#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# 01_map_degradome.sh  — revised for bowtie2 environment
#
# WHY THIS SCRIPT REPLACES THE BOWTIE1 VERSION:
#   The original 01_map_degradome.sh used bowtie1 (-v N mismatch model).
#   The working pipeline (map-degradome-xrna-sepe.sh) uses bowtie2, which is
#   the installed aligner in the virus-pipeline conda environment.
#   Mixing aligners produced 0 mappings because:
#     1. bowtie1 binary was absent or non-functional in the environment
#     2. The bowtie1 index format (.ebwt) differs from bowtie2 (.bt2)
#     3. Raw (untrimmed) reads were passed to a script expecting trimmed reads
#
# SENSITIVITY ANALYSIS — NM TAG FILTERING:
#   With bowtie2 we cannot use the -v N flag (bowtie1 syntax).
#   Instead we map ONCE and filter the resulting BAM by the NM tag
#   (edit distance reported per read by bowtie2):
#     NM<=0  exact match only   (equivalent to bowtie1 -v 0)
#     NM<=1  up to 1 mismatch   (equivalent to bowtie1 -v 1)
#     NM<=2  up to 2 mismatches (equivalent to bowtie1 -v 2)
#   CPM bedgraphs are generated for each NM level and feed directly into
#   02_plot_xrna.py and 03_peak_concordance.py.
#
# REFERENCE STRATEGY — combined host + virus:
#   Reads are mapped to a concatenated host+virus FASTA.
#   A read from a plant transcript with partial similarity to TuMV will
#   receive a low MAPQ when host sequence competes.  MAPQ>=30 filtering
#   cleanly separates true viral reads from host background without any
#   virus-specific multi-mapper logic.
#
# Usage:
#   bash 01_map_degradome.sh [options]
#   (see --help for full list)
# =============================================================================

# ── Defaults (overridden by flags or environment variables) ───────────────────
VIRUS_FA="${VIRUS_FA:-}"
HOST_FA="${HOST_FA:-}"
READS="${READS:-}"
OUT="${OUT:-xrna}"
UTR3_BED="${UTR3_BED:-refs/virus.3utr.bed}"
ADAPTER="${ADAPTER:-TGGAATTCTCGGGTGCCAAGG}"   # TruSeq small RNA 3' adapter
THREADS="${THREADS:-$(nproc)}"
SKIP_TRIM=0
(( THREADS > 64 )) && THREADS=64

# ── Helpers ───────────────────────────────────────────────────────────────────
die()  { echo ""; echo "ERROR: $*" >&2; exit 1; }
log()  { echo "[$(date '+%H:%M:%S')] $*"; }
need() {
  command -v "$1" >/dev/null 2>&1 \
    || die "Missing dependency: $1 — is the virus-pipeline conda env active?"
}

usage() {
cat <<EOF
Usage: $(basename "$0") [options]

Required:
  --virus  FILE   Virus reference FASTA (e.g. virus/TuMV.fa)

Optional:
  --host   FILE   Host reference FASTA (e.g. host/arabidopsis.fa)
                  If provided, reads are mapped to a combined host+virus
                  reference; MAPQ>=30 then cleanly separates viral reads.
  --reads  FILE   SE FASTQ — raw or trimmed (auto-detected in raw/ if absent)
  --out    STR    Output prefix [xrna]
  --utr    FILE   3'UTR BED annotation [refs/virus.3utr.bed]
  --adapter STR   3' adapter sequence [TruSeq small RNA default]
  --threads INT   CPU threads [all available cores, capped at 64]
  --skip_trim     Treat --reads as already adapter-trimmed (skip cutadapt)
  -h|--help

Environment variables with the same names (VIRUS_FA, HOST_FA, READS, etc.)
are also accepted and override defaults.

Examples:
  # With host genome (recommended):
  bash 01_map_degradome.sh \\
    --virus  virus/TuMV.fa \\
    --host   host/arabidopsis.fa \\
    --reads  raw/sample.fastq.gz \\
    --out    tumv_sample \\
    --utr    refs/TuMV.3utr.bed

  # Reuse trimmed reads from existing pipeline run:
  bash 01_map_degradome.sh \\
    --virus  virus/TuMV.fa \\
    --reads  trimmed/sample.trim.fastq.gz \\
    --out    tumv_sample \\
    --skip_trim
EOF
exit 0
}

# ── Argument parsing ──────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
  case "$1" in
    --virus)     VIRUS_FA="${2:-}";   shift 2 ;;
    --host)      HOST_FA="${2:-}";    shift 2 ;;
    --reads)     READS="${2:-}";      shift 2 ;;
    --out)       OUT="${2:-}";        shift 2 ;;
    --utr)       UTR3_BED="${2:-}";   shift 2 ;;
    --adapter)   ADAPTER="${2:-}";    shift 2 ;;
    --threads)   THREADS="${2:-}";    shift 2 ;;
    --skip_trim) SKIP_TRIM=1;         shift 1 ;;
    -h|--help)   usage ;;
    *) die "Unknown argument: $1 (use --help)" ;;
  esac
done

# ── Validate required inputs ──────────────────────────────────────────────────
[[ -n "$VIRUS_FA" ]] || die "--virus is required (path to virus FASTA)"
[[ -f "$VIRUS_FA" ]] || die "Virus FASTA not found: $VIRUS_FA"
[[ -n "$HOST_FA" && ! -f "$HOST_FA" ]] && die "HOST_FA set but not found: $HOST_FA"

# ── Check dependencies ────────────────────────────────────────────────────────
need bowtie2
need bowtie2-build
need samtools
need bedtools
need cutadapt
need awk

# samtools view -e expression syntax requires >= 1.13
ST_VER=$(samtools --version | awk 'NR==1{print $2}')
ST_MAJ=$(echo "$ST_VER" | cut -d. -f1)
ST_MIN=$(echo "$ST_VER" | cut -d. -f2)
if [[ "$ST_MAJ" -lt 1 ]] || { [[ "$ST_MAJ" -eq 1 ]] && [[ "$ST_MIN" -lt 13 ]]; }; then
  die "samtools >= 1.13 required for NM tag filtering (found: $ST_VER)
       Update with: conda update -n virus-pipeline samtools"
fi
log "samtools version: $ST_VER ✓"

log "============================================================"
log " Degradome → xrNA mapping pipeline (bowtie2 / NM-stratified)"
log "============================================================"
log " Virus FASTA : $VIRUS_FA"
log " Host FASTA  : ${HOST_FA:-[none — virus only reference]}"
log " Reads       : ${READS:-[will auto-detect in raw/]}"
log " Output      : $OUT"
log " 3'UTR BED   : $UTR3_BED"
log " Threads     : $THREADS"
log " Skip trim   : $SKIP_TRIM"
log "============================================================"

mkdir -p refs logs trimmed aln tracks

# =============================================================================
# STEP 1 — Build combined reference and bowtie2 index
# =============================================================================
log ""
log "=== STEP 1 / 5 — Reference preparation ==="

# Combined FASTA (virus [+ host])
if [[ ! -f refs/host_virus.fa ]]; then
  if [[ -n "$HOST_FA" ]]; then
    log "Concatenating virus + host → refs/host_virus.fa"
    cat "$VIRUS_FA" "$HOST_FA" > refs/host_virus.fa
  else
    log "No host FASTA — using virus FASTA only"
    cp "$VIRUS_FA" refs/host_virus.fa
  fi
else
  log "refs/host_virus.fa already present — skipping concatenation"
fi

# bowtie2 index: rebuild if FASTA is newer than index
if [[ ! -f refs/host_virus.1.bt2 ]] \
   || [[ refs/host_virus.fa -nt refs/host_virus.1.bt2 ]]; then
  log "Building bowtie2 index → refs/host_virus"
  bowtie2-build refs/host_virus.fa refs/host_virus \
    2>&1 | tee logs/bowtie2-build.log
  log "Index built"
else
  log "bowtie2 index up to date — skipping rebuild"
fi

# Virus genome sizes file for bedtools (chrom<TAB>length)
if [[ ! -f refs/virus.genome ]]; then
  log "Generating refs/virus.genome"
  awk '
    /^>/{
      if (NR>1){ print name"\t"len }
      name = substr($0,2)
      sub(/ .*/,"",name)
      len = 0
      next
    }
    { gsub(/\r/,""); len += length($0) }
    END{ print name"\t"len }
  ' "$VIRUS_FA" | LC_ALL=C sort -k1,1 > refs/virus.genome
fi

# Virus contig names (for samtools view extraction later)
grep '^>' "$VIRUS_FA" | sed 's/^>//; s/ .*//' > refs/virus.contigs.txt

log "Virus contigs:"
sed 's/^/  /' refs/virus.contigs.txt
log "Genome sizes:"
column -t refs/virus.genome | sed 's/^/  /'

# =============================================================================
# STEP 2 — Adapter trimming
# =============================================================================
log ""
log "=== STEP 2 / 5 — Adapter trimming ==="

# Auto-detect reads if not provided via --reads
if [[ -z "$READS" ]]; then
  log "No --reads provided; searching raw/ ..."
  READS=$(ls raw/*.fastq.gz raw/*.fq.gz raw/*.fastq raw/*.fq 2>/dev/null \
          | head -1 || true)
  [[ -n "$READS" ]] || die "No FASTQ found in raw/ — use --reads to specify the file"
  log "Auto-detected: $READS"
fi
[[ -f "$READS" ]] || die "Reads file not found: $READS"

# Derive clean sample name
SAMPLE=$(basename "$READS")
for EXT in .fastq.gz .fq.gz .fastq .fq .trim; do
  SAMPLE="${SAMPLE%$EXT}"
done

TRIMMED="trimmed/${SAMPLE}.trim.fastq.gz"

if [[ "$SKIP_TRIM" -eq 1 ]]; then
  log "--skip_trim: using reads as-is → $READS"
  TRIMMED="$READS"
elif [[ -f "$TRIMMED" ]]; then
  log "Trimmed file exists: $TRIMMED — skipping cutadapt"
else
  log "Running cutadapt on: $READS"
  log "  3' adapter  : $ADAPTER"
  log "  Length range: 18–26 nt"
  log "  Quality     : Q20"
  cutadapt \
    -a "$ADAPTER" \
    --minimum-length 18 \
    --maximum-length 26 \
    -q 20 \
    --trim-n \
    -o "$TRIMMED" \
    "$READS" \
    2>&1 | tee logs/cutadapt.log
  log "Trimming done → $TRIMMED"
fi

# Read length QC — always printed; critical sanity check
# NOTE: pipefail is temporarily disabled around head commands.
# When head exits after N lines it closes the pipe, sending SIGPIPE to
# upstream awk (exit 141). With pipefail active, set -e treats this as a
# fatal error and kills the script silently. Disabling pipefail for these
# display-only blocks is safe because we do not need their exit status.
log "Read length distribution (up to 500k reads sampled):"
set +o pipefail
{ zcat "$TRIMMED" 2>/dev/null || cat "$TRIMMED"; } \
  | awk 'NR%4==2{ print length($0) }' \
  | head -n 500000 \
  | sort -n | uniq -c \
  | awk '{ printf "  %3s nt : %s reads\n", $2, $1 }'
set -o pipefail

# Check maximum read length and warn if not trimmed
set +o pipefail
MAX_LEN=$(
  { zcat "$TRIMMED" 2>/dev/null || cat "$TRIMMED"; } \
  | awk 'NR%4==2{ print length($0) }' \
  | head -n 500000 \
  | sort -n | tail -1
)
set -o pipefail
MAX_LEN="${MAX_LEN:-0}"   # default to 0 if subshell returned empty
if (( MAX_LEN > 30 )); then
  log ""
  log "  WARNING: reads up to ${MAX_LEN} nt after trimming."
  log "  Degradome reads should be 18–26 nt. Reads longer than 30 nt"
  log "  suggest adapter trimming was incomplete, or --skip_trim was"
  log "  passed on untrimmed data. Mapping rate will likely be low."
  log ""
fi

# =============================================================================
# STEP 3 — Map with bowtie2
# =============================================================================
log ""
log "=== STEP 3 / 5 — Alignment (bowtie2) ==="

ALLBAM="aln/${OUT}.all.bam"

if [[ ! -f "$ALLBAM" ]]; then
  log "Mapping to refs/host_virus..."
  log "  --end-to-end  : full-read alignment (correct for short trimmed reads)"
  log "  -N 1 -L 18    : allow 1 mismatch in seed, seed length = 18 nt"
  log "  --score-min L,0,-0.4 : ~1-2 mismatches permitted across 20-22 nt read"
  log "  --no-unal     : suppress unmapped reads from BAM output"
  bowtie2 \
    -p "$THREADS" \
    --end-to-end \
    -N 1 \
    -L 18 \
    --no-unal \
    --score-min "L,0,-0.4" \
    -x refs/host_virus \
    -U "$TRIMMED" \
    2> logs/bowtie2.log \
  | samtools sort -@ "$THREADS" -o "$ALLBAM" -
  samtools index -@ "$THREADS" "$ALLBAM"
else
  log "$ALLBAM exists — skipping alignment"
fi

log "Alignment summary:"
sed 's/^/  /' logs/bowtie2.log

# =============================================================================
# STEP 4 — Extract viral unique-mapper reads (MAPQ >= 30)
# =============================================================================
log ""
log "=== STEP 4 / 5 — Viral read extraction (MAPQ >= 30) ==="

VIRUSBAM="aln/${OUT}.virus.q30.bam"

if [[ ! -f "$VIRUSBAM" ]]; then
  log "Filtering MAPQ>=30 reads on viral contigs..."
  #
  # With bowtie2 mapping to a combined host+virus reference:
  #   - A read uniquely mapping to TuMV gets MAPQ ~42
  #   - A read with equal or better matches in the host gets MAPQ < 30
  # MAPQ>=30 is therefore equivalent to unique-mapper filtering and avoids
  # the host-contamination problem that affects virus-only references.
  #
  samtools view \
    -@ "$THREADS" \
    -b \
    -q 30 \
    "$ALLBAM" \
    $(cat refs/virus.contigs.txt) \
    > "$VIRUSBAM"
  samtools index -@ "$THREADS" "$VIRUSBAM"
else
  log "$VIRUSBAM exists — skipping"
fi

VIRAL_TOTAL=$(samtools view -c -F 2304 "$VIRUSBAM")
log "Viral unique-mapper reads (MAPQ>=30): $VIRAL_TOTAL"

if [[ "$VIRAL_TOTAL" -eq 0 ]]; then
  log ""
  log "  FATAL: 0 viral reads after MAPQ>=30 filtering."
  log "  Diagnostic commands:"
  log "    # Total mapped (any MAPQ):"
  log "    samtools view -c $ALLBAM"
  log "    # Per-contig breakdown:"
  log "    samtools idxstats $ALLBAM | column -t | head -20"
  log "    # Virus contig names in reference:"
  log "    grep '>' $VIRUS_FA | head"
  log "    # Virus contig names in contig list:"
  log "    cat refs/virus.contigs.txt"
  log "    # Check MAPQ distribution:"
  log "    samtools view $ALLBAM | awk '{print \$5}' | sort -n | uniq -c | tail -10"
  die "0 viral reads — see diagnostic commands above"
fi

log "Per-contig read counts:"
samtools idxstats "$VIRUSBAM" \
  | awk '$3>0{ printf "  %-35s %s reads\n", $1, $3 }'

# =============================================================================
# STEP 5 — NM-stratified sensitivity analysis + CPM bedgraphs
# =============================================================================
log ""
log "=== STEP 5 / 5 — NM-stratified CPM bedgraphs ==="
log ""
log "NM = edit distance (mismatches) between read and reference."
log "Filtering by NM simulates re-running at different mismatch tolerances"
log "without re-aligning. This is the bowtie2 equivalent of bowtie1 -v 0/1/2."

printf "nm_filter\tviral_reads\tpct_of_total\n" > logs/nm_sensitivity.tsv

for NM in 0 1 2; do
  log ""
  log "--- NM <= ${NM} ---"
  NMBAM="aln/${OUT}.virus.NM${NM}.bam"

  if [[ ! -f "$NMBAM" ]]; then
    # samtools view -e uses htslib filter expressions (samtools >= 1.13)
    samtools view \
      -@ "$THREADS" \
      -b \
      -e "[NM] <= ${NM}" \
      "$VIRUSBAM" \
      > "$NMBAM"
    samtools index -@ "$THREADS" "$NMBAM"
  fi

  NM_COUNT=$(samtools view -c -F 2304 "$NMBAM")
  PCT=$(awk -v n="$NM_COUNT" -v t="$VIRAL_TOTAL" \
    'BEGIN{ printf "%.1f", (t>0 ? n/t*100 : 0) }')
  printf "NM<=%s\t%s\t%s%%\n" "$NM" "$NM_COUNT" "$PCT" \
    >> logs/nm_sensitivity.tsv
  log "  Reads: ${NM_COUNT}  (${PCT}% of viral total)"

  # Handle empty BAM gracefully
  if [[ "$NM_COUNT" -eq 0 ]]; then
    log "  WARNING: 0 reads — writing empty bedgraphs"
    for STRAND in plus minus; do
      : > "tracks/${OUT}_NM${NM}.${STRAND}.5p.cpm.bedgraph"
    done
    continue
  fi

  NM_SCALE=$(awk -v n="$NM_COUNT" \
    'BEGIN{ printf "%.10f", 1000000/n }')

  for STRAND in plus minus; do
    [[ "$STRAND" == "plus" ]] && SOPT="+" || SOPT="-"
    BG="tracks/${OUT}_NM${NM}.${STRAND}.5p.cpm.bedgraph"

    bedtools genomecov \
      -5 \
      -strand "$SOPT" \
      -ibam   "$NMBAM" \
      -g      refs/virus.genome \
      -bg \
    | awk -v sc="$NM_SCALE" \
        'BEGIN{ OFS="\t" }
         { printf "%s\t%d\t%d\t%.6f\n", $1, $2, $3, $4*sc }' \
    | LC_ALL=C sort -k1,1 -k2,2n \
    > "$BG"
    log "  Written: $BG"
  done
done

# ── Sensitivity table interpretation ─────────────────────────────────────────
log ""
log "NM sensitivity summary:"
column -t logs/nm_sensitivity.tsv | sed 's/^/  /'

NM0=$(awk 'NR==2{ print $2 }' logs/nm_sensitivity.tsv)
NM1=$(awk 'NR==3{ print $2 }' logs/nm_sensitivity.tsv)
NM2=$(awk 'NR==4{ print $2 }' logs/nm_sensitivity.tsv)
GAIN_01=$(( NM1 - NM0 ))
GAIN_12=$(( NM2 - NM1 ))
PCT_01=$(awk -v g="$GAIN_01" -v b="$NM0" \
  'BEGIN{ printf "%.1f", (b>0 ? g/b*100 : 0) }')
log ""
log "  Reads gained allowing 1 mismatch  (NM0 → NM1): ${GAIN_01}  (+${PCT_01}%)"
log "  Reads gained allowing 2 mismatches (NM1 → NM2): ${GAIN_12}"
if (( GAIN_01 < NM0 / 10 )); then
  log "  >> NM0→NM1 gain <10%: peaks are dominated by exact-match reads."
  log "     Mismatch tolerance is unlikely to affect peak calls."
else
  log "  >> NM0→NM1 gain is substantial (${PCT_01}%)."
  log "     Inspect NM composition at peak positions carefully using"
  log "     03_peak_concordance.py --bams."
fi

# ── Full-library CPM bedgraphs (primary output for downstream analysis) ───────
log ""
log "Writing full-library CPM bedgraphs (all MAPQ>=30 viral reads)..."

FULL_SCALE=$(awk -v n="$VIRAL_TOTAL" \
  'BEGIN{ printf "%.10f", 1000000/n }')

for STRAND in plus minus; do
  [[ "$STRAND" == "plus" ]] && SOPT="+" || SOPT="-"
  BG="tracks/${OUT}.${STRAND}.5p.cpm.bedgraph"

  bedtools genomecov \
    -5 \
    -strand "$SOPT" \
    -ibam   "$VIRUSBAM" \
    -g      refs/virus.genome \
    -bg \
  | awk -v sc="$FULL_SCALE" \
      'BEGIN{ OFS="\t" }
       { printf "%s\t%d\t%d\t%.6f\n", $1, $2, $3, $4*sc }' \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > "$BG"
  log "  Written: $BG"
done

# 3'UTR subset (if BED available)
if [[ -f "$UTR3_BED" ]]; then
  log "Subsetting to 3'UTR region ($UTR3_BED)..."
  for STRAND in plus minus; do
    bedtools intersect \
      -a "tracks/${OUT}.${STRAND}.5p.cpm.bedgraph" \
      -b "$UTR3_BED" \
      -wa -u \
    | LC_ALL=C sort -k1,1 -k2,2n \
    > "tracks/${OUT}.${STRAND}.5p.3utr.cpm.bedgraph"
    log "  Written: tracks/${OUT}.${STRAND}.5p.3utr.cpm.bedgraph"
  done
else
  log "No 3'UTR BED at $UTR3_BED — skipping UTR subset tracks"
fi

# =============================================================================
# Final summary
# =============================================================================
log ""
log "============================================================"
log " Done."
log "============================================================"
log ""
log " Outputs:"
log "   logs/bowtie2.log                  alignment rate"
log "   logs/nm_sensitivity.tsv           reads per NM level"
log "   aln/${OUT}.virus.q30.bam         viral reads (MAPQ>=30)"
log "   aln/${OUT}.virus.NM{0,1,2}.bam  NM-filtered subsets"
log "   tracks/${OUT}.{plus,minus}.5p.cpm.bedgraph"
log "   tracks/${OUT}_NM{0,1,2}.{plus,minus}.5p.cpm.bedgraph"
log ""
log " Next steps:"
log ""
log " 1) Call peaks for each NM level:"
log "    for NM in 0 1 2; do"
log "      python3 02_plot_xrna.py \\"
log "        --plus  tracks/${OUT}_NM\${NM}.plus.5p.cpm.bedgraph \\"
log "        --minus tracks/${OUT}_NM\${NM}.minus.5p.cpm.bedgraph \\"
log "        --utr   $UTR3_BED \\"
log "        --out   ${OUT}_NM\${NM}"
log "    done"
log ""
log " 2) Concordance analysis:"
log "    python3 03_peak_concordance.py \\"
log "      --peaks  ${OUT}_NM0.peaks.tsv \\"
log "               ${OUT}_NM1.peaks.tsv \\"
log "               ${OUT}_NM2.peaks.tsv \\"
log "      --labels NM0 NM1 NM2 \\"
log "      --bams   aln/${OUT}.virus.NM0.bam \\"
log "               aln/${OUT}.virus.NM1.bam \\"
log "               aln/${OUT}.virus.NM2.bam \\"
log "      --out    ${OUT}.concordance"
log "============================================================"
