# Potyvirus xRNA Degradome Pipeline

A bioinformatics pipeline for identifying evidence of exoribonuclease-resistant RNA (xRNA) structures in potyvirus 3′UTRs using degradome (PARE-seq) sequencing data. Developed as part of a structural conservation and functional analysis of potyvirus 3′UTRs.

---

## Biological Background

In flaviviruses, highly structured elements in the 3′UTR stall the host 5′→3′ exoribonuclease XRN1 (XRN4 in plants), generating stable subgenomic RNAs known as sfRNAs or xRNAs. These structures are identified in degradome data by an accumulation of 5′ ends precisely at the 5′ boundary of the blocking RNA fold.

This pipeline tests whether an analogous mechanism operates in potyvirus 3′UTRs, using degradome sequencing from infected plants as independent functional evidence alongside structural conservation data (LocaRNA/covariance analysis). The approach is speculative — XRN4 stalling has not been demonstrated in potyviruses — and the degradome evidence presented here is circumstantial without XRN4 knockout validation.

**Key analytical strategy:**

- Map degradome reads to a combined host+virus reference with `bowtie2`
- Generate CPM-normalised 5′ end bedgraphs (plus and minus strand separately)
- Call peaks at each NM mismatch level (NM≤0, NM≤1, NM≤2) independently
- Identify **robust peaks**: positions called under all three NM thresholds
- Quantify the NM tag composition at each robust peak to confirm results are not driven by permissive alignment

---

## Pipeline Overview

```
Adapter-trimmed FASTQ
        │
        ▼
01_map_degradome.sh      Trim → bowtie2 → extract viral reads (MAPQ≥30)
                         → NM-stratified BAMs + CPM bedgraphs
        │
        ▼
02_plot_xrna.py          Peak calling for each NM level
                         Full-genome + 3′UTR zoom plots
        │
        ▼
03_peak_concordance.py   Robust peak identification
                         Spearman CPM correlation across NM levels
                         NM tag composition at peak positions
        │
        ▼
04_xrna_bundle.sh        BED → windowed BED → FASTA
                         (input for RNAfold / LocaRNA)
```

Run everything with the master script:

```bash
bash 00_run_pipeline.sh \
  --virus virus/TuMV.fasta \
  --host  host/arabidopsis.fa \
  --reads raw_in/sample.fastq.gz \
  --utr   refs/TuMV.3utr.bed \
  --out   TuMV_xrna
```

---

## Requirements

### Software

| Tool | Version tested | Purpose |
|---|---|---|
| `bowtie2` | ≥ 2.4 | Read alignment |
| `samtools` | **≥ 1.13** | BAM filtering; NM expression syntax |
| `bedtools` | ≥ 2.26 | Coverage and interval operations |
| `cutadapt` | ≥ 4.0 | Adapter trimming |
| Python | ≥ 3.8 | Peak calling and concordance analysis |
| `pandas` | any | Data handling |
| `numpy` | any | Array operations |
| `matplotlib` | any | Plotting |

> **Note:** `samtools ≥ 1.13` is required for the `-e "[NM] <= N"` expression filter used in NM-stratified sensitivity analysis. The pipeline will check this and report the version found.

### Conda environment (recommended)

```bash
conda create -n xrna-pipeline python=3.10 \
  bowtie2 samtools bedtools cutadapt \
  pandas numpy matplotlib -c conda-forge -c bioconda

conda activate xrna-pipeline
```

---

## Installation

```bash
git clone https://github.com/YOUR_USERNAME/potyvirus-xrna-pipeline.git
cd potyvirus-xrna-pipeline
chmod +x *.sh
```

---

## Input Files

| File | Description |
|---|---|
| Virus FASTA | Reference genome (e.g. `TuMV_NC_002509.2.fasta`) |
| Host FASTA | Plant genome/transcriptome (strongly recommended; improves read specificity) |
| Degradome FASTQ | Raw or trimmed single-end reads from a PARE-seq/degradome library |
| 3′UTR BED | Coordinates of the viral 3′UTR (`chrom start end`) |

> **Adapter trimming** is performed internally by the pipeline using `cutadapt`. If your reads are already trimmed, pass `--skip_trim`. Degradome reads should be 18–26 nt after trimming.

---

## Usage

### Full pipeline (recommended)

```bash
bash 00_run_pipeline.sh \
  --virus   virus/TuMV.fasta \
  --host    host/arabidopsis.fa \
  --reads   raw_in/SRR8303018.fastq.gz \
  --utr     refs/TuMV.3utr.bed \
  --out     TuMV_xrna \
  --threads 8
```

`--ref` is accepted as an alias for `--virus` for convenience.

### Step-by-step

```bash
# Step 1: Map and generate NM-stratified bedgraphs
bash 01_map_degradome.sh \
  --virus  virus/TuMV.fasta \
  --host   host/arabidopsis.fa \
  --reads  raw_in/SRR8303018.fastq.gz \
  --out    TuMV_xrna \
  --utr    refs/TuMV.3utr.bed

# Step 2: Call peaks for each NM level
for NM in 0 1 2; do
  python3 02_plot_xrna.py \
    --plus  tracks/TuMV_xrna_NM${NM}.plus.5p.cpm.bedgraph \
    --minus tracks/TuMV_xrna_NM${NM}.minus.5p.cpm.bedgraph \
    --utr   refs/TuMV.3utr.bed \
    --out   TuMV_xrna_NM${NM}
done

# Step 3: Concordance analysis and NM composition
python3 03_peak_concordance.py \
  --peaks  TuMV_xrna_NM0.peaks.tsv \
           TuMV_xrna_NM1.peaks.tsv \
           TuMV_xrna_NM2.peaks.tsv \
  --labels NM0 NM1 NM2 \
  --bams   aln/TuMV_xrna.virus.NM0.bam \
           aln/TuMV_xrna.virus.NM1.bam \
           aln/TuMV_xrna.virus.NM2.bam \
  --out    TuMV_xrna.concordance

# Step 4: Extract FASTA windows around robust peaks
bash 04_xrna_bundle.sh \
  --peaks  TuMV_xrna.concordance.robust_peaks.tsv \
  --fasta  virus/TuMV.fasta \
  --sizes  refs/virus.genome \
  --out    TuMV_xrna.candidates \
  --up     60 \
  --down   120 \
  --strand both \
  --merge
```

### All options

**`00_run_pipeline.sh` / `01_map_degradome.sh`**

| Flag | Default | Description |
|---|---|---|
| `--virus` / `--ref` | required | Virus reference FASTA |
| `--host` | — | Host FASTA (recommended) |
| `--reads` | auto-detect in `raw/` | FASTQ input |
| `--out` | `xrna` | Output prefix |
| `--utr` | `refs/virus.3utr.bed` | 3′UTR BED annotation |
| `--adapter` | TruSeq small RNA | 3′ adapter sequence |
| `--threads` | all cores (max 64) | CPU threads |
| `--skip_trim` | off | Skip cutadapt (reads already trimmed) |

**`02_plot_xrna.py`**

| Flag | Default | Description |
|---|---|---|
| `--plus` | required | Plus-strand CPM bedgraph |
| `--minus` | — | Minus-strand CPM bedgraph |
| `--utr` | — | 3′UTR BED for annotation and zoom plot |
| `--out` | `out` | Output prefix |
| `--min_cpm` | `5.0` | Absolute CPM floor for peak calling |
| `--bg_fold` | `0` | Peak must exceed N × local background mean (±500 nt); 0 = disabled |
| `--w` | `3` | Local maxima half-window in bp |

**`04_xrna_bundle.sh`**

| Flag | Default | Description |
|---|---|---|
| `--peaks` | required | Robust peaks TSV |
| `--fasta` | required | Virus FASTA |
| `--sizes` | required | Genome sizes (`refs/virus.genome`) |
| `--out` | `candidates` | Output prefix |
| `--up` | `60` | nt upstream of peak |
| `--down` | `120` | nt downstream of peak |
| `--strand` | `both` | `plus` / `minus` / `both` |
| `--merge` | off | Merge overlapping windows (strand-aware) |

---

## Output Files

```
refs/
  host_virus.fa               combined reference FASTA
  host_virus.*.bt2            bowtie2 index
  virus.genome                chromosome sizes (virus only)
  virus.contigs.txt           viral contig names

logs/
  bowtie2.log                 alignment summary (overall rate)
  cutadapt.log                trimming summary
  nm_sensitivity.tsv          read counts per NM level
  summary.mapping.txt         per-sample mapping stats

trimmed/
  {sample}.trim.fastq.gz      adapter-trimmed reads

aln/
  {out}.all.bam               all mapped reads (host + virus)
  {out}.virus.q30.bam         viral unique-mappers (MAPQ≥30)
  {out}.virus.NM{0,1,2}.bam  NM-filtered subsets for sensitivity analysis

tracks/
  {out}.plus.5p.cpm.bedgraph          full-library 5′ CPM (plus strand)
  {out}.minus.5p.cpm.bedgraph         full-library 5′ CPM (minus strand)
  {out}_NM{0,1,2}.plus.5p.cpm.bedgraph   NM-stratified bedgraphs
  {out}.plus.5p.3utr.cpm.bedgraph     3′UTR subset bedgraph

{out}_NM{0,1,2}.peaks.tsv            peaks per NM level (chrom/pos/strand/cpm)
{out}_NM{0,1,2}.{chrom}.plus.png     full-genome track plot
{out}_NM{0,1,2}.{chrom}.plus.3utr.png  3′UTR zoom (±200 nt)

{out}.concordance.robust_peaks.tsv   peaks called under ALL NM levels
{out}.concordance.nm_composition.tsv NM tag breakdown at each robust peak
{out}.concordance.peak_counts.png    bar chart: peaks per NM level
{out}.concordance.cpm_correlation.png  Spearman scatter (CPM stability)
{out}.concordance.nm_composition.png   stacked bar of NM read fractions
{out}.concordance.summary.txt        methods-ready text summary

{out}.candidates.plus.fa             FASTA windows (input for RNAfold/LocaRNA)
{out}.candidates.plus.bed            peak BED
{out}.candidates.plus.win.bed        windowed BED
{out}.candidates.plus.win.merged.bed merged windows (if --merge used)
```

---

## Design Decisions

### Why bowtie2 with MAPQ≥30 rather than bowtie with -m 1?

The installed aligner in this environment is `bowtie2`. The original prototype used `bowtie` (bowtie1) with `-v N -m 1` to approximate different mismatch tolerances, which produced 0 mappings because the bowtie1 binary was absent.

With `bowtie2`, uniqueness is handled by MAPQ: a read mapping uniquely to the virus in a combined host+virus reference receives MAPQ ~42; a read with equal or better matches in the host receives MAPQ < 30. This approach is more principled than bowtie1's `-m 1` because it accounts for host competition rather than just counting viral mapping locations.

### Why NM tag filtering instead of re-running the aligner?

`bowtie2` does not expose a simple "allow exactly N mismatches" flag equivalent to `bowtie -v N`. Instead we map once and filter the BAM by the `NM` tag (edit distance per read). This achieves the same sensitivity analysis in a single alignment run with no index rebuilding.

### Why a combined host+virus reference?

Mapping to the virus genome alone risks assigning host-derived reads to the virus wherever weak sequence similarity exists. The combined reference forces these reads to compete with the host, suppressing them via low MAPQ. This is essential for a 10 kb viral genome embedded in a 100–900 Mb host genome context.

### Bedgraph interval expansion

Bedgraph format defines half-open intervals `[start, end)` which may span multiple nucleotides (commonly in zero-coverage regions). The original `plot_xrna.py` used only the `start` coordinate, silently discarding multi-nt intervals. The revised version expands every interval to per-nucleotide resolution before peak calling.

---

## Interpreting Results

### What a positive xRNA result looks like

| Evidence | Interpretation |
|---|---|
| Sharp CPM peak on plus strand at 3′ end of genome | Consistent with XRN4 stalling |
| Peak called under all NM levels (robust peak) | Not an alignment artefact |
| ≥90% NM=0 reads at peak position | Result independent of mismatch tolerance |
| Peak CPM >> coding region maximum | Signal is 3′UTR-specific |
| Peak position matches 5′ boundary of predicted structure | Mechanistically consistent with stalling |
| No equivalent peak on minus strand at same position | Not a replication or antisense artefact |

### What this pipeline cannot prove

A degradome peak in the 3′UTR is **consistent with** but does not **prove** XRN4 stalling. Alternative explanations producing identical signal include:

- **miRNA/vsiRNA-directed RISC cleavage** at the same position
- **Cotranslational decay** with ribosome drop-off
- **Decapping-independent 5′→3′ decay** intermediates unrelated to XRN4

The definitive experiment is degradome from *Arabidopsis xrn4* mutant plants infected with the poty: the stalling peak should disappear in the absence of XRN4. Corroborating evidence from an in vitro XRN1 resistance assay and a northern blot detecting the discrete xRNA product would make the xRNA interpretation publishable as a primary finding.

### miRNA target exclusion

For each robust peak, check whether the position corresponds to a predicted miRNA or vsiRNA cleavage site (position 10–11 of the guide RNA). If the peak aligns with the 5′ boundary of the conserved LocaRNA structure but not with any predicted small RNA target site, the XRN4 stalling interpretation is strengthened.

```bash
# Predict host miRNA target sites in the viral 3'UTR
# (requires TargetFinder or psRNATarget)
perl TargetFinder.pl \
  -f virus.3utr.fa \
  -s host_mature_miRNA.fa \
  -c 5.0 \
  -o miRNA_targets_3utr.txt
```

---

## Example Results (TuMV — NC_002509.2)

Applied to public degradome data from TuMV-infected plants (SRR8303018):

- **24 robust peaks** called identically at NM≤0, NM≤1, and NM≤2
- **100% NM=0 reads** at all 24 peak positions — results are entirely independent of mismatch tolerance
- Peak cluster spanning **positions 9,513–9,814** on the plus strand (last ~320 nt; 3′UTR region)
- Dominant peak at **position 9,778** (49,098 CPM) — 57 nt from genome terminus
- One minus-strand outlier at position 971 (likely unrelated to xRNA biology)

The clustering of high-CPM peaks at the 3′ terminus of the genome, with a dominant stalling signal ~57–320 nt from the poly-A tail, is consistent with XRN4 encountering a structured element in the TuMV 3′UTR.

---

## Limitations

- This pipeline provides **circumstantial** evidence for xRNA structures. It should be combined with structural conservation data (LocaRNA, CMfinder, covariance analysis), in vitro XRN resistance assays, and if possible degradome from XRN4 knockout plants.
- The approach assumes degradome reads represent **5′-monophosphate** RNA ends. Standard PARE-seq/degradome protocols capture these; confirm your library preparation is compatible.
- Potyvirus HCPro suppresses plant RNA silencing, which may elevate background noise in the degradome relative to uninfected or non-suppressor-encoding virus systems.
- A **host genome** should always be provided with `--host`. Without it, host-derived reads mapping to the small viral genome may inflate CPM values and generate spurious peaks.

---

## Citation

If you use this pipeline, please cite:

>If you use this pipeline, please cite this repository:
> Osundahunsi B (2026). xRNA-detector: potyvirus xRNA degradome pipeline.
> https://github.com/BOsun-ENPL/xRNA-detector 

Dependency citations:
- Langmead B & Salzberg SL (2012). Fast gapped-read alignment with Bowtie 2. *Nature Methods* 9:357–359
- Li H et al. (2009). The Sequence Alignment/Map format and SAMtools. *Bioinformatics* 25:2078–2079
- Quinlan AR & Hall IM (2010). BEDTools. *Bioinformatics* 26:841–842
- Martin M (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 17:10–12

---

## License

MIT License — see `LICENSE` for details.

:wq
:x

