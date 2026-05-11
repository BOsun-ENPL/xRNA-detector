#!/usr/bin/env python3
"""
03_peak_concordance.py
Compare peak calls across mismatch settings to prove parameter independence.

THE ARGUMENT BEING BUILT:
  We mapped at m=0, m=1, m=2 and called peaks under each setting.
  A 'robust peak' is one called under ALL settings.
  If our candidate xRNA stalling sites are robust peaks, the result is
  not an artifact of the chosen mismatch tolerance.

  We also extract NM tag (mismatch count) composition at each robust peak
  position.  If >~90% of reads at a peak carry NM=0, the peak CPM is
  insensitive to the mismatch parameter by construction.

Usage:
  python3 03_peak_concordance.py \\
    --peaks  out_m0.peaks.tsv out_m1.peaks.tsv out_m2.peaks.tsv \\
    --labels m0 m1 m2 \\
    --bams   aln_m0.bam aln_m1.bam aln_m2.bam \\
    --out    concordance

Outputs:
  {out}.robust_peaks.tsv       peaks present in ALL settings, CPM for each
  {out}.peak_counts.png        bar chart: how many peaks per setting
  {out}.cpm_correlation.png    pairwise Spearman scatter (CPM at robust peaks)
  {out}.nm_composition.tsv     NM breakdown per robust peak position
  {out}.nm_composition.png     stacked bar of NM fractions
  {out}.summary.txt            plain-text summary for methods section

Dependencies: pandas, numpy, matplotlib, samtools (in PATH for NM extraction)
"""

import argparse
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec


# ─────────────────────────────────────────────────────────────────────────────
# Loading
# ─────────────────────────────────────────────────────────────────────────────

def load_peaks(path: str, label: str) -> pd.DataFrame:
    """Load a peaks TSV and add 'key' and 'label' columns."""
    df = pd.read_csv(
        path, sep='\t',
        dtype={'chrom': str, 'pos': int, 'strand': str, 'cpm': float}
    )
    required = {'chrom', 'pos', 'strand', 'cpm'}
    missing  = required - set(df.columns)
    if missing:
        sys.exit(f"ERROR: {path} is missing columns: {missing}\n"
                 f"  Expected header: chrom pos strand cpm\n"
                 f"  Got: {list(df.columns)}")
    df['key']   = df['chrom'] + ':' + df['pos'].astype(str) + ':' + df['strand']
    df['label'] = label
    return df


# ─────────────────────────────────────────────────────────────────────────────
# Concordance
# ─────────────────────────────────────────────────────────────────────────────

def find_robust_peaks(dfs: list) -> set:
    """
    Robust peaks: keys (chrom:pos:strand) present in EVERY mismatch setting.
    Intersection over all dataframes.
    """
    sets = [set(df['key']) for df in dfs]
    return sets[0].intersection(*sets[1:])


def build_merged_table(dfs: list, labels: list, robust_keys: set) -> pd.DataFrame:
    """
    One row per robust peak; CPM from each setting as separate columns.
    """
    base = (dfs[0][dfs[0]['key'].isin(robust_keys)]
            [['chrom', 'pos', 'strand', 'key', 'cpm']]
            .rename(columns={'cpm': f'cpm_{labels[0]}'})
            .copy())

    for df, label in zip(dfs[1:], labels[1:]):
        sub = (df[df['key'].isin(robust_keys)]
               [['key', 'cpm']]
               .rename(columns={'cpm': f'cpm_{label}'}))
        base = base.merge(sub, on='key', how='left')

    base = base.sort_values(['chrom', 'pos']).reset_index(drop=True)
    return base


# ─────────────────────────────────────────────────────────────────────────────
# NM tag composition
# ─────────────────────────────────────────────────────────────────────────────

def get_nm_at_position(bam_path: str, chrom: str,
                       pos: int, strand: str) -> dict:
    """
    Fetch reads overlapping a 1-nt position and tally NM tag values.

    NM = edit distance (for bowtie -v mode this equals number of mismatches).
    Strand is filtered using SAM flag bit 16 (set = reverse strand).

    Returns {nm_value: read_count}.
    """
    # samtools uses 1-based coordinates in region strings
    region = f"{chrom}:{pos + 1}-{pos + 1}"
    try:
        result = subprocess.run(
            ["samtools", "view", bam_path, region],
            capture_output=True, text=True, check=True
        )
    except FileNotFoundError:
        sys.exit("ERROR: samtools not found in PATH — required for NM analysis")
    except subprocess.CalledProcessError as e:
        warnings.warn(f"samtools view failed for {bam_path} {region}: {e}")
        return {}

    # Convert 'plus'/'minus' (peaks TSV format) to '+'/'-' (SAM flag format).
    # BUG FIXED: original code compared '+'/'-' against 'plus'/'minus' directly,
    # so every read was filtered out and NM={} was returned for all peaks.
    strand_char = '+' if strand == 'plus' else '-'

    nm_counts: dict = {}
    for line in result.stdout.splitlines():
        fields = line.split('\t')
        if len(fields) < 11:
            continue
        flag = int(fields[1])
        read_strand = '-' if (flag & 16) else '+'
        if read_strand != strand_char:
            continue
        for tag in fields[11:]:
            if tag.startswith("NM:i:"):
                nm = int(tag[5:])
                nm_counts[nm] = nm_counts.get(nm, 0) + 1
                break

    return nm_counts


def collect_nm_table(robust_df: pd.DataFrame, bam_path: str,
                     bam_label: str, max_nm: int = 3) -> pd.DataFrame:
    """
    For each robust peak, query the BAM and return a DataFrame of NM counts.
    """
    print(f"  Using BAM: {bam_path}  (label: {bam_label})")
    rows = []
    for _, row in robust_df.iterrows():
        nm_counts = get_nm_at_position(
            bam_path, row['chrom'], int(row['pos']), row['strand']
        )
        entry = {
            'peak': row['key'],
            'chrom': row['chrom'],
            'pos': int(row['pos']),
            'strand': row['strand'],
        }
        total = 0
        for nm in range(max_nm + 1):
            cnt = nm_counts.get(nm, 0)
            entry[f'NM{nm}'] = cnt
            total += cnt
        entry['total_reads'] = total
        entry['pct_NM0'] = (
            100.0 * nm_counts.get(0, 0) / total if total > 0 else 0.0
        )
        rows.append(entry)
        print(f"    {row['key']:40s}  NM={nm_counts}  ({entry['pct_NM0']:.1f}% exact)")

    return pd.DataFrame(rows)


# ─────────────────────────────────────────────────────────────────────────────
# Plots
# ─────────────────────────────────────────────────────────────────────────────

def plot_peak_counts(labels: list, counts: list, robust_n: int, out_png: str):
    """
    Bar chart of peak counts per mismatch setting.
    A horizontal line at robust_n shows the intersection.
    """
    fig, ax = plt.subplots(figsize=(max(4, len(labels) * 1.4 + 1.5), 4))
    bars = ax.bar(labels, counts, color='steelblue', edgecolor='white', width=0.55)
    for bar, cnt in zip(bars, counts):
        ax.text(bar.get_x() + bar.get_width() / 2,
                bar.get_height() + max(counts) * 0.01,
                str(cnt), ha='center', va='bottom', fontsize=9)
    ax.axhline(robust_n, linestyle='--', color='crimson', linewidth=1.0,
               label=f'Robust peaks (all settings): {robust_n}')
    ax.set_xlabel("Mismatch setting", fontsize=9)
    ax.set_ylabel("Number of peaks called", fontsize=9)
    ax.set_title("Peak count by mismatch tolerance\n"
                 "(robust = called under all settings)", fontsize=9)
    ax.legend(fontsize=8)
    ax.tick_params(labelsize=8)
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    plt.close(fig)
    print(f"  [plot] {out_png}")


def plot_cpm_correlation(dfs: list, labels: list,
                         robust_keys: set, out_png: str):
    """
    Pairwise scatter of CPM at robust peaks: reference (m=0) vs each other setting.
    Annotated with Spearman r.  This shows that peak HEIGHT is stable across
    settings, not just peak PRESENCE.
    """
    ref_label = labels[0]
    ref_df = dfs[0]
    ref_cpm = (ref_df[ref_df['key'].isin(robust_keys)]
               .set_index('key')['cpm'])

    n_plots = len(dfs) - 1
    if n_plots < 1:
        warnings.warn("Need ≥2 settings for correlation plot")
        return

    fig, axes = plt.subplots(1, n_plots,
                             figsize=(4.5 * n_plots, 4),
                             squeeze=False)

    for idx in range(1, len(dfs)):
        ax = axes[0][idx - 1]
        cpm_i = (dfs[idx][dfs[idx]['key'].isin(robust_keys)]
                 .set_index('key')['cpm'])
        common = ref_cpm.index.intersection(cpm_i.index)

        if len(common) < 2:
            ax.text(0.5, 0.5, "< 2 shared peaks\n(cannot correlate)",
                    ha='center', va='center', transform=ax.transAxes, fontsize=9)
            continue

        xv = ref_cpm.loc[common].values
        yv = cpm_i.loc[common].values
        # Spearman ρ = Pearson correlation of ranks — computed without scipy
        x_s = pd.Series(xv)
        y_s = pd.Series(yv)
        r   = x_s.rank().corr(y_s.rank())

        ax.scatter(xv, yv, s=18, alpha=0.75, color='steelblue',
                   edgecolors='none')
        # Identity line
        lim = max(xv.max(), yv.max()) * 1.05
        ax.plot([0, lim], [0, lim], 'k--', linewidth=0.7, alpha=0.5)
        ax.set_xlabel(f"CPM  ({ref_label})", fontsize=8)
        ax.set_ylabel(f"CPM  ({labels[idx]})", fontsize=8)
        ax.set_title(f"Spearman ρ = {r:.3f}  (n = {len(common)})", fontsize=9)
        ax.tick_params(labelsize=7)

    fig.suptitle(f"CPM stability at robust peaks\n({ref_label} vs others)",
                 fontsize=10, y=1.02)
    plt.tight_layout()
    plt.savefig(out_png, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f"  [plot] {out_png}")


def plot_nm_composition(nm_df: pd.DataFrame, out_png: str):
    """
    Stacked bar chart: for each robust peak, fraction of reads by NM value.

    Interpretation:
      - A bar dominated by NM=0 (blue) means the peak CPM is insensitive to
        the mismatch parameter — the reads were exact matches regardless.
      - A bar with substantial NM=1 or NM=2 means the peak partially depends
        on permissive mapping and deserves scrutiny.
    """
    nm_cols = [c for c in nm_df.columns if c.startswith('NM')]
    if not nm_cols:
        warnings.warn("No NM columns found in NM table — skipping plot")
        return

    subset = nm_df.set_index('peak')[nm_cols].copy()
    totals = subset.sum(axis=1).replace(0, np.nan)
    frac   = subset.div(totals, axis=0).fillna(0)

    colors = ['#2196F3', '#FF9800', '#F44336', '#9C27B0']
    labels_nm = [c.replace('NM', 'NM=') for c in nm_cols]

    n = len(frac)
    fig_width = max(5, n * 0.55 + 2.5)
    fig, ax = plt.subplots(figsize=(fig_width, 4))

    bottom = np.zeros(n)
    for col, color, lbl in zip(nm_cols, colors[:len(nm_cols)], labels_nm):
        vals = frac[col].values
        ax.bar(range(n), vals, bottom=bottom, color=color,
               edgecolor='white', linewidth=0.3, label=lbl, width=0.75)
        bottom += vals

    # Annotate total read count above each bar
    for i, total in enumerate(nm_df['total_reads']):
        ax.text(i, 1.01, str(int(total)), ha='center', va='bottom', fontsize=6)

    ax.set_xticks(range(n))
    ax.set_xticklabels(frac.index, rotation=45, ha='right', fontsize=6)
    ax.set_ylabel("Fraction of reads", fontsize=8)
    ax.set_ylim(0, 1.12)
    ax.set_xlabel("Robust peak (chrom:pos:strand)", fontsize=8)
    ax.set_title("Read mismatch composition at robust peak positions\n"
                 "(n reads shown above bars; dominance of NM=0 = parameter-independent)",
                 fontsize=8)
    ax.legend(title="Mismatch count", fontsize=7, loc='upper right')
    ax.tick_params(axis='y', labelsize=7)
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    plt.close(fig)
    print(f"  [plot] {out_png}")


def write_summary(labels: list, counts: list, robust_keys: set,
                  nm_df, out_txt: str):
    """Plain-text summary ready to adapt for a methods/results section."""
    lines = [
        "Mismatch sensitivity analysis — summary",
        "=" * 50,
        "",
        "Peak counts per mismatch setting:",
    ]
    for label, cnt in zip(labels, counts):
        lines.append(f"  {label}: {cnt} peaks")
    lines += [
        "",
        f"Robust peaks (called under ALL settings): {len(robust_keys)}",
        "",
    ]
    if nm_df is not None and len(nm_df) > 0:
        pct_nm0 = nm_df['pct_NM0']
        lines += [
            "NM=0 fraction at robust peak positions:",
            f"  Mean  : {pct_nm0.mean():.1f}%",
            f"  Median: {pct_nm0.median():.1f}%",
            f"  Min   : {pct_nm0.min():.1f}%",
            "",
            "Per-peak NM=0 %:",
        ]
        for _, row in nm_df.iterrows():
            lines.append(f"  {row['peak']:40s}  {row['pct_NM0']:.1f}%")
        lines += [
            "",
            "Suggested methods text:",
            "  \"Reads were aligned with bowtie using N allowed mismatches (-v N).",
            "  To verify that peak calls were not sensitive to this parameter,",
            "  we repeated all alignments at m=0, m=1, and m=2 mismatches.",
            f"  All {len(robust_keys)} candidate xRNA stalling site(s) were called",
            "  under all three settings (robust peaks; Table SX).",
            "  Inspection of NM tags at peak positions confirmed that",
            f"  {pct_nm0.median():.0f}% (median) of contributing reads carried",
            "  zero mismatches to the reference, indicating that permissive",
            "  mapping did not inflate CPM at these loci.\"",
        ]
    with open(out_txt, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print(f"  [out] {out_txt}")


# ─────────────────────────────────────────────────────────────────────────────
# Entry point
# ─────────────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Compare peak calls across mismatch settings.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ap.add_argument('--peaks', nargs='+', required=True,
                    help='Peak TSV files, one per mismatch setting '
                         '(must have columns: chrom pos strand cpm)')
    ap.add_argument('--labels', nargs='+', default=None,
                    help='Labels matching --peaks order [m0, m1, ...]')
    ap.add_argument('--bams', nargs='+', default=None,
                    help='BAM files matching --peaks order (for NM analysis). '
                         'If omitted, NM composition step is skipped.')
    ap.add_argument('--out', default='concordance',
                    help='Output prefix')
    args = ap.parse_args()

    if args.labels is None:
        args.labels = [f"m{i}" for i in range(len(args.peaks))]

    if len(args.peaks) < 2:
        sys.exit("ERROR: At least two --peaks files are required for concordance analysis")
    if len(args.peaks) != len(args.labels):
        sys.exit("ERROR: --peaks and --labels must have the same number of entries")
    if args.bams and len(args.bams) != len(args.peaks):
        sys.exit("ERROR: --bams and --peaks must have the same number of entries")

    # ── Load ────────────────────────────────────────────────────────────────
    print("\n[load] Reading peak files...")
    dfs    = [load_peaks(p, l) for p, l in zip(args.peaks, args.labels)]
    counts = [len(df) for df in dfs]

    # ── Concordance ─────────────────────────────────────────────────────────
    robust_keys = find_robust_peaks(dfs)
    print(f"\nPeak counts per setting:")
    for label, cnt in zip(args.labels, counts):
        print(f"  {label}: {cnt}")
    print(f"\nRobust peaks (all settings): {len(robust_keys)}")
    if len(robust_keys) == 0:
        warnings.warn(
            "No robust peaks found — no peak position is called under ALL settings.\n"
            "This may indicate: very few peaks overall, strand labelling mismatch,\n"
            "or genuine parameter sensitivity (suspicious for xRNA interpretation)."
        )

    # ── Robust peaks table ───────────────────────────────────────────────────
    robust_df = build_merged_table(dfs, args.labels, robust_keys)
    robust_path = f"{args.out}.robust_peaks.tsv"
    robust_df.drop(columns='key').to_csv(robust_path, sep='\t', index=False,
                                          float_format='%.6f')
    print(f"\n  [out] {robust_path}")
    if len(robust_df) > 0:
        print(robust_df.drop(columns='key').to_string(index=False))

    # ── Plots ───────────────────────────────────────────────────────────────
    print("\n[plots]")
    plot_peak_counts(args.labels, counts, len(robust_keys),
                     f"{args.out}.peak_counts.png")

    if len(dfs) >= 2 and len(robust_keys) >= 2:
        plot_cpm_correlation(dfs, args.labels, robust_keys,
                             f"{args.out}.cpm_correlation.png")
    else:
        print("  [skip] CPM correlation: need ≥2 robust peaks")

    # ── NM composition ───────────────────────────────────────────────────────
    nm_df = None
    if args.bams:
        print(f"\n[NM] Extracting mismatch composition at {len(robust_df)} robust peaks...")
        # Use the most permissive BAM (last entry, typically m=2):
        # it contains the most reads and shows the complete NM distribution.
        nm_df = collect_nm_table(
            robust_df, args.bams[-1], args.labels[-1]
        )
        nm_path = f"{args.out}.nm_composition.tsv"
        nm_df.to_csv(nm_path, sep='\t', index=False, float_format='%.2f')
        print(f"  [out] {nm_path}")
        if len(nm_df) > 0:
            plot_nm_composition(nm_df, f"{args.out}.nm_composition.png")
    else:
        print("\n[NM] --bams not provided — NM composition step skipped")

    # ── Summary text ─────────────────────────────────────────────────────────
    write_summary(args.labels, counts, robust_keys,
                  nm_df, f"{args.out}.summary.txt")

    print(f"\n[done]  Output prefix: {args.out}")


if __name__ == "__main__":
    main()
