#!/usr/bin/env python3
"""
02_plot_xrna.py — Revised: plot degradome 5' CPM tracks and call simple peaks.

FIXES vs original:
  1. Bedgraph intervals are EXPANDED to per-nt resolution.
     The original used only the 'start' coordinate, silently discarding
     multi-nt intervals (common where coverage is zero or uniform).
  2. Both plus AND minus strand peaks are written to the TSV (with a
     'strand' column). The original omitted minus-strand peaks entirely.
  3. Peak plateau handling fixed: strict local maximum (>) is required;
     if two adjacent positions tie, neither is called. The original used >=
     which called every position of a plateau as a separate peak.
  4. UTR variable scoping made explicit: utr_start/utr_end are now passed
     as arguments rather than captured from outer scope.
  5. Chromosome name mismatch is detected and warned explicitly.
  6. 3'UTR zoom is produced for BOTH strands (not just plus).
  7. --bg_fold option: peak must also exceed N × local background mean,
     making the threshold relative to local noise rather than globally fixed.

Inputs:
  --plus    BEDGRAPH   Plus-strand 5p CPM bedgraph  (required)
  --minus   BEDGRAPH   Minus-strand 5p CPM bedgraph (optional)
  --utr     BED        3'UTR BED (first entry used for annotation/zoom)
  --out     STR        Output prefix [out]
  --min_cpm FLOAT      Absolute CPM floor for peaks [5.0]
  --bg_fold FLOAT      Peak must also be >= bg_fold × local background mean
                       (computed over ±500 nt window); 0 = disabled [0]
  --w       INT        Local maxima half-window in bp [3]

Outputs:
  {out}.peaks.tsv                     chrom / pos / strand / cpm
  {out}.{chrom}.plus.png
  {out}.{chrom}.minus.png             (if --minus given)
  {out}.{chrom}.plus.3utr.png         (if --utr given and chrom matches)
  {out}.{chrom}.minus.3utr.png        (if --utr and --minus given)
"""

import argparse
import csv
import sys
import warnings
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ─────────────────────────────────────────────────────────────────────────────
# I/O helpers
# ─────────────────────────────────────────────────────────────────────────────

def read_bedgraph(path: str) -> dict:
    """
    Read a bedgraph into {chrom: (x_array, y_array)}.

    IMPORTANT — interval expansion:
    Bedgraph defines half-open intervals [start, end).  The original code
    used only 'start', silently losing data when an interval spans >1 nt
    (which happens in zero-coverage regions and in some bedgraph writers
    that collapse identical adjacent values).  We expand every interval
    to individual nucleotide positions so array indexing = genomic position.
    """
    pos_cpm: dict = defaultdict(dict)   # {chrom: {pos: cpm}}

    with open(path) as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip()
            if not line or line.startswith(('#', 'track', 'browser')):
                continue
            parts = line.split()
            if len(parts) < 4:
                warnings.warn(f"{path}:{lineno}: expected ≥4 columns, "
                              f"got {len(parts)} — line skipped")
                continue
            chrom, start, end, val = parts[:4]
            try:
                start, end, val = int(start), int(end), float(val)
            except ValueError:
                warnings.warn(f"{path}:{lineno}: could not parse numbers — skipped")
                continue
            if end <= start:
                warnings.warn(f"{path}:{lineno}: end ≤ start — skipped")
                continue
            # Expand the interval
            for pos in range(start, end):
                pos_cpm[chrom][pos] = val

    result = {}
    for chrom, pd in pos_cpm.items():
        positions = sorted(pd.keys())
        result[chrom] = (
            np.array(positions,              dtype=np.int64),
            np.array([pd[p] for p in positions], dtype=np.float64),
        )
    return result


def read_utr_bed(path: str):
    """Return (chrom, start, end) for the first non-comment BED entry, or None."""
    if not path:
        return None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                return parts[0], int(parts[1]), int(parts[2])
            except ValueError:
                continue
    warnings.warn(f"No valid BED entry found in {path}")
    return None


# ─────────────────────────────────────────────────────────────────────────────
# Peak calling
# ─────────────────────────────────────────────────────────────────────────────

def local_background_mean(y: np.ndarray, i: int, bg_window: int = 500) -> float:
    """
    Mean CPM in a ±bg_window neighbourhood, excluding position i itself.
    Used for the optional fold-over-background filter.
    """
    left  = max(0, i - bg_window)
    right = min(len(y), i + bg_window + 1)
    neighbourhood = np.concatenate([y[left:i], y[i + 1:right]])
    return float(neighbourhood.mean()) if len(neighbourhood) > 0 else 0.0


def find_peaks(x: np.ndarray, y: np.ndarray,
               min_cpm: float = 5.0,
               w: int = 3,
               bg_fold: float = 0.0) -> list:
    """
    Identify local maxima in a CPM track.

    A position i qualifies as a peak if ALL of the following hold:
      1. y[i] >= min_cpm                     (absolute floor)
      2. y[i] > y[j] for ALL j in [i-w, i+w] (strict local maximum)
         Note: strict '>' means plateau ties are NOT called as peaks,
         avoiding inflated peak counts in flat high-signal regions.
      3. If bg_fold > 0: y[i] >= bg_fold * local_background_mean(y, i)
         (relative noise filter; recommended bg_fold = 3–5)

    Returns list of (genomic_pos, cpm).
    """
    peaks = []
    n = len(y)
    for i in range(n):
        val = float(y[i])
        if val < min_cpm:
            continue
        left  = max(0, i - w)
        right = min(n, i + w + 1)
        # Strict local maximum: val must be GREATER than every neighbour
        if not all(val > float(y[j]) for j in range(left, right) if j != i):
            continue
        # Optional fold-over-background filter
        if bg_fold > 0.0:
            bg = local_background_mean(y, i)
            if bg > 0.0 and val < bg_fold * bg:
                continue
        peaks.append((int(x[i]), val))
    return peaks


# ─────────────────────────────────────────────────────────────────────────────
# Plotting
# ─────────────────────────────────────────────────────────────────────────────

def plot_series(x, y, title: str, out_png: str,
                utr_bounds=None, peaks=None):
    fig, ax = plt.subplots(figsize=(12, 3))
    ax.plot(x, y, linewidth=0.7, color='steelblue')

    handles = []
    if utr_bounds is not None:
        u_start, u_end = utr_bounds
        l1 = ax.axvline(u_start, linestyle='--', color='darkorange',
                        linewidth=1.0, label="3'UTR boundary")
        ax.axvline(u_end, linestyle='--', color='darkorange', linewidth=1.0)
        handles.append(l1)

    if peaks:
        px = [p[0] for p in peaks]
        py = [p[1] for p in peaks]
        sc = ax.scatter(px, py, s=14, color='crimson', zorder=5,
                        label=f'peaks (n={len(peaks)})')
        handles.append(sc)

    if handles:
        ax.legend(handles=handles, fontsize=7, loc='upper left')

    ax.set_title(title, fontsize=9)
    ax.set_xlabel("Genomic position (nt, 0-based)", fontsize=8)
    ax.set_ylabel("CPM (5' starts)", fontsize=8)
    ax.tick_params(labelsize=7)
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    plt.close(fig)
    print(f"  [plot] {out_png}")


def zoom_plot(x, y, utr_start: int, utr_end: int,
              title: str, out_png: str,
              flank: int = 200, peaks=None):
    """
    Zoom to ±flank around the UTR boundaries.
    utr_start and utr_end are passed explicitly to avoid outer-scope capture.
    """
    mask = (x >= utr_start - flank) & (x <= utr_end + flank)
    if not mask.any():
        warnings.warn(f"No data in zoom window [{utr_start-flank}, "
                      f"{utr_end+flank}] — {out_png} not written")
        return
    visible_peaks = [p for p in (peaks or [])
                     if utr_start - flank <= p[0] <= utr_end + flank]
    plot_series(x[mask], y[mask], title, out_png,
                utr_bounds=(utr_start, utr_end),
                peaks=visible_peaks)


# ─────────────────────────────────────────────────────────────────────────────
# Per-strand processing (called for both plus and minus)
# ─────────────────────────────────────────────────────────────────────────────

def process_strand(chrom_data: dict,
                   strand_label: str,   # 'plus' or 'minus'
                   out_prefix: str,
                   utr_info,            # (chrom, start, end) or None
                   min_cpm: float,
                   w: int,
                   bg_fold: float,
                   tsv_writer) -> dict:
    """
    For every chromosome in chrom_data:
      - call peaks
      - write peaks to tsv_writer (chrom, pos, strand, cpm)
      - save full-genome PNG
      - save 3'UTR zoom PNG if utr_info matches the chromosome

    Returns {chrom: [(pos, cpm), ...]} for all called peaks.
    """
    # Unpack UTR info once; all variables are local — no outer-scope capture
    utr_chrom  = utr_info[0] if utr_info else None
    utr_start  = utr_info[1] if utr_info else None
    utr_end    = utr_info[2] if utr_info else None

    # Warn early if the UTR chromosome is absent from this bedgraph
    if utr_chrom and utr_chrom not in chrom_data:
        warnings.warn(
            f"UTR chromosome '{utr_chrom}' is NOT present in the "
            f"{strand_label}-strand bedgraph.\n"
            f"  Available chromosomes: {sorted(chrom_data.keys())}\n"
            f"  UTR annotation will be skipped. "
            f"Check for chromosome name mismatches between your bedgraph and BED file."
        )

    all_peaks = {}

    for chrom in sorted(chrom_data.keys()):
        x, y = chrom_data[chrom]
        peaks = find_peaks(x, y, min_cpm=min_cpm, w=w, bg_fold=bg_fold)

        # Write every peak to TSV — both strands, clearly labelled
        for pos, cpm in peaks:
            tsv_writer.writerow([chrom, pos, strand_label, f"{cpm:.6f}"])

        this_utr_bounds = (utr_start, utr_end) if chrom == utr_chrom else None

        # Full-genome plot
        plot_series(
            x, y,
            title=f"{chrom}  {strand_label}-strand  5' CPM  (n peaks = {len(peaks)})",
            out_png=f"{out_prefix}.{chrom}.{strand_label}.png",
            utr_bounds=this_utr_bounds,
            peaks=peaks,
        )

        # 3'UTR zoom — only when this chromosome hosts the annotated UTR
        # utr_start and utr_end are passed explicitly as arguments
        if chrom == utr_chrom:
            zoom_plot(
                x, y,
                utr_start=utr_start,    # explicit — no outer scope reliance
                utr_end=utr_end,
                title=f"{chrom}  {strand_label}  5' CPM  (3'UTR ±200 nt zoom)",
                out_png=f"{out_prefix}.{chrom}.{strand_label}.3utr.png",
                peaks=peaks,
            )

        all_peaks[chrom] = peaks

    return all_peaks


# ─────────────────────────────────────────────────────────────────────────────
# Entry point
# ─────────────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Plot xrRNA 5' CPM tracks and call simple peaks (revised).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ap.add_argument('--plus',    required=True,
                    help='Plus-strand 5p CPM bedgraph')
    ap.add_argument('--minus',   default=None,
                    help='Minus-strand 5p CPM bedgraph')
    ap.add_argument('--utr',     default=None,
                    help="3'UTR BED file (first non-comment entry used)")
    ap.add_argument('--out',     default='out',
                    help='Output prefix')
    ap.add_argument('--min_cpm', type=float, default=5.0,
                    help='Absolute CPM floor for peaks')
    ap.add_argument('--bg_fold', type=float, default=0.0,
                    help='Peak must be >= bg_fold × local background mean '
                         '(±500 nt window); 0 = disabled')
    ap.add_argument('--w',       type=int, default=3,
                    help='Local maxima half-window in bp')
    args = ap.parse_args()

    print(f"[read] Plus-strand bedgraph: {args.plus}")
    plus_data = read_bedgraph(args.plus)
    print(f"       Chromosomes loaded: {sorted(plus_data.keys())}")

    minus_data = {}
    if args.minus:
        print(f"[read] Minus-strand bedgraph: {args.minus}")
        minus_data = read_bedgraph(args.minus)
        print(f"       Chromosomes loaded: {sorted(minus_data.keys())}")

    utr_info = read_utr_bed(args.utr)
    if utr_info:
        print(f"[utr]  3'UTR: {utr_info[0]}:{utr_info[1]}-{utr_info[2]}")
    else:
        print("[utr]  No UTR annotation provided — zoom plots skipped")

    peaks_path = f"{args.out}.peaks.tsv"
    print(f"\n[peaks] Output: {peaks_path}")
    print(f"        min_cpm={args.min_cpm}, bg_fold={args.bg_fold}, w={args.w}")

    with open(peaks_path, "w", newline='') as pf:
        writer = csv.writer(pf, delimiter='\t')
        writer.writerow(["chrom", "pos", "strand", "cpm"])

        print("\n--- Plus strand ---")
        process_strand(plus_data, "plus", args.out,
                       utr_info, args.min_cpm, args.w, args.bg_fold, writer)

        if minus_data:
            print("\n--- Minus strand ---")
            process_strand(minus_data, "minus", args.out,
                           utr_info, args.min_cpm, args.w, args.bg_fold, writer)

    # Summary
    import pandas as pd
    try:
        df = pd.read_csv(peaks_path, sep='\t')
        print(f"\n[summary] Total peaks written: {len(df)}")
        print(df.groupby('strand').size().to_string())
    except Exception:
        pass

    print(f"\n[done] {peaks_path}")


if __name__ == "__main__":
    main()
