#!/usr/bin/env python3
"""
Regenerate 5S rDNA (formerly Fig S2) and 45S rDNA (formerly Fig S3) figures
for Sedum lineare Scientific Data major revision.

Fixes:
- R2-Min6 (5S rDNA): Uses a TRUE shared global physical scale (0-15 Mb) across all
  four chromosomes (chr2_1, chr12_1, chr2_2, chr12_2) so visual bar spans accurately
  reflect physical chromosome lengths extracted directly from final submission .fai.
- R2-Maj1 (45S rDNA): Extracts chromosome lengths directly from final released FASTA
  .fai indices (11.97, 11.43, 8.32, 12.60, 10.81, 8.78 Mb), completely eliminating
  the ~17 Mb length discrepancy with Table 1 and Table S3.
- E5: Publication-ready main manuscript figures (vector PDF, SVG, 600 DPI PNG)
  meeting Nature / Scientific Data typography and layout QA standards.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np

try:
    from audit_panel_alignment import require_matplotlib_panel_alignment
except ImportError:
    require_matplotlib_panel_alignment = None

# ── Mandatory Nature-figure typography & vector export rules ──────────────────
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "font.size": 7.5,
    "axes.linewidth": 0.75,
    "axes.edgecolor": "#333333",
    "xtick.color": "#272727",
    "ytick.color": "#272727",
    "text.color": "#1E2A2F",
    "legend.frameon": False,
})

# Colorblind-safe restrained palette (Okabe-Ito / Nature genomics aligned)
COL_BAR = "#2B6CB0"       # Steel blue for density histogram
COL_CLUSTER = "#C85A32"   # Terracotta / vermilion for rDNA clusters / units
COL_CLUSTER_EDGE = "#8B2E16"
COL_CHROM_FILL = "#DCE3E6"
COL_CHROM_EDGE = "#6B7B83"
COL_GRID = "#E2E7EA"
COL_SUBTEXT = "#4A5A63"

OUT_FINAL = Path("figures")
PUBLIC_DIR = Path(".")


def load_fai_chrom_lengths(fai_path: Path) -> dict[str, int]:
    """Read exact chromosome lengths directly from released FASTA .fai index."""
    lengths: dict[str, int] = {}
    with fai_path.open() as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                lengths[parts[0]] = int(parts[1])
    return lengths


def load_5s_hits(blast_tsv: Path, pident_min: float = 98.0, qcov_min: float = 100.0) -> dict[str, list[tuple[int, int]]]:
    by_chr: dict[str, list[tuple[int, int]]] = {}
    with blast_tsv.open() as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row:
                continue
            pident = float(row[2])
            qcovs = float(row[14])
            if pident < pident_min or qcovs < qcov_min:
                continue
            chrom = row[1]
            s, e = sorted((int(row[8]), int(row[9])))
            by_chr.setdefault(chrom, []).append((s, e))
    return by_chr


def cluster_hits(hits: list[tuple[int, int]], merge_gap: int = 1000) -> list[tuple[int, int, int]]:
    if not hits:
        return []
    ordered = sorted(hits)
    clusters: list[tuple[int, int, int]] = []
    cur_s, cur_e, cur_n = ordered[0][0], ordered[0][1], 1
    for s, e in ordered[1:]:
        if s <= cur_e + merge_gap:
            cur_e = max(cur_e, e)
            cur_n += 1
        else:
            clusters.append((cur_s, cur_e, cur_n))
            cur_s, cur_e, cur_n = s, e, 1
    clusters.append((cur_s, cur_e, cur_n))
    return clusters


def build_bins(intervals: list[tuple[int, int]], chrom_len: int, bin_size: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n_bins = (chrom_len + bin_size - 1) // bin_size
    counts = np.zeros(n_bins, dtype=int)
    for s, e in intervals:
        mid = 0.5 * (s + e)
        idx = min(int(mid // bin_size), n_bins - 1)
        counts[idx] += 1
    lefts_mb = np.arange(n_bins) * (bin_size / 1e6)
    rights_mb = np.minimum((np.arange(n_bins) + 1) * bin_size, chrom_len) / 1e6
    widths_mb = rights_mb - lefts_mb
    return lefts_mb, widths_mb, counts


def load_45s_units(tsv_path: Path) -> dict[str, list[tuple[int, int]]]:
    by_chr: dict[str, list[tuple[int, int]]] = {}
    with tsv_path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            chrom = row.get("seqid") or row.get("chromosome")
            s = int(row.get("unit_start_1based") or row.get("unit_start"))
            e = int(row.get("unit_end_1based") or row.get("unit_end"))
            by_chr.setdefault(chrom, []).append((s, e))
    return by_chr


def draw_rounded_chrom_bar(ax, length_mb: float, y_center: float, height: float) -> None:
    """Draw a clean pill-shaped chromosome bar spanning strictly [0, length_mb]."""
    patch = mpatches.FancyBboxPatch(
        (0.0, y_center - height / 2.0),
        length_mb,
        height,
        boxstyle=mpatches.BoxStyle.Round(pad=0.0, rounding_size=0.08),
        mutation_aspect=height / 0.25,
        facecolor=COL_CHROM_FILL,
        edgecolor=COL_CHROM_EDGE,
        linewidth=0.8,
        zorder=3,
    )
    ax.add_patch(patch)


def make_5s_figure(lengths: dict[str, int], public_dir: Path, out_final: Path) -> dict:
    bin_size = 250_000  # 0.25 Mb
    hits_h1 = load_5s_hits(public_dir / "Sedum_lineare_hap1.5S_rDNA.blastn.tsv")
    hits_h2 = load_5s_hits(public_dir / "Sedum_lineare_hap2.5S_rDNA.blastn.tsv")

    panels = [
        ("hap1", "chr2_1", "hap1 chr2_1", hits_h1.get("chr2_1", [])),
        ("hap1", "chr12_1", "hap1 chr12_1", hits_h1.get("chr12_1", [])),
        ("hap2", "chr2_2", "hap2 chr2_2", hits_h2.get("chr2_2", [])),
        ("hap2", "chr12_2", "hap2 chr12_2", hits_h2.get("chr12_2", [])),
    ]

    max_len_mb = max(lengths[c] for _, c, _, _ in panels) / 1e6
    xlim_max = 15.6  # Accommodates 14.13 Mb bar + clean end label on shared global scale

    # Determine global y max across all 4 panels (uniform y-scale)
    all_max_bin = 0
    panel_bins = []
    panel_clusters = []
    for hap, chrom, label, hits in panels:
        clen = lengths[chrom]
        lefts, widths, counts = build_bins(hits, clen, bin_size)
        clusters = cluster_hits(hits, merge_gap=1000)
        all_max_bin = max(all_max_bin, int(counts.max()) if len(counts) else 0)
        panel_bins.append((lefts, widths, counts))
        panel_clusters.append(clusters)

    ymax_hist = max(500, int(np.ceil(all_max_bin / 100.0) * 100))

    # Double-column width = 180 mm (7.09 in), height = 132 mm (5.20 in)
    fig, axes = plt.subplots(
        4, 1,
        figsize=(180 / 25.4, 132 / 25.4),
        sharex=True,
        gridspec_kw={"hspace": 0.48},
    )

    # Coordinate system per subplot:
    #   y in [0, ymax_hist]: density bars (0.25 Mb bins)
    #   y in [-0.30*ymax_hist, -0.10*ymax_hist]: chromosome ideogram + >=20-hit clusters
    bar_center = -0.20 * ymax_hist
    bar_height = 0.14 * ymax_hist
    cluster_height = 0.22 * ymax_hist

    metadata = {"figure": "5S_rDNA_distribution", "bin_size_bp": bin_size, "global_xlim_mb": [0, 15.0], "panels": []}

    for idx, (ax, (hap, chrom, label, hits), (lefts, widths, counts), clusters) in enumerate(
        zip(axes, panels, panel_bins, panel_clusters)
    ):
        clen = lengths[chrom]
        clen_mb = clen / 1e6
        max_bin = int(counts.max()) if len(counts) else 0
        dense_clusters = [c for c in clusters if c[2] >= 20]

        # Horizontal reference gridlines in density region ONLY across [0, clen_mb]
        for yt in (0, 250, 500):
            ax.plot([0, clen_mb], [yt, yt], color=COL_GRID, lw=0.6, zorder=1)

        # Density bars
        ax.bar(
            lefts,
            counts,
            width=widths * 0.92,
            align="edge",
            color=COL_BAR,
            alpha=0.88,
            edgecolor="none",
            zorder=2,
        )

        # Chromosome ideogram bar strictly to scale [0, clen_mb]
        rect = mpatches.Rectangle(
            (0.0, bar_center - bar_height / 2.0),
            clen_mb,
            bar_height,
            facecolor=COL_CHROM_FILL,
            edgecolor=COL_CHROM_EDGE,
            linewidth=0.75,
            zorder=3,
        )
        ax.add_patch(rect)

        # Highlight >=20-hit 1-kb clusters on chromosome ideogram
        for cs, ce, cn in dense_clusters:
            x0 = cs / 1e6
            w_mb = max((ce - cs + 1) / 1e6, 0.045)  # minimum visible tick width ~45 kb on 15 Mb axis
            crect = mpatches.Rectangle(
                (x0, bar_center - cluster_height / 2.0),
                w_mb,
                cluster_height,
                facecolor=COL_CLUSTER,
                edgecolor=COL_CLUSTER_EDGE,
                linewidth=0.5,
                alpha=0.85,
                zorder=4,
            )
            ax.add_patch(crect)

        # Exact physical chromosome length label immediately right of bar end
        ax.text(
            clen_mb + 0.16,
            bar_center,
            f"{clen_mb:.2f} Mb",
            va="center",
            ha="left",
            fontsize=7.2,
            fontweight="bold",
            color="#272727",
        )

        # Clean panel header (direct label above plot area, zero overlap)
        ax.text(
            0.0,
            1.05,
            f"{label}",
            transform=ax.transAxes,
            fontsize=8.5,
            fontweight="bold",
            va="bottom",
            ha="left",
            color="#1E2A2F",
        )
        ax.text(
            1.0,
            1.05,
            f"Length: {clen_mb:.2f} Mb  |  5S hits: {len(hits):,}  |  Max/0.25 Mb: {max_bin}",
            transform=ax.transAxes,
            fontsize=7.0,
            va="bottom",
            ha="right",
            color=COL_SUBTEXT,
        )

        # Axes styling
        ax.set_xlim(-0.15, xlim_max)
        ax.set_ylim(-0.36 * ymax_hist, ymax_hist * 1.06)
        ax.set_yticks([0, 250, 500])
        ax.set_yticklabels(["0", "250", "500"], fontsize=7.0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_bounds(0, ymax_hist)
        ax.tick_params(axis="y", length=3.0, width=0.7)
        if idx < 3:
            ax.spines["bottom"].set_visible(False)
            ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        else:
            ax.spines["bottom"].set_bounds(0, 15.0)
            ax.set_xticks(np.arange(0, 16, 1))
            ax.set_xticklabels([f"{i}" for i in range(16)], fontsize=7.2)
            ax.tick_params(axis="x", length=3.5, width=0.75)
            ax.set_xlabel("Physical chromosome position (Mb, shared global scale)", fontsize=8.0, fontweight="bold", labelpad=4)

        metadata["panels"].append({
            "haplotype": hap,
            "chromosome": chrom,
            "length_bp": clen,
            "length_mb": round(clen_mb, 2),
            "total_5s_loci": len(hits),
            "max_per_250kb_bin": max_bin,
            "clusters_ge20_hits": len(dense_clusters),
        })

    # Shared Y-axis label centered vertically across density plots
    fig.text(
        0.028,
        0.53,
        "5S rDNA BLAST hits per 0.25 Mb bin",
        va="center",
        ha="center",
        rotation="vertical",
        rotation_mode="anchor",
        fontsize=8.0,
        fontweight="bold",
        color="#1E2A2F",
    )

    # Compact legend centered at top
    legend_handles = [
        mpatches.Patch(facecolor=COL_BAR, alpha=0.88, label="0.25 Mb density bin"),
        mpatches.Patch(facecolor=COL_CHROM_FILL, edgecolor=COL_CHROM_EDGE, lw=0.75, label="Chromosome span (to true scale)"),
        mpatches.Patch(facecolor=COL_CLUSTER, edgecolor=COL_CLUSTER_EDGE, lw=0.5, alpha=0.85, label="≤1 kb cluster (≥20 hits)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.53, 0.99),
        ncol=3,
        fontsize=7.3,
        handlelength=1.4,
        columnspacing=1.6,
        frameon=False,
    )

    fig.subplots_adjust(left=0.105, right=0.975, top=0.90, bottom=0.095)

    out_base = out_final / "Fig5_5S_rDNA_distribution"
    if require_matplotlib_panel_alignment is not None:
        require_matplotlib_panel_alignment(
            fig,
            axes=list(axes),
            panel_ids=["a", "b", "c", "d"],
            column_groups=[["a", "b", "c", "d"]],
            require_panel_labels=False,
            json_out=str(out_base) + ".alignment.json",
            overlay_svg=str(out_base) + ".alignment.svg",
            tolerance_pt=1.5,
            gutter_tolerance_pt=1.5,
            strict=True,
        )

    fig.savefig(str(out_base) + ".pdf")
    fig.savefig(str(out_base) + ".svg")
    fig.savefig(str(out_base) + ".png", dpi=600)
    plt.close(fig)
    return metadata


def make_45s_figure(lengths: dict[str, int], public_dir: Path, out_final: Path) -> dict:
    bin_size = 100_000  # 0.1 Mb
    units_h1 = load_45s_units(public_dir / "Sedum_lineare_hap1.45S_rDNA_units.tsv")
    units_h2 = load_45s_units(public_dir / "Sedum_lineare_hap2.45S_rDNA_units.tsv")

    panels = [
        ("hap1", "chr6_1", "hap1 chr6_1", units_h1.get("chr6_1", [])),
        ("hap1", "chr8_1", "hap1 chr8_1", units_h1.get("chr8_1", [])),
        ("hap1", "chr16_1", "hap1 chr16_1", units_h1.get("chr16_1", [])),
        ("hap2", "chr6_2", "hap2 chr6_2", units_h2.get("chr6_2", [])),
        ("hap2", "chr8_2", "hap2 chr8_2", units_h2.get("chr8_2", [])),
        ("hap2", "chr16_2", "hap2 chr16_2", units_h2.get("chr16_2", [])),
    ]

    xlim_max = 13.95  # Accommodates max length 12.60 Mb + right-end label

    # Verify every unit lies strictly within final FASTA chromosome length & find max bin count
    all_max_bin = 0
    panel_bins = []
    for hap, chrom, label, units in panels:
        clen = lengths[chrom]
        for s, e in units:
            assert 0 <= s <= e <= clen, f"45S unit ({s}, {e}) exceeds {chrom} length {clen}!"
        lefts, widths, counts = build_bins(units, clen, bin_size)
        all_max_bin = max(all_max_bin, int(counts.max()) if len(counts) else 0)
        panel_bins.append((lefts, widths, counts))

    ymax_hist = max(10, int(np.ceil(all_max_bin / 5.0) * 5))
    yticks = [0, ymax_hist // 2, ymax_hist]

    # Double-column width = 180 mm (7.09 in), height = 172 mm (6.77 in)
    fig, axes = plt.subplots(
        6, 1,
        figsize=(180 / 25.4, 172 / 25.4),
        sharex=True,
        gridspec_kw={"hspace": 0.56},
    )

    bar_center = -0.22 * ymax_hist
    bar_height = 0.16 * ymax_hist
    tick_half = 0.14 * ymax_hist

    metadata = {"figure": "45S_rDNA_distribution", "bin_size_bp": bin_size, "global_xlim_mb": [0, 13.0], "max_bin_observed": all_max_bin, "panels": []}

    for idx, (ax, (hap, chrom, label, units), (lefts, widths, counts)) in enumerate(
        zip(axes, panels, panel_bins)
    ):
        clen = lengths[chrom]
        clen_mb = clen / 1e6
        max_bin = int(counts.max()) if len(counts) else 0
        min_u_mb = min(u[0] for u in units) / 1e6 if units else 0.0
        max_u_mb = max(u[1] for u in units) / 1e6 if units else 0.0

        # Gridlines strictly over chromosome span [0, clen_mb]
        for yt in yticks:
            ax.plot([0, clen_mb], [yt, yt], color=COL_GRID, lw=0.6, zorder=1)

        # Density bars
        ax.bar(
            lefts,
            counts,
            width=widths * 0.90,
            align="edge",
            color=COL_BAR,
            alpha=0.88,
            edgecolor="none",
            zorder=2,
        )

        # Chromosome ideogram bar at exact final FASTA length
        rect = mpatches.Rectangle(
            (0.0, bar_center - bar_height / 2.0),
            clen_mb,
            bar_height,
            facecolor=COL_CHROM_FILL,
            edgecolor=COL_CHROM_EDGE,
            linewidth=0.75,
            zorder=3,
        )
        ax.add_patch(rect)

        # Individual complete 45S units as crisp vertical ticks
        mids_mb = [0.5 * (s + e) / 1e6 for s, e in units]
        ax.vlines(
            mids_mb,
            bar_center - tick_half,
            bar_center + tick_half,
            colors=COL_CLUSTER,
            linewidth=0.7,
            alpha=0.92,
            zorder=4,
        )

        # Right-end physical length label
        ax.text(
            clen_mb + 0.14,
            bar_center,
            f"{clen_mb:.2f} Mb",
            va="center",
            ha="left",
            fontsize=7.2,
            fontweight="bold",
            color="#272727",
        )

        # Panel header
        ax.text(
            0.0,
            1.05,
            f"{label}",
            transform=ax.transAxes,
            fontsize=8.3,
            fontweight="bold",
            va="bottom",
            ha="left",
            color="#1E2A2F",
        )
        ax.text(
            1.0,
            1.05,
            f"Length: {clen_mb:.2f} Mb  |  Candidate 45S clusters: {len(units)}  |  Span: {min_u_mb:.2f}–{max_u_mb:.2f} Mb",
            transform=ax.transAxes,
            fontsize=6.9,
            va="bottom",
            ha="right",
            color=COL_SUBTEXT,
        )

        ax.set_xlim(-0.15, xlim_max)
        ax.set_ylim(-0.40 * ymax_hist, ymax_hist * 1.08)
        ax.set_yticks(yticks)
        ax.set_yticklabels([str(t) for t in yticks], fontsize=7.0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_bounds(0, ymax_hist)
        ax.tick_params(axis="y", length=3.0, width=0.7)
        if idx < 5:
            ax.spines["bottom"].set_visible(False)
            ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        else:
            ax.spines["bottom"].set_bounds(0, 13.0)
            ax.set_xticks(np.arange(0, 14, 1))
            ax.set_xticklabels([f"{i}" for i in range(14)], fontsize=7.2)
            ax.tick_params(axis="x", length=3.5, width=0.75)
            ax.set_xlabel("Physical chromosome position (Mb, exact final FASTA scale)", fontsize=8.0, fontweight="bold", labelpad=4)

        metadata["panels"].append({
            "haplotype": hap,
            "chromosome": chrom,
            "length_bp": clen,
            "length_mb": round(clen_mb, 2),
            "candidate_45s_clusters": len(units),
            "max_per_100kb_bin": max_bin,
            "unit_span_mb": [round(min_u_mb, 2), round(max_u_mb, 2)],
        })

    fig.text(
        0.028,
        0.52,
        "Candidate 45S (18S–5.8S–26S) clusters per 0.1 Mb bin",
        va="center",
        ha="center",
        rotation="vertical",
        rotation_mode="anchor",
        fontsize=8.0,
        fontweight="bold",
        color="#1E2A2F",
    )

    legend_handles = [
        mpatches.Patch(facecolor=COL_BAR, alpha=0.88, label="0.1 Mb density bin"),
        mpatches.Patch(facecolor=COL_CHROM_FILL, edgecolor=COL_CHROM_EDGE, lw=0.75, label="Chromosome span (final FASTA length)"),
        Line2D([0], [0], color=COL_CLUSTER, marker="|", linestyle="None", markersize=9, markeredgewidth=1.5, label="Individual candidate 45S cluster"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.53, 0.99),
        ncol=3,
        fontsize=7.3,
        handlelength=1.4,
        columnspacing=1.5,
        frameon=False,
    )

    fig.subplots_adjust(left=0.095, right=0.975, top=0.92, bottom=0.075)

    out_base = out_final / "Fig6_45S_rDNA_distribution"
    if require_matplotlib_panel_alignment is not None:
        require_matplotlib_panel_alignment(
            fig,
            axes=list(axes),
            panel_ids=["a", "b", "c", "d", "e", "f"],
            column_groups=[["a", "b", "c", "d", "e", "f"]],
            require_panel_labels=False,
            json_out=str(out_base) + ".alignment.json",
            overlay_svg=str(out_base) + ".alignment.svg",
            tolerance_pt=1.5,
            gutter_tolerance_pt=1.5,
            strict=True,
        )

    fig.savefig(str(out_base) + ".pdf")
    fig.savefig(str(out_base) + ".svg")
    fig.savefig(str(out_base) + ".png", dpi=600)
    plt.close(fig)
    return metadata


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate Figure 5 (5S rDNA) and Figure 6 (45S rDNA) directly from released public files.")
    ap.add_argument("--public-dir", type=Path, default=Path("."), help="Directory containing released .fa.fai, .5S_rDNA.blastn.tsv, and .45S_rDNA_units.tsv files.")
    ap.add_argument("--out-dir", type=Path, default=Path("figures"), help="Output directory for PDF/SVG/PNG figures.")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    lengths = {}
    lengths.update(load_fai_chrom_lengths(args.public_dir / "Sedum_lineare_hap1.fa.fai"))
    lengths.update(load_fai_chrom_lengths(args.public_dir / "Sedum_lineare_hap2.fa.fai"))

    m5 = make_5s_figure(lengths, args.public_dir, args.out_dir)
    m45 = make_45s_figure(lengths, args.public_dir, args.out_dir)

    meta_out = args.out_dir / "rdna_figures_metadata.json"
    meta_out.write_text(json.dumps({"5S": m5, "45S": m45}, indent=2), encoding="utf-8")
    print("Generated 5S and 45S figures successfully.")
    print(json.dumps({"5S": m5, "45S": m45}, indent=2))


if __name__ == "__main__":
    main()
