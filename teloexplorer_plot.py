#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publication-style telomere landscape from quarTeT/TeloExplorer .telo.info.

Dependencies: pandas, numpy, matplotlib

Examples:
    python teloexplorer_plot.py -i quarTeT.telo.info -n 27 -o hap2_telomeres
    python teloexplorer_plot.py -i quarTeT.telo.info -n 0 --sort length -o all_scaffolds

The endpoints are qualitative markers and DO NOT encode the physical
length of a telomeric array. 'Left' and 'Right' are FASTA sequence ends.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")  # Works on headless servers.
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FuncFormatter
import numpy as np
import pandas as pd


# ---- Color palette: edit here if desired ----
INK          = "#25364C"   # text
MUTED        = "#667789"   # secondary text
TRACK        = "#E4ECF1"   # scaffold body
TRACK_BORDER = "#A7BBC9"   # scaffold outline
BOTH         = "#D88BAA"   # both ends (pastel pink)
ONE          = "#9CCFA7"   # one end (pastel green)
ABSENT       = "#D7E0E8"   # end without signal
GRID         = "#E2E9EE"
STRIPE       = "#F7F9FB"
WHITE        = "#FFFFFF"


STATUS_MAP = {
    "both": "both", "left": "left", "right": "right",
    "no": "none", "none": "none", "neither": "none", "0": "none",
}


def read_quartet(path: Path) -> pd.DataFrame:
    """Read the seven TeloExplorer fields, ignoring comment lines.

    Expected format:
        scaffold length status leftnum leftdir rightnum rightdir
    """
    if not path.is_file():
        raise FileNotFoundError(f"Input not found: {path}")

    # TeloExplorer writes true TSV with 7 fields, including EMPTY directions
    # when an end has no signal. Never use sep=r"\s+" or line.strip().split()
    # here: that would drop the empty fields.
    columns = [
        "scaffold", "length", "status", "leftnum", "leftdir",
        "rightnum", "rightdir",
    ]
    records = []
    with path.open("r", encoding="utf-8-sig") as handle:
        for lineno, line in enumerate(handle, start=1):
            line = line.rstrip("\r\n")  # keep trailing tabs
            if not line.strip() or line.lstrip().startswith("#"):
                continue

            fields = line.split("\t") if "\t" in line else line.split()
            fields = [value.strip() for value in fields]

            # Optional: header line without a leading '#'.
            if fields[0].lower() in {"chrid", "scaffold", "seqid", "chr", "chromosome"} and (
                len(fields) > 1 and fields[1].lower() in {"chrlen", "length", "size", "bp"}
            ):
                continue

            if len(fields) != 7:
                raise ValueError(
                    f"Line {lineno} of {path}: expected 7 TSV fields; "
                    f"found {len(fields)}. "
                    "Check with: sed -n '1,15p' quarTeT.telo.info | cat -A. "
                    f"Line: {line[:180]!r}"
                )
            records.append(fields)

    df = pd.DataFrame.from_records(records, columns=columns)
    if df.empty:
        raise ValueError("The file contains no valid scaffolds.")

    df["length"] = pd.to_numeric(df["length"], errors="coerce")
    bad_lengths = df["length"].isna() | (df["length"] <= 0)
    if bad_lengths.any():
        examples = df.loc[bad_lengths, "scaffold"].head(5).tolist()
        raise ValueError(f"Invalid length in records: {examples}")

    original = df["status"].astype(str).str.strip().str.lower()
    df["status"] = original.map(STATUS_MAP)
    if df["status"].isna().any():
        bad = sorted(original[df["status"].isna()].unique().tolist())
        raise ValueError(
            f"Unrecognized telomere status: {bad}. "
            "Expected: both, left, right, no/none."
        )

    df["scaffold"] = df["scaffold"].astype(str)
    df["has_left"] = df["status"].isin(["both", "left"])
    df["has_right"] = df["status"].isin(["both", "right"])
    df["length_mb"] = df["length"] / 1_000_000

    # leftnum/rightnum keep their original text: repeat counts, not physical length.
    return df.reset_index(drop=True)


def make_figure(df: pd.DataFrame, title: str, subtitle: str, out: Path) -> None:
    n = len(df)
    max_mb = float(df["length_mb"].max())
    num_both = int((df["status"] == "both").sum())
    num_one = int(df["status"].isin(["left", "right"]).sum())
    num_none = n - num_both - num_one
    total_mb = df["length_mb"].sum()

    # Responsive height; 27 chromosomes -> ~11.3 in.
    fig_h = max(5.6, 2.7 + 0.32 * n)
    fig_w = 14.5

    # Header and footer have a fixed height in inches, whatever the row count.
    def from_top(inches: float) -> float:
        return 1 - inches / fig_h

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "svg.fonttype": "none",    # editable text in Illustrator/Inkscape
        "pdf.fonttype": 42,
        "axes.unicode_minus": False,
    })
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor=WHITE)

    # Wider left margin for long names (e.g. ht1tg...).
    longest = max(map(len, df["scaffold"]))
    left_margin = min(0.36, max(0.185, 0.185 + (longest - 14) * 0.006))
    gs = fig.add_gridspec(
        nrows=1, ncols=2, width_ratios=[7.7, 2.2],
        left=left_margin, right=0.963, top=from_top(1.64), bottom=1.25 / fig_h,
        wspace=0.035,
    )
    ax = fig.add_subplot(gs[0, 0])
    matrix = fig.add_subplot(gs[0, 1], sharey=ax)

    y = np.arange(n)
    for axes in (ax, matrix):
        axes.set_facecolor(WHITE)
        axes.set_ylim(n - 0.52, -0.52)
        for idx in range(n):
            if idx % 2 == 1:
                axes.axhspan(idx - 0.50, idx + 0.50,
                             color=STRIPE, lw=0, zorder=0)
        for spine in axes.spines.values():
            spine.set_visible(False)
        axes.tick_params(axis="y", length=0)

    ax.set_xlim(-0.014 * max_mb, 1.045 * max_mb)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, linestyle=(0, (2, 4)), linewidth=0.85)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6, min_n_ticks=3))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}" if x >= 0 else ""))
    ax.tick_params(axis="x", labelsize=10, colors=MUTED, length=0, pad=10)
    ax.set_xlabel("Scaffold length (Mb)", fontsize=11, color=INK, labelpad=12)

    ax.set_yticks(y)
    ax.set_yticklabels(df["scaffold"], fontsize=9.3, color=INK)
    ax.tick_params(axis="y", pad=12)
    matrix.tick_params(axis="y", left=False, right=False,
                       labelleft=False, labelright=False)
    matrix.set_xticks([])
    matrix.set_xlim(-0.25, 3.48)

    # Sequence lengths are drawn to scale (Mb).
    # Telomere markers are qualitative, with a fixed size.
    for i, row in df.iterrows():
        L = float(row["length_mb"])
        state = row["status"]
        tel_color = BOTH if state == "both" else ONE

        # Body with thin outline and rounded caps.
        ax.plot([0, L], [i, i], color=TRACK_BORDER, linewidth=17,
                solid_capstyle="round", zorder=2)
        ax.plot([0, L], [i, i], color=TRACK, linewidth=14,
                solid_capstyle="round", zorder=3)

        for x, present in ((0, bool(row["has_left"])),
                           (L, bool(row["has_right"]))):
            if present:
                ax.scatter([x], [i], s=94, c=[tel_color],
                           edgecolors=INK, linewidths=0.85, zorder=5)

        # End matrix: removes ambiguity for short fragments.
        for x, present in ((0.35, bool(row["has_left"])),
                           (1.15, bool(row["has_right"]))):
            matrix.scatter([x], [i], s=76 if present else 52,
                           facecolors=tel_color if present else WHITE,
                           edgecolors=INK if present else ABSENT,
                           linewidths=0.9, zorder=5)

        matrix.text(1.87, i, f"{L:,.2f}",
                    ha="left", va="center", fontsize=9.2,
                    color=INK, fontweight="medium")
    # Column titles in axes coordinates.
    header_y = 1 + 0.19 / (fig_h - 2.89)
    ax.text(0.01, header_y, "CHROMOSOMAL SPAN", transform=ax.transAxes,
            ha="left", va="bottom", fontsize=9, weight="bold", color=MUTED)
    matrix.text(0.35, header_y, "L", transform=matrix.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=9, weight="bold", color=MUTED)
    matrix.text(1.15, header_y, "R", transform=matrix.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=9, weight="bold", color=MUTED)
    matrix.text(1.87, header_y, "SIZE (Mb)", transform=matrix.get_xaxis_transform(),
                ha="left", va="bottom", fontsize=9, weight="bold", color=MUTED)

    # Title, legend and summary with actual counts.
    fig.text(0.055, from_top(0.43), title, fontsize=22, color=INK,
             weight="bold", ha="left", va="top")
    fig.text(0.056, from_top(0.91), subtitle, fontsize=10.2,
             color=MUTED, ha="left", va="top")
    fig.text(0.964, from_top(0.45), f"{n} sequences  |  {total_mb:,.1f} Mb",
             color=MUTED, fontsize=10.2, ha="right", va="top")

    legends = [
        Line2D([], [], marker="o", linestyle="None", markersize=8,
               markerfacecolor=BOTH, markeredgecolor=INK,
               label=f"Both ends  ·  {num_both}"),
        Line2D([], [], marker="o", linestyle="None", markersize=8,
               markerfacecolor=ONE, markeredgecolor=INK,
               label=f"One end  ·  {num_one}"),
        Line2D([], [], marker="o", linestyle="None", markersize=8,
               markerfacecolor=WHITE, markeredgecolor=ABSENT,
               label=f"Neither  ·  {num_none}"),
    ]
    fig.legend(handles=legends, loc="upper right", bbox_to_anchor=(0.966, from_top(0.90)),
               frameon=False, ncol=3, columnspacing=1.8, handletextpad=0.4,
               fontsize=9.8, labelcolor=INK)

    fig.text(0.056, 0.28 / fig_h,
             "Terminal signals refer to the left/right ends of the FASTA sequences; "
             "marker size is schematic, not telomere-array length.",
             fontsize=8.6, color=MUTED, ha="left", va="bottom")

    out.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "svg", "png"):
        fig.savefig(f"{out}.{suffix}",
                    dpi=400, facecolor=WHITE)
    plt.close(fig)

    # Auditable table keeping all original fields.
    cols = ["scaffold", "length", "length_mb", "status", "has_left", "has_right",
            "leftnum", "leftdir", "rightnum", "rightdir"]
    df[cols].to_csv(f"{out}.csv", index=False)

    print(f"[OK] {n} scaffolds  |  both={num_both}  one={num_one}  neither={num_none}")
    print(f"[OK] Outputs: {out}.pdf / .svg / .png / .csv")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Telomere landscape from quarTeT TeloExplorer (.telo.info)."
    )
    parser.add_argument("-i", "--input", default="quarTeT.telo.info",
                        help="Input .telo.info file (default: quarTeT.telo.info)")
    parser.add_argument("-n", "--number", type=int, default=0,
                        help="Plot only the first N scaffolds (default: 0 = all)")
    parser.add_argument("-o", "--output", default="telomere_landscape",
                        help="Output prefix, without extension")
    parser.add_argument("--sort", choices=["input", "length", "length-asc"],
                        default="input", help="Scaffold order; 'input' keeps the .info order")
    parser.add_argument("--title", default="Telomere landscape")
    parser.add_argument("--subtitle", default="Terminal repeat signatures  |  quarTeT TeloExplorer")
    args = parser.parse_args()

    if args.number < 0:
        parser.error("-n/--number must be >= 0")

    try:
        df = read_quartet(Path(args.input))
        if args.sort == "length":
            df = df.sort_values("length", ascending=False, kind="stable")
        elif args.sort == "length-asc":
            df = df.sort_values("length", ascending=True, kind="stable")
        if args.number > 0:
            df = df.head(args.number)
        df = df.reset_index(drop=True)
        make_figure(df, args.title, args.subtitle, Path(args.output))
    except (OSError, ValueError, pd.errors.ParserError) as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
