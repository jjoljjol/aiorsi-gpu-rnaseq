#!/usr/bin/env python3
"""Create Figure 1 v4: full-read seed/candidate order vs STAR default local alignment."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = Path("preprint/figures/mapping-methods-v4.png")
fig, axes = plt.subplots(1, 2, figsize=(18, 11), dpi=150)
fig.patch.set_facecolor("#f7f8fa")
plt.subplots_adjust(left=0.035, right=0.965, top=0.86, bottom=0.23, wspace=0.08)

def box(ax, x, y, w, h, title, body, fc, ec, title_size=13.8, body_size=11.4):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.025",
                                linewidth=1.8, edgecolor=ec, facecolor=fc))
    ax.text(x + w/2, y + h - 0.045, title, ha="center", va="top", fontsize=title_size,
            fontweight="bold", color="#1b263b")
    ax.text(x + w/2, y + h - 0.105, body, ha="center", va="top", fontsize=body_size,
            color="#263238", linespacing=1.28)

def arrow(ax, x1, y1, x2, y2, color):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                 mutation_scale=20, linewidth=2.4, color=color))

def readbar(ax, ec, fc, label, optional=False):
    ax.text(0.5, 0.905, label, ha="center", va="bottom", fontsize=12.8,
            fontweight="bold", color=ec)
    ax.add_patch(FancyBboxPatch((0.07, 0.78), 0.86, 0.10, boxstyle="round,pad=0.006",
                                fc=fc, ec=ec, lw=1.8))
    if optional:
        ax.add_patch(FancyBboxPatch((0.085, 0.795), 0.16, 0.07, boxstyle="round,pad=0.004",
                                    fc="#ffe5ec", ec="#9d4edd", lw=1.3, ls="--"))
        ax.text(0.165, 0.83, "adapter\n(optional)", ha="center", va="center", fontsize=9.5, color="#5a189a")
        ax.add_patch(FancyBboxPatch((0.26, 0.795), 0.655, 0.07, boxstyle="round,pad=0.004",
                                    fc="#e9d8fd", ec=ec, lw=1.2))
        ax.text(0.588, 0.83, "read / insert query", ha="center", va="center", fontsize=11.5, color="#3c096c")
    else:
        ax.add_patch(FancyBboxPatch((0.085, 0.795), 0.15, 0.07, boxstyle="round,pad=0.004",
                                    fc="#ffddd2", ec="#c1121f", lw=1.5))
        ax.text(0.16, 0.83, "adapter", ha="center", va="center", fontsize=10.5, color="#7f1d1d")
        ax.add_patch(FancyBboxPatch((0.25, 0.795), 0.60, 0.07, boxstyle="round,pad=0.004",
                                    fc="#caf0f8", ec=ec, lw=1.2))
        ax.text(0.55, 0.83, "insert / candidate sequence", ha="center", va="center", fontsize=11.5, color="#023047")
        ax.add_patch(FancyBboxPatch((0.865, 0.795), 0.065, 0.07, boxstyle="round,pad=0.004",
                                    fc="#ffddd2", ec="#c1121f", lw=1.5))
        ax.text(0.8975, 0.83, "linker", ha="center", va="center", fontsize=9, color="#7f1d1d")

for ax in axes:
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

# left panel
ax = axes[0]; c = "#0b4f6c"
ax.text(0.5, 1.01, "This pipeline: full read from seed stage", ha="center", va="bottom",
        fontsize=17.5, fontweight="bold", color=c)
readbar(ax, c, "#e0fbfc", "Read: adapters/linkers are not pre-trimmed")
arrow(ax, 0.5, 0.765, 0.5, 0.685, "#345995")
box(ax, 0.06, 0.47, 0.88, 0.205, "1. Full-read seed + candidate query",
    "The full read, including adapter/linker bases,\nis used from the start for seeding and\ncandidate selection.", "#e8f1ff", "#345995")
arrow(ax, 0.5, 0.455, 0.5, 0.375, "#345995")
box(ax, 0.06, 0.19, 0.88, 0.175, "2. Splice-aware candidates + GASAL2-HIP DP",
    "Go/Weiqi candidate exon/junction search,\nthen GPU DP extension and chaining.", "#eef8ee", "#2d6a4f")
arrow(ax, 0.5, 0.175, 0.5, 0.105, "#2d6a4f")
ax.add_patch(FancyBboxPatch((0.06, 0.0), 0.88, 0.095, boxstyle="round,pad=0.006", fc="#fff3cd", ec="#b7791f", lw=1.5))
ax.text(0.5, 0.0475, "After mapping: unaligned ends become CIGAR S soft clips\nNo adapter pre-trimming was applied", ha="center", va="center", fontsize=10.7, color="#5c4300", fontweight="bold")

# right panel
ax = axes[1]; c = "#5a3e85"
ax.text(0.5, 1.01, "STAR default local alignment", ha="center", va="bottom",
        fontsize=17.5, fontweight="bold", color=c)
readbar(ax, c, "#f3e8ff", "Read: adapter clipping is optional", optional=True)
arrow(ax, 0.5, 0.765, 0.5, 0.685, "#7b2cbf")
box(ax, 0.06, 0.47, 0.88, 0.205, "STAR local alignment",
    "Default behavior is local alignment; unaligned\nread ends can be soft-clipped. Adapter\nclipping is optional.", "#f3e8ff", "#7b2cbf")
arrow(ax, 0.5, 0.455, 0.5, 0.375, "#7b2cbf")
box(ax, 0.06, 0.19, 0.88, 0.175, "Spliced alignment and output",
    "Candidate splice alignment and CIGAR; exact\npublished STAR run options are not recorded.", "#fff0f6", "#9d4edd")
arrow(ax, 0.5, 0.175, 0.5, 0.105, "#9d4edd")
ax.add_patch(FancyBboxPatch((0.06, 0.0), 0.88, 0.095, boxstyle="round,pad=0.006", fc="#fff3cd", ec="#b7791f", lw=1.5))
ax.text(0.5, 0.0475, "Not: \"STAR cuts the read end first, then maps\"", ha="center", va="center", fontsize=10.7, color="#5c4300", fontweight="bold")

fig.suptitle("Actual design difference: full-read seed/candidate stage, not a pre-mapping read-end cut", fontsize=19.5, fontweight="bold", y=0.965, color="#1b263b")
fig.text(0.5, 0.135,
         "Adapter handling was NOT validated on these data: ENCODE ENCSR000AFM is total RNA with RNA size >200 nt (protocol metadata);\n"
         "no pre-trimming comparison, adapter-length/soft-clip distribution, or adapter spike-in was recorded.",
         ha="center", va="center", fontsize=12.2, color="#7f1d1d",
         bbox=dict(boxstyle="round,pad=0.55", facecolor="#fff5f5", edgecolor="#c1121f", linewidth=1.5))
fig.text(0.5, 0.035, "Conceptual schematic; no count or junction number is implied by this figure.", ha="center", va="center", fontsize=10.5, color="#546e7a")
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, facecolor=fig.get_facecolor())
print("wrote", OUT)
