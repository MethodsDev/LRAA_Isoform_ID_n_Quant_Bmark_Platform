#!/usr/bin/env python3
"""Supplementary figure: the read-to-isoform assignment cascade, steps 1-5 (plus a
read that only Phase 2 assigns), drawn in the style of Figure 1.

A toy splice graph, one isoform and six reads. Before drawing, each read is run
through the cascade using LRAA's own path tests (Simple_path_utils from the LRAA
checkout, identical to LRAA_v0.51.0), and the script stops if a read is not
assigned at the step its row illustrates. The boundary-anchoring check and the
step order are copied from Quantify.py (resolve_mp_to_transcripts,
_assign_path_to_transcript) at LRAA_v0.51.0.

usage: SuppFig_read_assignment.py [--out SuppFig_read_assignment.pdf]
env:   LRAA_PYLIB (default ~/GITHUB/MDL/LongReadAlignmentAssembler/pylib)
"""

import argparse
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Ellipse, Polygon, Rectangle

# ---------------------------------------------------------------------------
# toy splice graph (inclusive 1-based coords, + strand)
# ---------------------------------------------------------------------------
# E1 is split at TSS b; E3 is split at the I3 donor, its continuation E3b ends at
# PolyA site p.
NODES = {
    "TSS:a": ("TSS", 1, 1),
    "TSS:b": ("TSS", 71, 71),
    "E1a": ("exon", 1, 70),
    "E1b": ("exon", 71, 150),
    "I:1": ("intron", 151, 230),
    "E2": ("exon", 231, 330),
    "I:2": ("intron", 331, 410),
    "E3": ("exon", 411, 510),
    "E3b": ("exon", 511, 560),
    "I:3": ("intron", 511, 620),
    "E4": ("exon", 621, 670),
    "POLYA:p": ("PolyA", 560, 560),
}

ISOFORM = ["TSS:a", "E1a", "E1b", "I:1", "E2", "I:2", "E3"]

# (row label, read path, step it must be assigned at, note)
READS = [
    ("Step 1\nExact", ["TSS:a", "E1a", "E1b", "I:1", "E2", "I:2", "E3"], 1,
     "Identical to the isoform path,\nincluding TSS a."),
    ("Step 2\nContained", ["E1b", "I:1", "E2", "I:2", "E3"], 2,
     "5′-truncated read: a consecutive\nrun of the isoform's nodes."),
    ("Step 3\nIntron-compatible", ["E2", "I:2", "E3", "E3b"], 3,
     "Extends past the isoform's 3′ end;\nsame introns within its span\n(read overlap {ov})."),
    ("Step 4\nOverlap-compatible", ["E2", "I:2", "E3", "I:3", "E4"], 4,
     "Extends past the 3′ end with an\nextra intron; paths agree up to\nthe isoform's end (read overlap {ov})."),
    ("Step 5\nOverlap-compatible,\nnot anchored", ["E2", "I:2", "E3", "E3b", "POLYA:p"], 5,
     "Ends at PolyA site p, which the\nisoform lacks, so it fails\nanchoring in steps 1–4."),
    ("Phase 2\n(step 7)", ["TSS:b", "E1b", "I:1", "E2", "I:2", "E3"], 7,
     "Starts at TSS b, not the isoform's\nTSS a: fails steps 1–5; contained\nonce boundary nodes are trimmed."),
]

FRACTION_READ_ALIGN_OVERLAP = 0.75  # LRAA_Globals fraction_read_align_overlap


# ---------------------------------------------------------------------------
# cascade check with LRAA's path tests
# ---------------------------------------------------------------------------
class _Node:
    def __init__(self, kind, lend, rend):
        self.kind, self.lend, self.rend = kind, lend, rend

    def get_coords(self):
        return (self.lend, self.rend)


class _ToySG:
    def get_node_obj_via_id(self, node_id):
        return _Node(*NODES[node_id])


def load_spu():
    pylib = os.environ.get(
        "LRAA_PYLIB",
        os.path.expanduser("~/GITHUB/MDL/LongReadAlignmentAssembler/pylib"),
    )
    sys.path.insert(0, pylib)
    import Simple_path_utils as SPU

    # fraction_read_overlap keeps exon nodes by GenomeFeature type; the toy graph
    # marks them by kind instead.
    SPU.simple_path_to_exon_objs = lambda sg, sp: [
        sg.get_node_obj_via_id(n) for n in sp if NODES[n][0] == "exon"
    ]
    return SPU


def is_boundary(node):
    return re.match("^(TSS|POLYA):", node) is not None


def anchoring_fails(read_sp, tx_sp):
    for i in (0, -1):
        if is_boundary(read_sp[i]) and not is_boundary(tx_sp[i]):
            return True
        if is_boundary(read_sp[i]) and is_boundary(tx_sp[i]) and read_sp[i] != tx_sp[i]:
            return True
    return False


def passes(SPU, sg, test, read_sp, tx_sp, trim, anchor):
    if trim:
        read_sp = SPU.trim_TSS_and_PolyA(read_sp, "+")[0]
        tx_sp = SPU.trim_TSS_and_PolyA(tx_sp, "+")[0]
    elif anchor and anchoring_fails(read_sp, tx_sp):
        return False
    ov = SPU.fraction_read_overlap(sg, read_sp, tx_sp)
    if test == "exact":
        return tx_sp == read_sp
    if test == "contained":
        return SPU.path_A_contains_path_B(tx_sp, read_sp)
    if test == "introns":
        return (SPU.read_introns_match_transcript_introns_overlapping_read_span(sg, read_sp, tx_sp)
                and ov >= FRACTION_READ_ALIGN_OVERLAP)
    if test == "overlap":
        return (SPU.are_overlapping_and_compatible_NO_gaps_in_overlap(tx_sp, read_sp)
                and ov >= FRACTION_READ_ALIGN_OVERLAP)
    raise ValueError(test)


CASCADE = [  # (test, trim_TSS_polyA, anchor_PolyA_TSS), steps 1-9
    ("exact", False, True), ("contained", False, True), ("introns", False, True),
    ("overlap", False, True), ("overlap", False, False),
    ("exact", True, False), ("contained", True, False), ("introns", True, False),
    ("overlap", True, False),
]


def assigned_step(SPU, sg, read_sp):
    for step, (test, trim, anchor) in enumerate(CASCADE, start=1):
        if passes(SPU, sg, test, read_sp, ISOFORM, trim, anchor):
            return step
    return None


# ---------------------------------------------------------------------------
# drawing (Figure 1 conventions: filled exons, thin introns, TSS flags,
# PolyA lollipops; splice graph as open boxes with intron arcs)
# ---------------------------------------------------------------------------
ISO_COL = "#7B2D8E"  # Figure 1 purple
READ_COL = "#7B2D8E"
OFF_COL = "black"  # read nodes absent from the isoform
X0, XSCALE = 0.0, 1.0 / 670.0
EXON_H = 0.16
# data units per inch, set in main() once the axes are laid out, so flags and
# lollipops keep their shape
UX = UY = 1.0


def gx(coord):
    return X0 + (coord - 1) * XSCALE


def draw_tss(ax, x, y, col):
    h, w, ph = 0.17 * UY, 0.09 * UX, 0.08 * UY
    ax.plot([x, x], [y, y + h], color=col, lw=0.9, solid_capstyle="butt")
    ax.add_patch(Polygon([[x, y + h], [x + w, y + h - ph / 2], [x, y + h - ph]],
                         closed=True, facecolor="white", edgecolor=col, lw=0.9))
    return y + h


def draw_polya(ax, x, y, col):
    h, r = 0.11 * UY, 0.032
    ax.plot([x, x], [y, y - h], color=col, lw=0.9)
    ax.add_patch(Ellipse((x, y - h - r * UY), 2 * r * UX, 2 * r * UY, facecolor="white",
                         edgecolor=col, lw=0.9))
    return y - h - 2 * r * UY


def draw_path(ax, path, y, col, iso_nodes=None):
    exons = [n for n in path if NODES[n][0] == "exon"]
    lo = min(NODES[n][1] for n in exons)
    hi = max(NODES[n][2] for n in exons)
    ax.plot([gx(lo), gx(hi)], [y, y], color=col, lw=1.0, zorder=1)
    for n in exons:
        _, a, b = NODES[n]
        c = col if iso_nodes is None or n in iso_nodes else OFF_COL
        ax.add_patch(Rectangle((gx(a), y - EXON_H / 2), gx(b + 1) - gx(a), EXON_H,
                               facecolor=c, edgecolor="none", zorder=2))
    for n in path:
        kind, a, _ = NODES[n]
        if kind == "TSS":
            c = col if iso_nodes is None or n in iso_nodes else OFF_COL
            draw_tss(ax, gx(a), y, c)
        elif kind == "PolyA":
            c = col if iso_nodes is None or n in iso_nodes else OFF_COL
            draw_polya(ax, gx(a + 1), y, c)


def draw_splice_graph(ax, y):
    for n, (kind, a, b) in NODES.items():
        if kind == "exon":
            ax.add_patch(Rectangle((gx(a), y - EXON_H / 2), gx(b + 1) - gx(a), EXON_H,
                                   facecolor="white", edgecolor="black", lw=0.9, zorder=2))
            ax.text((gx(a) + gx(b + 1)) / 2, y - EXON_H / 2 - 0.04 * UY, n, ha="center",
                    va="top", fontsize=6.5)
        elif kind == "intron":
            x1, x2 = gx(a), gx(b + 1)
            ax.add_patch(Arc(((x1 + x2) / 2, y + EXON_H / 2), x2 - x1, 0.55, theta1=0,
                             theta2=180, lw=0.9, color="black"))
            ax.text((x1 + x2) / 2, y + EXON_H / 2 + 0.30, n.replace("I:", "I"), ha="center",
                    va="bottom", fontsize=6.5)
        elif kind == "TSS":
            top = draw_tss(ax, gx(a), y + EXON_H / 2, "black")
            ax.text(gx(a), top + 0.02 * UY, "TSS " + n.split(":")[1], fontsize=6.5,
                    ha="center", va="bottom")
        elif kind == "PolyA":
            bot = draw_polya(ax, gx(a + 1), y - EXON_H / 2, "black")
            ax.text(gx(a + 1), bot - 0.02 * UY, "PolyA " + n.split(":")[1], fontsize=6.5,
                    ha="center", va="top")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default="SuppFig_read_assignment.pdf")
    args = ap.parse_args()

    SPU = load_spu()
    sg = _ToySG()
    overlaps = {}
    for label, path, want, _ in READS:
        got = assigned_step(SPU, sg, path)
        if got != want:
            sys.exit(f"{label!r}: assigned at step {got}, figure says {want}")
        overlaps[label] = SPU.fraction_read_overlap(sg, path, ISOFORM)
        print(f"ok  step {got}  {label.splitlines()[0]}  read overlap {overlaps[label]:.2f}")

    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "Nimbus Sans", "DejaVu Sans"]
    plt.rcParams["pdf.fonttype"] = 3  # Nimbus Sans is OpenType CFF; type 42 embeds it inconsistently

    row_h = 0.85
    n_rows = len(READS) + 2
    fig_h = 0.62 * n_rows + 0.3
    fig = plt.figure(figsize=(7.2, fig_h))
    ax = fig.add_axes([0, 0, 1, 1])
    xlim, top = (-0.42, 1.62), 0.0
    ylim = (-row_h * (n_rows - 1) - 0.55, top + 0.95)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.axis("off")
    global UX, UY
    UX = (xlim[1] - xlim[0]) / 7.2
    UY = (ylim[1] - ylim[0]) / fig_h

    lab_x, note_x = -0.40, 1.07
    y = top
    ax.text(lab_x, y, "Splice graph", fontsize=8, va="center", fontweight="bold")
    draw_splice_graph(ax, y)

    y -= row_h
    ax.text(lab_x, y, "Isoform", fontsize=8, va="center", fontweight="bold", color=ISO_COL)
    draw_path(ax, ISOFORM, y, ISO_COL)
    ax.text(note_x, y, "Starts at TSS a; 3′ end placed\nfrom reads (no PolyA site).",
            fontsize=7, va="center")
    ax.plot([lab_x, 1.60], [y - row_h / 2, y - row_h / 2], color="0.75", lw=0.6)

    iso_nodes = set(ISOFORM)
    for label, path, _, note in READS:
        y -= row_h
        ax.text(lab_x, y, label, fontsize=7.5, va="center", linespacing=1.15)
        draw_path(ax, path, y, READ_COL, iso_nodes)
        ax.text(note_x, y, note.format(ov=f"{overlaps[label]:.0%}"), fontsize=7,
                va="center", linespacing=1.15)

    fig.savefig(args.out, bbox_inches="tight")
    print("wrote", args.out)


if __name__ == "__main__":
    main()
