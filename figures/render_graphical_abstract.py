#!/usr/bin/env python3
"""Programmatically render Graphical_Abstract_KCNE1_IPF (pure matplotlib vector graphics; no AI tools)."""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MplPath


INK = "#132234"
SLATE = "#4A5E72"
MUTED = "#63778B"
DIVIDER = "#D6E0E8"
CORAL = "#E35A49"
BLUE = "#2E7DD1"
TEAL_FILL = "#A6E2D9"
TEAL_EDGE = "#389D91"
TEAL_NUC = "#1F6D68"
MAC_FILL = "#C5D4F7"
MAC_EDGE = "#6E8BD8"
MAC_NUC = "#6982CC"
BANNER_BG = "#E4F2F1"
CARD_BG = "#EBF0F4"


def draw_kidney_nucleus(ax, cx, cy, rx, ry, angle_deg=-25, color=TEAL_NUC, zorder=5):
    """Draw a smooth bean/kidney-shaped monocyte nucleus using a closed Bezier loop."""
    pts = np.array([
        [-0.85,  0.35],
        [-0.95,  0.95], [-0.15,  1.05], [ 0.45,  0.75],
        [ 1.05,  0.45], [ 1.00, -0.55], [ 0.35, -0.92],
        [-0.25, -1.10], [-0.95, -0.70], [-0.65, -0.18],
        [-0.35,  0.10], [-0.15,  0.05], [-0.10, -0.12],
        [-0.20, -0.25], [-0.55,  0.05], [-0.85,  0.35],
    ], dtype=float)
    # Simpler, super-smooth kidney contour via polar deformation
    theta = np.linspace(0, 2 * np.pi, 160)
    # Bean curve: dent on one side
    r = 1.0 - 0.34 * np.exp(-((theta - 0.85) / 0.55) ** 2) + 0.08 * np.cos(2 * theta)
    x = r * np.cos(theta) * rx
    y = r * np.sin(theta) * ry * 0.78
    ang = np.deg2rad(angle_deg)
    xr = cx + x * np.cos(ang) - y * np.sin(ang)
    yr = cy + x * np.sin(ang) + y * np.cos(ang)
    poly = Polygon(np.column_stack([xr, yr]), closed=True, facecolor=color, edgecolor="none", zorder=zorder)
    ax.add_patch(poly)


def draw_monocyte(ax, cx, cy, r=0.38, highlight=False, dots=None, zorder=4):
    """Draw a clean vector monocyte (soft ruffled circle + kidney nucleus + optional transcript dots)."""
    theta = np.linspace(0, 2 * np.pi, 180)
    wobble = 1.0 + 0.032 * np.sin(5 * theta + 0.4) + 0.022 * np.cos(7 * theta - 0.8)
    x = cx + r * wobble * np.cos(theta)
    y = cy + r * wobble * np.sin(theta)
    if highlight:
        outer = Circle((cx, cy), r * 1.15, facecolor="#D6F4EF", edgecolor="#7CCBC0", lw=1.0, zorder=zorder - 1)
        ax.add_patch(outer)
    body = Polygon(np.column_stack([x, y]), closed=True, facecolor=TEAL_FILL, edgecolor=TEAL_EDGE, lw=1.35, zorder=zorder)
    ax.add_patch(body)
    draw_kidney_nucleus(ax, cx + 0.03 * r, cy - 0.02 * r, rx=0.56 * r, ry=0.52 * r, angle_deg=-30, color=TEAL_NUC, zorder=zorder + 1)
    if dots:
        for dx, dy, sz in dots:
            ax.add_patch(Circle((cx + dx * r, cy + dy * r), sz * r, facecolor="#F07D22", edgecolor="none", zorder=zorder + 2))


def draw_macrophage(ax, cx, cy, r=0.45, zorder=4):
    """Draw a ruffled alveolar macrophage with bilobed nucleus and pale cytoplasmic vacuoles."""
    theta = np.linspace(0, 2 * np.pi, 240)
    wobble = 1.0 + 0.075 * np.sin(11 * theta) + 0.04 * np.cos(7 * theta + 0.5)
    x = cx + r * wobble * np.cos(theta)
    y = cy + r * wobble * np.sin(theta)
    body = Polygon(np.column_stack([x, y]), closed=True, facecolor=MAC_FILL, edgecolor=MAC_EDGE, lw=1.35, zorder=zorder)
    ax.add_patch(body)
    # Bilobed nucleus
    ax.add_patch(Ellipse((cx - 0.16 * r, cy - 0.08 * r), 0.46 * r, 0.36 * r, angle=25, facecolor=MAC_NUC, edgecolor="none", zorder=zorder + 1))
    ax.add_patch(Ellipse((cx + 0.14 * r, cy + 0.12 * r), 0.44 * r, 0.34 * r, angle=20, facecolor=MAC_NUC, edgecolor="none", zorder=zorder + 1))
    # Cytoplasmic vacuoles / granules
    vac_pts = [(-0.52, 0.32, 0.09), (-0.42, 0.56, 0.065), (0.50, 0.36, 0.07), (0.56, -0.10, 0.085),
               (0.42, -0.45, 0.08), (0.08, -0.58, 0.075), (-0.48, -0.35, 0.08), (-0.12, 0.56, 0.07)]
    for dx, dy, vr in vac_pts:
        ax.add_patch(Circle((cx + dx * r, cy + dy * r), vr * r, facecolor="#9BB3EC", edgecolor="none", alpha=0.85, zorder=zorder + 1))


def draw_lymphocyte(ax, cx, cy, r=0.25, kind="T", zorder=4):
    if kind == "T":
        bg, edge, nuc = "#E8EDF2", "#B7C3CF", "#B2BECB"
    elif kind == "B":
        bg, edge, nuc = "#DCE4F5", "#8FA6D8", "#8BA2D4"
    else:  # NK
        bg, edge, nuc = "#DCE6F6", "#95ADD8", "#9EB4DC"
    ax.add_patch(Circle((cx, cy), r, facecolor=bg, edgecolor=edge, lw=1.2, zorder=zorder))
    if kind == "NK":
        draw_kidney_nucleus(ax, cx - 0.04 * r, cy + 0.02 * r, rx=0.52 * r, ry=0.45 * r, angle_deg=15, color=nuc, zorder=zorder + 1)
        for gx, gy in [(0.35, 0.25), (0.42, -0.05), (0.28, -0.32), (0.12, -0.45)]:
            ax.add_patch(Circle((cx + gx * r, cy + gy * r), 0.06 * r, facecolor="#6C85B8", zorder=zorder + 2))
    else:
        ax.add_patch(Circle((cx + 0.04 * r, cy - 0.02 * r), 0.62 * r, facecolor=nuc, edgecolor="none", zorder=zorder + 1))


def draw_pbmc_cluster(ax, cx, cy):
    """Draw a compact PBMC cluster icon for Panel a step 1."""
    specs = [
        (-0.34,  0.18, 0.175, "#CFD6F0", "#8998CC", "#7B8CC4", False),
        ( 0.04,  0.26, 0.165, "#D3DCF2", "#8EA3D2", "#7D95CB", False),
        ( 0.34,  0.11, 0.180, "#C8D5F0", "#7D96CC", "#6782BF", True),
        (-0.26, -0.18, 0.180, "#CFDDF2", "#82A0CE", "#6C8BC0", True),
        ( 0.12, -0.15, 0.175, "#D8CCF0", "#9C89CC", "#8B75C0", False),
        ( 0.39, -0.20, 0.150, "#D4DEF2", "#95A8CE", "#8197C2", False),
    ]
    for dx, dy, r, bg, ed, nc, kid in specs:
        ax.add_patch(Circle((cx + dx, cy + dy), r, facecolor=bg, edgecolor=ed, lw=1.05, zorder=4))
        if kid:
            draw_kidney_nucleus(ax, cx + dx, cy + dy, rx=0.55 * r, ry=0.48 * r, angle_deg=-20, color=nc, zorder=5)
        else:
            ax.add_patch(Circle((cx + dx + 0.015, cy + dy), 0.52 * r, facecolor=nc, edgecolor="none", zorder=5))


def draw_donors_icon(ax, cx, cy):
    """Draw three clean human silhouette icons."""
    for dx, dy, sc, col in [(-0.34, -0.05, 0.78, "#7D91A4"), (0.34, -0.05, 0.78, "#7D91A4"), (0.0, 0.02, 0.94, "#5E748A")]:
        x0, y0 = cx + dx, cy + dy
        ax.add_patch(Circle((x0, y0 + 0.22 * sc), 0.145 * sc, facecolor=col, edgecolor="white", lw=0.7, zorder=5 if sc > 0.85 else 4))
        verts = [
            (x0 - 0.25 * sc, y0 - 0.24 * sc),
            (x0 - 0.25 * sc, y0 + 0.02 * sc),
            (x0 - 0.12 * sc, y0 + 0.06 * sc),
            (x0 + 0.12 * sc, y0 + 0.06 * sc),
            (x0 + 0.25 * sc, y0 + 0.02 * sc),
            (x0 + 0.25 * sc, y0 - 0.24 * sc),
            (x0 - 0.25 * sc, y0 - 0.24 * sc),
        ]
        codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3, MplPath.LINETO, MplPath.CURVE3, MplPath.CURVE3, MplPath.CLOSEPOLY]
        ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=col, edgecolor="white", lw=0.8, zorder=5 if sc > 0.85 else 4))


def draw_dna_icon(ax, cx, cy):
    """Draw a horizontal stylized DNA double helix."""
    t = np.linspace(-0.56, 0.56, 120)
    y1 = cy + 0.19 * np.sin(t * 4.8)
    y2 = cy - 0.19 * np.sin(t * 4.8)
    # Rungs
    for rt in np.linspace(-0.48, 0.48, 9):
        ry1 = cy + 0.19 * np.sin(rt * 4.8)
        ry2 = cy - 0.19 * np.sin(rt * 4.8)
        if abs(ry1 - ry2) > 0.06:
            ax.plot([cx + rt, cx + rt], [ry1, ry2], color="#8EA3B5", lw=1.6, solid_capstyle="round", zorder=3)
    ax.plot(cx + t, y1, color="#59748C", lw=3.0, solid_capstyle="round", zorder=4)
    ax.plot(cx + t, y2, color="#6A879E", lw=3.0, solid_capstyle="round", zorder=4)


def draw_clipboard_icon(ax, cx, cy):
    """Draw a clean clipboard / checklist icon."""
    ax.add_patch(FancyBboxPatch((cx - 0.32, cy - 0.36), 0.64, 0.72, boxstyle="round,pad=0.02,rounding_size=0.07",
                                facecolor="#F7FAFC", edgecolor="#5B7388", lw=2.0, zorder=4))
    ax.add_patch(FancyBboxPatch((cx - 0.14, cy + 0.31), 0.28, 0.11, boxstyle="round,pad=0.01,rounding_size=0.04",
                                facecolor="#5B7388", edgecolor="none", zorder=5))
    ax.add_patch(Circle((cx, cy + 0.41), 0.045, facecolor="white", edgecolor="#5B7388", lw=1.4, zorder=6))
    for i, ly in enumerate([0.14, -0.05, -0.24]):
        ax.plot([cx - 0.20, cx - 0.14, cx - 0.06], [cy + ly, cy + ly - 0.04, cy + ly + 0.05],
                color="#4E687F", lw=1.8, solid_capstyle="round", zorder=5)
        ax.plot([cx + 0.01, cx + 0.21], [cy + ly, cy + ly], color="#7B91A6", lw=2.0, solid_capstyle="round", zorder=5)


def draw_blood_tube(ax, cx, cy, s=0.78):
    """Draw a clean blood collection tube icon."""
    # Glass body
    ax.add_patch(FancyBboxPatch((cx - 0.13 * s, cy - 0.44 * s), 0.26 * s, 0.78 * s, boxstyle=f"round,pad={0.01*s},rounding_size={0.11*s}",
                                facecolor="#EEF3F7", edgecolor="#5D7286", lw=1.5, zorder=4))
    # Blood fill
    ax.add_patch(FancyBboxPatch((cx - 0.105 * s, cy - 0.41 * s), 0.21 * s, 0.44 * s, boxstyle=f"round,pad=0.0,rounding_size={0.09*s}",
                                facecolor="#D94B3D", edgecolor="none", zorder=5))
    # Cap
    ax.add_patch(FancyBboxPatch((cx - 0.16 * s, cy + 0.32 * s), 0.32 * s, 0.11 * s, boxstyle=f"round,pad={0.01*s},rounding_size={0.03*s}",
                                facecolor="#BCC8D4", edgecolor="#5D7286", lw=1.35, zorder=6))
    # Highlight stripe
    ax.plot([cx - 0.06 * s, cx - 0.06 * s], [cy - 0.32 * s, cy + 0.24 * s], color="white", lw=1.35, alpha=0.55, solid_capstyle="round", zorder=6)


def draw_lung_silhouette(ax, cx, cy, scale=1.0):
    """Draw a soft pale-blue vector lung background behind Panel c."""
    bg = "#EBF3FA"
    tr = "#E1EDF7"
    # Trachea (stays cleanly below subtitle)
    ax.add_patch(Rectangle((cx - 0.15 * scale, cy + 1.05 * scale), 0.30 * scale, 0.68 * scale,
                           facecolor=tr, edgecolor="none", zorder=1))
    for ry in np.linspace(1.16, 1.62, 4):
        ax.plot([cx - 0.12 * scale, cx + 0.12 * scale], [cy + ry * scale, cy + ry * scale],
                color="white", lw=2.0, alpha=0.75, zorder=2)
    # Left lobe (viewer's left)
    l_verts = [
        (cx - 0.17 * scale, cy + 1.15 * scale),
        (cx - 0.55 * scale, cy + 1.62 * scale),
        (cx - 1.55 * scale, cy + 1.05 * scale),
        (cx - 1.92 * scale, cy - 0.25 * scale),
        (cx - 2.15 * scale, cy - 1.40 * scale),
        (cx - 1.75 * scale, cy - 1.95 * scale),
        (cx - 0.95 * scale, cy - 1.68 * scale),
        (cx - 0.45 * scale, cy - 1.40 * scale),
        (cx - 0.17 * scale, cy - 1.18 * scale),
        (cx - 0.17 * scale, cy + 1.15 * scale),
    ]
    l_codes = [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
               MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
               MplPath.CURVE3, MplPath.CURVE3, MplPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MplPath(l_verts, l_codes), facecolor=bg, edgecolor="none", zorder=1))
    # Mirror right lobe
    r_verts = [(2 * cx - x, y) for x, y in l_verts]
    ax.add_patch(PathPatch(MplPath(r_verts, l_codes), facecolor=bg, edgecolor="none", zorder=1))


def draw_block_arrow(ax, cx, cy, direction="up", filled=True, color=CORAL, h=0.58, w=0.34, zorder=5):
    """Draw a crisp geometric up or down block arrow (filled for FDR<0.05, open outline for FDR>=0.05)."""
    hw_stem = w * 0.26
    hw_head = w * 0.56
    if direction == "up":
        pts = [
            (cx - hw_stem, cy - h * 0.48),
            (cx + hw_stem, cy - h * 0.48),
            (cx + hw_stem, cy + h * 0.04),
            (cx + hw_head, cy + h * 0.04),
            (cx,           cy + h * 0.52),
            (cx - hw_head, cy + h * 0.04),
            (cx - hw_stem, cy + h * 0.04),
        ]
    else:
        pts = [
            (cx - hw_stem, cy + h * 0.48),
            (cx + hw_stem, cy + h * 0.48),
            (cx + hw_stem, cy - h * 0.04),
            (cx + hw_head, cy - h * 0.04),
            (cx,           cy - h * 0.52),
            (cx - hw_head, cy - h * 0.04),
            (cx - hw_stem, cy - h * 0.04),
        ]
    poly = Polygon(
        pts, closed=True,
        facecolor=color if filled else "white",
        edgecolor=color,
        lw=2.0 if not filled else 0.8,
        joinstyle="miter",
        zorder=zorder,
    )
    ax.add_patch(poly)


def render(out_png: Path, out_svg: Path | None = None) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "DejaVu Sans",
        "mathtext.it": "DejaVu Sans:italic",
        "mathtext.bf": "DejaVu Sans:bold",
        "mathtext.bfit": "DejaVu Sans:bold:italic",
        "axes.edgecolor": "none",
    })
    fig = plt.figure(figsize=(12.8, 7.2), dpi=300, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], facecolor="white")
    ax.set_xlim(0, 12.8)
    ax.set_ylim(0, 7.2)
    ax.axis("off")

    # Main Title
    ax.text(6.40, 6.80, r"Cell-population-dependent $\mathbfit{KCNE1}$ expression in IPF",
            ha="center", va="center", fontsize=21.5, fontweight="bold", color=INK)

    # Vertical dividers between columns a, b, c
    ax.plot([3.92, 3.92], [1.18, 6.26], color=DIVIDER, lw=1.1, zorder=2)
    ax.plot([8.10, 8.10], [1.18, 6.26], color=DIVIDER, lw=1.1, zorder=2)

    # ==================== COLUMN A ====================
    ax.text(0.24, 6.20, "a", ha="left", va="center", fontsize=14.0, fontweight="bold", color=INK)
    ax.text(0.54, 6.20, "Exploratory candidate context", ha="left", va="center", fontsize=13.0, fontweight="bold", color=INK)

    steps_a = [
        (5.32, draw_pbmc_cluster, "All-PBMC disease screen"),
        (4.24, draw_donors_icon,  "Donor-level;\nage- and sex-adjusted"),
        (3.22, draw_dna_icon,     "Blood $\\mathbfit{cis}$-eQTLs +\nFinnGen R5"),
        (2.26, draw_clipboard_icon, "Exploratory $\\mathbfit{KCNE1}$\nfollow-up"),
    ]
    icon_x = 0.94
    text_x = 1.66
    for idx, (yy, fn, label) in enumerate(steps_a):
        fn(ax, icon_x, yy)
        ax.text(text_x, yy, label, ha="left", va="center", fontsize=11.0, fontweight="bold", color=INK, linespacing=1.28)
        if idx < len(steps_a) - 1:
            y_top = yy - 0.38 if idx != 2 else yy - 0.28
            y_bot = steps_a[idx + 1][0] + (0.36 if idx != 1 else 0.28)
            ax.annotate("", xy=(icon_x, y_bot), xytext=(icon_x, y_top),
                        arrowprops={"arrowstyle": "->,head_width=0.20,head_length=0.20", "color": "#6E8296", "lw": 1.5}, zorder=5)

    # Bottom callout card in Column A
    ax.add_patch(FancyBboxPatch((0.28, 1.22), 3.42, 0.56, boxstyle="round,pad=0.02,rounding_size=0.09",
                                facecolor=CARD_BG, edgecolor="#D8E1E8", lw=0.9, zorder=3))
    ax.text(1.99, 1.59, r"$\mathbfit{KCNE1}$ nominal P = 0.00167", ha="center", va="center",
            fontsize=10.6, fontweight="bold", color=INK, zorder=4)
    ax.text(1.99, 1.35, "Exploratory prioritization (FinnGen R5)", ha="center", va="center",
            fontsize=9.8, color=SLATE, zorder=4)

    # ==================== COLUMN B ====================
    ax.text(4.14, 6.20, "b", ha="left", va="center", fontsize=14.0, fontweight="bold", color=INK)
    ax.text(4.48, 6.20, "Blood expression context", ha="left", va="center", fontsize=13.0, fontweight="bold", color=INK)

    # Sub-section 1: Healthy immune reference
    ax.text(6.01, 5.81, "Healthy immune reference (DICE)", ha="center", va="center", fontsize=11.2, fontweight="bold", color=INK)
    ref_x = [4.56, 5.38, 6.22, 7.22]
    draw_lymphocyte(ax, ref_x[0], 5.28, r=0.225, kind="T")
    draw_lymphocyte(ax, ref_x[1], 5.28, r=0.225, kind="B")
    draw_lymphocyte(ax, ref_x[2], 5.28, r=0.225, kind="NK")
    draw_monocyte(ax,   ref_x[3], 5.28, r=0.30, highlight=True)
    for rx, lbl, fw in zip(ref_x, ["T cells", "B cells", "NK cells", "Monocytes"], ["normal", "normal", "normal", "bold"]):
        ax.text(rx, 4.84, lbl, ha="center", va="center", fontsize=9.8, fontweight=fw, color=INK)
    ax.text(6.01, 4.55, r"$\mathit{KCNE1}$ enriched in reference monocytes (11.6 vs 0.10 TPM)",
            ha="center", va="center", fontsize=8.9, color=INK)

    ax.plot([4.16, 7.86], [4.34, 4.34], color=DIVIDER, lw=0.95)

    # Sub-section 2: Discovery broad monocytes
    ax.text(6.01, 4.12, "Discovery broad monocytes (GSE233844)", ha="center", va="center", fontsize=11.2, fontweight="bold", color=INK)
    ctrl_dots = [(-0.42, 0.34, 0.065), (-0.50, -0.22, 0.055)]
    ipf_dots = [
        (-0.48, 0.42, 0.072), (-0.22, 0.56, 0.068), (-0.54, 0.05, 0.065),
        (-0.46, -0.34, 0.072), (-0.12, -0.52, 0.065), (0.30, -0.44, 0.068),
        (0.46, 0.38, 0.068), (0.52, 0.02, 0.065), (0.14, 0.22, 0.060),
    ]
    draw_monocyte(ax, 5.22, 3.47, r=0.36, highlight=False, dots=ctrl_dots)
    draw_monocyte(ax, 6.80, 3.47, r=0.36, highlight=False, dots=ipf_dots)
    ax.text(5.22, 2.97, "Control", ha="center", va="center", fontsize=10.5, fontweight="bold", color=INK)
    ax.text(6.80, 2.97, "IPF", ha="center", va="center", fontsize=10.5, fontweight="bold", color=INK)
    ax.text(6.01, 2.68, "Higher age- and sex-adjusted expression", ha="center", va="center", fontsize=9.8, color=INK)
    ax.text(6.01, 2.45, "log₂FC = 0.758; FDR = 0.0166", ha="center", va="center", fontsize=10.0, fontweight="semibold", color=INK)

    ax.plot([4.16, 7.86], [2.24, 2.24], color=DIVIDER, lw=0.95)

    # Sub-section 3: External blood datasets
    ax.text(6.01, 2.02, "External blood datasets", ha="center", va="center", fontsize=11.2, fontweight="bold", color=INK)
    draw_blood_tube(ax, 4.46, 1.54, s=0.78)
    ax.text(4.78, 1.65, "Bulk: positive estimates in three cohorts", ha="left", va="center", fontsize=9.5, fontweight="semibold", color=INK)
    ax.text(4.78, 1.40, "Expression context, not validation", ha="left", va="center", fontsize=9.3, color=SLATE)

    # ==================== COLUMN C ====================
    ax.text(8.30, 6.20, "c", ha="left", va="center", fontsize=14.0, fontweight="bold", color=INK)
    ax.text(8.64, 6.20, "Age/sex-adjusted lung (GSE136831)", ha="left", va="center", fontsize=12.8, fontweight="bold", color=INK)
    ax.text(10.45, 5.81, r"$\mathbfit{KCNE1}$ expression: IPF vs control", ha="center", va="center", fontsize=11.2, fontweight="bold", color=INK)

    # Background lung silhouette (cleanly framed below subtitle)
    draw_lung_silhouette(ax, 10.42, 3.65, scale=1.06)

    # Row 1: Classical monocytes
    y_c1 = 4.86
    draw_monocyte(ax, 8.76, y_c1, r=0.38, highlight=False)
    draw_block_arrow(ax, 9.48, y_c1 - 0.04, direction="up", filled=True, color=CORAL, h=0.54, w=0.33)
    ax.text(9.80, y_c1 + 0.24, "Classical monocytes", ha="left", va="center", fontsize=11.2, fontweight="bold", color=INK)
    ax.text(9.80, y_c1 - 0.02, "Higher", ha="left", va="center", fontsize=10.2, color=INK)
    ax.text(9.80, y_c1 - 0.25, "log₂FC = 0.843; FDR = 0.0160", ha="left", va="center", fontsize=9.6, fontweight="semibold", color=INK)

    # Row 2: Nonclassical monocytes
    y_c2 = 3.44
    draw_monocyte(ax, 8.76, y_c2, r=0.38, highlight=False)
    draw_block_arrow(ax, 9.48, y_c2 - 0.04, direction="up", filled=False, color=CORAL, h=0.54, w=0.33)
    ax.text(9.80, y_c2 + 0.30, "Nonclassical monocytes", ha="left", va="center", fontsize=11.2, fontweight="bold", color=INK)
    ax.text(9.80, y_c2 + 0.06, "Positive estimate", ha="left", va="center", fontsize=10.2, color=INK)
    ax.text(9.80, y_c2 - 0.16, "log₂FC = 0.807; FDR = 0.0950", ha="left", va="center", fontsize=9.6, color=INK)
    ax.text(9.80, y_c2 - 0.37, "Not FDR-significant", ha="left", va="center", fontsize=9.5, color=SLATE)

    # Row 3: Alveolar macrophages
    y_c3 = 2.00
    draw_macrophage(ax, 8.76, y_c3, r=0.45)
    draw_block_arrow(ax, 9.48, y_c3 - 0.04, direction="down", filled=True, color=BLUE, h=0.54, w=0.33)
    ax.text(9.80, y_c3 + 0.24, "Alveolar macrophages", ha="left", va="center", fontsize=11.2, fontweight="bold", color=INK)
    ax.text(9.80, y_c3 - 0.02, "Lower", ha="left", va="center", fontsize=10.2, color=INK)
    ax.text(9.80, y_c3 - 0.25, "log₂FC = −0.737; FDR = 3.54 × 10⁻⁴", ha="left", va="center", fontsize=9.6, fontweight="semibold", color=INK)

    # ==================== BOTTOM BANNER ====================
    ax.add_patch(FancyBboxPatch((0.24, 0.40), 12.32, 0.64, boxstyle="round,pad=0.02,rounding_size=0.09",
                                facecolor=BANNER_BG, edgecolor="#CDE3E1", lw=1.0, zorder=3))
    ax.text(6.40, 0.83, r"Opposing $\mathbfit{KCNE1}$ associations in lung classical monocytes and alveolar macrophages",
            ha="center", va="center", fontsize=13.8, fontweight="bold", color=INK, zorder=4)
    ax.text(6.40, 0.54, "Fine-state composition remains unresolved; independent replication and protein validation are needed.",
            ha="center", va="center", fontsize=11.2, color=SLATE, zorder=4)

    # Footnote (fits cleanly with wide margins)
    ax.text(6.40, 0.17,
            "Illustrative schematic. Red/blue arrows indicate expression estimates (filled, FDR < 0.05; open, FDR ≥ 0.05), "
            "not cell numbers or cell movement. IPF, idiopathic pulmonary fibrosis; PBMCs, peripheral blood mononuclear cells.",
            ha="center", va="center", fontsize=7.0, color=MUTED)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    # Save strictly without any AI/C2PA chunks (standard clean matplotlib PNG + SVG)
    fig.savefig(out_png, dpi=300, facecolor="white", metadata={"Software": "Matplotlib programmatic vector render"})
    if out_svg is not None:
        fig.savefig(out_svg, facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-png", type=Path, required=True)
    parser.add_argument("--out-svg", type=Path, default=None)
    args = parser.parse_args()
    render(args.out_png, args.out_svg)
    print(f"Rendered clean programmatic Graphical Abstract: {args.out_png}")


if __name__ == "__main__":
    main()
