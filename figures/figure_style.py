# Shared Nature-style figure mechanics.  Scientific values and panel content
# remain owned by the individual renderers.
MM_TO_INCH = 1 / 25.4
NATURE_DOUBLE_COLUMN_IN = 183 * MM_TO_INCH
NATURE_MAX_DEPTH_IN = 247 * MM_TO_INCH
NATURE_FONT = "Liberation Sans"  # Arial-compatible sans serif with complete scientific glyph coverage
META_GREY = "#666666"


def apply_figure_style(*, frame="open", font=NATURE_FONT, sizes=(7, 6, 5), grid=False):
    """Set matplotlib rcParams for publication-grade output. Call once before plotting.

    This sets mechanics (role-mapped font-size ladder, outward ticks, frameless
    legends, 300-dpi save, Type-42 embedded fonts) — not a house aesthetic.
    Frame, font and the size ladder are parameters.

    frame : 'open' (bottom+left spines, default) | 'boxed' (all four) | 'none'
    font  : sans-serif family name; None = system default sans-serif
    sizes : (base, secondary, tick) — titles/axis-labels, legend/annotation, ticks
    grid  : whether to draw axes.grid (default False)
    """
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")

    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 600,
        "savefig.bbox": None,
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


def panel_heading(fig, x, y, letter, title=None, *, title_x_offset=0.045):
    """Nature-style lowercase panel label (8 pt) and optional 7-pt heading."""
    fig.text(x, y, letter.lower(), fontsize=8, fontweight="bold", va="top", ha="left")
    if title:
        fig.text(x + title_x_offset, y - 0.001, title, fontsize=7, va="top", ha="left")


def save_nature_figure(fig, output_dir, stem, *, dpi=600):
    """Save editable vector masters plus lossless RGB review/submission rasters."""
    from pathlib import Path
    from PIL import Image

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_dir / f"{stem}.svg", facecolor="white")
    fig.savefig(output_dir / f"{stem}.png", dpi=dpi, facecolor="white")
    with Image.open(output_dir / f"{stem}.png") as im:
        rgb = im.convert("RGB")
        rgb.save(output_dir / f"{stem}.png", dpi=(dpi, dpi))
        rgb.save(output_dir / f"{stem}.tiff", compression="tiff_lzw", dpi=(dpi, dpi))
    return output_dir / f"{stem}.png"
