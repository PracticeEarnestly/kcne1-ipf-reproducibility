"""Accepted Figure 2: current four-category display, actual OmicVerse dotplot."""
from pathlib import Path
import hashlib
import json
import sys
import inspect

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text
from matplotlib.transforms import IdentityTransform
from PIL import Image
import anndata as ad
import omicverse as ov
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, REPRO_ROOT, RUN_DIR, manifest_entry

from figure_style import apply_figure_style, NATURE_DOUBLE_COLUMN_IN, save_nature_figure

ROOT = REPRO_ROOT
OUT = RUN_DIR/'rendered/figures'
CODE = ROOT / 'data/processed'
sys.path.insert(0, str(Path(__file__).resolve().parent))
from annotation_helpers import frame, stack, STRATA, EXPR_COLORS

KEEP = ['Classical_Monocyte', 'Intermediate_Monocyte', 'Nonclassical_Monocyte', 'DC']
LABELS = ['Classical monocytes', 'Intermediate monocytes', 'Nonclassical monocytes', 'DC']
COLORS = ['#0072B2', '#E69F00', '#009E73', '#CC79A7']
GENES = ['CD14', 'FCN1', 'VCAN', 'S100A8', 'S100A9', 'FCGR3A', 'CDKN1C',
         'MS4A7', 'LST1', 'HLA-DRA', 'CD74', 'CD1C', 'FCER1A', 'CLEC10A',
         'CLEC9A', 'XCR1', 'CADM1']


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    protected = {str(p.relative_to(ROOT)): digest(p)
                 for p in [CODE/'R6_annotation_expression_display.parquet', CODE/'marker_mean_log1p.parquet', CODE/'marker_detection_fraction.parquet', CODE/'Figure2_marker_expression.parquet']}
    sources = [CODE / 'R6_annotation_expression_display.parquet',
               CODE / 'marker_mean_log1p.parquet', CODE / 'marker_detection_fraction.parquet',
               ROOT / 'results/tables/Figure2_current_expression_strata.tsv']
    full = pd.read_parquet(sources[0])
    data = full.loc[full.manual_celltype_v2.isin(KEEP)].copy()
    assert len(full) == 55874 and len(data) == 48514 and data.index.is_unique
    counts = data.manual_celltype_v2.value_counts().reindex(KEEP)
    assert counts.tolist() == [34425, 3543, 8342, 2204]
    mean, frac = [pd.read_parquet(p).loc[KEEP, GENES] for p in sources[1:3]]
    expression_path = CODE / 'Figure2_marker_expression.parquet'
    expression = pd.read_parquet(expression_path).loc[data.index, GENES]
    assert expression.index.equals(data.index) and expression.index.is_unique
    obs = pd.DataFrame({'annotation': pd.Categorical(data.manual_celltype_v2.map(dict(zip(KEEP, LABELS))),
                                                    categories=LABELS, ordered=True)}, index=data.index)
    adata = ad.AnnData(X=expression.to_numpy(), obs=obs, var=pd.DataFrame(index=GENES))
    adata.uns['annotation_colors'] = COLORS
    # Only descriptive plotting aggregation; check against archived summaries.
    recalculated_mean = np.stack([expression.loc[data.manual_celltype_v2.eq(k)].mean().to_numpy() for k in KEEP])
    recalculated_fraction = np.stack([expression.loc[data.manual_celltype_v2.eq(k)].gt(0).mean().to_numpy() for k in KEEP])
    assert np.allclose(recalculated_mean, mean, rtol=1e-5, atol=1e-6)
    assert np.allclose(recalculated_fraction, frac, rtol=0, atol=1e-12)
    assert np.isfinite(mean.to_numpy()).all() and frac.ge(0).all().all() and frac.le(1).all().all()
    cutoff = float(np.median(full.loc[full.KCNE1_log1p.gt(0), 'KCNE1_log1p']))
    data['KCNE1_stratum'] = np.where(data.KCNE1_log1p.eq(0), 'Not detected',
                                   np.where(data.KCNE1_log1p.le(cutoff), 'Low', 'High'))
    archived = pd.read_csv(sources[3], sep='\t')
    states = archived.loc[archived.manual_celltype_v2.isin(KEEP)].copy()
    actual = data.groupby(['manual_celltype_v2', 'KCNE1_stratum'], observed=True).size()
    for row in states.itertuples():
        assert actual.loc[(row.manual_celltype_v2, row.KCNE1_stratum)] == row.n_cells
        assert row.denominator == counts[row.manual_celltype_v2]
    states.to_csv(OUT / 'displayed_expression_strata.tsv', sep='\t', index=False)
    mean.to_csv(OUT / 'displayed_marker_mean_log1p.tsv', sep='\t')
    frac.to_csv(OUT / 'displayed_marker_detection_fraction.tsv', sep='\t')
    counts.rename('n_cells').to_csv(OUT / 'displayed_cell_counts.tsv', sep='\t')

    apply_figure_style(frame='open', sizes=(7, 6, 5), grid=False)
    fig = plt.figure(figsize=(NATURE_DOUBLE_COLUMN_IN, 7.55), dpi=150)
    ax = fig.add_axes([.035, .71, .42, .255])
    ex = fig.add_axes([.54, .71, .42, .255])
    plot = data.iloc[np.random.default_rng(42).permutation(len(data))]
    ax.scatter(plot.UMAP1, plot.UMAP2, c=plot.manual_celltype_v2.map(dict(zip(KEEP, COLORS))),
               s=.5, lw=0, rasterized=True)
    frame(ax, full)
    frame(ex, full)
    v = ex.scatter(plot.UMAP1, plot.UMAP2, c=np.minimum(plot.KCNE1_log1p, 1.25),
                   s=.5, lw=0, cmap='Reds', vmin=0, vmax=1.25, rasterized=True)
    cb = fig.colorbar(v, cax=fig.add_axes([.66, .688, .24, .009]), orientation='horizontal')
    cb.set_ticks([0,.5,1,1.25],labels=['0','0.5','1','≥1.25'])
    cb.set_label('KCNE1 log1p expression', fontsize=6, labelpad=2)
    cb.ax.tick_params(labelsize=6, length=2)
    fig.text(.025, .975, 'a', weight='bold', fontsize=8, va='top')
    fig.text(.53, .975, 'b', weight='bold', fontsize=8, va='top')
    handles = [Line2D([], [], marker='o', ls='', color=c, ms=4, label=l) for c, l in zip(COLORS, LABELS)]
    fig.legend(handles=handles, loc='center', bbox_to_anchor=(.50, .612), ncol=2,
               frameon=False, fontsize=7, columnspacing=1.5, handletextpad=.4)

    # Actual OmicVerse public API creates the expression-dot artists from real cells.
    board = ov.pl.dotplot(adata, var_names=GENES, groupby='annotation', use_raw=False,
                         categories_order=LABELS, expression_cutoff=0,
                         mean_only_expressed=False, standard_scale=None, dendrogram=False,
                         cmap='YlGnBu', vmin=0, vmax=float(mean.to_numpy().max()),
                         figsize=(NATURE_DOUBLE_COLUMN_IN, 4), fontsize=7, show=False, return_fig=False)
    source_figure = board.figure
    native_axis = board.get_main_ax()
    dots = native_axis.collections[0]
    api_mean = np.asarray(dots.get_array()).reshape(4, len(GENES))
    assert np.allclose(api_mean, mean, rtol=1e-5, atol=1e-6)
    # Compose the native OmicVerse dot collection (not a raster screenshot),
    # explicitly rebinding its offset transform and clipping to the target axes.
    dots.remove()
    marker = fig.add_axes([.29, .365, .56, .16])
    marker.add_collection(dots)
    dots.set_transform(IdentityTransform())
    dots.set_offset_transform(marker.transData)
    dots.set_clip_path(marker.patch)
    plt.close(source_figure)
    # Marsilea defaults use min-max area with a nonzero floor. Restore a literal
    # 0-100% area scale, preserving zero-detection cells as no dot.
    dots.set_sizes(frac.to_numpy().ravel()*90)
    dots.set_edgecolors('#475569')
    dots.set_linewidths(.18)
    marker.set_axis_on()
    marker.set(xlim=(0, len(GENES)), ylim=(4, 0), yticks=np.arange(4)+.5, yticklabels=LABELS)
    marker.set_xticks(np.arange(len(GENES))+.5, GENES, rotation=90, fontstyle='italic')
    marker.tick_params(length=0, labelleft=True, labelbottom=True, labelsize=7)
    for row in [0, 2]:
        marker.axhspan(row, row+1, color='#F1F5F9', zorder=-2)
    for boundary in np.arange(1, len(GENES)):
        marker.axvline(boundary, color='#E2E8F0', lw=.3, zorder=-1)
    marker.axvline(11, color='#94A3B8', lw=.8, zorder=-1)
    for start, end, label, color in [(0, 11, 'Monocyte markers', '#466B83'),
                                    (11, 17, 'DC markers', '#A35F91')]:
        marker.plot([start+.15, end-.15], [1.06, 1.06], transform=marker.get_xaxis_transform(),
                    color=color, lw=2, clip_on=False)
        marker.text((start+end)/2, 1.1, label, transform=marker.get_xaxis_transform(),
                    ha='center', va='bottom', fontsize=6, color=color)
    marker.spines[:].set_visible(False)
    cb = fig.colorbar(dots, cax=fig.add_axes([.9, .41, .013, .095]))
    cb.ax.tick_params(labelsize=6)
    fig.text(.87, .535, 'Mean log1p', fontsize=6)
    handles = [Line2D([], [], ls='', marker='o', color='.45', ms=np.sqrt(f*90), label=f'{f:.0%}')
               for f in [.25, .5, 1]]
    fig.legend(handles=handles, loc='center', bbox_to_anchor=(.62, .575), ncol=3,
               frameon=False, fontsize=6, title='RNA detected', title_fontsize=6,
               handletextpad=.4, columnspacing=1)
    fig.text(.025, .55, 'c', weight='bold', fontsize=8, va='top')

    ax = fig.add_axes([.32, .12, .65, .145])
    stack(ax, states, 'manual_celltype_v2', KEEP, LABELS, 'Cells within each annotation (%)')
    fig.text(.025, .282, 'd', weight='bold', fontsize=8, va='top')
    definition_labels = ['Not detected: x = 0', 'Low: 0 < x ≤ m', 'High: x > m']
    fig.legend(handles=[Patch(color=c, label=l) for c, l in zip(EXPR_COLORS, definition_labels)],
               loc='lower center', bbox_to_anchor=(.61, .042), ncol=3, frameon=False, fontsize=6,
               columnspacing=1, handlelength=1.5)
    fig.text(.61, .025, f'x = KCNE1 log1p expression; m ≈ {cutoff:.4f}', ha='center', fontsize=6)
    fig.text(.61, .009, 'm: median among positive singlet cells in the 55,874-cell monocyte parent subset', ha='center', fontsize=6)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    texts = [(t, t.get_window_extent(renderer)) for t in fig.findobj(Text)
             if t.get_visible() and t.get_text().strip() and t.get_window_extent(renderer).width > 0]
    overlaps = [(a.get_text(), b.get_text()) for i, (a, ab) in enumerate(texts)
                for b, bb in texts[i+1:] if ab.overlaps(bb)]
    clipped = [t.get_text() for t, box in texts if not fig.bbox.contains(box.x0, box.y0)
               or not fig.bbox.contains(box.x1, box.y1)]
    assert not overlaps, overlaps
    assert not clipped, clipped
    stem = OUT / 'Figure2'
    fig.savefig(OUT/'Figure2.svg', facecolor='white')
    fig.savefig(OUT/'Figure2.png', dpi=600, facecolor='white')
    plt.close(fig)
    with Image.open(stem.with_suffix('.png')) as im:
        rgb = im.convert('RGB')
        rgb.save(stem.with_suffix('.tiff'), compression='tiff_lzw', dpi=(600, 600))
        preview = im.copy()
        preview.thumbnail((1434, 1540))
        preview.save(OUT / 'preview.png')
        for letter, box in {'A': (0, 0, .5, .31), 'B': (.5, 0, 1, .36),
                            'C': (0, .40, 1, .70), 'D': (0, .70, 1, 1)}.items():
            crop = im.crop(tuple(round(v*(im.width if i % 2 == 0 else im.height)) for i, v in enumerate(box)))
            crop.thumbnail((1500, 900))
            crop.save(OUT / f'qa_panel_{letter}.png')
        pixels = im.size
    with Image.open(stem.with_suffix('.tiff')) as im:
        assert im.mode == 'RGB' and im.size == pixels
        assert np.array_equal(np.asarray(im), np.asarray(rgb))
    after = {str(p.relative_to(ROOT)): digest(p) for p in [CODE/'R6_annotation_expression_display.parquet', CODE/'marker_mean_log1p.parquet', CODE/'marker_detection_fraction.parquet', CODE/'Figure2_marker_expression.parquet']}
    assert protected == after, 'Original submission changed'
    report = {'status': 'PASS', 'display_only': True, 'full_n': len(full), 'shown_n': len(data),
              'hidden_n': len(full)-len(data), 'counts': counts.to_dict(), 'positive_median_unchanged': cutoff,
              'UMAP_coordinates_and_limits': 'unchanged', 'models_run': [],
              'marker_source': 'existing cell-weighted means and detection fractions',
              'DC_markers_added': GENES[-6:], 'text_bbox_overlaps': overlaps, 'clipped_text': clipped,
              'png_tiff_rgb_pixels_identical': True, 'pixels': pixels, 'dpi': 600,
              'original_submission_unchanged': True, 'original_files_checked': len(protected),
              'source_sha256': {str(p.relative_to(ROOT)): digest(p) for p in sources}}
    report.update({'panel_C_api': 'omicverse.pl.dotplot', 'omicverse_version': ov.__version__,
                   'panel_C_api_source_sha256': digest(Path(inspect.getsourcefile(ov.pl.dotplot))),
                   'marker_per_cell_source': str(expression_path.relative_to(ROOT)),
                   'marker_per_cell_sha256': digest(expression_path),
                   'mean_max_abs_difference': float(np.max(np.abs(api_mean-mean.to_numpy()))),
                   'fraction_max_abs_difference': float(np.max(np.abs(recalculated_fraction-frac.to_numpy()))),
                   'API_data_matches_archived_summaries': True,
                   'proportion_tables_unchanged': True,
                   'panel_D_definition': {'not_detected': 'x = 0', 'low': '0 < x <= m', 'high': 'x > m',
                                          'x': 'KCNE1 log1p expression', 'm': cutoff}})
    (OUT / 'QA.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    sys.dont_write_bytecode = True
    main()
