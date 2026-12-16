#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import sys
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from matplotlib.text import Text
import numpy as np
import pandas as pd


INK = "#243447"
MUTED = "#60758A"
GRID = "#E6EBF0"
FOCAL = "#D2645A"
CONTROL = "#60758A"
IPF = "#D2645A"


def read_rows(path: Path, delimiter: str = "\t") -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def panel_label(ax, letter: str, title: str, y: float = 1.075, title_x: float = 0.065) -> None:
    ax.text(-0.02, y, letter.lower(), transform=ax.transAxes, fontsize=8, fontweight="bold", color="#111827", va="bottom")
    ax.text(title_x, y, title, transform=ax.transAxes, fontsize=7, color=INK, va="bottom")


def donor_boxplot(ax, groups: dict[str, list[float]]) -> None:
    vals = [groups["Control"], groups["IPF"]]
    bp = ax.boxplot(
        vals, positions=[0, 1], widths=0.52, patch_artist=True, showfliers=False,
        medianprops={"color": INK, "linewidth": 1.25},
        whiskerprops={"color": "#526170", "linewidth": 0.9},
        capprops={"color": "#526170", "linewidth": 0.9},
    )
    for patch, name in zip(bp["boxes"], ["Control", "IPF"]):
        color = CONTROL if name == "Control" else IPF
        patch.set(facecolor=color, alpha=0.15, edgecolor=color, linewidth=1.1)
    rng = np.random.default_rng(24)
    for i, name in enumerate(["Control", "IPF"]):
        v = np.asarray(groups[name], float)
        color = CONTROL if name == "Control" else IPF
        ax.scatter(i + rng.uniform(-0.115, 0.115, len(v)), v, s=10, color=color, alpha=0.92, edgecolors="white", linewidths=0.35, zorder=3)
    ax.set_xticks([0, 1], [f"Control\n(n={len(vals[0])})", f"IPF\n(n={len(vals[1])})"])
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.65)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default=os.environ.get("KCNE1_REPRO_ROOT"), type=Path)
    parser.add_argument("--analysis-run", type=Path)
    parser.add_argument("--revision-run", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    if args.root is None:
        parser.error("Set KCNE1_REPRO_ROOT or pass --root")
    root = args.root.resolve()
    analysis = (args.analysis_run or root / "data/processed/current_analysis").resolve()
    revision = (args.revision_run or root).resolve()
    output = args.output_dir or (Path(os.environ["KCNE1_RUN_DIR"]) / "rendered/figures")
    out = output.resolve()
    out.mkdir(parents=True, exist_ok=True)

    style_dir = Path(__file__).resolve().parent
    sys.path.insert(0, str(style_dir))
    from figure_style import apply_figure_style, NATURE_DOUBLE_COLUMN_IN
    from PIL import Image
    def save_nature_figure(fig, out, stem, dpi=600):
        fig.savefig(out / (stem + ".svg"), facecolor="white")
        fig.savefig(out / (stem + ".png"), dpi=dpi, facecolor="white")
        with Image.open(out / (stem + ".png")) as im:
            im.convert("RGB").save(out / (stem + ".tiff"), compression="tiff_lzw", dpi=(dpi,dpi))

    discovery = pd.read_csv(analysis / "results/discovery/all_PBMC_DESeq2_age_sex_adjusted_genomewide.tsv.gz", sep="\t")
    ranked = pd.read_csv(analysis / "results/genetics/05_ranked_primary_MR.tsv", sep="\t")
    eqtl_counts = pd.read_csv(analysis / "results/genetics/eligible_eqtl_counts.tsv", sep="\t")
    mixed = pd.read_csv(revision / "results/top5_mixed_blood.tsv", sep="\t")
    build = pd.read_csv(analysis / "results/discovery/all_PBMC_DESeq2_summary.tsv", sep="\t").set_index("metric").value

    figdata = root / "data/processed/figure1"
    dice = pd.read_csv(figdata / "dice_mean_tpm_merged_frozen.csv")
    subject = pd.read_csv(figdata / "Figure1E_broad_monocytes_subject_values.tsv", sep="\t")
    broad_models = pd.read_csv(figdata / "Figure1E_broad_monocytes_DESeq2.tsv", sep="\t")
    broad_primary = broad_models.loc[broad_models.model.eq("adjusted")].iloc[0]

    kc = ranked.loc[ranked.gene.eq("KCNE1")].iloc[0]
    funnel = [
        int(build.genes_tested),
        int(build.primary_DEGs_BH05),
        int((eqtl_counts.n_eligible_eqtlgen_cis_eqtls > 0).sum()),
        len(ranked),
        int((ranked.wald_pvalue < 0.05).sum()),
    ]
    assert funnel == [20845, 1695, 1284, 1277, 69]
    assert int(kc.wald_nominal_P_rank) == 4

    apply_figure_style(frame="open", sizes=(7, 6, 5), grid=False)
    plt.rcParams.update({"mathtext.fontset": "dejavusans", "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#526170", "xtick.color": "#526170", "ytick.color": "#526170"})
    fig = plt.figure(figsize=(NATURE_DOUBLE_COLUMN_IN, 5.85), facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.62, 2.38], hspace=0.80, wspace=0.55, left=0.22, right=0.975, top=0.905, bottom=0.092)

    cgrid = gs[0, :].subgridspec(1, 3, wspace=0.25)
    order = ["GSE38958", "GSE33566", "GSE93606"]
    titles = ["GSE38958 · PBMC\n35 controls / 60 IPF", "GSE33566 · whole blood\n28 controls / 93 IPF", "GSE93606 · whole blood\n20 controls / 57 IPF"]
    genes = ["TOLLIP", "RPUSD2", "ZNF672", "KCNE1", "TOMM40L"]
    y = np.arange(len(genes))[::-1]
    for j, (dataset, title) in enumerate(zip(order, titles)):
        ax = fig.add_subplot(cgrid[0, j])
        if j == 0:
            panel_label(ax, "A", "Candidate expression in external blood cohorts", y=1.29)
        dd = mixed[mixed.dataset.eq(dataset)].set_index("gene").reindex(genes)
        ax.axvline(0, color="#8A98A5", lw=0.75, ls=(0, (3, 3)), zorder=1)
        for yi, (gene, row) in zip(y, dd.iterrows()):
            if not np.isfinite(row.log2FC):
                ax.text(0.0, yi, "×", ha="center", va="center", color="#7A8794", fontsize=7)
                continue
            value, low, high = float(row.log2FC), float(row.CI_low), float(row.CI_high)
            color = FOCAL if gene == "KCNE1" else "#8A99A7"
            nominal = float(row.P) < 0.05
            ax.errorbar(
                value, yi, xerr=[[value - low], [high - value]], fmt="o",
                ms=4.5 if gene == "KCNE1" else 3.8,
                mfc=color if nominal else "white", mec=color, mew=0.85,
                color=color, elinewidth=1.0, capsize=0, zorder=3,
            )
        ax.set_title(title, fontsize=5.6, color=INK, pad=5)
        ax.set_xlim(-0.43, 0.65)
        ax.set_xticks([-.4,-.2,0,.2,.4,.6])
        ax.set_ylim(-0.65, len(genes) - 0.35)
        ax.set_yticks(y, [rf"$\it{{{g}}}$" for g in genes] if j == 0 else [])
        ax.tick_params(axis="y", length=0)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=0.55)
        if j == 1:
            ax.set_xlabel("Adjusted log₂-scale difference (IPF − control); nominal 95% CI")
    leg_color = "#334155"
    leg_handles = [
        Line2D([0], [0], marker="o", linestyle="none", color=leg_color, markerfacecolor=leg_color, markeredgewidth=0.9, markersize=4.2),
        Line2D([0], [0], marker="o", linestyle="none", color=leg_color, markerfacecolor="white", markeredgewidth=0.9, markersize=4.2),
        Line2D([0], [0], marker="x", linestyle="none", color="#7A8794", markeredgewidth=0.85, markersize=4.2),
    ]
    leg_labels = ["Nominal P < 0.05", "Nominal P ≥ 0.05", "No unambiguous probe"]
    leg = fig.legend(
        leg_handles, leg_labels,
        loc="center", bbox_to_anchor=(0.598, 0.571), ncol=3,
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=1.0,
        fontsize=5.5, handlelength=1.4, handletextpad=0.5, columnspacing=1.35, borderpad=0.55,
    )
    leg.get_frame().set_linewidth(0.55)

    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "B", "Healthy immune reference")
    labs = [c for c in dice.columns if c != "gene"]
    dindex = dice.set_index("gene")
    profile_labels = {
        "Monocyte, non-classical": "Nonclassical monocytes",
        "Monocyte, classical": "Classical monocytes",
        "T cell, CD4, naive [activated]": "CD4 naive (activated)",
        "NK cell, CD56dim CD16+": "NK CD56dim CD16+",
        "T cell, CD4, memory TREG": "CD4 memory TREG",
        "T cell, CD8, naive [activated]": "CD8 naive (activated)",
        "T cell, CD4, TH2": "CD4 TH2",
        "T cell, CD4, TH1": "CD4 TH1",
        "T cell, CD8, naive": "CD8 naive",
        "T cell, CD4, TFH": "CD4 TFH",
        "T cell, CD4, TH1/17": "CD4 TH1/17",
        "T cell, CD4, naive TREG": "CD4 naive TREG",
        "T cell, CD4, TH17": "CD4 TH17",
        "B cell, naive": "B naive",
        "T cell, CD4, naive": "CD4 naive",
    }
    kc_profiles = dindex.loc["ENSG00000180509", labs].astype(float).sort_values(ascending=False)
    values = np.log10(kc_profiles.to_numpy() + 1)
    yd = np.arange(len(kc_profiles))[::-1]
    is_monocyte = np.array([name.startswith("Monocyte") for name in kc_profiles.index])
    colors = np.where(is_monocyte, FOCAL, "#9AA8B5")
    ax.axhspan(yd[1] - 0.48, yd[0] + 0.48, color="#F4EFF9", zorder=0)
    ax.hlines(yd, 0, values, color="#D4DCE3", lw=0.75, zorder=1)
    ax.scatter(values, yd, s=np.where(is_monocyte, 28, 20), color=colors, edgecolors="white", linewidths=0.5, zorder=3)
    ax.set_yticks(yd, [profile_labels[name] for name in kc_profiles.index])
    ax.set_ylim(-0.65, len(kc_profiles) - 0.35)
    ax.set_xlim(-0.02, 1.20)
    ax.set_xlabel("KCNE1 expression, log₁₀(TPM + 1)")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.55)

    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "C", "Discovery blood monocytes")
    groups = {"Control": [], "IPF": []}
    for _, row in subject.iterrows():
        groups["Control" if row.disease_group == "Control" else "IPF"].append(float(row.KCNE1_log2CPM))
    donor_boxplot(ax, groups)
    ax.set_ylabel("KCNE1 expression, log₂(CPM + 1)")
    ax.set_ylim(2.0, 5.35)
    ax.text(
        0.025, 0.98,
        f"Age/sex-adjusted DESeq2\nlog₂FC = {broad_primary.log2FC:.3f}\nBH-FDR = {broad_primary.FDR:.3g}",
        transform=ax.transAxes, va="top", fontsize=6, color=INK,
        bbox={"boxstyle": "round,pad=.3", "facecolor": "white", "edgecolor": "#D7DEE5", "alpha": 0.92},
    )

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    texts = [(t, t.get_window_extent(renderer)) for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    outside = [t.get_text() for t, b in texts if b.x0 < 0 or b.y0 < 0 or b.x1 > fig.bbox.x1 or b.y1 > fig.bbox.y1]
    overlaps = [(a_.get_text(), b_.get_text()) for i, (a_, ba) in enumerate(texts) for b_, bb in texts[i + 1:] if ba.overlaps(bb)]
    assert not outside and not overlaps, (outside, overlaps)
    save_nature_figure(fig, out, "Figure1", dpi=600)
    plt.close(fig)

    # Supplementary Figure S1: the unbiased all-PBMC discovery universe.
    fig = plt.figure(figsize=(NATURE_DOUBLE_COLUMN_IN, 7.3))
    gs = fig.add_gridspec(2,2,height_ratios=[1,1.3],hspace=.52,wspace=.42,left=.12,right=.96,bottom=.08,top=.94)
    ax = fig.add_subplot(gs[0, 0])
    ax.axis("off")
    panel_label(ax, "A", "All-PBMC screen to nominal R5 candidates", y=1.04)
    labels = [
        "All-PBMC genes\ntested",
        "Global disease DEGs\nBH-FDR < 0.05",
        "Eligible eQTLGen\ncis-eQTLs",
        "FinnGen R5\nevaluable",
        "Nominal P < 0.05",
    ]
    y_positions = [0.815, 0.635, 0.455, 0.275, 0.095]
    for i, (number, label, y_box) in enumerate(zip(funnel, labels, y_positions)):
        face = "#F4EFF9" if i == 4 else "#F7F9FB"
        edge = FOCAL if i == 4 else "#BBC7D1"
        ax.add_patch(FancyBboxPatch((0.10, y_box), 0.82, 0.115, boxstyle="round,pad=.008,rounding_size=.018", transform=ax.transAxes, facecolor=face, edgecolor=edge, lw=1.0))
        ax.text(0.30, y_box + 0.058, f"{number:,}", ha="center", va="center", fontsize=7, fontweight="bold", color=FOCAL if i == 4 else INK, transform=ax.transAxes)
        ax.text(0.64, y_box + 0.058, label, ha="center", va="center", fontsize=4.8, color=MUTED, linespacing=1.0, transform=ax.transAxes)
        if i < 4:
            ax.text(0.51, y_box - 0.027, "↓", ha="center", va="center", fontsize=6.5, color="#7D8C99", transform=ax.transAxes)


    ax=fig.add_subplot(gs[0,1])
    panel_label(ax,"B","Nominal genetic prioritization",y=1.04)
    top=ranked.head(5)
    y=np.arange(5)[::-1]
    x=-np.log10(top.wald_pvalue.to_numpy(float))
    colors=np.where(top.gene.eq("KCNE1"),FOCAL,"#8A99A7")
    ax.hlines(y,0,x,color=colors,lw=1.0)
    ax.scatter(x,y,c=colors,s=22,zorder=3)
    ax.set_yticks(y,[rf"$\it{{{g}}}$" for g in top.gene])
    ax.set_xlim(0,16)
    ax.set_xlabel("−log₁₀(nominal Wald P)")
    ax.axvline(-np.log10(.05),ls="--",lw=.65,c=MUTED)
    ax.text(-np.log10(.05)+.15,4.55,"P = 0.05",fontsize=5.5,color=MUTED)
    ax.set_ylim(-.4,4.9)
    def _sci_tex(val: float) -> str:
        s = f"{val:.2e}"
        mant, exp = s.split("e")
        return rf"{mant} $\times$ 10$^{{{int(exp)}}}$"

    tollip_fdr = float(top.loc[top.gene.eq("TOLLIP"), "wald_BH_FDR_all_evaluable_genes"].iloc[0])
    kc_fdr = float(top.loc[top.gene.eq("KCNE1"), "wald_BH_FDR_all_evaluable_genes"].iloc[0])
    for xp, yp, pv, gname, fdr in zip(x, y, top.wald_pvalue, top.gene, top.wald_BH_FDR_all_evaluable_genes):
        if gname == "TOLLIP":
            ax.text(xp - 0.35, yp + 0.24, f"P = {_sci_tex(float(pv))}; FDR = {_sci_tex(float(fdr))}", ha="right", va="center", fontsize=5.3)
        else:
            ax.text(xp + 0.30, yp, f"P = {float(pv):.3g}", ha="left", va="center", fontsize=5.5)
    ax.spines[["top","right"]].set_visible(False)
    ax.text(.02, -.27, f"Screen-wide BH-FDR: $\\it{{TOLLIP}}$ = {_sci_tex(tollip_fdr)} (only < 0.05); $\\it{{KCNE1}}$ = {kc_fdr:.3f}", transform=ax.transAxes, fontsize=5.2)
    ax=fig.add_subplot(gs[1,:])
    panel_label(ax,"C","All-PBMC differential expression",y=1.05)

    finite = discovery[np.isfinite(discovery.pvalue) & np.isfinite(discovery.log2FoldChange)].copy()
    sig = finite.BH_FDR_explicit < 0.05
    ax.scatter(finite.loc[~sig, "log2FoldChange"], -np.log10(finite.loc[~sig, "pvalue"].clip(lower=1e-300)), s=5, color="#C4CCD4", alpha=0.55, edgecolors="none", rasterized=True,label="BH-FDR ≥ 0.05")
    ax.scatter(finite.loc[sig, "log2FoldChange"], -np.log10(finite.loc[sig, "pvalue"].clip(lower=1e-300)), s=6, color="#7E93A6", alpha=0.7, edgecolors="none", rasterized=True,label="BH-FDR < 0.05")
    kcde = finite.loc[finite.gene_symbol.eq("KCNE1")].iloc[0]
    ax.scatter([kcde.log2FoldChange], [-np.log10(kcde.pvalue)], s=48, color=FOCAL, edgecolors="white", linewidths=0.8, zorder=4)
    ax.annotate(f"KCNE1\nlog₂FC = {kcde.log2FoldChange:.3f}; FDR = {kcde.BH_FDR_explicit:.3g}", xy=(kcde.log2FoldChange, -np.log10(kcde.pvalue)), xytext=(0.70, 0.72), textcoords="axes fraction", fontsize=6, color=FOCAL, fontweight="semibold", arrowprops={"arrowstyle": "-", "color": FOCAL, "lw": 0.8})
    ax.axvline(0, color="#8A98A5", lw=0.7, ls=(0, (3, 3)))
    ax.set_xlabel("All-PBMC donor-pseudobulk log₂FC (IPF − control)")
    ax.set_ylabel("−log₁₀(DESeq2 P)")
    
    ax.set_xlim(-6, 6)
    ax.legend(loc="upper left",frameon=False,fontsize=5.5,markerscale=1.7)
    outside_genes = finite.loc[finite.log2FoldChange.abs() > 6, "gene_symbol"].tolist()
    assert outside_genes == ["XIST"], f"Unexpected off-scale genes in S1c: {outside_genes}"
    ax.text(0.99, 0.02, "Display limited to −6 ≤ log₂FC ≤ 6; XIST lies outside", transform=ax.transAxes, ha="right", va="bottom", fontsize=5, color=MUTED)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.55)
    save_nature_figure(fig, out, "FigureS1", dpi=600)
    plt.close(fig)

    summary = pd.DataFrame(
        [
            {"metric": "genes_tested", "value": funnel[0]},
            {"metric": "global_DEGs_BH05", "value": funnel[1]},
            {"metric": "eligible_eQTLGen_cis_eQTLs", "value": funnel[2]},
            {"metric": "R5_evaluable", "value": funnel[3]},
            {"metric": "R5_nominal_P_lt_0.05", "value": funnel[4]},
            {"metric": "KCNE1_R5_rank", "value": int(kc.wald_nominal_P_rank)},
            {"metric": "KCNE1_R5_P", "value": float(kc.wald_pvalue)},
            {"metric": "KCNE1_mixed_blood_positive_cohorts", "value": int((mixed.loc[mixed.gene.eq("KCNE1"), "log2FC"] > 0).sum())},
            {"metric": "KCNE1_mixed_blood_nominal_P_lt_0.05", "value": int((mixed.loc[mixed.gene.eq("KCNE1"), "P"] < 0.05).sum())},
            {"metric": "TOLLIP_mixed_blood_nominal_P_lt_0.05", "value": int((mixed.loc[mixed.gene.eq("TOLLIP"), "P"] < 0.05).sum())},
            {"metric": "KCNE1_DICE_monocyte_mean_TPM", "value": float(kc_profiles.loc[[x for x in kc_profiles.index if x.startswith("Monocyte")]].mean())},
            {"metric": "KCNE1_DICE_other_mean_TPM", "value": float(kc_profiles.loc[[x for x in kc_profiles.index if not x.startswith("Monocyte")]].mean())},
            {"metric": "Figure1e_broad_monocyte_cells", "value": int(broad_primary.n_cells)},
            {"metric": "Figure1e_broad_monocyte_log2FC", "value": float(broad_primary.log2FC)},
            {"metric": "Figure1e_broad_monocyte_FDR", "value": float(broad_primary.FDR)},
        ]
    )
    qa_dir = out.parent / "qa"
    qa_dir.mkdir(parents=True, exist_ok=True)
    summary.to_csv(qa_dir / "Figure1_numeric_source_check.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
