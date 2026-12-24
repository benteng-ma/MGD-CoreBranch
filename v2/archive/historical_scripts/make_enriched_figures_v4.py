from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch
import numpy as np
import pandas as pd
import seaborn as sns
from PIL import Image

import make_upgrade_figures as base


import os
ROOT = Path(os.environ["MGD_LEGACY_ROOT"])
MGD = ROOT / "15_MGD_CoreBranch_BiologyDirect"
UPGRADE = MGD / "02_analysis" / "pure_comp_upgrade_2026-08-31"
BASE_TABLES = UPGRADE / "results" / "tables"
V3 = UPGRADE / "results" / "tables_v3"
V4 = UPGRADE / "results" / "tables_v4"
FIGURES = UPGRADE / "results" / "figures_v4"
FIGURES.mkdir(parents=True, exist_ok=True)
ORIGINAL_XLSX = (
    MGD
    / "01_working"
    / "final_build"
    / "MGD_CoreBranch_BiologyDirect_v1.1.0_FINAL_SUBMISSION_READY_FINAL"
    / "Additional_file_3.xlsx"
)
PHASE = ROOT / "00_Cross_Project_Integration" / "osfu_redesign_preflight_2026-08-25" / "phase0_5"
SPATIAL = PHASE / "results" / "tables" / "pure_comp_c4" / "C4_MG_SPATIAL_CLASS_MARKER_CORRELATIONS_2026-08-27.tsv"

DATE = "2026-09-01"
COLORS = base.COLORS
CLASS_ORDER = base.CLASS_ORDER
CLASS_LABEL = base.CLASS_LABEL
PRIMARY = ["aging", "Awat2_loss", "Hsd3b6_loss", "UVB", "clinical_MGD"]
PRIMARY_LABELS = ["Aging", "Awat2 loss", "Hsd3b6 loss", "UVB", "Clinical MGD"]
REGULATORY = ["androgen_by_inflammation", "GLI2_activation", "KROX20_18H", "KROX20_42H", "KROX20_66H", "MR_by_UVB"]
REGULATORY_LABELS = ["Androgen × inflammation", "GLI2 activation", "KROX20 18 h", "KROX20 42 h", "KROX20 66 h", "MR × UVB"]
PALETTE = {
    "aging": COLORS["gray"],
    "Awat2_loss": COLORS["red"],
    "Hsd3b6_loss": COLORS["orange"],
    "UVB": COLORS["purple"],
    "clinical_MGD": COLORS["blue"],
}


def setup() -> None:
    sns.set_theme(style="ticks", context="paper")
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.titlesize": 7.5,
            "axes.labelsize": 7.2,
            "xtick.labelsize": 6.0,
            "ytick.labelsize": 6.0,
            "legend.fontsize": 5.6,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def panel_label(axis: plt.Axes, label: str, x: float = -0.15, y: float = 1.08) -> None:
    axis.text(x, y, label, transform=axis.transAxes, fontsize=10, fontweight="bold", va="top")


def save(fig: plt.Figure, stem: str) -> None:
    png = FIGURES / f"{stem}.png"
    tiff = FIGURES / f"{stem}.tiff"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(tiff, dpi=600, bbox_inches="tight", facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    with Image.open(tiff) as image:
        image.convert("RGB").save(tiff, format="TIFF", compression="tiff_lzw", dpi=(600, 600))


def covariance_ellipse(x: np.ndarray, y: np.ndarray, axis: plt.Axes, color: str) -> None:
    covariance = np.cov(x, y)
    values, vectors = np.linalg.eigh(covariance)
    order = values.argsort()[::-1]
    values, vectors = values[order], vectors[:, order]
    angle = np.degrees(np.arctan2(*vectors[:, 0][::-1]))
    width, height = 2 * np.sqrt(values * 2.279)
    axis.add_patch(Ellipse((np.median(x), np.median(y)), width, height, angle=angle, edgecolor=color, facecolor=color, alpha=0.10, lw=0.8))


def shorten_term(term: str) -> str:
    replacements = {
        "Positive Regulation of Neuroinflammatory Response (GO:0150078)": "Positive neuroinflammatory regulation",
        "Cellular Response to Oxidative Stress (GO:0034599)": "Cellular response to oxidative stress",
        "Mitochondrial Respiratory Chain Complex Assembly (GO:0033108)": "Respiratory-chain assembly",
        "Endoplasmic Reticulum to Golgi Vesicle-Mediated Transport (GO:0006888)": "ER-to-Golgi transport",
        "Response to Endoplasmic Reticulum Stress (GO:0034976)": "Response to ER stress",
        "Fatty Acid Beta-Oxidation (GO:0006635)": "Fatty-acid beta-oxidation",
        "Lipid Biosynthetic Process (GO:0008610)": "Lipid biosynthesis",
        "Epithelial Cell Migration (GO:0010631)": "Epithelial-cell migration",
        "Tight Junction Assembly (GO:0120192)": "Tight-junction assembly",
        "Sensory Perception of Pain (GO:0019233)": "Sensory perception of pain",
        "Neuron Apoptotic Process (GO:0051402)": "Neuron apoptotic process",
        "Response to Axon Injury (GO:0048678)": "Response to axon injury",
        "Protein Secretion (GO:0009306)": "Protein secretion (GO)",
    }
    return replacements.get(term, term)


def main_figure_3_term_atlas() -> None:
    atlas = pd.read_csv(V4 / f"MGD_TERM_ATLAS_V4_{DATE}.tsv", sep="\t")
    concordance = pd.read_csv(V4 / f"MGD_TERM_CONCORDANCE_V4_{DATE}.tsv", sep="\t")
    profiles = pd.read_csv(V3 / f"MGD_DUAL_AXIS_CLASS_PROFILES_V3_{DATE}.tsv", sep="\t")
    pca_scores = pd.read_csv(V3 / f"MGD_PRIMARY_PROFILE_PCA_SCORES_V3_{DATE}.tsv", sep="\t").set_index("profile_label").reindex(PRIMARY)
    pca_loadings = pd.read_csv(V3 / f"MGD_PRIMARY_PROFILE_PCA_LOADINGS_V3_{DATE}.tsv", sep="\t")

    order = concordance.sort_values(["module_class", "term"])["term"].tolist()
    matrix = atlas.pivot(index="term", columns="profile_label", values="within_profile_term_z").reindex(order)[PRIMARY]
    class_map = concordance.set_index("term")["module_class"]
    class_boundaries = []
    last = None
    for index, term in enumerate(order):
        current = class_map.loc[term]
        if last is not None and current != last:
            class_boundaries.append(index)
        last = current
    profile_matrix = profiles[profiles["profile_label"].isin(PRIMARY)].pivot(index="profile_label", columns="module_class", values="within_profile_z").reindex(PRIMARY)[CLASS_ORDER]

    fig = plt.figure(figsize=(7.2, 9.2), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=[2.45, 1.0], width_ratios=[1.45, 1.0])
    ax_a = fig.add_subplot(grid[0, :])
    sns.heatmap(matrix, ax=ax_a, cmap=sns.diverging_palette(240, 15, as_cmap=True), center=0, vmin=-2.4, vmax=2.4, linewidths=0.25, linecolor="white", cbar_kws={"label": "Within-family term z", "shrink": 0.55})
    ax_a.set_xticklabels(PRIMARY_LABELS, rotation=0)
    ax_a.set_yticklabels([shorten_term(x) for x in order], rotation=0, fontsize=5.1)
    ax_a.set_xlabel("")
    ax_a.set_ylabel("")
    for boundary in class_boundaries:
        ax_a.axhline(boundary, color="#222222", lw=0.8)
    panel_label(ax_a, "A", x=-0.08, y=1.03)

    ax_b = fig.add_subplot(grid[1, 0])
    sns.heatmap(profile_matrix, ax=ax_b, cmap=sns.diverging_palette(240, 15, as_cmap=True), center=0, vmin=-2.3, vmax=2.3, linewidths=0.35, linecolor="white", cbar_kws={"label": "Within-family class z", "shrink": 0.65})
    ax_b.set_xticklabels([CLASS_LABEL[x] for x in CLASS_ORDER], rotation=38, ha="right")
    ax_b.set_yticklabels(PRIMARY_LABELS, rotation=0)
    ax_b.set_xlabel("")
    ax_b.set_ylabel("")
    panel_label(ax_b, "B")

    ax_c = fig.add_subplot(grid[1, 1])
    for family in PRIMARY:
        ax_c.scatter(pca_scores.loc[family, "PC1"], pca_scores.loc[family, "PC2"], color=PALETTE[family], s=34)
        ax_c.annotate(family.replace("_", " "), (pca_scores.loc[family, "PC1"], pca_scores.loc[family, "PC2"]), xytext=(3, 2), textcoords="offset points", fontsize=5.0)
    for _, row in pca_loadings.nlargest(5, "PC1").iterrows():
        ax_c.arrow(0, 0, row["PC1"] * 1.7, row["PC2"] * 1.7, color="#777777", width=0.005, head_width=0.07, alpha=0.65, length_includes_head=True)
    ax_c.axhline(0, color="#CCCCCC", lw=0.6)
    ax_c.axvline(0, color="#CCCCCC", lw=0.6)
    ax_c.set_xlabel(f"PC1 ({100*pca_scores.iloc[0]['PC1_variance_fraction']:.1f}%)")
    ax_c.set_ylabel(f"PC2 ({100*pca_scores.iloc[0]['PC2_variance_fraction']:.1f}%)")
    sns.despine(ax=ax_c)
    panel_label(ax_c, "C")
    save(fig, "Figure_v4_3_term_atlas_topology")


def main_figure_4_uncertainty() -> None:
    coordinates = pd.read_csv(V3 / f"MGD_DUAL_AXIS_COORDINATES_V3_{DATE}.tsv", sep="\t").set_index("profile_label")
    bootstrap = pd.read_csv(V3 / f"MGD_PRIMARY_AXIS_BOOTSTRAP_COORDINATES_V3_{DATE}.tsv", sep="\t")
    gate = pd.read_csv(V3 / f"MGD_PRIMARY_BOOTSTRAP_GATE_SUMMARY_V3_{DATE}.tsv", sep="\t").iloc[0]
    pairwise = pd.read_csv(V3 / f"MGD_PRIMARY_PROFILE_PAIRWISE_V3_{DATE}.tsv", sep="\t")
    loo = pd.read_csv(V3 / f"MGD_PRIMARY_LOO_INFLUENCE_V3_{DATE}.tsv", sep="\t").set_index("omitted_family").reindex(PRIMARY)
    cosine = pd.DataFrame(np.eye(5), index=PRIMARY, columns=PRIMARY)
    for row in pairwise.itertuples(index=False):
        cosine.loc[row.family_1, row.family_2] = row.cosine_similarity_8class
        cosine.loc[row.family_2, row.family_1] = row.cosine_similarity_8class

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.5), constrained_layout=True)
    ax = axes[0, 0]
    ax.axhline(0, color="#CCCCCC", lw=0.6); ax.axvline(0, color="#CCCCCC", lw=0.6)
    for family in PRIMARY:
        block = bootstrap[bootstrap["profile_label"] == family]
        x, y = block["defense_axis"].to_numpy(), block["epithelial_fate_axis"].to_numpy()
        covariance_ellipse(x, y, ax, PALETTE[family])
        row = coordinates.loc[family]
        ax.errorbar(row["defense_axis"], row["epithelial_fate_axis"], xerr=[[row["defense_axis"]-np.quantile(x,.025)],[np.quantile(x,.975)-row["defense_axis"]]], yerr=[[row["epithelial_fate_axis"]-np.quantile(y,.025)],[np.quantile(y,.975)-row["epithelial_fate_axis"]]], fmt="o", color=PALETTE[family], capsize=1.5, ms=4.5)
        ax.annotate(family.replace("_", " "), (row["defense_axis"], row["epithelial_fate_axis"]), xytext=(3, 3), textcoords="offset points", fontsize=5.1)
    ax.set_xlabel("Defense prominence"); ax.set_ylabel("Epithelial-fate prominence"); sns.despine(ax=ax); panel_label(ax, "A")

    ax = axes[0, 1]
    sns.heatmap(cosine, ax=ax, cmap=sns.diverging_palette(240, 15, as_cmap=True), center=0, vmin=-1, vmax=1, annot=True, fmt=".2f", annot_kws={"fontsize": 5.1}, cbar_kws={"label": "8-class cosine", "shrink": .68})
    ax.set_xticklabels(PRIMARY_LABELS, rotation=35, ha="right"); ax.set_yticklabels(PRIMARY_LABELS, rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); panel_label(ax, "B")

    ax = axes[1, 0]
    labels = ["Defense", "Branch", "2D occupancy", "Joint"]
    values = [gate["recurrence_pass_fraction"], gate["branch_pass_fraction"], gate["occupancy_pass_fraction"], gate["all_three_pass_fraction"]]
    bars = ax.bar(np.arange(4), values, color=[COLORS["blue"], COLORS["orange"], COLORS["green"], COLORS["gray"]])
    ax.axhline(.8, color="#333333", ls="--", lw=.8); ax.set_ylim(0,1.08); ax.set_ylabel("Bootstrap pass fraction"); ax.set_xticks(np.arange(4), labels, rotation=18)
    for bar, value in zip(bars, values): ax.text(bar.get_x()+bar.get_width()/2, value+.025, f"{100*value:.1f}%", ha="center", fontsize=5.6)
    sns.despine(ax=ax); panel_label(ax, "C")

    ax = axes[1, 1]
    y = np.arange(5)
    ax.barh(y+.14, loo["convex_hull_area_retained_fraction"], height=.26, color=COLORS["blue"], label="2D hull area")
    ax.barh(y-.14, loo["fate_span_retained_fraction"], height=.26, color=COLORS["orange"], label="Fate span")
    ax.axvline(1, color="#777777", lw=.6); ax.set_yticks(y, PRIMARY_LABELS); ax.invert_yaxis(); ax.set_xlabel("Fraction retained after omission")
    ax.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(.5, 1.01), borderaxespad=0)
    for idx, (_, row) in enumerate(loo.iterrows()):
        if not bool(row["occupancy_pass"]): ax.text(.02, idx, "occupancy fails", va="center", fontsize=5.0, color=COLORS["red"], fontweight="bold")
    sns.despine(ax=ax); panel_label(ax, "D")
    save(fig, "Figure_v4_4_geometry_uncertainty")


def main_figure_6_krox20() -> None:
    panel = pd.read_csv(BASE_TABLES / f"GSE288952_KROX20_PREEXISTING_PANEL_CONTRASTS_2026-08-31.tsv", sep="\t")
    class_contrasts = pd.read_csv(BASE_TABLES / f"GSE288952_KROX20_SAMPLE_CLASS_CONTRASTS_2026-08-31.tsv", sep="\t")
    random = pd.read_csv(BASE_TABLES / f"GSE288952_KROX20_CORE_MATCHED_RANDOM_PANEL_AUDIT_2026-08-31.tsv", sep="\t")
    axes_data = pd.read_csv(V3 / f"GSE288952_KROX20_SAMPLE_AXES_V3_{DATE}.tsv", sep="\t")
    tests = pd.read_csv(V3 / f"GSE288952_KROX20_AXIS_PERMUTATION_SUMMARY_V3_{DATE}.tsv", sep="\t").set_index("metric")
    effect = pd.concat([pd.read_csv(path, sep="\t") for path in sorted((BASE_TABLES / "gene_effects").glob("GSE288952*.tsv"))], ignore_index=True)
    selected = ["AWAT2", "ELOVL3", "PPARG", "PLIN2", "FASN", "KRT5", "KRT14", "KRT1", "CXCL5", "CXCL1", "CXCL2", "CCL20", "IFITM1", "IFITM3", "IL1RN", "LCN2"]
    gene_matrix = effect[effect["gene"].isin(selected)].pivot(index="gene", columns="contrast", values="effect").reindex(selected)
    gene_matrix.columns = [x.replace("KROX20_vs_GFP_", "") for x in gene_matrix.columns]
    class_matrix = class_contrasts.pivot(index="module_class", columns="timepoint", values="mean_difference").reindex(CLASS_ORDER)[["18H","42H","66H"]]

    fig = plt.figure(figsize=(7.2, 9.1), constrained_layout=True)
    grid = fig.add_gridspec(3, 2, height_ratios=[.9, 1.25, 1.0], width_ratios=[1,1])
    ax = fig.add_subplot(grid[0,0])
    for name, block in panel.groupby("panel"):
        block = block.set_index("timepoint").reindex(["18H","42H","66H"])
        color = {"locked_inflammatory_defense_10":COLORS["red"],"lipogenic_meibocyte_7":COLORS["orange"],"ductal_epithelial_5":COLORS["blue"]}[name]
        label = {"locked_inflammatory_defense_10":"Defense-10","lipogenic_meibocyte_7":"Lipogenic-7","ductal_epithelial_5":"Ductal-5"}[name]
        ax.plot([18,42,66], block["mean_difference"], marker="o", lw=1.3, color=color, label=label)
    ax.axhline(0,color="#BBBBBB",lw=.7); ax.set_xticks([18,42,66]); ax.set_xlabel("Hours"); ax.set_ylabel("KROX20 − GFP score"); ax.legend(frameon=False); sns.despine(ax=ax); panel_label(ax,"A")

    ax = fig.add_subplot(grid[0,1])
    sns.heatmap(class_matrix, ax=ax, cmap=sns.diverging_palette(240,15,as_cmap=True), center=0, vmin=-.9, vmax=.9, annot=True, fmt=".2f", annot_kws={"fontsize":5.2}, linewidths=.35, linecolor="white", cbar_kws={"label":"Mean score difference","shrink":.66})
    ax.set_yticklabels([CLASS_LABEL[x] for x in CLASS_ORDER],rotation=0); ax.set_xticklabels(["18 h","42 h","66 h"],rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); panel_label(ax,"B")

    ax = fig.add_subplot(grid[1,:])
    sns.heatmap(gene_matrix.clip(-4,4), ax=ax, cmap=sns.diverging_palette(240,15,as_cmap=True), center=0, vmin=-4, vmax=4, annot=True, fmt=".1f", annot_kws={"fontsize":4.5}, linewidths=.3, linecolor="white", cbar_kws={"label":"log2 fold change (clipped)","shrink":.55})
    ax.set_xlabel(""); ax.set_ylabel(""); ax.set_xticklabels(ax.get_xticklabels(),rotation=0); ax.axhline(8,color="#222222",lw=.9); panel_label(ax,"C",x=-.08,y=1.03)

    ax = fig.add_subplot(grid[2,0])
    x=np.arange(len(random)); ax.errorbar(x-.08,random["matched_random_mean"],yerr=random["matched_random_sd"],fmt="o",color=COLORS["gray"],capsize=2,label="Matched random"); ax.scatter(x+.08,random["observed_mean_log_fold_change"],color=COLORS["red"],marker="D",s=23,label="Defense-10")
    ax.axhline(0,color="#BBBBBB",lw=.7); ax.set_xticks(x,["18 h","42 h","66 h"]); ax.set_ylabel("Mean log2 FC"); ax.legend(frameon=False,ncol=2)
    for i,row in random.iterrows(): ax.text(i, min(-1.12,row["observed_mean_log_fold_change"]-.15), f"P={row['empirical_two_sided_pvalue']:.3g}",ha="center",fontsize=5.0)
    sns.despine(ax=ax); panel_label(ax,"D")

    ax = fig.add_subplot(grid[2,1])
    colors={"18H":"#4C78A8","42H":"#E07A3F","66H":"#7B61A8"}
    for timepoint in ["18H","42H","66H"]:
        block=axes_data[axes_data["timepoint"]==timepoint]; means=block.groupby("vector")[["defense_axis","epithelial_fate_axis"]].mean()
        for vector in ["GFP","KROX20"]:
            sub=block[block["vector"]==vector]; ax.scatter(sub["defense_axis"],sub["epithelial_fate_axis"],s=17,marker="s" if vector=="KROX20" else "o",facecolor=colors[timepoint] if vector=="KROX20" else "white",edgecolor=colors[timepoint],lw=.8)
        ax.annotate("",xy=(means.loc["KROX20","defense_axis"],means.loc["KROX20","epithelial_fate_axis"]),xytext=(means.loc["GFP","defense_axis"],means.loc["GFP","epithelial_fate_axis"]),arrowprops={"arrowstyle":"->","color":colors[timepoint],"lw":1})
        ax.text(means.loc["KROX20","defense_axis"],means.loc["KROX20","epithelial_fate_axis"],timepoint,fontsize=5,color=colors[timepoint])
    ax.axhline(0,color="#CCCCCC",lw=.6); ax.axvline(0,color="#CCCCCC",lw=.6); ax.set_xlabel("Sample defense axis"); ax.set_ylabel("Sample fate axis"); ax.text(.02,.98,f"joint exact P={tests.loc['joint_energy','exact_pvalue']:.3f}\ndefense P={tests.loc['defense_energy','exact_pvalue']:.3f}; fate P={tests.loc['fate_energy','exact_pvalue']:.3f}",transform=ax.transAxes,va="top",fontsize=5.0); sns.despine(ax=ax); panel_label(ax,"E")
    save(fig,"Figure_v4_6_KROX20_trajectory")


def main_figure_7_regulatory() -> None:
    profiles = pd.read_csv(V3 / f"MGD_DUAL_AXIS_CLASS_PROFILES_V3_{DATE}.tsv", sep="\t")
    audit = pd.read_csv(V4 / f"MGD_REGULATORY_ALIGNMENT_AUDIT_V4_{DATE}.tsv", sep="\t")
    best = pd.read_csv(V4 / f"MGD_REGULATORY_BEST_MATCH_STABILITY_V4_{DATE}.tsv", sep="\t")
    spatial = pd.read_csv(SPATIAL, sep="\t")
    reg_matrix = profiles[profiles["profile_label"].isin(REGULATORY)].pivot(index="profile_label",columns="module_class",values="within_profile_z").reindex(REGULATORY)[CLASS_ORDER]
    align = audit.pivot(index="regulatory_profile",columns="primary_family",values="cosine_similarity_8class").reindex(REGULATORY)[PRIMARY]
    qmat = audit.pivot(index="regulatory_profile",columns="primary_family",values="BH_qvalue_30_alignment_tests").reindex(REGULATORY)[PRIMARY]
    best_matrix = best.pivot(index="regulatory_profile",columns="best_matching_primary_family",values="best_match_count_across_8_omissions").reindex(REGULATORY).reindex(columns=PRIMARY,fill_value=0).fillna(0)
    spatial_matrix = spatial.pivot(index="anatomical_marker_program",columns="module_class",values="spearman_rho").reindex(["lipogenic_meibocyte","ductal_epithelial","immune_lineage"])
    spatial_matrix = spatial_matrix[[x for x in CLASS_ORDER if x in spatial_matrix.columns]]

    fig=plt.figure(figsize=(7.2,8.6),constrained_layout=True); grid=fig.add_gridspec(2,2,height_ratios=[1.05,1])
    ax=fig.add_subplot(grid[0,0]); sns.heatmap(reg_matrix,ax=ax,cmap=sns.diverging_palette(240,15,as_cmap=True),center=0,vmin=-2.2,vmax=2.2,linewidths=.3,linecolor="white",cbar_kws={"label":"Within-profile z","shrink":.62}); ax.set_xticklabels([CLASS_LABEL[x] for x in CLASS_ORDER],rotation=38,ha="right"); ax.set_yticklabels(REGULATORY_LABELS,rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); panel_label(ax,"A")
    ax=fig.add_subplot(grid[0,1]); sns.heatmap(align,ax=ax,cmap=sns.diverging_palette(240,15,as_cmap=True),center=0,vmin=-1,vmax=1,annot=True,fmt=".2f",annot_kws={"fontsize":4.8},linewidths=.3,linecolor="white",cbar_kws={"label":"8-class cosine","shrink":.62}); ax.set_xticklabels(PRIMARY_LABELS,rotation=35,ha="right"); ax.set_yticklabels(REGULATORY_LABELS,rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); panel_label(ax,"B")
    ax=fig.add_subplot(grid[1,0]); sns.heatmap(best_matrix,ax=ax,cmap="Blues",vmin=0,vmax=8,annot=True,fmt=".0f",annot_kws={"fontsize":5.2},linewidths=.3,linecolor="white",cbar_kws={"label":"Best match across 8 omissions","shrink":.62}); ax.set_xticklabels(PRIMARY_LABELS,rotation=35,ha="right"); ax.set_yticklabels(REGULATORY_LABELS,rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); ax.text(.01,-.29,"No alignment survived 30-test BH correction; minimum q=%.3f"%qmat.min().min(),transform=ax.transAxes,fontsize=5.2); panel_label(ax,"C")
    ax=fig.add_subplot(grid[1,1]); sns.heatmap(spatial_matrix,ax=ax,cmap=sns.diverging_palette(240,15,as_cmap=True),center=0,vmin=-.8,vmax=.8,annot=True,fmt=".2f",annot_kws={"fontsize":4.8},linewidths=.3,linecolor="white",cbar_kws={"label":"Spearman ρ","shrink":.62}); ax.set_xticklabels([CLASS_LABEL[x] for x in spatial_matrix.columns],rotation=38,ha="right"); ax.set_yticklabels(["Lipogenic meibocyte","Ductal epithelium","Immune lineage"],rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); panel_label(ax,"D")
    save(fig,"Figure_v4_7_regulatory_alignment")


def main_figure_8_clinical() -> None:
    axes_data=pd.read_csv(V3/f"GSE17822_SAMPLE_AXES_V3_{DATE}.tsv",sep="\t")
    tests=pd.read_csv(V3/f"GSE17822_AXIS_EXACT_TESTS_V3_{DATE}.tsv",sep="\t").set_index("axis")
    profile=pd.read_csv(V3/f"GSE17822_AGE_SEX_CORRECTED_CLASS_PROFILE_V3_{DATE}.tsv",sep="\t").set_index("module_class").reindex(CLASS_ORDER)
    gsea=pd.read_csv(V3/f"GSE17822_AGE_SEX_CORRECTED_FROZEN_GSEA_V3_{DATE}.tsv",sep="\t")
    genes=pd.read_csv(V4/f"GSE17822_TOP_DIRECTIONAL_GENES_V4_{DATE}.tsv",sep="\t")
    fig,axs=plt.subplots(2,2,figsize=(7.2,7.3),constrained_layout=True)
    ax=axs[0,0]; long=axes_data.melt(id_vars=["sample","group"],value_vars=["defense_axis","epithelial_fate_axis"],var_name="axis",value_name="score"); long["axis"]=long["axis"].map({"defense_axis":"Defense","epithelial_fate_axis":"Epithelial fate"}); sns.stripplot(data=long,x="axis",y="score",hue="group",dodge=True,jitter=.08,palette={"Normal":COLORS["blue"],"MGD":COLORS["orange"]},size=3.8,ax=ax); handles,labels=ax.get_legend_handles_labels(); ax.legend(handles[:2],labels[:2],frameon=False,loc="lower left"); ax.axhline(0,color="#BBBBBB",lw=.6); ax.set_xlabel(""); ax.set_ylabel("Frozen sample score"); ylim=ax.get_ylim()[1]; ax.text(0,ylim*.86,f"age/sex OLS P={tests.loc['defense_axis','OLS_two_sided_pvalue']:.3f}",ha="center",fontsize=5); ax.text(1,ylim*.86,f"age/sex OLS P={tests.loc['epithelial_fate_axis','OLS_two_sided_pvalue']:.3f}",ha="center",fontsize=5); sns.despine(ax=ax); panel_label(ax,"A")
    ax=axs[0,1]; values=profile["median_NES"]; colors=[COLORS["red"] if x>0 else COLORS["blue"] for x in values]; y=np.arange(len(values)); ax.barh(y,values,color=colors); ax.set_yticks(y,[CLASS_LABEL[x] for x in CLASS_ORDER]); ax.axvline(0,color="#777777",lw=.6); ax.set_xlabel("Median age/sex-adjusted NES"); ax.invert_yaxis(); sns.despine(ax=ax); panel_label(ax,"B")
    ax=axs[1,0]; display=gsea.assign(absNES=gsea["NES"].abs()).nlargest(12,"absNES").sort_values("NES"); y=np.arange(len(display)); colors=[COLORS["red"] if x>0 else COLORS["blue"] for x in display["NES"]]; ax.hlines(y,0,display["NES"],color=colors,lw=1.3); ax.scatter(display["NES"],y,color=colors,s=20); ax.set_yticks(y,[shorten_term(x) for x in display["term"]]); ax.axvline(0,color="#777777",lw=.6); ax.set_xlabel("Age/sex-adjusted NES");
    for i,(_,row) in enumerate(display.iterrows()): ax.text(row["NES"]+(.05 if row["NES"]>=0 else -.05),i,("q<0.001" if row["fdr_qvalue"]==0 else f"q={row['fdr_qvalue']:.3f}"),ha="left" if row["NES"]>=0 else "right",va="center",fontsize=4.4)
    sns.despine(ax=ax,left=True); panel_label(ax,"C")
    ax=axs[1,1]; display=genes.sort_values("statistic"); y=np.arange(len(display)); colors=[COLORS["red"] if x>0 else COLORS["blue"] for x in display["statistic"]]; ax.hlines(y,0,display["statistic"],color=colors,lw=1.2); ax.scatter(display["statistic"],y,color=colors,s=17); ax.set_yticks(y,display["gene"]); ax.axvline(0,color="#777777",lw=.6); ax.set_xlabel("Gene-level age/sex-adjusted t statistic"); ax.text(.02,.98,"0/19,593 genes at BH q<0.05\nminimum q=0.942",transform=ax.transAxes,va="top",fontsize=5.2,fontweight="bold"); sns.despine(ax=ax,left=True); panel_label(ax,"D")
    save(fig,"Figure_v4_8_clinical_resolution")


def main_figure_9_conceptual() -> None:
    fig,axis=plt.subplots(figsize=(7.2,5.7)); axis.set_xlim(0,1); axis.set_ylim(0,1); axis.axis("off")
    def box(x,y,w,h,text,face,edge,size=6.2,weight="normal"):
        axis.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.010,rounding_size=0.014",lw=.9,edgecolor=edge,facecolor=face)); axis.text(x+w/2,y+h/2,text,ha="center",va="center",fontsize=size,fontweight=weight)
    def connector(x1,y1,x2,y2): axis.plot([x1,x2],[y1,y2],color="#6A6A6A",lw=.9,solid_capstyle="round",zorder=1)
    def arrow(x1,y1,x2,y2): axis.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=9,lw=.9,color="#6A6A6A",shrinkA=0,shrinkB=0,zorder=2))
    axis.text(.5,.965,"Evidence-calibrated MGD response geometry",ha="center",va="top",fontsize=10.2,fontweight="bold")
    top_boxes=[("Aging",.035),("Awat2 loss",.225),("Hsd3b6 loss",.415),("UVB",.605),("Clinical MGD",.795)]
    for label,x in top_boxes: box(x,.835,.17,.07,label,"#F5F5F5","#777777",6.0,"bold")
    # Collect etiologic inputs on a bus below the boxes; no connector enters a box.
    top_centers=[x+.085 for _,x in top_boxes]
    for x in top_centers: connector(x,.818,x,.795)
    connector(top_centers[0],.795,top_centers[-1],.795)
    arrow(.5,.795,.5,.772)
    box(.22,.665,.56,.09,"Frozen 30-term / 8-class space\nsource scales standardized within family","#EAF1F8",COLORS["blue"],6.5,"bold")
    box(.035,.47,.285,.13,"Observed recurrence\ninnate direction: 5/5\nterm-bootstrap: 75.3%\n(<80% release gate)","#FCECEC",COLORS["red"],6.0)
    box(.357,.47,.285,.13,"Robust topology\nbranch: 99.8%\n2D occupancy: 86.2%\nPC1+PC2: 84.8%","#FFF2E8",COLORS["orange"],6.0,"bold")
    box(.679,.47,.285,.13,"Term-level structure\n8 recurrent-positive\n5 recurrent-negative\n17 heterogeneous","#F1ECF8",COLORS["purple"],6.0)
    # Split the frozen space through a second bus, with arrowheads stopping in the gap.
    branch_centers=[.1775,.5,.8215]
    connector(.5,.648,.5,.635)
    connector(branch_centers[0],.635,branch_centers[-1],.635)
    for x in branch_centers: arrow(x,.635,x,.617)
    for x in branch_centers: arrow(x,.453,x,.417)
    box(.035,.25,.285,.15,"Human KROX20 trajectory\njoint exact P=0.010\ndefense–fate ρ=0.907\nlate lipogenic acquisition","#EEE8F8",COLORS["purple"],5.9,"bold")
    box(.357,.25,.285,.15,"Orthogonal UVB phenotype\nceramide/cholesterol ↑\ndiester-II ↓\nselective lipid remodeling","#E9F5EF",COLORS["green"],5.9)
    box(.679,.25,.285,.15,"Clinical correspondence\nselective pathway enrichment\nbroad axes null\n0 genes at BH q<0.05","#EAF1F8",COLORS["blue"],5.9)
    # Merge outcome streams above the conclusion rather than drawing crossing diagonals.
    for x in branch_centers: connector(x,.233,x,.215)
    connector(branch_centers[0],.215,branch_centers[-1],.215)
    arrow(.5,.215,.5,.197)
    box(.17,.095,.66,.085,"MGD is represented by etiology-dependent coupling among defense,\nepithelial-fate and lipid programs—not a universal fixed core","#F6F6F6","#333333",6.1,"bold")
    axis.text(.5,.04,"Boundaries: pooled libraries • heterogeneous platforms • descriptive regulatory alignment • no new causal experiment",ha="center",fontsize=5.5,color="#4D4D4D")
    save(fig,"Figure_v4_9_conceptual_model")


def supplementary_figure_1() -> None:
    comp=pd.read_excel(ORIGINAL_XLSX,sheet_name="Awat2_state_composition")
    defense=pd.read_excel(ORIGINAL_XLSX,sheet_name="Awat2_state_defense")
    leiden=pd.read_excel(ORIGINAL_XLSX,sheet_name="Awat2_Leiden_sensitivity")
    states=comp["State"].tolist(); short=[x.replace("/differentiated ","/").replace("Defense/stress duct-like","Defense/stress").replace("Early/differentiating meibocyte","Early meibocyte").replace("Lipogenic/differentiated meibocyte","Lipogenic meibocyte") for x in states]
    fig,axs=plt.subplots(2,2,figsize=(7.2,6.2),constrained_layout=True)
    ax=axs[0,0]; bottom=np.zeros(4); colors=sns.color_palette("Set2",len(states)); x=np.arange(4)
    for state,label,color in zip(states,short,colors): vals=comp.loc[comp["State"]==state,["WT1_pct","WT2_pct","WT3_pct","KO_pct"]].iloc[0].to_numpy(float); ax.bar(x,vals,bottom=bottom,color=color,label=label,width=.72); bottom+=vals
    ax.set_xticks(x,["WT1","WT2","WT3","Awat2 KO"]); ax.set_ylabel("State composition (%)"); ax.legend(frameon=False,bbox_to_anchor=(1.02,1),loc="upper left",fontsize=4.8); sns.despine(ax=ax); panel_label(ax,"A")
    ax=axs[0,1]; vals=comp["KO_minus_WT3_pp"]; colors=[COLORS["red"] if x>0 else COLORS["blue"] for x in vals]; y=np.arange(len(states)); ax.barh(y,vals,color=colors); ax.set_yticks(y,short); ax.axvline(0,color="#777777",lw=.6); ax.set_xlabel("KO − WT3 (percentage points)"); ax.invert_yaxis(); sns.despine(ax=ax); panel_label(ax,"B")
    ax=axs[1,0]; matrix=defense.pivot(index="State",columns="Gene",values="log2FC_KO_vs_WT3").reindex(states); flags=defense.pivot(index="State",columns="Gene",values="KO_CPM_above_all_3_WT").reindex(states); annot=matrix.copy().astype(str)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]): annot.iloc[i,j]=f"{matrix.iloc[i,j]:.1f}"+("*" if bool(flags.iloc[i,j]) else "")
    sns.heatmap(matrix,ax=ax,cmap=sns.diverging_palette(240,15,as_cmap=True),center=0,annot=annot,fmt="",annot_kws={"fontsize":5},linewidths=.3,linecolor="white",cbar_kws={"label":"log2 FC","shrink":.62}); ax.set_yticklabels(short,rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); panel_label(ax,"C")
    ax=axs[1,1]; sens=leiden.iloc[:3].copy(); cols=["Basal duct","Cycling MG","Defense/stress","Differentiated duct","Early/differentiating meibocyte","Lipogenic/differentiated meibocyte"]; code={"below WT range":-1,"within WT range":0,"above WT range":1}; mat=sens[cols].replace(code).astype(float); sns.heatmap(mat,ax=ax,cmap=sns.diverging_palette(240,15,as_cmap=True),center=0,vmin=-1,vmax=1,annot=False,linewidths=.4,linecolor="white",cbar_kws={"ticks":[-1,0,1],"label":"KO relative to WT range","shrink":.6}); ax.set_yticklabels(["r=0.2","r=0.4","r=0.6"],rotation=0); ax.set_xticklabels(["Basal","Cycling","Defense","Differentiated","Early","Lipogenic"],rotation=35,ha="right"); ax.set_xlabel(""); ax.set_ylabel(""); panel_label(ax,"D")
    save(fig,"Supplementary_Figure_S1_rebuilt_Awat2")


def supplementary_figure_2() -> None:
    up=pd.read_excel(ORIGINAL_XLSX,sheet_name="Hsd3b6_FDR_UP"); down=pd.read_excel(ORIGINAL_XLSX,sheet_name="Hsd3b6_FDR_DOWN")
    profiles=pd.read_csv(V3/f"MGD_DUAL_AXIS_CLASS_PROFILES_V3_{DATE}.tsv",sep="\t"); hsd=profiles[profiles["profile_label"]=="Hsd3b6_loss"].set_index("module_class").reindex(CLASS_ORDER)
    fig,axs=plt.subplots(2,2,figsize=(7.2,6.4),constrained_layout=True)
    ax=axs[0,0]; allg=pd.concat([up.assign(direction="Up"),down.assign(direction="Down")]).sort_values("log2FoldChange"); y=np.arange(len(allg)); ax.hlines(y,0,allg["log2FoldChange"],color=[COLORS["red"] if x>0 else COLORS["blue"] for x in allg["log2FoldChange"]],lw=1); ax.scatter(allg["log2FoldChange"],y,s=11,color=[COLORS["red"] if x>0 else COLORS["blue"] for x in allg["log2FoldChange"]]); ax.set_yticks(y,allg["Gene"],fontsize=4.4); ax.axvline(0,color="#777777",lw=.6); ax.set_xlabel("Hsd3b6-KO log2 fold change"); sns.despine(ax=ax,left=True); panel_label(ax,"A")
    for ax,data,label,color in [(axs[0,1],up,"B",COLORS["red"]),(axs[1,0],down,"C",COLORS["blue"])]:
        ax.scatter(data["log2FoldChange"],-np.log10(data["adj_pvalue"]),color=color,s=18); ax.set_xlabel("log2 fold change"); ax.set_ylabel("−log10 FDR q")
        label_rows = data.nlargest(8, "log2FoldChange") if label == "B" else data.nsmallest(5, "adj_pvalue")
        for offset,(_,row) in enumerate(label_rows.iterrows()):
            ax.annotate(row["Gene"],(row["log2FoldChange"],-np.log10(row["adj_pvalue"])),xytext=(3, 3 + 5*(offset % 2)),textcoords="offset points",fontsize=4.5)
        sns.despine(ax=ax); panel_label(ax,label)
    ax=axs[1,1]; vals=hsd["within_profile_z"]; y=np.arange(len(vals)); ax.barh(y,vals,color=[COLORS["red"] if x>0 else COLORS["blue"] for x in vals]); ax.set_yticks(y,[CLASS_LABEL[x] for x in CLASS_ORDER]); ax.axvline(0,color="#777777",lw=.6); ax.set_xlabel("Within-profile class z"); ax.invert_yaxis(); sns.despine(ax=ax); panel_label(ax,"D")
    save(fig,"Supplementary_Figure_S2_rebuilt_Hsd3b6")


def supplementary_figure_3() -> None:
    gsea=pd.read_excel(ORIGINAL_XLSX,sheet_name="GSEA_main"); overlap=pd.read_excel(ORIGINAL_XLSX,sheet_name="CrossModel_overlap"); wt=pd.read_excel(ORIGINAL_XLSX,sheet_name="Awat2_WTref_GSEA_summary"); summary=pd.read_excel(ORIGINAL_XLSX,sheet_name="CrossModel_allWT_summary").set_index("Metric")["Final value"]
    fig,axs=plt.subplots(2,2,figsize=(7.2,6.0),constrained_layout=True)
    ax=axs[0,0]; y=np.arange(len(gsea)); colors=[COLORS["red"] if x<.05 else COLORS["gray"] for x in gsea["FDR_q"]]; ax.barh(y,gsea["NES"],color=colors); clean_terms=[x.replace(" (GO:0034341)","").replace(" (GO:0034097)","").replace(" (GO:0051607)","") for x in gsea["Gene_set"]]; labels=[("Awat2" if dataset=="Mouse Awat2" else "Human MGD")+" | "+term for dataset,term in zip(gsea["Dataset"],clean_terms)]; ax.set_yticks(y,labels); ax.set_xlabel("NES"); ax.invert_yaxis(); sns.despine(ax=ax); panel_label(ax,"A")
    ax=axs[0,1]; y=np.arange(len(overlap)); ax.barh(y,overlap["Hsd3b6_log2FC"],color=[COLORS["red"] if bool(x) else COLORS["gray"] for x in overlap["Awat2_KO_above_all_WT"]]); ax.set_yticks(y,overlap["Gene"]); ax.set_xlabel("Hsd3b6-KO log2 FC"); ax.invert_yaxis(); ax.text(.02,.04,"red: Awat2 KO > all three WT pools",transform=ax.transAxes,fontsize=5); sns.despine(ax=ax); panel_label(ax,"B")
    ax=axs[1,0]; pivot=wt.pivot(index="Pathway",columns="Comparison",values="10-run stability"); comparisons=[x for x in ["KO vs WT1","KO vs WT2","KO vs WT3","KO vs WT mean"] if x in pivot.columns]; mat=pivot[comparisons].applymap(lambda x:1 if str(x).startswith("10/10") else 0); sns.heatmap(mat,ax=ax,cmap=sns.color_palette(["#E5E5E5",COLORS["green"]],as_cmap=True),vmin=0,vmax=1,annot=False,linewidths=.4,linecolor="white",cbar=False); ax.set_xticklabels(comparisons,rotation=30,ha="right"); ax.set_yticklabels(pivot.index,rotation=0); ax.set_xlabel(""); ax.set_ylabel(""); panel_label(ax,"C")
    ax=axs[1,1]; background=float(summary["Awat2 expressed-gene background"]); bg_hit=float(summary["Background genes with KO > all 3 WT"]); tested=float(summary["Hsd3b6 FDR-up genes detected in Awat2 background"]); observed=float(summary["Detected Hsd3b6-up genes with KO > all 3 WT"]); vals=[bg_hit/background,observed/tested]; bars=ax.bar([0,1],vals,color=[COLORS["gray"],COLORS["red"]]); ax.set_xticks([0,1],["Expressed background","Hsd3b6-up genes"]); ax.set_ylabel("Fraction Awat2 KO > all WT"); ax.text(.5,.93,f"Fisher OR=5.90\none-sided P=0.0107",transform=ax.transAxes,ha="center",va="top",fontsize=5.5,fontweight="bold"); ax.set_ylim(0,.85); sns.despine(ax=ax); panel_label(ax,"D")
    save(fig,"Supplementary_Figure_S3_rebuilt_cross_model")


def supplementary_figure_4() -> None:
    ocular=pd.read_csv(BASE_TABLES/f"OCULAR_CONTEXT_DUAL_AXIS_SPECIFICITY_2026-08-31.tsv",sep="\t")
    chip=pd.read_csv(BASE_TABLES/f"GSE289069_KROX20_DIRECT_TARGET_ENRICHMENT_2026-08-31.tsv",sep="\t")
    dependence=pd.read_csv(BASE_TABLES/f"UVB_DATASET_DEPENDENCE_AUDIT_2026-08-31.tsv",sep="\t")
    fig,axs=plt.subplots(2,2,figsize=(7.2,6.3),constrained_layout=True)
    ax=axs[0,0]
    for context,block in ocular.groupby("context"):
        ax.scatter(block["defense_axis"],block["epithelial_fate_axis"],s=28,label="MG/HMGEC" if context=="MG_or_HMGEC" else "Other ocular",color=COLORS["red"] if context=="MG_or_HMGEC" else COLORS["gray"])
    ax.axhline(0,color="#CCCCCC",lw=.6); ax.axvline(0,color="#CCCCCC",lw=.6); ax.set_xlabel("Defense axis"); ax.set_ylabel("Epithelial-fate axis"); ax.legend(frameon=False); sns.despine(ax=ax); panel_label(ax,"A")
    ax=axs[0,1]; long=ocular.melt(id_vars=["context"],value_vars=["defense_axis","epithelial_fate_axis"],var_name="axis",value_name="score"); long["context"]=long["context"].map({"MG_or_HMGEC":"MG/HMGEC","non_MG_ocular":"Other ocular"}); long["axis"]=long["axis"].map({"defense_axis":"Defense","epithelial_fate_axis":"Fate"}); sns.stripplot(data=long,x="axis",y="score",hue="context",dodge=True,jitter=.12,palette={"MG/HMGEC":COLORS["red"],"Other ocular":COLORS["gray"]},ax=ax,size=3.5); ax.axhline(0,color="#CCCCCC",lw=.6); ax.set_xlabel(""); ax.set_ylabel("Frozen axis score"); ax.legend(frameon=False); sns.despine(ax=ax); panel_label(ax,"B")
    ax=axs[1,0]; chip=chip.copy(); chip["label"]=chip["contrast"].str.replace("KROX20_vs_GFP_", "", regex=False)+" "+chip["direction"].astype(str); y=np.arange(len(chip)); ax.barh(y,-np.log10(chip["BH_qvalue_6_tests"].clip(lower=1e-12)),color=COLORS["gray"]); ax.axvline(-np.log10(.05),color=COLORS["red"],ls="--",lw=.8); ax.set_yticks(y,chip["label"]); ax.set_xlabel("−log10 BH q"); ax.text(.02,.05,"Only one expression-testable\nspecific proximal candidate",transform=ax.transAxes,fontsize=5); sns.despine(ax=ax); panel_label(ax,"C")
    ax=axs[1,1]; metrics=[]
    for column in dependence.columns:
        if any(key in column.lower() for key in ["pearson","spearman"]):
            try: metrics.append((column,float(pd.to_numeric(dependence[column],errors="coerce").dropna().min())))
            except Exception: pass
    if metrics:
        ax.bar(np.arange(len(metrics)),[v for _,v in metrics],color=COLORS["blue"]); ax.set_xticks(np.arange(len(metrics)),[k.replace("_"," ") for k,_ in metrics],rotation=25,ha="right"); ax.set_ylim(.999,1.00005); ax.set_ylabel("Minimum sample correlation")
    else:
        ax.text(.5,.6,"All 7 WT RNA-seq libraries shared",ha="center",fontsize=7,fontweight="bold"); ax.text(.5,.42,"GSE277020 was not counted as\nan independent transcriptomic validation",ha="center",fontsize=6); ax.set_xticks([]); ax.set_yticks([])
    sns.despine(ax=ax); panel_label(ax,"D")
    save(fig,"Supplementary_Figure_S4_rebuilt_boundaries")


def supplementary_figure_5() -> None:
    rat_scores=pd.read_excel(ORIGINAL_XLSX,sheet_name="GSE291177_scores"); rat_genes=pd.read_excel(ORIGINAL_XLSX,sheet_name="GSE291177_gene_effects"); human_scores=pd.read_excel(ORIGINAL_XLSX,sheet_name="GSE111496_scores"); human_genes=pd.read_excel(ORIGINAL_XLSX,sheet_name="GSE111496_gene_effects")
    fig,axs=plt.subplots(2,2,figsize=(7.2,6.2),constrained_layout=True)
    ax=axs[0,0]; sns.stripplot(data=rat_scores,x="group",y="module_score",palette={"Control_WT":COLORS["blue"],"UVB_WT":COLORS["red"]},size=5,ax=ax); ax.set_xlabel(""); ax.set_ylabel("Locked-panel score"); sns.despine(ax=ax); panel_label(ax,"A")
    ax=axs[0,1]; y=np.arange(len(rat_genes)); ax.barh(y,rat_genes["delta_mean_log2_TPM_plus1"],color=[COLORS["red"] if x=="UP" else COLORS["blue"] for x in rat_genes["direction"]]); ax.set_yticks(y,rat_genes["gene"]); ax.set_xlabel("UVB − control mean log2(TPM+1)"); ax.invert_yaxis(); sns.despine(ax=ax); panel_label(ax,"B")
    ax=axs[1,0]; human_scores=human_scores.copy(); human_scores["group"]=human_scores.apply(lambda r:("DHT" if r.DHT else "EtOH")+" / "+("LPS+LBP" if r.LPS_LBP else "control"),axis=1); order=["EtOH / control","EtOH / LPS+LBP","DHT / control","DHT / LPS+LBP"]; sns.stripplot(data=human_scores,x="group",y="module_score",order=order,color=COLORS["purple"],size=4.5,ax=ax); ax.set_xticklabels(order,rotation=28,ha="right"); ax.set_xlabel(""); ax.set_ylabel("Locked-panel score"); sns.despine(ax=ax); panel_label(ax,"C")
    ax=axs[1,1]; y=np.arange(len(human_genes)); ax.barh(y,human_genes["mean_LPS_effect_across_DHT_strata"],color=[COLORS["red"] if x>0 else COLORS["blue"] for x in human_genes["mean_LPS_effect_across_DHT_strata"]]); ax.set_yticks(y,human_genes["gene"]); ax.axvline(0,color="#777777",lw=.6); ax.set_xlabel("Mean LPS effect across androgen strata"); ax.invert_yaxis(); sns.despine(ax=ax); panel_label(ax,"D")
    save(fig,"Supplementary_Figure_S5_rebuilt_transfer")


def supplementary_figure_6_and_7() -> None:
    bootstrap=pd.read_csv(V3/f"MGD_PRIMARY_AXIS_BOOTSTRAP_COORDINATES_V3_{DATE}.tsv",sep="\t"); observed=pd.read_csv(V3/f"MGD_DUAL_AXIS_COORDINATES_V3_{DATE}.tsv",sep="\t").set_index("profile_label")
    fig,axes=plt.subplots(2,3,figsize=(7.2,4.8),constrained_layout=True)
    for ax,family,label in zip(axes.flat,PRIMARY,PRIMARY_LABELS):
        block=bootstrap[bootstrap["profile_label"]==family]; ax.hexbin(block["defense_axis"],block["epithelial_fate_axis"],gridsize=35,cmap="Blues",mincnt=1); ax.scatter(observed.loc[family,"defense_axis"],observed.loc[family,"epithelial_fate_axis"],color=PALETTE[family],s=28,edgecolor="white",lw=.5); ax.axhline(0,color="#CCCCCC",lw=.5); ax.axvline(0,color="#CCCCCC",lw=.5); ax.set_title(label); ax.set_xlabel("Defense"); ax.set_ylabel("Fate"); sns.despine(ax=ax)
    axes.flat[-1].axis("off"); save(fig,"Supplementary_Figure_S6_rebuilt_bootstrap")
    null=pd.read_csv(V3/f"GSE288952_KROX20_AXIS_PERMUTATION_NULL_V3_{DATE}.tsv",sep="\t"); tests=pd.read_csv(V3/f"GSE288952_KROX20_AXIS_PERMUTATION_SUMMARY_V3_{DATE}.tsv",sep="\t").set_index("metric")
    fig,axes=plt.subplots(1,3,figsize=(7.2,2.45),constrained_layout=True)
    for ax,metric,title in zip(axes,["joint_energy","defense_energy","fate_energy"],["Joint trajectory","Defense trajectory","Fate trajectory"]): ax.hist(null[metric],bins=35,color="#B8CDE0",edgecolor="white",lw=.25); ax.axvline(tests.loc[metric,"observed_statistic"],color=COLORS["red"],lw=1.3); ax.set_title(f"{title}\nexact P={tests.loc[metric,'exact_pvalue']:.3f}"); ax.set_xlabel("Permutation energy"); ax.set_ylabel("Count"); sns.despine(ax=ax)
    save(fig,"Supplementary_Figure_S7_rebuilt_exact_nulls")


def main() -> None:
    setup()
    main_figure_3_term_atlas()
    main_figure_4_uncertainty()
    main_figure_6_krox20()
    main_figure_7_regulatory()
    main_figure_8_clinical()
    main_figure_9_conceptual()
    supplementary_figure_1()
    supplementary_figure_2()
    supplementary_figure_3()
    supplementary_figure_4()
    supplementary_figure_5()
    supplementary_figure_6_and_7()
    print(FIGURES)


if __name__ == "__main__":
    main()
