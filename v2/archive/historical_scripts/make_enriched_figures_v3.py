from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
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
TABLES = UPGRADE / "results" / "tables_v3"
FIGURES = UPGRADE / "results" / "figures_v3"
FIGURES.mkdir(parents=True, exist_ok=True)

PHASE = (
    ROOT
    / "00_Cross_Project_Integration"
    / "osfu_redesign_preflight_2026-08-25"
    / "phase0_5"
)
SPATIAL = (
    PHASE
    / "results"
    / "tables"
    / "pure_comp_c4"
    / "C4_MG_SPATIAL_CLASS_MARKER_CORRELATIONS_2026-08-27.tsv"
)

COLORS = base.COLORS
CLASS_ORDER = base.CLASS_ORDER
CLASS_LABEL = base.CLASS_LABEL
PRIMARY = ["aging", "Awat2_loss", "Hsd3b6_loss", "UVB", "clinical_MGD"]
PRIMARY_LABELS = ["Aging", "Awat2 loss", "Hsd3b6 loss", "UVB", "Clinical MGD"]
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
            "axes.labelsize": 7.3,
            "xtick.labelsize": 6.2,
            "ytick.labelsize": 6.2,
            "legend.fontsize": 5.8,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def panel_label(axis: plt.Axes, label: str, x: float = -0.16, y: float = 1.08) -> None:
    axis.text(x, y, label, transform=axis.transAxes, fontsize=10, fontweight="bold", va="top")


def save(fig: plt.Figure, stem: str) -> None:
    png = FIGURES / f"{stem}.png"
    tiff = FIGURES / f"{stem}.tiff"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(
        tiff,
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)
    with Image.open(tiff) as image:
        image.convert("RGB").save(tiff, format="TIFF", compression="tiff_lzw", dpi=(600, 600))


def covariance_ellipse(x: np.ndarray, y: np.ndarray, axis: plt.Axes, color: str) -> None:
    covariance = np.cov(x, y)
    values, vectors = np.linalg.eigh(covariance)
    order = values.argsort()[::-1]
    values = values[order]
    vectors = vectors[:, order]
    angle = np.degrees(np.arctan2(*vectors[:, 0][::-1]))
    # A compact 68% covariance ellipse is a visual density guide; 95% marginal CIs are plotted separately.
    width, height = 2 * np.sqrt(values * 2.279)
    ellipse = Ellipse(
        (np.median(x), np.median(y)),
        width=width,
        height=height,
        angle=angle,
        edgecolor=color,
        facecolor=color,
        alpha=0.10,
        linewidth=0.8,
        zorder=1,
    )
    axis.add_patch(ellipse)


def figure3_topology_enriched() -> None:
    profiles = pd.read_csv(TABLES / "MGD_DUAL_AXIS_CLASS_PROFILES_V3_2026-09-01.tsv", sep="\t")
    coordinates = pd.read_csv(TABLES / "MGD_DUAL_AXIS_COORDINATES_V3_2026-09-01.tsv", sep="\t")
    bootstrap = pd.read_csv(TABLES / "MGD_PRIMARY_AXIS_BOOTSTRAP_COORDINATES_V3_2026-09-01.tsv", sep="\t")
    gate = pd.read_csv(TABLES / "MGD_PRIMARY_BOOTSTRAP_GATE_SUMMARY_V3_2026-09-01.tsv", sep="\t").iloc[0]
    pca_scores = pd.read_csv(TABLES / "MGD_PRIMARY_PROFILE_PCA_SCORES_V3_2026-09-01.tsv", sep="\t").set_index("profile_label").reindex(PRIMARY)
    pca_loadings = pd.read_csv(TABLES / "MGD_PRIMARY_PROFILE_PCA_LOADINGS_V3_2026-09-01.tsv", sep="\t")
    pairwise = pd.read_csv(TABLES / "MGD_PRIMARY_PROFILE_PAIRWISE_V3_2026-09-01.tsv", sep="\t")
    loo = pd.read_csv(TABLES / "MGD_PRIMARY_LOO_INFLUENCE_V3_2026-09-01.tsv", sep="\t").set_index("omitted_family").reindex(PRIMARY)

    primary = profiles[profiles["profile_label"].isin(PRIMARY)]
    matrix = primary.pivot(index="profile_label", columns="module_class", values="within_profile_z").reindex(PRIMARY)[CLASS_ORDER]
    coord = coordinates[coordinates["profile_label"].isin(PRIMARY)].set_index("profile_label").reindex(PRIMARY)

    fig = plt.figure(figsize=(7.2, 7.55), constrained_layout=True)
    grid = fig.add_gridspec(2, 3, width_ratios=[1.35, 1.0, 1.0], height_ratios=[1.0, 1.0])

    ax_a = fig.add_subplot(grid[0, 0])
    sns.heatmap(
        matrix,
        ax=ax_a,
        cmap=sns.diverging_palette(240, 15, as_cmap=True),
        center=0,
        vmin=-2.2,
        vmax=2.2,
        cbar_kws={"label": "Within-profile z", "shrink": 0.62},
        linewidths=0.35,
        linecolor="white",
    )
    ax_a.set_xticklabels([CLASS_LABEL[item] for item in CLASS_ORDER], rotation=38, ha="right")
    ax_a.set_yticklabels(PRIMARY_LABELS, rotation=0)
    ax_a.set_xlabel("")
    ax_a.set_ylabel("")
    panel_label(ax_a, "A")

    ax_b = fig.add_subplot(grid[0, 1])
    ax_b.axhline(0, color="#C8C8C8", lw=0.7)
    ax_b.axvline(0, color="#C8C8C8", lw=0.7)
    for profile in PRIMARY:
        block = bootstrap[bootstrap["profile_label"] == profile]
        x = block["defense_axis"].to_numpy()
        y = block["epithelial_fate_axis"].to_numpy()
        covariance_ellipse(x, y, ax_b, PALETTE[profile])
        row = coord.loc[profile]
        xerr = np.array(
            [[row["defense_axis"] - np.quantile(x, 0.025)], [np.quantile(x, 0.975) - row["defense_axis"]]]
        )
        yerr = np.array(
            [[row["epithelial_fate_axis"] - np.quantile(y, 0.025)], [np.quantile(y, 0.975) - row["epithelial_fate_axis"]]]
        )
        ax_b.errorbar(
            row["defense_axis"],
            row["epithelial_fate_axis"],
            xerr=xerr,
            yerr=yerr,
            fmt="o",
            ms=4.8,
            color=PALETTE[profile],
            ecolor=PALETTE[profile],
            elinewidth=0.75,
            capsize=1.5,
            zorder=3,
        )
        ax_b.annotate(profile.replace("_", " "), (row["defense_axis"], row["epithelial_fate_axis"]), xytext=(3, 3), textcoords="offset points", fontsize=5.2)
    ax_b.set_xlabel("Defense prominence")
    ax_b.set_ylabel("Epithelial-fate prominence")
    sns.despine(ax=ax_b)
    panel_label(ax_b, "B")

    ax_c = fig.add_subplot(grid[0, 2])
    for profile in PRIMARY:
        ax_c.scatter(pca_scores.loc[profile, "PC1"], pca_scores.loc[profile, "PC2"], color=PALETTE[profile], s=32)
        ax_c.annotate(profile.replace("_", " "), (pca_scores.loc[profile, "PC1"], pca_scores.loc[profile, "PC2"]), xytext=(3, 2), textcoords="offset points", fontsize=5.1)
    scale = 2.2
    loading_labels = {
        "innate_neuroimmune": "Innate",
        "interferon_positive_control": "IFN",
        "adaptive_immune": "Adaptive",
        "secretion_proteostasis_ER": "Secretion/ER",
        "epithelial_barrier_wound": "Barrier/wound",
        "mitochondrial_oxidative": "Mito/ROS",
    }
    for _, row in pca_loadings[pca_loadings["module_class"].isin(loading_labels)].iterrows():
        ax_c.arrow(0, 0, row["PC1"] * scale, row["PC2"] * scale, color="#6E6E6E", width=0.006, head_width=0.08, length_includes_head=True, alpha=0.72)
        ax_c.text(row["PC1"] * scale * 1.08, row["PC2"] * scale * 1.08, loading_labels[row["module_class"]], fontsize=4.4, ha="center")
    ax_c.axhline(0, color="#D0D0D0", lw=0.6)
    ax_c.axvline(0, color="#D0D0D0", lw=0.6)
    ax_c.set_xlabel(f"PC1 ({100*pca_scores.iloc[0]['PC1_variance_fraction']:.1f}%)")
    ax_c.set_ylabel(f"PC2 ({100*pca_scores.iloc[0]['PC2_variance_fraction']:.1f}%)")
    sns.despine(ax=ax_c)
    panel_label(ax_c, "C")

    ax_d = fig.add_subplot(grid[1, 0])
    cosine = pd.DataFrame(np.eye(len(PRIMARY)), index=PRIMARY, columns=PRIMARY)
    for row in pairwise.itertuples(index=False):
        cosine.loc[row.family_1, row.family_2] = row.cosine_similarity_8class
        cosine.loc[row.family_2, row.family_1] = row.cosine_similarity_8class
    sns.heatmap(
        cosine,
        ax=ax_d,
        cmap=sns.diverging_palette(240, 15, as_cmap=True),
        center=0,
        vmin=-1,
        vmax=1,
        annot=True,
        fmt=".2f",
        annot_kws={"fontsize": 5.3},
        linewidths=0.35,
        linecolor="white",
        cbar_kws={"label": "Cosine similarity", "shrink": 0.65},
    )
    ax_d.set_xticklabels(PRIMARY_LABELS, rotation=38, ha="right")
    ax_d.set_yticklabels(PRIMARY_LABELS, rotation=0)
    ax_d.set_xlabel("")
    ax_d.set_ylabel("")
    panel_label(ax_d, "D")

    ax_e = fig.add_subplot(grid[1, 1])
    labels = ["Defense", "Branch", "2D", "Joint"]
    values = [
        gate["recurrence_pass_fraction"],
        gate["branch_pass_fraction"],
        gate["occupancy_pass_fraction"],
        gate["all_three_pass_fraction"],
    ]
    colors = [COLORS["blue"], COLORS["orange"], COLORS["green"], COLORS["gray"]]
    bars = ax_e.bar(np.arange(4), values, color=colors, width=0.68)
    ax_e.axhline(0.8, color="#333333", ls="--", lw=0.8)
    ax_e.set_ylim(0, 1.08)
    ax_e.set_ylabel("Bootstrap pass fraction")
    ax_e.set_xticks(np.arange(4), labels)
    for bar, value in zip(bars, values):
        ax_e.text(bar.get_x() + bar.get_width() / 2, value + 0.025, f"{100*value:.1f}%", ha="center", fontsize=5.5)
    sns.despine(ax=ax_e)
    panel_label(ax_e, "E")

    ax_f = fig.add_subplot(grid[1, 2])
    y = np.arange(len(loo))
    ax_f.barh(y + 0.14, loo["convex_hull_area_retained_fraction"], height=0.26, color=COLORS["blue"], label="2D hull area")
    ax_f.barh(y - 0.14, loo["fate_span_retained_fraction"], height=0.26, color=COLORS["orange"], label="Fate span")
    ax_f.axvline(1, color="#777777", lw=0.6)
    ax_f.set_yticks(y, PRIMARY_LABELS)
    ax_f.set_xlim(0, 1.08)
    ax_f.invert_yaxis()
    ax_f.set_xlabel("Fraction retained after omission")
    ax_f.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.54, -0.14), ncol=2)
    failed = loo.index[~loo["occupancy_pass"]]
    for profile in failed:
        index = PRIMARY.index(profile)
        ax_f.text(0.02, index, "occupancy fails", va="center", fontsize=4.9, color=COLORS["red"], fontweight="bold")
    sns.despine(ax=ax_f)
    panel_label(ax_f, "F")
    save(fig, "Figure_enriched_3_topology_uncertainty")


def figure5_krox20_enriched() -> None:
    panel = pd.read_csv(BASE_TABLES / "GSE288952_KROX20_PREEXISTING_PANEL_CONTRASTS_2026-08-31.tsv", sep="\t")
    random = pd.read_csv(BASE_TABLES / "GSE288952_KROX20_CORE_MATCHED_RANDOM_PANEL_AUDIT_2026-08-31.tsv", sep="\t")
    axes = pd.read_csv(TABLES / "GSE288952_KROX20_SAMPLE_AXES_V3_2026-09-01.tsv", sep="\t")
    tests = pd.read_csv(TABLES / "GSE288952_KROX20_AXIS_PERMUTATION_SUMMARY_V3_2026-09-01.tsv", sep="\t").set_index("metric")
    coupling = pd.read_csv(TABLES / "GSE288952_KROX20_AXIS_COUPLING_V3_2026-09-01.tsv", sep="\t").set_index("analysis")
    effect_files = sorted((BASE_TABLES / "gene_effects").glob("GSE288952*.tsv"))
    effect = pd.concat([pd.read_csv(path, sep="\t") for path in effect_files], ignore_index=True)
    selected = ["AWAT2", "ELOVL3", "PPARG", "PLIN2", "FASN", "KRT5", "KRT14", "KRT1", "CXCL5", "CXCL1", "CXCL2", "CCL20", "IFITM1", "IFITM3", "IL1RN", "LCN2"]
    gene_matrix = effect[effect["gene"].isin(selected)].pivot(index="gene", columns="contrast", values="effect").reindex(selected)
    gene_matrix.columns = [item.replace("KROX20_vs_GFP_", "") for item in gene_matrix.columns]

    fig = plt.figure(figsize=(7.2, 8.7), constrained_layout=True)
    grid = fig.add_gridspec(3, 2, height_ratios=[1.15, 0.72, 1.15], width_ratios=[1.0, 1.28])

    ax_a = fig.add_subplot(grid[0, 0])
    marker = {"locked_inflammatory_defense_10": "o", "lipogenic_meibocyte_7": "s", "ductal_epithelial_5": "^"}
    color = {"locked_inflammatory_defense_10": COLORS["red"], "lipogenic_meibocyte_7": COLORS["orange"], "ductal_epithelial_5": COLORS["blue"]}
    label = {"locked_inflammatory_defense_10": "Defense-10", "lipogenic_meibocyte_7": "Lipogenic-7", "ductal_epithelial_5": "Ductal-5"}
    times = ["18H", "42H", "66H"]
    for name, block in panel.groupby("panel"):
        block = block.set_index("timepoint").reindex(times)
        ax_a.plot([18, 42, 66], block["mean_difference"], marker=marker[name], color=color[name], lw=1.4, ms=4.5, label=label[name])
    ax_a.axhline(0, color="#BEBEBE", lw=0.8)
    ax_a.set_xticks([18, 42, 66])
    ax_a.set_xlabel("Hours after vector exposure")
    ax_a.set_ylabel("KROX20 − GFP panel score")
    ax_a.legend(frameon=False)
    sns.despine(ax=ax_a)
    panel_label(ax_a, "A")

    ax_b = fig.add_subplot(grid[:, 1])
    sns.heatmap(
        gene_matrix.clip(-4, 4),
        ax=ax_b,
        cmap=sns.diverging_palette(240, 15, as_cmap=True),
        center=0,
        vmin=-4,
        vmax=4,
        cbar_kws={"label": "log2 fold change (clipped)", "shrink": 0.56},
        linewidths=0.35,
        linecolor="white",
    )
    ax_b.set_xlabel("")
    ax_b.set_ylabel("")
    ax_b.set_xticklabels(ax_b.get_xticklabels(), rotation=0)
    ax_b.axhline(8, color="#222222", lw=1)
    panel_label(ax_b, "B")

    ax_c = fig.add_subplot(grid[1, 0])
    x = np.arange(len(random))
    ax_c.errorbar(x - 0.08, random["matched_random_mean"], yerr=random["matched_random_sd"], fmt="o", color=COLORS["gray"], capsize=2.5, label="Matched random")
    ax_c.scatter(x + 0.08, random["observed_mean_log_fold_change"], color=COLORS["red"], marker="D", s=25, label="Defense-10")
    ax_c.axhline(0, color="#BEBEBE", lw=0.8)
    ax_c.set_xticks(x, ["18 h", "42 h", "66 h"])
    ax_c.set_ylabel("Mean log2 FC")
    for index, row in random.iterrows():
        ax_c.text(index, -1.18, f"P={row['empirical_two_sided_pvalue']:.3g}", ha="center", va="top", fontsize=5.1)
    ax_c.set_ylim(-1.32, 1.02)
    ax_c.legend(frameon=False, ncol=2, loc="upper left")
    sns.despine(ax=ax_c)
    panel_label(ax_c, "C", x=-0.18, y=1.16)

    ax_d = fig.add_subplot(grid[2, 0])
    time_colors = {"18H": "#4C78A8", "42H": "#E07A3F", "66H": "#7B61A8"}
    vector_marker = {"GFP": "o", "KROX20": "s"}
    for timepoint in times:
        block = axes[axes["timepoint"] == timepoint]
        means = block.groupby("vector")[["defense_axis", "epithelial_fate_axis"]].mean()
        for vector in ["GFP", "KROX20"]:
            sub = block[block["vector"] == vector]
            face = time_colors[timepoint] if vector == "KROX20" else "white"
            ax_d.scatter(sub["defense_axis"], sub["epithelial_fate_axis"], marker=vector_marker[vector], s=18, facecolor=face, edgecolor=time_colors[timepoint], linewidth=0.8, alpha=0.9)
        ax_d.annotate("", xy=(means.loc["KROX20", "defense_axis"], means.loc["KROX20", "epithelial_fate_axis"]), xytext=(means.loc["GFP", "defense_axis"], means.loc["GFP", "epithelial_fate_axis"]), arrowprops={"arrowstyle": "->", "color": time_colors[timepoint], "lw": 1.0})
        ax_d.text(means.loc["KROX20", "defense_axis"], means.loc["KROX20", "epithelial_fate_axis"], timepoint, fontsize=5.0, color=time_colors[timepoint], ha="left", va="bottom")
    ax_d.axhline(0, color="#D0D0D0", lw=0.6)
    ax_d.axvline(0, color="#D0D0D0", lw=0.6)
    ax_d.set_xlabel("Sample defense axis")
    ax_d.set_ylabel("Sample fate axis")
    rho = coupling.loc["all_samples", "spearman_rho"]
    ax_d.text(0.02, 0.98, f"joint exact P={tests.loc['joint_energy', 'exact_pvalue']:.3f}\ndefense P={tests.loc['defense_energy', 'exact_pvalue']:.3f}; fate P={tests.loc['fate_energy', 'exact_pvalue']:.3f}\nSpearman ρ={rho:.3f}", transform=ax_d.transAxes, va="top", fontsize=5.0)
    sns.despine(ax=ax_d)
    panel_label(ax_d, "D", x=-0.18, y=1.10)
    save(fig, "Figure_enriched_5_KROX20_sample_axes")


def figure6_regulatory_clinical_enriched() -> None:
    profiles = pd.read_csv(TABLES / "MGD_DUAL_AXIS_CLASS_PROFILES_V3_2026-09-01.tsv", sep="\t")
    coordinates = pd.read_csv(TABLES / "MGD_DUAL_AXIS_COORDINATES_V3_2026-09-01.tsv", sep="\t")
    alignment = pd.read_csv(TABLES / "MGD_REGULATORY_PRIMARY_ALIGNMENT_V3_2026-09-01.tsv", sep="\t")
    clinical_axes = pd.read_csv(TABLES / "GSE17822_SAMPLE_AXES_V3_2026-09-01.tsv", sep="\t")
    clinical_tests = pd.read_csv(TABLES / "GSE17822_AXIS_EXACT_TESTS_V3_2026-09-01.tsv", sep="\t").set_index("axis")
    clinical_gsea = pd.read_csv(TABLES / "GSE17822_AGE_SEX_CORRECTED_FROZEN_GSEA_V3_2026-09-01.tsv", sep="\t")
    spatial = pd.read_csv(SPATIAL, sep="\t")

    regulatory_order = ["androgen_by_inflammation", "GLI2_activation", "KROX20_18H", "KROX20_42H", "KROX20_66H", "MR_by_UVB"]
    regulatory_labels = ["Androgen × inflammation", "GLI2 activation", "KROX20 18H", "KROX20 42H", "KROX20 66H", "MR × UVB"]
    regulator = profiles[profiles["profile_label"].isin(regulatory_order)]
    component_matrix = regulator.pivot(index="profile_label", columns="module_class", values="within_profile_z").reindex(regulatory_order)[CLASS_ORDER]
    coord = coordinates[coordinates["profile_label"].isin(regulatory_order)].set_index("profile_label").reindex(regulatory_order)
    align_matrix = alignment.pivot(index="regulatory_profile", columns="primary_family", values="cosine_similarity_8class").reindex(regulatory_order)[PRIMARY]
    spatial_matrix = spatial.pivot(index="anatomical_marker_program", columns="module_class", values="spearman_rho").reindex(["lipogenic_meibocyte", "ductal_epithelial", "immune_lineage"])
    spatial_matrix = spatial_matrix[[column for column in CLASS_ORDER if column in spatial_matrix.columns]]

    fig = plt.figure(figsize=(7.2, 9.2), constrained_layout=True)
    grid = fig.add_gridspec(3, 2, width_ratios=[0.9, 1.35], height_ratios=[0.95, 1.08, 1.0])

    ax_a = fig.add_subplot(grid[0, 0])
    ax_a.axhline(0, color="#C8C8C8", lw=0.7)
    ax_a.axvline(0, color="#C8C8C8", lw=0.7)
    for label, row in coord.iterrows():
        color = COLORS["purple"] if "KROX20" in label else COLORS["green"]
        ax_a.scatter(row["defense_axis"], row["epithelial_fate_axis"], color=color, s=27)
        ax_a.annotate(label.replace("_", " "), (row["defense_axis"], row["epithelial_fate_axis"]), xytext=(3, 2), textcoords="offset points", fontsize=4.8)
    ax_a.set_xlabel("Defense prominence")
    ax_a.set_ylabel("Epithelial-fate prominence")
    sns.despine(ax=ax_a)
    panel_label(ax_a, "A")

    ax_b = fig.add_subplot(grid[0, 1])
    sns.heatmap(component_matrix, ax=ax_b, cmap=sns.diverging_palette(240, 15, as_cmap=True), center=0, vmin=-2.2, vmax=2.2, linewidths=0.35, linecolor="white", cbar_kws={"label": "Within-profile z", "shrink": 0.62})
    ax_b.set_xticklabels([CLASS_LABEL[item] for item in CLASS_ORDER], rotation=38, ha="right")
    ax_b.set_yticklabels(regulatory_labels, rotation=0)
    ax_b.set_xlabel("")
    ax_b.set_ylabel("")
    panel_label(ax_b, "B")

    ax_c = fig.add_subplot(grid[1, 1])
    sns.heatmap(align_matrix, ax=ax_c, cmap=sns.diverging_palette(240, 15, as_cmap=True), center=0, vmin=-1, vmax=1, annot=True, fmt=".2f", annot_kws={"fontsize": 4.8}, linewidths=0.35, linecolor="white", cbar_kws={"label": "Cosine similarity", "shrink": 0.62})
    ax_c.set_xticklabels(PRIMARY_LABELS, rotation=38, ha="right")
    ax_c.set_yticklabels(regulatory_labels, rotation=0)
    ax_c.set_xlabel("")
    ax_c.set_ylabel("")
    panel_label(ax_c, "D")

    ax_d = fig.add_subplot(grid[1, 0])
    sns.heatmap(spatial_matrix, ax=ax_d, cmap=sns.diverging_palette(240, 15, as_cmap=True), center=0, vmin=-0.8, vmax=0.8, annot=True, fmt=".2f", annot_kws={"fontsize": 4.8}, linewidths=0.35, linecolor="white", cbar_kws={"label": "Spearman ρ", "shrink": 0.62})
    ax_d.set_xticklabels([CLASS_LABEL[item] for item in spatial_matrix.columns], rotation=38, ha="right")
    ax_d.set_yticklabels(["Lipogenic meibocyte", "Ductal epithelium", "Immune lineage"], rotation=0)
    ax_d.set_xlabel("")
    ax_d.set_ylabel("")
    panel_label(ax_d, "C")

    ax_e = fig.add_subplot(grid[2, 0])
    long = clinical_axes.melt(id_vars=["sample", "group"], value_vars=["defense_axis", "epithelial_fate_axis"], var_name="axis", value_name="score")
    long["axis"] = long["axis"].map({"defense_axis": "Defense", "epithelial_fate_axis": "Epithelial fate"})
    sns.stripplot(data=long, x="axis", y="score", hue="group", dodge=True, jitter=0.09, palette={"Normal": COLORS["blue"], "MGD": COLORS["orange"]}, size=3.6, ax=ax_e)
    sns.pointplot(data=long, x="axis", y="score", hue="group", dodge=0.4, palette={"Normal": "#1F4E79", "MGD": "#A64B1A"}, markers="_", linestyles="none", errorbar=None, ax=ax_e)
    handles, labels = ax_e.get_legend_handles_labels()
    ax_e.legend(handles[:2], labels[:2], frameon=False, loc="lower left")
    ax_e.axhline(0, color="#C8C8C8", lw=0.7)
    ax_e.set_xlabel("")
    ax_e.set_ylabel("Sample-level frozen score")
    ax_e.text(0, ax_e.get_ylim()[1] * 0.88, f"age/sex OLS P={clinical_tests.loc['defense_axis', 'OLS_two_sided_pvalue']:.3f}", ha="center", fontsize=4.8)
    ax_e.text(1, ax_e.get_ylim()[1] * 0.88, f"age/sex OLS P={clinical_tests.loc['epithelial_fate_axis', 'OLS_two_sided_pvalue']:.3f}", ha="center", fontsize=4.8)
    sns.despine(ax=ax_e)
    panel_label(ax_e, "E")

    ax_f = fig.add_subplot(grid[2, 1])
    display = clinical_gsea.assign(abs_NES=clinical_gsea["NES"].abs()).nlargest(8, "abs_NES").sort_values("NES")
    colors = [COLORS["red"] if value > 0 else COLORS["blue"] for value in display["NES"]]
    y = np.arange(len(display))
    ax_f.hlines(y, 0, display["NES"], color=colors, lw=1.5)
    ax_f.scatter(display["NES"], y, color=colors, s=22)
    for index, (_, row) in enumerate(display.iterrows()):
        ax_f.text(row["NES"] + (0.06 if row["NES"] >= 0 else -0.06), index, f"q={row['fdr_qvalue']:.3f}", ha="left" if row["NES"] >= 0 else "right", va="center", fontsize=4.5)
    short_terms = {
        "Oxidative Phosphorylation": "Oxidative phosphorylation",
        "Sensory Perception of Pain (GO:0019233)": "Sensory perception of pain",
        "Interferon Alpha Response": "Interferon-alpha response",
        "Wound Healing (GO:0042060)": "Wound healing",
        "Interferon Gamma Response": "Interferon-gamma response",
        "Endoplasmic Reticulum to Golgi Vesicle-Mediated Transport (GO:0006888)": "ER-to-Golgi transport",
        "Epithelial Mesenchymal Transition": "Epithelial-mesenchymal transition",
        "Response to Endoplasmic Reticulum Stress (GO:0034976)": "Response to ER stress",
    }
    term_labels = [short_terms.get(item, item) for item in display["term"]]
    ax_f.set_yticks(y, term_labels)
    ax_f.axvline(0, color="#888888", lw=0.7)
    ax_f.set_xlabel("Corrected clinical NES")
    ax_f.set_xlim(-2.25, 2.25)
    sns.despine(ax=ax_f, left=True)
    panel_label(ax_f, "F")
    save(fig, "Figure_enriched_6_regulatory_clinical")


def supplementary_figures() -> None:
    bootstrap = pd.read_csv(TABLES / "MGD_PRIMARY_AXIS_BOOTSTRAP_COORDINATES_V3_2026-09-01.tsv", sep="\t")
    observed = pd.read_csv(TABLES / "MGD_DUAL_AXIS_COORDINATES_V3_2026-09-01.tsv", sep="\t")
    observed = observed[observed["profile_label"].isin(PRIMARY)].set_index("profile_label")
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.8), constrained_layout=True)
    for axis, profile, label in zip(axes.flat, PRIMARY, PRIMARY_LABELS):
        block = bootstrap[bootstrap["profile_label"] == profile]
        axis.hexbin(block["defense_axis"], block["epithelial_fate_axis"], gridsize=35, cmap="Blues", mincnt=1)
        axis.scatter(observed.loc[profile, "defense_axis"], observed.loc[profile, "epithelial_fate_axis"], color=PALETTE[profile], s=28, edgecolor="white", linewidth=0.5)
        axis.axhline(0, color="#D0D0D0", lw=0.5)
        axis.axvline(0, color="#D0D0D0", lw=0.5)
        axis.set_title(label)
        axis.set_xlabel("Defense")
        axis.set_ylabel("Fate")
        sns.despine(ax=axis)
    axes.flat[-1].axis("off")
    save(fig, "Supplementary_Figure_S6_axis_bootstrap_densities")

    null = pd.read_csv(TABLES / "GSE288952_KROX20_AXIS_PERMUTATION_NULL_V3_2026-09-01.tsv", sep="\t")
    tests = pd.read_csv(TABLES / "GSE288952_KROX20_AXIS_PERMUTATION_SUMMARY_V3_2026-09-01.tsv", sep="\t").set_index("metric")
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.45), constrained_layout=True)
    for axis, metric, title in zip(axes, ["joint_energy", "defense_energy", "fate_energy"], ["Joint trajectory", "Defense trajectory", "Fate trajectory"]):
        axis.hist(null[metric], bins=35, color="#B8CDE0", edgecolor="white", linewidth=0.25)
        observed_value = tests.loc[metric, "observed_statistic"]
        axis.axvline(observed_value, color=COLORS["red"], lw=1.3)
        axis.set_title(f"{title}\nexact P={tests.loc[metric, 'exact_pvalue']:.3f}")
        axis.set_xlabel("Permutation energy")
        axis.set_ylabel("Count")
        sns.despine(ax=axis)
    save(fig, "Supplementary_Figure_S7_KROX20_exact_nulls")


def figure7_conceptual_reframed() -> None:
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    fig, axis = plt.subplots(figsize=(7.2, 5.9))
    axis.set_xlim(0, 1)
    axis.set_ylim(0, 1)
    axis.axis("off")

    def box(x: float, y: float, width: float, height: float, text: str, face: str, edge: str, size: float = 6.4, weight: str = "normal") -> None:
        patch = FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.010,rounding_size=0.014",
            linewidth=0.9,
            edgecolor=edge,
            facecolor=face,
        )
        axis.add_patch(patch)
        axis.text(x + width / 2, y + height / 2, text, ha="center", va="center", fontsize=size, fontweight=weight)

    def arrow(x1: float, y1: float, x2: float, y2: float, color: str = "#6A6A6A") -> None:
        axis.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=9, linewidth=0.9, color=color))

    axis.text(0.50, 0.965, "Etiology-resolved defense–epithelial fate coupling", ha="center", va="top", fontsize=10.2, fontweight="bold")

    etiologies = [
        ("Aging", 0.035),
        ("Awat2 loss", 0.225),
        ("Hsd3b6 loss", 0.415),
        ("UVB", 0.605),
        ("Clinical MGD", 0.795),
    ]
    for label, x in etiologies:
        box(x, 0.835, 0.17, 0.072, label, "#F5F5F5", "#7A7A7A", size=6.1, weight="bold")
        arrow(x + 0.085, 0.835, 0.50, 0.755)

    box(
        0.235,
        0.665,
        0.53,
        0.090,
        "Frozen 30-term / 8-class response geometry\nno raw cross-dataset expression pooling",
        "#EAF1F8",
        COLORS["blue"],
        size=6.7,
        weight="bold",
    )

    arrow(0.50, 0.665, 0.50, 0.605)
    box(0.035, 0.475, 0.285, 0.125, "Directional innate recurrence\nobserved: 5/5 families\nterm bootstrap: 75.3% (<80% gate)", "#FCECEC", COLORS["red"], size=6.1)
    box(0.357, 0.475, 0.285, 0.125, "Stable etiologic heterogeneity\nbranch gate: 99.8%\n2D occupancy: 86.2%", "#FFF2E8", COLORS["orange"], size=6.1)
    box(0.679, 0.475, 0.285, 0.125, "Full-profile structure\nPC1 + PC2: 84.8% variance\nfamily fingerprints remain distinct", "#F1ECF8", COLORS["purple"], size=6.1)

    for x in [0.1775, 0.50, 0.8215]:
        arrow(x, 0.475, x, 0.415)

    box(0.035, 0.265, 0.285, 0.145, "KROX20 human epithelial time course\n18 → 42 → 66 h trajectory\njoint exact P=0.010\ndefense–fate ρ=0.907", "#EEE8F8", COLORS["purple"], size=6.0, weight="bold")
    box(0.357, 0.265, 0.285, 0.145, "UVB orthogonal phenotype\nceramide and cholesterol-related ↑\ndiester-II ↓\nselective lipid redistribution", "#E9F5EF", COLORS["green"], size=6.0)
    box(0.679, 0.265, 0.285, 0.145, "Clinical age/sex-adjusted signal\nIFN, lipid and oxidative terms enriched\nbroad sample axes not shifted", "#EAF1F8", COLORS["blue"], size=6.0)

    for x in [0.1775, 0.50, 0.8215]:
        arrow(x, 0.265, 0.50, 0.195)

    box(
        0.185,
        0.105,
        0.63,
        0.085,
        "MGD is better represented as etiology-dependent program coupling\nthan as a universal fixed inflammatory core",
        "#F6F6F6",
        "#333333",
        size=6.1,
        weight="bold",
    )
    axis.text(0.50, 0.047, "Boundaries: pooled-library designs • one Awat2-KO pool • dependent UVB transcriptomes • no new causal experiment", ha="center", va="center", fontsize=5.7, color="#4D4D4D")
    save(fig, "Figure_enriched_7_conceptual_model")


def main() -> None:
    setup()
    figure3_topology_enriched()
    figure5_krox20_enriched()
    figure6_regulatory_clinical_enriched()
    figure7_conceptual_reframed()
    supplementary_figures()
    print(FIGURES)


if __name__ == "__main__":
    main()
