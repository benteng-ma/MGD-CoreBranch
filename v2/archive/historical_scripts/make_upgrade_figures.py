from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import seaborn as sns
from PIL import Image


import os
ROOT = Path(os.environ["MGD_LEGACY_ROOT"])
UPGRADE = ROOT / "15_MGD_CoreBranch_BiologyDirect" / "02_analysis" / "pure_comp_upgrade_2026-08-31"
TABLES = UPGRADE / "results" / "tables"
FIGURES = UPGRADE / "results" / "figures"
FIGURES.mkdir(parents=True, exist_ok=True)
PHASE = ROOT / "00_Cross_Project_Integration" / "osfu_redesign_preflight_2026-08-25" / "phase0_5"
C2 = PHASE / "results" / "tables" / "pure_comp_c2" / "C2_CONTRAST_CLASS_EFFECTS_2026-08-27.tsv"
EXISTING = PHASE / "results" / "tables" / "module_prerank_extended" / "FROZEN_MODULE_PRERANK_RESULTS_2026-08-25.tsv"
SPATIAL = PHASE / "results" / "tables" / "pure_comp_c4" / "C4_MG_SPATIAL_CLASS_MARKER_CORRELATIONS_2026-08-27.tsv"

COLORS = {
    "blue": "#2C6EAA",
    "orange": "#E07A3F",
    "green": "#3A9679",
    "purple": "#7B61A8",
    "gray": "#7A7A7A",
    "red": "#C84A4A",
}
CLASS_ORDER = [
    "innate_neuroimmune",
    "interferon_positive_control",
    "adaptive_immune",
    "lipid_metabolism",
    "secretion_proteostasis_ER",
    "epithelial_barrier_wound",
    "mitochondrial_oxidative",
]
CLASS_LABEL = {
    "innate_neuroimmune": "Innate",
    "interferon_positive_control": "IFN",
    "adaptive_immune": "Adaptive",
    "lipid_metabolism": "Lipid",
    "secretion_proteostasis_ER": "Secretion/ER",
    "epithelial_barrier_wound": "Barrier/wound",
    "mitochondrial_oxidative": "Mito/ROS",
}


def setup() -> None:
    sns.set_theme(style="ticks", context="paper")
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7,
            "axes.titlesize": 8,
            "axes.labelsize": 7.5,
            "xtick.labelsize": 6.5,
            "ytick.labelsize": 6.5,
            "legend.fontsize": 6.5,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def panel_label(axis, label: str) -> None:
    axis.text(-0.16, 1.08, label, transform=axis.transAxes, fontsize=10, fontweight="bold", va="top")


def save(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIGURES / f"{stem}.png", dpi=300, bbox_inches="tight")
    tiff_path = FIGURES / f"{stem}.tiff"
    fig.savefig(
        tiff_path,
        dpi=600,
        bbox_inches="tight",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)
    # Journal production systems are more reliable with flattened RGB TIFFs
    # than with Matplotlib's default RGBA TIFF output.
    with Image.open(tiff_path) as image:
        rgb = image.convert("RGB")
        rgb.save(tiff_path, format="TIFF", compression="tiff_lzw", dpi=(600, 600))


def figure1_dual_axis() -> None:
    profiles = pd.read_csv(TABLES / "MGD_DUAL_AXIS_CLASS_PROFILES_2026-08-31.tsv", sep="\t")
    coordinates = pd.read_csv(TABLES / "MGD_DUAL_AXIS_COORDINATES_2026-08-31.tsv", sep="\t")
    bootstrap = pd.read_csv(TABLES / "MGD_DUAL_AXIS_TERM_BOOTSTRAP_SUMMARY_2026-08-31.tsv", sep="\t").iloc[0]
    loo = pd.read_csv(TABLES / "MGD_DUAL_AXIS_LEAVE_ONE_FAMILY_OUT_2026-08-31.tsv", sep="\t")
    primary = profiles[profiles["profile_role"] == "primary_MGD_etiology"]
    order = ["aging", "Awat2_loss", "Hsd3b6_loss", "UVB", "clinical_MGD"]
    matrix = primary.pivot(index="profile_label", columns="module_class", values="within_profile_z").reindex(order)[CLASS_ORDER]

    fig = plt.figure(figsize=(7.2, 6.3), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, width_ratios=[1.35, 1], height_ratios=[1.05, 1])
    ax_a = fig.add_subplot(grid[0, 0])
    sns.heatmap(
        matrix,
        ax=ax_a,
        cmap=sns.diverging_palette(240, 15, as_cmap=True),
        center=0,
        vmin=-2.2,
        vmax=2.2,
        cbar_kws={"label": "Within-profile z", "shrink": 0.72},
        linewidths=0.4,
        linecolor="white",
    )
    ax_a.set_xlabel("")
    ax_a.set_ylabel("")
    ax_a.set_xticklabels([CLASS_LABEL[x] for x in CLASS_ORDER], rotation=35, ha="right")
    ax_a.set_yticklabels(["Aging", "Awat2 loss", "Hsd3b6 loss", "UVB", "Clinical MGD"], rotation=0)
    panel_label(ax_a, "A")

    ax_b = fig.add_subplot(grid[0, 1])
    coord = coordinates[coordinates["profile_role"] == "primary_MGD_etiology"].set_index("profile_label").reindex(order)
    ax_b.axhline(0, color="#C8C8C8", lw=0.8)
    ax_b.axvline(0, color="#C8C8C8", lw=0.8)
    palette = [COLORS["gray"], COLORS["red"], COLORS["orange"], COLORS["purple"], COLORS["blue"]]
    for (label, row), color in zip(coord.iterrows(), palette):
        ax_b.scatter(row["defense_axis"], row["epithelial_fate_axis"], s=42, color=color, edgecolor="white", linewidth=0.6, zorder=3)
        ax_b.annotate(label.replace("_", " "), (row["defense_axis"], row["epithelial_fate_axis"]), xytext=(4, 3), textcoords="offset points", fontsize=6)
    ax_b.set_xlabel("Relative defense prominence")
    ax_b.set_ylabel("Relative epithelial-fate prominence")
    sns.despine(ax=ax_b)
    panel_label(ax_b, "B")

    ax_c = fig.add_subplot(grid[1, 0])
    labels = ["Defense\nrecurrence", "Branch\nheterogeneity", "2D\noccupancy", "Joint"]
    values = [
        bootstrap["recurrence_pass_fraction"],
        bootstrap["branch_pass_fraction"],
        bootstrap["occupancy_pass_fraction"],
        bootstrap["all_three_pass_fraction"],
    ]
    colors = [COLORS["blue"], COLORS["orange"], COLORS["green"], COLORS["gray"]]
    bars = ax_c.bar(np.arange(4), values, color=colors, width=0.68)
    ax_c.axhline(0.80, color="#333333", ls="--", lw=0.8)
    ax_c.text(3.45, 0.805, "80%", va="bottom", ha="right", fontsize=6)
    ax_c.set_ylim(0, 1.08)
    ax_c.set_ylabel("Bootstrap pass fraction")
    ax_c.set_xticks(np.arange(4), labels)
    for bar, value in zip(bars, values):
        ax_c.text(bar.get_x() + bar.get_width() / 2, value + 0.025, f"{100*value:.1f}%", ha="center", va="bottom", fontsize=6.2)
    sns.despine(ax=ax_c)
    panel_label(ax_c, "C")

    ax_d = fig.add_subplot(grid[1, 1])
    loo = loo.set_index("omitted_family").reindex(order)
    y = np.arange(len(loo))
    for i, (_, row) in enumerate(loo.iterrows()):
        ax_d.scatter(0, i, s=34, marker="o" if row["recurrence_pass"] else "x", color=COLORS["blue"])
        ax_d.scatter(1, i, s=34, marker="o" if row["branch_pass"] else "x", color=COLORS["orange"])
        ax_d.scatter(2, i, s=34, marker="o" if row["occupancy_pass"] else "x", color=COLORS["green"])
    ax_d.set_xlim(-0.5, 2.5)
    ax_d.set_ylim(len(loo) - 0.5, -0.5)
    ax_d.set_xticks([0, 1, 2], ["Defense", "Branch", "Occupancy"])
    ax_d.set_yticks(y, [x.replace("_", " ") for x in order])
    ax_d.set_xlabel("Gate after omitting one family")
    ax_d.grid(axis="x", color="#E8E8E8", lw=0.6)
    sns.despine(ax=ax_d, left=True)
    panel_label(ax_d, "D")
    save(fig, "Figure_upgrade_1_dual_axis_topology")


def figure2_krox20() -> None:
    panel = pd.read_csv(TABLES / "GSE288952_KROX20_PREEXISTING_PANEL_CONTRASTS_2026-08-31.tsv", sep="\t")
    core = pd.read_csv(TABLES / "GSE288952_KROX20_LOCKED_CORE_GENE_EFFECTS_2026-08-31.tsv", sep="\t")
    random = pd.read_csv(TABLES / "GSE288952_KROX20_CORE_MATCHED_RANDOM_PANEL_AUDIT_2026-08-31.tsv", sep="\t")
    gsea = pd.read_csv(TABLES / "GSE288952_KROX20_CLASS_TRAJECTORY_2026-08-31.tsv", sep="\t")
    effect_files = sorted((TABLES / "gene_effects").glob("GSE288952*.tsv"))
    effect = pd.concat([pd.read_csv(path, sep="\t") for path in effect_files], ignore_index=True)
    selected = ["AWAT2", "ELOVL3", "PPARG", "PLIN2", "FASN", "KRT5", "KRT14", "KRT1", "CXCL5", "CXCL1", "CXCL2", "CCL20", "IFITM1", "IFITM3", "IL1RN", "LCN2"]
    gene_matrix = effect[effect["gene"].isin(selected)].pivot(index="gene", columns="contrast", values="effect").reindex(selected)
    gene_matrix.columns = [x.replace("KROX20_vs_GFP_", "") for x in gene_matrix.columns]

    fig = plt.figure(figsize=(7.2, 7.0), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=[0.9, 1.25], width_ratios=[1, 1.25])
    ax_a = fig.add_subplot(grid[0, 0])
    marker = {"locked_inflammatory_defense_10": "o", "lipogenic_meibocyte_7": "s", "ductal_epithelial_5": "^"}
    color = {"locked_inflammatory_defense_10": COLORS["red"], "lipogenic_meibocyte_7": COLORS["orange"], "ductal_epithelial_5": COLORS["blue"]}
    label = {"locked_inflammatory_defense_10": "Defense-10", "lipogenic_meibocyte_7": "Lipogenic-7", "ductal_epithelial_5": "Ductal-5"}
    times = ["18H", "42H", "66H"]
    for name, block in panel.groupby("panel"):
        block = block.set_index("timepoint").reindex(times)
        ax_a.plot([18, 42, 66], block["mean_difference"], marker=marker[name], color=color[name], lw=1.4, ms=5, label=label[name])
    ax_a.axhline(0, color="#BEBEBE", lw=0.8)
    ax_a.set_xticks([18, 42, 66])
    ax_a.set_xlabel("Hours after vector exposure")
    ax_a.set_ylabel("KROX20 − GFP panel score")
    ax_a.legend(frameon=False, loc="best")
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
        cbar_kws={"label": "log2 fold change (clipped)", "shrink": 0.6},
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
    observed = random["observed_mean_log_fold_change"]
    mean = random["matched_random_mean"]
    sd = random["matched_random_sd"]
    ax_c.errorbar(x - 0.08, mean, yerr=sd, fmt="o", color=COLORS["gray"], capsize=3, label="Matched random mean ± SD")
    ax_c.scatter(x + 0.08, observed, color=COLORS["red"], marker="D", s=34, label="Defense-10 observed")
    ax_c.axhline(0, color="#BEBEBE", lw=0.8)
    ax_c.set_xticks(x, ["18 h", "42 h", "66 h"])
    ax_c.set_ylabel("Mean log2 fold change")
    for i, row in random.iterrows():
        ax_c.text(i, -1.20, f"P={row['empirical_two_sided_pvalue']:.3g}", ha="center", va="top", fontsize=6)
    ax_c.set_ylim(-1.34, 1.02)
    ax_c.legend(frameon=False, loc="upper left")
    sns.despine(ax=ax_c)
    panel_label(ax_c, "C")
    save(fig, "Figure_upgrade_2_KROX20_trajectory")


def figure3_uvb_multiomics() -> None:
    c2 = pd.read_csv(C2, sep="\t")
    uvb = c2[(c2["dataset"] == "GSE291177") & (c2["contrast"] == "UVB_vs_control_in_WT")].set_index("module_class").reindex(CLASS_ORDER)
    lipid = pd.read_csv(TABLES / "GSE277020_UVB_LIPID_CLASS_SUMMARY_2026-08-31.tsv", sep="\t").sort_values("median_log2_UVB_to_control_ratio")
    existing = pd.read_csv(EXISTING, sep="\t")
    mr = existing[(existing["dataset"] == "GSE291177") & (existing["contrast"] == "transgene_by_UVB_interaction")].copy()
    mr["NES"] = pd.to_numeric(mr["NES"], errors="coerce")
    mr = mr.groupby("module_class", as_index=False)["NES"].median().set_index("module_class").reindex(CLASS_ORDER)

    fig = plt.figure(figsize=(7.2, 5.75), constrained_layout=True)
    grid = fig.add_gridspec(3, 2, height_ratios=[1, 1, .06])
    ax_a = fig.add_subplot(grid[0, 0])
    colors = [COLORS["orange"] if x > 0 else COLORS["blue"] for x in uvb["median_NES"]]
    ax_a.barh(np.arange(len(uvb)), uvb["median_NES"], color=colors)
    ax_a.axvline(0, color="#888888", lw=0.8)
    ax_a.set_yticks(np.arange(len(uvb)), [CLASS_LABEL[x] for x in uvb.index])
    ax_a.invert_yaxis()
    ax_a.set_xlabel("Median NES, UVB vs control")
    sns.despine(ax=ax_a)
    panel_label(ax_a, "A")

    ax_b = fig.add_subplot(grid[0, 1])
    colors = [COLORS["blue"] if x < 0 else COLORS["orange"] for x in lipid["median_log2_UVB_to_control_ratio"]]
    ax_b.barh(np.arange(len(lipid)), lipid["median_log2_UVB_to_control_ratio"], color=colors)
    ax_b.axvline(0, color="#888888", lw=0.8)
    ax_b.set_yticks(np.arange(len(lipid)), lipid["lipid_class"])
    ax_b.set_xlabel("Median log2 UVB/control abundance")
    sns.despine(ax=ax_b)
    panel_label(ax_b, "B")

    ax_c = fig.add_subplot(grid[1, 0])
    y = np.arange(len(lipid))
    ax_c.barh(y, lipid["positive_species_count"], color=COLORS["orange"], label="Increased")
    ax_c.barh(y, -lipid["negative_species_count"], color=COLORS["blue"], label="Decreased")
    ax_c.axvline(0, color="#777777", lw=0.8)
    ax_c.set_yticks(y, lipid["lipid_class"])
    ax_c.set_xlabel("Number of lipid species")
    sns.despine(ax=ax_c)
    panel_label(ax_c, "C")

    ax_d = fig.add_subplot(grid[1, 1])
    colors = [COLORS["orange"] if x > 0 else COLORS["blue"] for x in mr["NES"]]
    ax_d.barh(np.arange(len(mr)), mr["NES"], color=colors)
    ax_d.axvline(0, color="#888888", lw=0.8)
    ax_d.set_yticks(np.arange(len(mr)), [CLASS_LABEL[x] for x in mr.index])
    ax_d.invert_yaxis()
    ax_d.set_xlabel("Median NES, MR × UVB interaction")
    sns.despine(ax=ax_d)
    panel_label(ax_d, "D")
    legend_ax = fig.add_subplot(grid[2, :])
    legend_ax.axis("off")
    legend_ax.legend(
        handles=[
            Patch(facecolor=COLORS["orange"], label="Positive / increased"),
            Patch(facecolor=COLORS["blue"], label="Negative / decreased"),
        ],
        frameon=False,
        ncol=2,
        loc="center",
    )
    save(fig, "Figure_upgrade_3_UVB_multiomics")


def figure4_regulatory_localization() -> None:
    coordinates = pd.read_csv(TABLES / "MGD_DUAL_AXIS_COORDINATES_2026-08-31.tsv", sep="\t")
    regulators = coordinates[coordinates["profile_role"] == "regulatory_projection"].copy()
    components = regulators.set_index("profile_label")[["innate_component_z", "interferon_component_z", "lipid_component_z", "barrier_component_z", "secretion_component_z", "mitochondrial_component_z"]]
    spatial = pd.read_csv(SPATIAL, sep="\t")
    spatial_focus = spatial[spatial["anatomical_marker_program"].isin(["lipogenic_meibocyte", "ductal_epithelial", "immune_lineage"])].copy()
    spatial_matrix = spatial_focus.pivot(index="anatomical_marker_program", columns="module_class", values="spearman_rho").reindex(["lipogenic_meibocyte", "ductal_epithelial", "immune_lineage"])
    spatial_matrix = spatial_matrix[[c for c in CLASS_ORDER if c in spatial_matrix.columns]]

    fig = plt.figure(figsize=(7.2, 5.6), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.3])
    ax_a = fig.add_subplot(grid[:, 0])
    ax_a.axhline(0, color="#C8C8C8", lw=0.8)
    ax_a.axvline(0, color="#C8C8C8", lw=0.8)
    for i, row in regulators.iterrows():
        label = row["profile_label"].replace("_", " ")
        color = COLORS["purple"] if "KROX20" in label else COLORS["green"]
        ax_a.scatter(row["defense_axis"], row["epithelial_fate_axis"], s=38, color=color, edgecolor="white", linewidth=0.5)
        ax_a.annotate(label, (row["defense_axis"], row["epithelial_fate_axis"]), xytext=(4, 3), textcoords="offset points", fontsize=5.8)
    ax_a.set_xlabel("Relative defense prominence")
    ax_a.set_ylabel("Relative epithelial-fate prominence")
    sns.despine(ax=ax_a)
    panel_label(ax_a, "A")

    ax_b = fig.add_subplot(grid[0, 1])
    sns.heatmap(
        components,
        ax=ax_b,
        cmap=sns.diverging_palette(240, 15, as_cmap=True),
        center=0,
        vmin=-2.2,
        vmax=2.2,
        cbar_kws={"label": "Within-profile z", "shrink": 0.7},
        linewidths=0.35,
        linecolor="white",
    )
    ax_b.set_xticklabels(["Innate", "IFN", "Lipid", "Barrier", "Secretion", "Mito"], rotation=35, ha="right")
    ax_b.set_yticklabels([x.get_text().replace("_", " ") for x in ax_b.get_yticklabels()], rotation=0)
    ax_b.set_xlabel("")
    ax_b.set_ylabel("")
    panel_label(ax_b, "B")

    ax_c = fig.add_subplot(grid[1, 1])
    sns.heatmap(
        spatial_matrix,
        ax=ax_c,
        cmap=sns.diverging_palette(240, 15, as_cmap=True),
        center=0,
        vmin=-0.8,
        vmax=0.8,
        cbar_kws={"label": "Spearman ρ", "shrink": 0.7},
        annot=True,
        fmt=".2f",
        annot_kws={"fontsize": 5.5},
        linewidths=0.35,
        linecolor="white",
    )
    ax_c.set_xticklabels([CLASS_LABEL[x] for x in spatial_matrix.columns], rotation=35, ha="right")
    ax_c.set_yticklabels(["Lipogenic meibocyte", "Ductal epithelium", "Immune lineage"], rotation=0)
    ax_c.set_xlabel("")
    ax_c.set_ylabel("")
    panel_label(ax_c, "C")
    save(fig, "Figure_upgrade_4_regulatory_localization")


def figure5_conceptual_model() -> None:
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    fig, ax = plt.subplots(figsize=(7.2, 5.8))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    def box(x, y, w, h, text, face, edge, fontsize=7.2, weight="normal"):
        patch = FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.012,rounding_size=0.012",
            facecolor=face, edgecolor=edge, linewidth=1.0,
        )
        ax.add_patch(patch)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fontsize, fontweight=weight, wrap=True)
        return patch

    def arrow(x1, y1, x2, y2, color="#6B6B6B", style="-|>", lw=1.0, rad=0.0):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style, mutation_scale=10, lw=lw, color=color, connectionstyle=f"arc3,rad={rad}"))

    etiologies = [
        (0.05, "Aging"), (0.24, "Awat2 loss"), (0.43, "Hsd3b6 loss"), (0.62, "UVB"), (0.81, "Clinical MGD")
    ]
    for x, label in etiologies:
        box(x, 0.87, 0.14, 0.07, label, "#F4F5F7", "#8D99A6", fontsize=6.8, weight="bold")
        arrow(x + 0.07, 0.87, 0.36 if x < 0.5 else 0.64, 0.77)

    box(0.17, 0.64, 0.32, 0.13, "Recurrent innate-defense direction\n5/5 families; bootstrap 80.8%", "#FDE9E7", COLORS["red"], weight="bold")
    box(0.51, 0.64, 0.32, 0.13, "Context-dependent epithelial fate\nlipid • secretion/ER • barrier • mitochondria\nbranch bootstrap 99.8%", "#FFF0DF", COLORS["orange"], weight="bold")
    arrow(0.49, 0.705, 0.51, 0.705, color="#444444", style="<->", lw=1.3)
    ax.text(0.50, 0.795, "coupling", ha="center", va="bottom", fontsize=6.3)

    box(0.05, 0.42, 0.27, 0.13, "KROX20 trajectory\nearly defense suppression\n→ late lipogenic state\n+ ductal-state loss", "#EEE8F8", COLORS["purple"], fontsize=6.7)
    box(0.365, 0.42, 0.27, 0.13, "Independent modifiers\nGLI2 • MR×UVB • androgen\nseparate defense from fate", "#E5F3EE", COLORS["green"], fontsize=6.7)
    box(0.68, 0.42, 0.27, 0.13, "Orthogonal phenotype\nUVB: CER/CHOL ↑\nDE-II ↓", "#E7EFF8", COLORS["blue"], fontsize=6.7)
    arrow(0.33, 0.64, 0.19, 0.55, color=COLORS["red"])
    arrow(0.67, 0.64, 0.50, 0.55, color=COLORS["orange"])
    arrow(0.67, 0.64, 0.815, 0.55, color=COLORS["orange"])

    box(
        0.08, 0.18, 0.84, 0.14,
        "Interpretation: MGD identity is not a unique inflammatory gene list.\nIt emerges from recurrent defense activity coupled to an etiology- and regulator-dependent epithelial-fate state.",
        "#F6F6F6", "#555555", fontsize=7.6, weight="bold"
    )
    arrow(0.19, 0.42, 0.32, 0.32)
    arrow(0.50, 0.42, 0.50, 0.32)
    arrow(0.815, 0.42, 0.68, 0.32)

    box(
        0.08, 0.025, 0.84, 0.09,
        "Boundaries: Awat2 anchors the negative fate pole • GSE277020 and GSE291177 share WT libraries\nprocessed ChIP does not yield robust new direct targets • association, not causal hierarchy",
        "#FFFFFF", "#9B9B9B", fontsize=5.9
    )
    arrow(0.50, 0.18, 0.50, 0.115, color="#888888")
    save(fig, "Figure_upgrade_5_conceptual_model")


def main() -> None:
    setup()
    figure1_dual_axis()
    figure2_krox20()
    figure3_uvb_multiomics()
    figure4_regulatory_localization()
    figure5_conceptual_model()
    print("\n".join(str(path) for path in sorted(FIGURES.glob("Figure_upgrade_*"))))


if __name__ == "__main__":
    main()
