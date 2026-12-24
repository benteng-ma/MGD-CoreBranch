from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from PIL import Image, ImageDraw

import make_upgrade_figures as base


import os
ROOT = Path(os.environ["MGD_LEGACY_ROOT"])
MGD = ROOT / "15_MGD_CoreBranch_BiologyDirect"
UPGRADE = MGD / "02_analysis" / "pure_comp_upgrade_2026-08-31"
FIGURES = UPGRADE / "results" / "figures_dense_v2"
FIGURES.mkdir(parents=True, exist_ok=True)
OLD_FIGURES = MGD / "02_analysis" / "final_previews" / "source_figure_pngs"
OLD_WORKBOOK = (
    MGD
    / "03_final_package"
    / "MGD_CoreBranch_BiologyDirect_v1.1.0_INITIAL_SUBMISSION_READY_v4"
    / "Additional_file_3.xlsx"
)


COLORS = base.COLORS
CLASS_ORDER = base.CLASS_ORDER
CLASS_LABEL = base.CLASS_LABEL


def setup() -> None:
    base.setup()
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.2,
            "axes.titlesize": 8,
            "axes.labelsize": 7.5,
            "xtick.labelsize": 6.5,
            "ytick.labelsize": 6.5,
            "legend.fontsize": 6.3,
        }
    )


def panel_label(axis, label: str, x: float = -0.15, y: float = 1.08) -> None:
    axis.text(x, y, label, transform=axis.transAxes, fontsize=10, fontweight="bold", va="top")


def save(fig: plt.Figure, stem: str) -> None:
    png_path = FIGURES / f"{stem}.png"
    tiff_path = FIGURES / f"{stem}.tiff"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(
        tiff_path,
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)
    with Image.open(tiff_path) as image:
        image.convert("RGB").save(
            tiff_path, format="TIFF", compression="tiff_lzw", dpi=(600, 600)
        )


def _crop_fraction(image: Image.Image, box: tuple[float, float, float, float]) -> Image.Image:
    width, height = image.size
    left, top, right, bottom = box
    return image.crop(
        (
            int(left * width),
            int(top * height),
            int(right * width),
            int(bottom * height),
        )
    )


def figure1_aging_recomposed() -> None:
    source = Image.open(OLD_FIGURES / "Figure_1.png").convert("RGB")
    draw = ImageDraw.Draw(source)
    draw.rectangle((0, 1450, 430, 2050), fill="white")
    draw.rectangle((1900, 1450, 2580, 2400), fill="white")
    crops = [
        _crop_fraction(source, (0.035, 0.055, 0.505, 0.405)),
        _crop_fraction(source, (0.515, 0.055, 0.985, 0.405)),
        _crop_fraction(source, (0.035, 0.445, 0.490, 0.985)),
        _crop_fraction(source, (0.630, 0.445, 0.985, 0.930)),
    ]
    fig = plt.figure(figsize=(7.2, 6.25), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=[0.88, 1.12], width_ratios=[1.05, 0.95])
    for index, (crop, label) in enumerate(zip(crops, "ABCD")):
        axis = fig.add_subplot(grid[index // 2, index % 2])
        axis.imshow(crop)
        axis.axis("off")
        panel_label(axis, label, x=-0.03, y=1.02)
    save(fig, "Figure_dense_1_aging_programs")


def figure2_genetic_source_branches() -> None:
    composition = pd.read_excel(OLD_WORKBOOK, sheet_name="Awat2_state_composition")
    defense = pd.read_excel(OLD_WORKBOOK, sheet_name="Awat2_state_defense")
    h_up = pd.read_excel(OLD_WORKBOOK, sheet_name="Hsd3b6_FDR_UP")
    h_down = pd.read_excel(OLD_WORKBOOK, sheet_name="Hsd3b6_FDR_DOWN")
    overlap = pd.read_excel(OLD_WORKBOOK, sheet_name="CrossModel_overlap")
    wtref = pd.read_excel(OLD_WORKBOOK, sheet_name="Awat2_WTref_GSEA_summary")

    state_order = composition["State"].tolist()
    short_state = [
        "Basal duct",
        "Differentiated duct",
        "Defense/stress duct",
        "Cycling MG",
        "Early meibocyte",
        "Lipogenic meibocyte",
    ]

    fig = plt.figure(figsize=(7.2, 7.1), constrained_layout=True)
    outer = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], width_ratios=[1.0, 1.0])

    ax_a = fig.add_subplot(outer[0, 0])
    y = np.arange(len(composition))
    wt_cols = ["WT1_pct", "WT2_pct", "WT3_pct"]
    wt_colors = ["#93B7D1", "#5F94BB", "#2C6EAA"]
    for col, color in zip(wt_cols, wt_colors):
        ax_a.scatter(composition[col], y, s=20, color=color, alpha=0.9)
    ax_a.scatter(composition["KO_pct"], y, s=42, marker="D", color=COLORS["red"])
    for i, row in composition.iterrows():
        low = min(row[c] for c in wt_cols)
        high = max(row[c] for c in wt_cols)
        ax_a.plot([low, high], [i, i], color="#AEB8C2", lw=2.0, zorder=0)
        ax_a.text(
            max(high, row["KO_pct"]) + 0.8,
            i,
            f"{row['KO_minus_WT3_pp']:+.1f} pp",
            va="center",
            fontsize=5.8,
        )
    ax_a.set_yticks(y, short_state)
    ax_a.set_xlabel("Within-library epithelial-state fraction (%)")
    ax_a.set_ylim(len(y) - 0.5, -0.5)
    sns.despine(ax=ax_a)
    panel_label(ax_a, "A")

    ax_b = fig.add_subplot(outer[0, 1])
    matrix = defense.pivot(index="State", columns="Gene", values="log2FC_KO_vs_WT3").reindex(state_order)
    mask = defense.pivot(index="State", columns="Gene", values="KO_CPM_above_all_3_WT").reindex(state_order)
    matrix = matrix[["Cxcl5", "Ifitm1", "Il1rn", "Lcn2"]]
    mask = mask[matrix.columns]
    annotations = np.empty(matrix.shape, dtype=object)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            annotations[i, j] = f"{matrix.iloc[i, j]:.2f}{'*' if bool(mask.iloc[i, j]) else ''}"
    sns.heatmap(
        matrix,
        ax=ax_b,
        cmap=sns.diverging_palette(240, 15, as_cmap=True),
        center=0,
        vmin=-1,
        vmax=4.5,
        annot=annotations,
        fmt="",
        annot_kws={"fontsize": 6},
        cbar_kws={"label": "log2 fold change, KO vs WT3", "shrink": 0.72},
        linewidths=0.45,
        linecolor="white",
    )
    ax_b.set_yticklabels(short_state, rotation=0)
    ax_b.set_xlabel("")
    ax_b.set_ylabel("")
    ax_b.text(0, 1.02, "* KO CPM exceeded all three WT pools", transform=ax_b.transAxes, fontsize=5.8)
    panel_label(ax_b, "B")

    lower = outer[1, :].subgridspec(1, 3, width_ratios=[1.05, 0.9, 0.92])
    ax_c = fig.add_subplot(lower[0, 0])
    selected_up = h_up.sort_values("adj_pvalue").head(8).copy()
    selected_down = h_down.sort_values("adj_pvalue").head(8).copy()
    selected = pd.concat([selected_down, selected_up], ignore_index=True).sort_values("log2FoldChange")
    colors = [COLORS["blue"] if value < 0 else COLORS["red"] for value in selected["log2FoldChange"]]
    y2 = np.arange(len(selected))
    ax_c.hlines(y2, 0, selected["log2FoldChange"], color=colors, lw=1.2)
    ax_c.scatter(selected["log2FoldChange"], y2, color=colors, s=24)
    ax_c.axvline(0, color="#888888", lw=0.8)
    ax_c.set_yticks(y2, selected["Gene"])
    ax_c.set_xlabel("Hsd3b6-KO log2 fold change")
    ax_c.set_title("38 FDR-significant genes: 18 up, 20 down", pad=4)
    sns.despine(ax=ax_c, left=True)
    panel_label(ax_c, "C")

    ax_d = fig.add_subplot(lower[0, 1])
    overlap = overlap.sort_values("Hsd3b6_log2FC")
    support = overlap["Awat2_KO_above_all_WT"].astype(bool)
    colors = np.where(support, COLORS["red"], "#B9B9B9")
    y3 = np.arange(len(overlap))
    ax_d.barh(y3, overlap["Hsd3b6_log2FC"], color=colors)
    ax_d.set_yticks(y3, overlap["Gene"])
    ax_d.set_xlabel("Hsd3b6-KO log2 fold change")
    ax_d.text(
        0.02,
        1.02,
        "Red: also KO > all 3 WT in Awat2 (6/9)\nOR=5.90; one-sided Fisher P=0.0107",
        transform=ax_d.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.7,
    )
    sns.despine(ax=ax_d)
    panel_label(ax_d, "D")

    ax_e = fig.add_subplot(lower[0, 2])
    comparisons = ["KO vs WT1", "KO vs WT2", "KO vs WT3", "KO vs WT mean", "WT3 vs WT1", "WT3 vs WT2"]
    pathways = ["Type II interferon", "Response to cytokine", "Defense response to virus"]
    status = wtref.pivot(index="Comparison", columns="Pathway", values="10-run stability").reindex(comparisons)[pathways]
    code = status.applymap(lambda value: 1 if "positive" in str(value) else (-1 if "negative" in str(value) else 0))
    sns.heatmap(
        code,
        ax=ax_e,
        cmap=sns.color_palette([COLORS["blue"], "#F0F0F0", COLORS["red"]], as_cmap=True),
        center=0,
        vmin=-1,
        vmax=1,
        cbar=False,
        annot=status.applymap(
            lambda value: "Stable +" if "positive" in str(value) else ("Stable -" if "negative" in str(value) else "Not stable")
        ),
        fmt="",
        annot_kws={"fontsize": 5.2},
        linewidths=0.6,
        linecolor="white",
    )
    ax_e.set_xticklabels(["Type II IFN", "Cytokine", "Antiviral"], rotation=35, ha="right")
    ax_e.set_yticklabels(comparisons, rotation=0)
    ax_e.set_xlabel("")
    ax_e.set_ylabel("")
    ax_e.set_title("Awat2 WT-reference sensitivity", pad=4)
    panel_label(ax_e, "E")

    save(fig, "Figure_dense_2_genetic_source_branches")


def figure6_regulatory_clinical() -> None:
    coordinates = pd.read_csv(base.TABLES / "MGD_DUAL_AXIS_COORDINATES_2026-08-31.tsv", sep="\t")
    regulators = coordinates[coordinates["profile_role"] == "regulatory_projection"].copy()
    components = regulators.set_index("profile_label")[
        [
            "innate_component_z",
            "interferon_component_z",
            "lipid_component_z",
            "barrier_component_z",
            "secretion_component_z",
            "mitochondrial_component_z",
        ]
    ]
    spatial = pd.read_csv(base.SPATIAL, sep="\t")
    spatial_focus = spatial[
        spatial["anatomical_marker_program"].isin(["lipogenic_meibocyte", "ductal_epithelial", "immune_lineage"])
    ].copy()
    spatial_matrix = spatial_focus.pivot(
        index="anatomical_marker_program", columns="module_class", values="spearman_rho"
    ).reindex(["lipogenic_meibocyte", "ductal_epithelial", "immune_lineage"])
    spatial_matrix = spatial_matrix[[column for column in CLASS_ORDER if column in spatial_matrix.columns]]
    clinical = pd.read_excel(OLD_WORKBOOK, sheet_name="Human_module_scores")
    clinical_gsea = pd.read_excel(OLD_WORKBOOK, sheet_name="GSEA_main")
    clinical_gsea = clinical_gsea[clinical_gsea["Dataset"] == "Human MGD"].copy()

    fig = plt.figure(figsize=(7.2, 7.0), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, width_ratios=[0.95, 1.35], height_ratios=[1.0, 1.05])

    ax_a = fig.add_subplot(grid[0, 0])
    ax_a.axhline(0, color="#C8C8C8", lw=0.8)
    ax_a.axvline(0, color="#C8C8C8", lw=0.8)
    for _, row in regulators.iterrows():
        label = row["profile_label"].replace("_", " ")
        color = COLORS["purple"] if "KROX20" in label else COLORS["green"]
        ax_a.scatter(row["defense_axis"], row["epithelial_fate_axis"], s=40, color=color, edgecolor="white", linewidth=0.5)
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
        cbar_kws={"label": "Within-profile z", "shrink": 0.72},
        linewidths=0.35,
        linecolor="white",
    )
    ax_b.set_xticklabels(["Innate", "IFN", "Lipid", "Barrier", "Secretion", "Mito"], rotation=35, ha="right")
    ax_b.set_yticklabels([label.get_text().replace("_", " ") for label in ax_b.get_yticklabels()], rotation=0)
    ax_b.set_xlabel("")
    ax_b.set_ylabel("")
    panel_label(ax_b, "B")

    ax_c = fig.add_subplot(grid[1, 0])
    sns.heatmap(
        spatial_matrix,
        ax=ax_c,
        cmap=sns.diverging_palette(240, 15, as_cmap=True),
        center=0,
        vmin=-0.8,
        vmax=0.8,
        cbar_kws={"label": "Spearman rho", "shrink": 0.70},
        annot=True,
        fmt=".2f",
        annot_kws={"fontsize": 5.6},
        linewidths=0.35,
        linecolor="white",
    )
    ax_c.set_xticklabels([CLASS_LABEL[x] for x in spatial_matrix.columns], rotation=35, ha="right")
    ax_c.set_yticklabels(["Lipogenic meibocyte", "Ductal epithelium", "Immune lineage"], rotation=0)
    ax_c.set_xlabel("")
    ax_c.set_ylabel("")
    panel_label(ax_c, "C")

    nested = grid[1, 1].subgridspec(2, 1, height_ratios=[1.15, 0.85], hspace=0.42)
    ax_d1 = fig.add_subplot(nested[0, 0])
    rng = np.random.default_rng(20260831)
    for position, group in enumerate(["Normal", "MGD"]):
        values = clinical.loc[clinical["Group"] == group, "DefenseScore"].to_numpy()
        jitter = rng.uniform(-0.08, 0.08, size=len(values))
        color = COLORS["blue"] if group == "Normal" else COLORS["orange"]
        ax_d1.scatter(position + jitter, values, s=24, color=color, alpha=0.95)
        ax_d1.hlines(values.mean(), position - 0.23, position + 0.23, color="#333333", lw=1.3)
    ax_d1.axhline(0, color="#BFBFBF", lw=0.8)
    ax_d1.set_xticks([0, 1], ["Normal", "MGD"])
    ax_d1.tick_params(axis="x", labelsize=5.8)
    ax_d1.set_ylabel("Fixed defense score")
    ax_d1.text(0.02, 0.98, "n=6/group\nAdjusted P=0.592", transform=ax_d1.transAxes, va="top", fontsize=5.6)
    sns.despine(ax=ax_d1)
    panel_label(ax_d1, "D", x=-0.28, y=1.08)

    ax_d2 = fig.add_subplot(nested[1, 0])
    labels = ["Type II IFN", "Cytokine"]
    values = clinical_gsea["NES"].to_numpy()
    qvalues = clinical_gsea["FDR_q"].to_numpy()
    y4 = np.arange(len(values))
    colors = [COLORS["purple"] if q < 0.05 else COLORS["gray"] for q in qvalues]
    ax_d2.hlines(y4, 0, values, color=colors, lw=1.5)
    ax_d2.scatter(values, y4, color=colors, s=35)
    for i, (value, qvalue) in enumerate(zip(values, qvalues)):
        ax_d2.text(value + 0.05, i, f"q={qvalue:.3g}", va="center", fontsize=5.8)
    ax_d2.set_yticks(y4, labels)
    ax_d2.set_xlabel("NES in human MGD")
    ax_d2.set_xlim(0, max(values) + 0.35)
    ax_d2.set_ylim(len(values) - 0.5, -0.5)
    sns.despine(ax=ax_d2, left=True)

    save(fig, "Figure_dense_6_regulatory_clinical")


def figure7_conceptual_model_clean() -> None:
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    fig, ax = plt.subplots(figsize=(7.2, 5.7))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    def box(x, y, width, height, text, facecolor, edgecolor, fontsize=6.5, weight="normal"):
        patch = FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.012,rounding_size=0.015",
            linewidth=0.9,
            edgecolor=edgecolor,
            facecolor=facecolor,
        )
        ax.add_patch(patch)
        ax.text(
            x + width / 2,
            y + height / 2,
            text,
            ha="center",
            va="center",
            fontsize=fontsize,
            fontweight=weight,
            linespacing=1.25,
        )
        return patch

    def arrow(start, end, color="#6A6A6A", style="-|>", width=0.8, mutation=9):
        ax.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle=style,
                mutation_scale=mutation,
                linewidth=width,
                color=color,
                connectionstyle="arc3,rad=0",
            )
        )

    top_labels = ["Aging", "Awat2 loss", "Hsd3b6 loss", "UVB", "Clinical MGD"]
    top_x = [0.025, 0.22, 0.415, 0.61, 0.805]
    for x, label in zip(top_x, top_labels):
        box(x, 0.89, 0.17, 0.065, label, "#F3F3F3", "#777777", fontsize=6.4, weight="bold")

    box(
        0.055,
        0.64,
        0.385,
        0.145,
        "RECURRENT DEFENSE DIRECTION\nInnate / cytokine / interferon\n5 of 5 etiologic families; bootstrap pass 80.8%",
        "#EAF2FB",
        COLORS["blue"],
        fontsize=6.2,
        weight="bold",
    )
    box(
        0.56,
        0.64,
        0.385,
        0.145,
        "CONTEXT-DEPENDENT EPITHELIAL FATE\nLipid • secretion/ER • barrier • mitochondria\nBranch bootstrap pass 99.8%",
        "#FCEFE8",
        COLORS["orange"],
        fontsize=6.2,
        weight="bold",
    )

    # A shared etiologic input rail avoids implying one-to-one mappings or creating crossing arrows.
    ax.plot([0.11, 0.89], [0.835, 0.835], color="#888888", lw=0.75)
    for x in [0.11, 0.305, 0.50, 0.695, 0.89]:
        arrow((x, 0.89), (x, 0.837), color="#888888", width=0.65, mutation=6)
    arrow((0.25, 0.835), (0.25, 0.79), color=COLORS["blue"], width=0.8, mutation=7)
    arrow((0.75, 0.835), (0.75, 0.79), color=COLORS["orange"], width=0.8, mutation=7)

    arrow((0.45, 0.712), (0.55, 0.712), color=COLORS["purple"], style="<->", width=1.0, mutation=9)
    ax.text(0.50, 0.754, "coupling", ha="center", va="center", fontsize=6.0, color=COLORS["purple"])

    box(
        0.035,
        0.395,
        0.28,
        0.125,
        "KROX20 time course\nEarly defense → later\ndifferentiation / ER-remodeling",
        "#F4EEFA",
        COLORS["purple"],
        fontsize=6.1,
    )
    box(
        0.36,
        0.395,
        0.28,
        0.125,
        "Independent modifiers\nGLI2 • androgen •\nmineralocorticoid receptor",
        "#EDF6ED",
        COLORS["green"],
        fontsize=6.1,
    )
    box(
        0.685,
        0.395,
        0.28,
        0.125,
        "UVB orthogonal phenotype\nTranscript–lipid coupling and\nacyl-chain remodeling",
        "#FFF7E4",
        "#C39120",
        fontsize=6.1,
    )
    arrow((0.25, 0.635), (0.175, 0.525), color=COLORS["purple"])
    arrow((0.50, 0.635), (0.50, 0.525), color=COLORS["green"])
    arrow((0.75, 0.635), (0.825, 0.525), color="#C39120")

    box(
        0.07,
        0.18,
        0.86,
        0.125,
        "CORE–BRANCH INTERPRETATION\nRepeated defense-associated transcription across etiologies; epithelial-state, secretory,\nbarrier, mitochondrial and lipid remodeling varies by context. The framework organizes\nheterogeneity; it does not define one invariant signature.",
        "#F6F6F6",
        "#4D4D4D",
        fontsize=5.8,
        weight="bold",
    )
    for x in [0.175, 0.50, 0.825]:
        arrow((x, 0.39), (x, 0.31), color="#777777", mutation=7)

    box(
        0.07,
        0.035,
        0.86,
        0.085,
        "Evidence boundary: pooled Awat2 directionality, non-equivalent platforms and tissues, observational spatial association,\nand no causal or diagnostic claim from public-data integration alone.",
        "#FFF2F1",
        "#B75C55",
        fontsize=6.0,
    )
    arrow((0.50, 0.175), (0.50, 0.125), color="#B75C55", mutation=7)

    save(fig, "Figure_dense_7_conceptual_model")


def main() -> None:
    setup()
    figure1_aging_recomposed()
    figure2_genetic_source_branches()
    figure6_regulatory_clinical()
    figure7_conceptual_model_clean()
    for path in sorted(FIGURES.glob("Figure_dense_*")):
        print(path)


if __name__ == "__main__":
    main()
