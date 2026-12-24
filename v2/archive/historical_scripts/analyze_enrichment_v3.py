from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial import ConvexHull
from sklearn.decomposition import PCA
from statsmodels.stats.multitest import multipletests


import os
ROOT = Path(os.environ["MGD_LEGACY_ROOT"])
MGD = ROOT / "15_MGD_CoreBranch_BiologyDirect"
UPGRADE = MGD / "02_analysis" / "pure_comp_upgrade_2026-08-31"
BASE_TABLES = UPGRADE / "results" / "tables"
TABLES = UPGRADE / "results" / "tables_v3"
TABLES.mkdir(parents=True, exist_ok=True)

PHASE = (
    ROOT
    / "00_Cross_Project_Integration"
    / "osfu_redesign_preflight_2026-08-25"
    / "phase0_5"
)
RAW = PHASE / "data" / "raw"
METADATA = PHASE / "metadata"
GMT = METADATA / "FROZEN_GENE_SETS_V1_2026-08-25.gmt"
INDEX = METADATA / "FROZEN_GENE_SET_INDEX_V1_2026-08-25.tsv"
META_LONG = METADATA / "SERIES_MATRIX_SAMPLE_METADATA_LONG_2026-08-25.tsv"

SEED = 20260831
DATE_TAG = "2026-09-01"
DEFENSE_CLASSES = [
    "innate_neuroimmune",
    "interferon_positive_control",
    "adaptive_immune",
]
FATE_CLASSES = [
    "lipid_metabolism",
    "epithelial_barrier_wound",
    "secretion_proteostasis_ER",
    "mitochondrial_oxidative",
]
PRIMARY = ["aging", "Awat2_loss", "Hsd3b6_loss", "UVB", "clinical_MGD"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def bh(values: np.ndarray) -> np.ndarray:
    output = np.full(len(values), np.nan)
    valid = np.isfinite(values)
    if valid.any():
        output[valid] = multipletests(values[valid], method="fdr_bh")[1]
    return output


def load_gmt() -> dict[str, list[str]]:
    output: dict[str, list[str]] = {}
    for line in GMT.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        output[parts[0]] = [gene.strip().upper() for gene in parts[2:] if gene.strip()]
    return output


def parse_series_expression(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.rstrip("\r\n") == "!series_matrix_table_begin":
                break
        return pd.read_csv(handle, sep="\t", comment="!", index_col=0)


def parse_platform_annotation(path: Path) -> pd.DataFrame:
    skip = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for index, line in enumerate(handle):
            if line.startswith("ID\t"):
                skip = index
                break
    return pd.read_csv(path, sep="\t", compression="gzip", skiprows=skip, dtype=str)


def collapse_expression(frame: pd.DataFrame, symbols: pd.Series) -> pd.DataFrame:
    work = frame.copy()
    work.index = symbols.fillna("").astype(str).str.strip().str.upper()
    work = work.loc[(work.index != "") & ~work.index.str.contains(r"///|;", regex=True)]
    return work.groupby(level=0, sort=True).mean()


def sample_titles(dataset: str) -> pd.Series:
    metadata = pd.read_csv(META_LONG, sep="\t", dtype=str)
    block = metadata[(metadata["dataset"] == dataset) & (metadata["field"] == "Sample_title")]
    return block.drop_duplicates("sample_geo_accession").set_index("sample_geo_accession")["value"]


def clinical_expression_and_design() -> tuple[pd.DataFrame, pd.DataFrame]:
    expression = parse_series_expression(RAW / "GSE17822" / "GSE17822_series_matrix.txt.gz")
    annotation = parse_platform_annotation(RAW / "platform_annotations" / "GPL6947.annot.gz")
    mapping = annotation.drop_duplicates("ID").set_index("ID")["Gene symbol"]
    symbols = expression.index.to_series().map(mapping)
    gene_expression = collapse_expression(np.log2(expression.astype(float) + 1), symbols)
    titles = sample_titles("GSE17822").reindex(gene_expression.columns)
    metadata_long = pd.read_csv(META_LONG, sep="\t", dtype=str)
    age_rows = metadata_long[
        (metadata_long["dataset"] == "GSE17822")
        & (metadata_long["field"] == "Sample_characteristics_ch1")
        & (metadata_long["field_occurrence"] == "2")
    ]
    age = (
        age_rows.drop_duplicates("sample_geo_accession")
        .set_index("sample_geo_accession")["value"]
        .str.extract(r"(\d+)")[0]
        .astype(float)
        .reindex(gene_expression.columns)
    )
    metadata = pd.DataFrame(
        {
            "sample": gene_expression.columns,
            "title": titles.to_numpy(),
            "MGD": titles.str.contains("Diseased", case=False).astype(int).to_numpy(),
            # Word boundaries are essential because the substring "Male" occurs in "Female".
            "male": titles.str.contains(r"\bMale\b", case=False, regex=True).astype(int).to_numpy(),
            "age": age.to_numpy(),
        }
    )
    metadata["age_centered"] = metadata["age"] - metadata["age"].mean()
    metadata["group"] = np.where(metadata["MGD"].eq(1), "MGD", "Normal")
    metadata["sex"] = np.where(metadata["male"].eq(1), "Male", "Female")
    return gene_expression, metadata


def corrected_clinical_gene_effects() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    expression, metadata = clinical_expression_and_design()
    design = np.column_stack(
        [
            np.ones(len(metadata)),
            metadata["MGD"].to_numpy(),
            metadata["male"].to_numpy(),
            metadata["age_centered"].to_numpy(),
        ]
    )
    response = expression.to_numpy(dtype=float).T
    inverse = np.linalg.pinv(design.T @ design)
    beta = inverse @ design.T @ response
    residual = response - design @ beta
    df_residual = len(metadata) - np.linalg.matrix_rank(design)
    sigma2 = np.sum(residual**2, axis=0) / df_residual
    standard_error = np.sqrt(np.maximum(sigma2 * inverse[1, 1], 0))
    statistic = np.divide(beta[1], standard_error, out=np.zeros_like(beta[1]), where=standard_error > 0)
    pvalue = 2 * stats.t.sf(np.abs(statistic), df_residual)
    effects = pd.DataFrame(
        {
            "dataset": "GSE17822",
            "contrast": "MGD_vs_normal_age_sex_adjusted_corrected",
            "gene": expression.index,
            "effect": beta[1],
            "se": standard_error,
            "statistic": statistic,
            "pvalue": pvalue,
            "padj": bh(pvalue),
            "method": "log2_processed_signal_OLS_age_sex_adjusted_word_boundary_fix",
        }
    ).sort_values(["statistic", "gene"], ascending=[False, True], kind="mergesort")
    effects.to_csv(
        TABLES / f"GSE17822_AGE_SEX_CORRECTED_GENE_EFFECTS_V3_{DATE_TAG}.tsv", sep="\t", index=False
    )

    gene_sets = load_gmt()
    term_to_class = pd.read_csv(INDEX, sep="\t").set_index("term")["module_class"].to_dict()
    rank = effects[["gene", "statistic"]].dropna().copy()
    result = gp.prerank(
        rnk=rank,
        gene_sets=gene_sets,
        permutation_num=1000,
        weight=1,
        min_size=5,
        max_size=500,
        ascending=False,
        threads=1,
        seed=SEED,
        outdir=None,
        no_plot=True,
        verbose=False,
    ).res2d.copy()
    result = result.rename(
        columns={
            "Term": "term",
            "NOM p-val": "nominal_pvalue",
            "FDR q-val": "fdr_qvalue",
            "FWER p-val": "fwer_pvalue",
            "Tag %": "tag_fraction",
            "Gene %": "rank_fraction",
            "Lead_genes": "leading_edge_genes",
        }
    )
    result.insert(0, "contrast", "MGD_vs_normal_age_sex_adjusted_corrected")
    result.insert(0, "dataset", "GSE17822")
    result["module_class"] = result["term"].map(term_to_class)
    for column in ["NES", "ES", "nominal_pvalue", "fdr_qvalue", "fwer_pvalue"]:
        result[column] = pd.to_numeric(result[column], errors="coerce")
    result.to_csv(
        TABLES / f"GSE17822_AGE_SEX_CORRECTED_FROZEN_GSEA_V3_{DATE_TAG}.tsv", sep="\t", index=False
    )
    class_summary = (
        result.groupby("module_class", as_index=False)
        .agg(
            median_NES=("NES", "median"),
            mean_NES=("NES", "mean"),
            term_count=("term", "size"),
            minimum_fdr=("fdr_qvalue", "min"),
        )
        .sort_values("module_class")
    )
    class_summary.to_csv(
        TABLES / f"GSE17822_AGE_SEX_CORRECTED_CLASS_PROFILE_V3_{DATE_TAG}.tsv", sep="\t", index=False
    )
    return effects, result, class_summary


def clinical_sample_scores(expression: pd.DataFrame, metadata: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    z = expression.sub(expression.mean(axis=1), axis=0).div(
        expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0
    )
    gene_sets = load_gmt()
    term_to_class = pd.read_csv(INDEX, sep="\t").set_index("term")["module_class"].to_dict()
    rows = []
    for term, genes in gene_sets.items():
        mapped = sorted(set(genes) & set(z.index))
        values = z.loc[mapped].mean(axis=0)
        for sample, score in values.items():
            rows.append(
                {
                    "sample": sample,
                    "term": term,
                    "module_class": term_to_class[term],
                    "mapped_gene_count": len(mapped),
                    "term_score": score,
                }
            )
    term_scores = pd.DataFrame(rows)
    class_scores = (
        term_scores.groupby(["sample", "module_class"], as_index=False)["term_score"]
        .median()
        .rename(columns={"term_score": "class_score"})
    )
    matrix = class_scores.pivot(index="sample", columns="module_class", values="class_score")
    axes = metadata.set_index("sample")[["group", "sex", "MGD", "male", "age", "age_centered"]].join(matrix)
    axes["defense_axis"] = axes[DEFENSE_CLASSES].median(axis=1)
    axes["epithelial_fate_axis"] = axes[FATE_CLASSES].median(axis=1)
    axes = axes.reset_index()
    axes.to_csv(TABLES / f"GSE17822_SAMPLE_AXES_V3_{DATE_TAG}.tsv", sep="\t", index=False)

    female = np.where(axes["male"].to_numpy() == 0)[0]
    male = np.where(axes["male"].to_numpy() == 1)[0]
    observed_labels = axes["MGD"].to_numpy(dtype=int)
    female_cases = int(observed_labels[female].sum())
    male_cases = int(observed_labels[male].sum())

    def coefficient_and_pvalue(values: np.ndarray, labels: np.ndarray) -> tuple[float, float]:
        design = np.column_stack(
            [
                np.ones(len(labels)),
                labels,
                axes["male"].to_numpy(),
                axes["age_centered"].to_numpy(),
            ]
        )
        inverse = np.linalg.pinv(design.T @ design)
        beta = inverse @ design.T @ values
        residual = values - design @ beta
        df_residual = len(values) - np.linalg.matrix_rank(design)
        sigma2 = float(np.sum(residual**2) / df_residual)
        standard_error = math.sqrt(max(sigma2 * inverse[1, 1], 0))
        statistic = beta[1] / standard_error if standard_error > 0 else 0.0
        return float(beta[1]), float(2 * stats.t.sf(abs(statistic), df_residual))

    permutations = []
    for chosen_female in itertools.combinations(female, female_cases):
        for chosen_male in itertools.combinations(male, male_cases):
            labels = np.zeros(len(axes), dtype=int)
            labels[list(chosen_female) + list(chosen_male)] = 1
            permutations.append(labels)
    tests = []
    for axis in ["defense_axis", "epithelial_fate_axis"]:
        values = axes[axis].to_numpy(dtype=float)
        observed, parametric_pvalue = coefficient_and_pvalue(values, observed_labels)
        null = np.array([coefficient_and_pvalue(values, labels)[0] for labels in permutations])
        tests.append(
            {
                "axis": axis,
                "MGD_coefficient_adjusted_for_age_and_sex": observed,
                "OLS_two_sided_pvalue": parametric_pvalue,
                "sex_stratified_enumeration_pvalue": float(
                    np.mean(np.abs(null) >= abs(observed) - 1e-12)
                ),
                "permutation_count": len(null),
                "normal_mean": float(values[observed_labels == 0].mean()),
                "MGD_mean": float(values[observed_labels == 1].mean()),
            }
        )
    test_frame = pd.DataFrame(tests)
    test_frame.to_csv(TABLES / f"GSE17822_AXIS_EXACT_TESTS_V3_{DATE_TAG}.tsv", sep="\t", index=False)
    return axes, test_frame


def updated_profiles_and_term_effects(
    clinical_gsea: pd.DataFrame, clinical_classes: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    term_effects = pd.read_csv(
        BASE_TABLES / "MGD_PRIMARY_TERM_EFFECTS_FOR_STABILITY_2026-08-31.tsv", sep="\t"
    )
    term_effects = term_effects[term_effects["profile_label"] != "clinical_MGD"].copy()
    replacement = clinical_gsea[["term", "module_class", "NES"]].rename(columns={"NES": "term_effect"})
    replacement.insert(0, "profile_label", "clinical_MGD")
    replacement.insert(0, "contrast", "MGD_vs_normal_age_sex_adjusted_corrected")
    replacement.insert(0, "dataset", "GSE17822")
    replacement["effect_scale"] = "term_NES_age_sex_corrected"
    term_effects = pd.concat([term_effects, replacement[term_effects.columns]], ignore_index=True)
    term_effects.to_csv(TABLES / f"MGD_PRIMARY_TERM_EFFECTS_V3_{DATE_TAG}.tsv", sep="\t", index=False)

    profiles = pd.read_csv(BASE_TABLES / "MGD_DUAL_AXIS_CLASS_PROFILES_2026-08-31.tsv", sep="\t")
    profiles = profiles[profiles["profile_label"] != "clinical_MGD"].copy()
    clinical = clinical_classes.rename(columns={"median_NES": "class_effect"})[
        ["module_class", "class_effect"]
    ]
    clinical.insert(0, "profile_label", "clinical_MGD")
    clinical.insert(0, "profile_role", "primary_MGD_etiology")
    clinical.insert(0, "contrast", "MGD_vs_normal_age_sex_adjusted_corrected")
    clinical.insert(0, "dataset", "GSE17822")
    clinical["effect_scale"] = "median_frozen_term_NES_age_sex_corrected"
    clinical["inference_tier"] = "dataset_level_rank_enrichment_age_sex_corrected"
    clinical["within_profile_z"] = (
        clinical["class_effect"] - clinical["class_effect"].mean()
    ) / clinical["class_effect"].std(ddof=0)
    profiles = pd.concat([profiles, clinical[profiles.columns]], ignore_index=True)
    profiles.to_csv(TABLES / f"MGD_DUAL_AXIS_CLASS_PROFILES_V3_{DATE_TAG}.tsv", sep="\t", index=False)

    coordinates = []
    group_columns = [
        "dataset",
        "contrast",
        "profile_label",
        "profile_role",
        "effect_scale",
        "inference_tier",
    ]
    for keys, block in profiles.groupby(group_columns):
        values = block.set_index("module_class")["within_profile_z"]
        coordinates.append(
            {
                **dict(zip(group_columns, keys)),
                "defense_axis": values.reindex(DEFENSE_CLASSES).median(),
                "epithelial_fate_axis": values.reindex(FATE_CLASSES).median(),
                "lipid_component_z": values.get("lipid_metabolism", np.nan),
                "barrier_component_z": values.get("epithelial_barrier_wound", np.nan),
                "secretion_component_z": values.get("secretion_proteostasis_ER", np.nan),
                "mitochondrial_component_z": values.get("mitochondrial_oxidative", np.nan),
                "innate_component_z": values.get("innate_neuroimmune", np.nan),
                "interferon_component_z": values.get("interferon_positive_control", np.nan),
            }
        )
    coordinate_frame = pd.DataFrame(coordinates)
    coordinate_frame.to_csv(TABLES / f"MGD_DUAL_AXIS_COORDINATES_V3_{DATE_TAG}.tsv", sep="\t", index=False)
    return term_effects, profiles, coordinate_frame


def gate_metrics(class_matrix: pd.DataFrame) -> dict[str, object]:
    innate_positive = int((class_matrix["innate_neuroimmune"] > 0).sum())
    mixed_fate = sum(
        bool((class_matrix[column] > 0).any() and (class_matrix[column] < 0).any())
        for column in FATE_CLASSES
    )
    standardized = class_matrix.apply(
        lambda row: (row - row.mean()) / row.std(ddof=0) if row.std(ddof=0) > 0 else row * 0,
        axis=1,
    )
    fate_axis = standardized[FATE_CLASSES].median(axis=1)
    threshold = math.ceil(0.8 * len(class_matrix))
    recurrence = innate_positive >= threshold
    branch = mixed_fate >= 2
    occupancy = bool(
        fate_axis.min() < 0
        and fate_axis.max() > 0
        and fate_axis.max() - fate_axis.min() >= 1.0
    )
    return {
        "family_count": len(class_matrix),
        "innate_positive_count": innate_positive,
        "recurrence_threshold": threshold,
        "mixed_fate_class_count": mixed_fate,
        "fate_axis_min": float(fate_axis.min()),
        "fate_axis_max": float(fate_axis.max()),
        "fate_axis_range": float(fate_axis.max() - fate_axis.min()),
        "recurrence_pass": recurrence,
        "branch_pass": branch,
        "occupancy_pass": occupancy,
        "all_three_pass": recurrence and branch and occupancy,
    }


def bootstrap_primary(term_effects: pd.DataFrame, iterations: int = 10_000) -> tuple[pd.DataFrame, ...]:
    rng = np.random.default_rng(SEED)
    module_classes = sorted(term_effects["module_class"].unique())
    grouped = {
        (profile, module_class): block["term_effect"].dropna().to_numpy(dtype=float)
        for (profile, module_class), block in term_effects.groupby(["profile_label", "module_class"])
    }
    metric_rows = []
    coordinate_rows = []
    for iteration in range(iterations):
        matrix = pd.DataFrame(index=PRIMARY, columns=module_classes, dtype=float)
        for profile in PRIMARY:
            for module_class in module_classes:
                values = grouped[(profile, module_class)]
                matrix.loc[profile, module_class] = np.median(
                    rng.choice(values, size=len(values), replace=True)
                )
        metric = gate_metrics(matrix)
        metric["iteration"] = iteration + 1
        metric_rows.append(metric)
        standardized = matrix.apply(
            lambda row: (row - row.mean()) / row.std(ddof=0) if row.std(ddof=0) > 0 else row * 0,
            axis=1,
        )
        for profile in PRIMARY:
            coordinate_rows.append(
                {
                    "iteration": iteration + 1,
                    "profile_label": profile,
                    "defense_axis": standardized.loc[profile, DEFENSE_CLASSES].median(),
                    "epithelial_fate_axis": standardized.loc[profile, FATE_CLASSES].median(),
                }
            )
    metrics = pd.DataFrame(metric_rows)
    coordinates = pd.DataFrame(coordinate_rows)
    metrics.to_csv(TABLES / f"MGD_PRIMARY_BOOTSTRAP_METRICS_V3_{DATE_TAG}.tsv", sep="\t", index=False)
    coordinates.to_csv(
        TABLES / f"MGD_PRIMARY_AXIS_BOOTSTRAP_COORDINATES_V3_{DATE_TAG}.tsv", sep="\t", index=False
    )
    summary_rows = []
    for profile, block in coordinates.groupby("profile_label", sort=False):
        summary_rows.append(
            {
                "profile_label": profile,
                "defense_median": block["defense_axis"].median(),
                "defense_CI025": block["defense_axis"].quantile(0.025),
                "defense_CI975": block["defense_axis"].quantile(0.975),
                "defense_positive_probability": (block["defense_axis"] > 0).mean(),
                "fate_median": block["epithelial_fate_axis"].median(),
                "fate_CI025": block["epithelial_fate_axis"].quantile(0.025),
                "fate_CI975": block["epithelial_fate_axis"].quantile(0.975),
                "fate_positive_probability": (block["epithelial_fate_axis"] > 0).mean(),
            }
        )
    coordinate_summary = pd.DataFrame(summary_rows)
    coordinate_summary.to_csv(
        TABLES / f"MGD_PRIMARY_AXIS_BOOTSTRAP_SUMMARY_V3_{DATE_TAG}.tsv", sep="\t", index=False
    )
    gate_summary = pd.DataFrame(
        [
            {
                "iterations": iterations,
                "recurrence_pass_fraction": metrics["recurrence_pass"].mean(),
                "branch_pass_fraction": metrics["branch_pass"].mean(),
                "occupancy_pass_fraction": metrics["occupancy_pass"].mean(),
                "all_three_pass_fraction": metrics["all_three_pass"].mean(),
                "median_innate_positive_families": metrics["innate_positive_count"].median(),
                "median_mixed_fate_classes": metrics["mixed_fate_class_count"].median(),
                "median_fate_axis_range": metrics["fate_axis_range"].median(),
            }
        ]
    )
    gate_summary.to_csv(
        TABLES / f"MGD_PRIMARY_BOOTSTRAP_GATE_SUMMARY_V3_{DATE_TAG}.tsv", sep="\t", index=False
    )
    return metrics, coordinates, coordinate_summary, gate_summary


def topology_diagnostics(
    term_effects: pd.DataFrame, profiles: pd.DataFrame, coordinates: pd.DataFrame
) -> tuple[pd.DataFrame, ...]:
    primary_profile = profiles[profiles["profile_label"].isin(PRIMARY)].pivot(
        index="profile_label", columns="module_class", values="within_profile_z"
    ).reindex(PRIMARY)
    pca = PCA().fit(primary_profile.to_numpy())
    scores = pd.DataFrame(
        pca.transform(primary_profile.to_numpy()),
        index=primary_profile.index,
        columns=[f"PC{i + 1}" for i in range(len(primary_profile))],
    ).reset_index()
    scores["PC1_variance_fraction"] = pca.explained_variance_ratio_[0]
    scores["PC2_variance_fraction"] = pca.explained_variance_ratio_[1]
    scores["PC1_PC2_variance_fraction"] = pca.explained_variance_ratio_[:2].sum()
    scores.to_csv(TABLES / f"MGD_PRIMARY_PROFILE_PCA_SCORES_V3_{DATE_TAG}.tsv", sep="\t", index=False)
    loadings = pd.DataFrame(
        pca.components_.T,
        index=primary_profile.columns,
        columns=[f"PC{i + 1}" for i in range(len(primary_profile))],
    ).reset_index()
    loadings.to_csv(TABLES / f"MGD_PRIMARY_PROFILE_PCA_LOADINGS_V3_{DATE_TAG}.tsv", sep="\t", index=False)

    primary_coordinates = coordinates[coordinates["profile_label"].isin(PRIMARY)].set_index("profile_label")
    pair_rows = []
    for left, right in itertools.combinations(PRIMARY, 2):
        left_full = primary_profile.loc[left].to_numpy(dtype=float)
        right_full = primary_profile.loc[right].to_numpy(dtype=float)
        cosine = float(np.dot(left_full, right_full) / (np.linalg.norm(left_full) * np.linalg.norm(right_full)))
        left_axis = primary_coordinates.loc[left, ["defense_axis", "epithelial_fate_axis"]].to_numpy(dtype=float)
        right_axis = primary_coordinates.loc[right, ["defense_axis", "epithelial_fate_axis"]].to_numpy(dtype=float)
        pair_rows.append(
            {
                "family_1": left,
                "family_2": right,
                "cosine_similarity_8class": cosine,
                "euclidean_distance_8class": float(np.linalg.norm(left_full - right_full)),
                "euclidean_distance_2axis": float(np.linalg.norm(left_axis - right_axis)),
            }
        )
    pairwise = pd.DataFrame(pair_rows)
    pairwise.to_csv(TABLES / f"MGD_PRIMARY_PROFILE_PAIRWISE_V3_{DATE_TAG}.tsv", sep="\t", index=False)

    observed_matrix = term_effects.pivot_table(
        index="profile_label", columns="module_class", values="term_effect", aggfunc="median"
    ).reindex(PRIMARY)
    full_xy = primary_coordinates.reindex(PRIMARY)[["defense_axis", "epithelial_fate_axis"]].to_numpy(dtype=float)
    full_area = float(ConvexHull(full_xy).volume)
    full_fate_span = float(np.ptp(full_xy[:, 1]))
    loo_rows = []
    for omitted in PRIMARY:
        subset = [profile for profile in PRIMARY if profile != omitted]
        metrics = gate_metrics(observed_matrix.loc[subset])
        xy = primary_coordinates.reindex(subset)[["defense_axis", "epithelial_fate_axis"]].to_numpy(dtype=float)
        area = float(ConvexHull(xy).volume)
        loo_rows.append(
            {
                "omitted_family": omitted,
                **metrics,
                "convex_hull_area": area,
                "convex_hull_area_retained_fraction": area / full_area,
                "fate_span_retained_fraction": float(np.ptp(xy[:, 1])) / full_fate_span,
            }
        )
    loo = pd.DataFrame(loo_rows)
    loo.to_csv(TABLES / f"MGD_PRIMARY_LOO_INFLUENCE_V3_{DATE_TAG}.tsv", sep="\t", index=False)
    return scores, loadings, pairwise, loo


def regulatory_alignment(profiles: pd.DataFrame) -> pd.DataFrame:
    matrix = profiles.pivot(index="profile_label", columns="module_class", values="within_profile_z")
    regulators = [profile for profile in matrix.index if profile not in PRIMARY]
    rows = []
    for regulator in regulators:
        for primary in PRIMARY:
            left = matrix.loc[regulator].to_numpy(dtype=float)
            right = matrix.loc[primary].to_numpy(dtype=float)
            rows.append(
                {
                    "regulatory_profile": regulator,
                    "primary_family": primary,
                    "cosine_similarity_8class": float(
                        np.dot(left, right) / (np.linalg.norm(left) * np.linalg.norm(right))
                    ),
                    "euclidean_distance_8class": float(np.linalg.norm(left - right)),
                }
            )
    output = pd.DataFrame(rows)
    output.to_csv(TABLES / f"MGD_REGULATORY_PRIMARY_ALIGNMENT_V3_{DATE_TAG}.tsv", sep="\t", index=False)
    return output


def krox20_axis_tests() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    class_scores = pd.read_csv(
        BASE_TABLES / "GSE288952_KROX20_SAMPLE_CLASS_SCORES_2026-08-31.tsv", sep="\t"
    )
    axes = class_scores.pivot(
        index=["sample", "timepoint", "vector"], columns="module_class", values="class_score"
    ).reset_index()
    axes["defense_axis"] = axes[DEFENSE_CLASSES].median(axis=1)
    axes["epithelial_fate_axis"] = axes[FATE_CLASSES].median(axis=1)
    axes.to_csv(TABLES / f"GSE288952_KROX20_SAMPLE_AXES_V3_{DATE_TAG}.tsv", sep="\t", index=False)

    timepoints = ["18H", "42H", "66H"]

    def differences(labels: dict[str, np.ndarray]) -> np.ndarray:
        output = []
        for timepoint in timepoints:
            block = axes[axes["timepoint"] == timepoint].reset_index(drop=True)
            label = labels[timepoint]
            output.append(
                [
                    block.loc[label == 1, "defense_axis"].mean()
                    - block.loc[label == 0, "defense_axis"].mean(),
                    block.loc[label == 1, "epithelial_fate_axis"].mean()
                    - block.loc[label == 0, "epithelial_fate_axis"].mean(),
                ]
            )
        return np.asarray(output)

    observed_labels = {
        timepoint: (
            axes[axes["timepoint"] == timepoint].reset_index(drop=True)["vector"] == "KROX20"
        )
        .to_numpy()
        .astype(int)
        for timepoint in timepoints
    }
    observed = differences(observed_labels)
    combinations = list(itertools.combinations(range(6), 3))
    null_rows = []
    for chosen_18 in combinations:
        label_18 = np.zeros(6, dtype=int)
        label_18[list(chosen_18)] = 1
        for chosen_42 in combinations:
            label_42 = np.zeros(6, dtype=int)
            label_42[list(chosen_42)] = 1
            for chosen_66 in combinations:
                label_66 = np.zeros(6, dtype=int)
                label_66[list(chosen_66)] = 1
                delta = differences({"18H": label_18, "42H": label_42, "66H": label_66})
                null_rows.append(
                    {
                        "joint_energy": float(np.sum(delta**2)),
                        "defense_energy": float(np.sum(delta[:, 0] ** 2)),
                        "fate_energy": float(np.sum(delta[:, 1] ** 2)),
                    }
                )
    null = pd.DataFrame(null_rows)
    null.to_csv(TABLES / f"GSE288952_KROX20_AXIS_PERMUTATION_NULL_V3_{DATE_TAG}.tsv", sep="\t", index=False)
    observed_values = {
        "joint_energy": float(np.sum(observed**2)),
        "defense_energy": float(np.sum(observed[:, 0] ** 2)),
        "fate_energy": float(np.sum(observed[:, 1] ** 2)),
    }
    summary_rows = []
    for metric, observed_value in observed_values.items():
        summary_rows.append(
            {
                "metric": metric,
                "observed_statistic": observed_value,
                "exact_pvalue": float((null[metric] >= observed_value - 1e-12).mean()),
                "permutation_count": len(null),
            }
        )
    for index, timepoint in enumerate(timepoints):
        summary_rows.append(
            {
                "metric": f"{timepoint}_KROX20_minus_GFP_defense",
                "observed_statistic": observed[index, 0],
                "exact_pvalue": np.nan,
                "permutation_count": len(null),
            }
        )
        summary_rows.append(
            {
                "metric": f"{timepoint}_KROX20_minus_GFP_fate",
                "observed_statistic": observed[index, 1],
                "exact_pvalue": np.nan,
                "permutation_count": len(null),
            }
        )
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(TABLES / f"GSE288952_KROX20_AXIS_PERMUTATION_SUMMARY_V3_{DATE_TAG}.tsv", sep="\t", index=False)

    rho, pvalue = stats.spearmanr(axes["defense_axis"], axes["epithelial_fate_axis"])
    residual = axes.copy()
    residual["defense_residual"] = residual["defense_axis"] - residual.groupby(
        ["timepoint", "vector"]
    )["defense_axis"].transform("mean")
    residual["fate_residual"] = residual["epithelial_fate_axis"] - residual.groupby(
        ["timepoint", "vector"]
    )["epithelial_fate_axis"].transform("mean")
    residual_rho, residual_p = stats.spearmanr(
        residual["defense_residual"], residual["fate_residual"]
    )
    loo = []
    for index in axes.index:
        block = axes.drop(index=index)
        loo.append(stats.spearmanr(block["defense_axis"], block["epithelial_fate_axis"]).statistic)
    coupling = pd.DataFrame(
        [
            {
                "analysis": "all_samples",
                "spearman_rho": rho,
                "pvalue": pvalue,
                "leave_one_sample_out_min_rho": min(loo),
                "leave_one_sample_out_max_rho": max(loo),
                "sample_count": len(axes),
            },
            {
                "analysis": "within_time_by_vector_residuals",
                "spearman_rho": residual_rho,
                "pvalue": residual_p,
                "leave_one_sample_out_min_rho": np.nan,
                "leave_one_sample_out_max_rho": np.nan,
                "sample_count": len(axes),
            },
        ]
    )
    coupling.to_csv(TABLES / f"GSE288952_KROX20_AXIS_COUPLING_V3_{DATE_TAG}.tsv", sep="\t", index=False)
    return axes, summary, coupling


def main() -> None:
    effects, clinical_gsea, clinical_classes = corrected_clinical_gene_effects()
    clinical_expression, clinical_metadata = clinical_expression_and_design()
    clinical_axes, clinical_tests = clinical_sample_scores(clinical_expression, clinical_metadata)
    term_effects, profiles, coordinates = updated_profiles_and_term_effects(
        clinical_gsea, clinical_classes
    )
    bootstrap_metrics, bootstrap_coordinates, bootstrap_summary, gate_summary = bootstrap_primary(
        term_effects
    )
    pca_scores, pca_loadings, pairwise, loo = topology_diagnostics(
        term_effects, profiles, coordinates
    )
    alignment = regulatory_alignment(profiles)
    krox_axes, krox_tests, krox_coupling = krox20_axis_tests()

    generated = sorted(
        path
        for path in TABLES.glob(f"*{DATE_TAG}.*")
        if "GSE17822_SEX_CORRECTED" not in path.name
    )
    manifest = {
        "analysis_date": DATE_TAG,
        "seed": SEED,
        "purpose": "Post-rejection v3 enrichment: corrected clinical sex covariate, axis uncertainty, full-profile topology, exact sample-level tests.",
        "clinical_covariate_fix": "Used GEO-derived age plus regex word boundary for Male so Female is not misclassified.",
        "primary_family_count": len(PRIMARY),
        "bootstrap_iterations": int(gate_summary.iloc[0]["iterations"]),
        "bootstrap_joint_pass_fraction": float(gate_summary.iloc[0]["all_three_pass_fraction"]),
        "pca_PC1_PC2_variance_fraction": float(
            pca_scores.iloc[0]["PC1_PC2_variance_fraction"]
        ),
        "krox20_joint_exact_pvalue": float(
            krox_tests.loc[krox_tests["metric"] == "joint_energy", "exact_pvalue"].iloc[0]
        ),
        "clinical_defense_sex_stratified_enumeration_pvalue": float(
            clinical_tests.loc[
                clinical_tests["axis"] == "defense_axis",
                "sex_stratified_enumeration_pvalue",
            ].iloc[0]
        ),
        "output_files": [
            {
                "file": path.name,
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            for path in generated
        ],
        "input_files": [
            {
                "file": str(path),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            for path in [
                RAW / "GSE17822" / "GSE17822_series_matrix.txt.gz",
                RAW / "platform_annotations" / "GPL6947.annot.gz",
                GMT,
                INDEX,
                META_LONG,
                BASE_TABLES / "MGD_PRIMARY_TERM_EFFECTS_FOR_STABILITY_2026-08-31.tsv",
                BASE_TABLES / "MGD_DUAL_AXIS_CLASS_PROFILES_2026-08-31.tsv",
                BASE_TABLES / "GSE288952_KROX20_SAMPLE_CLASS_SCORES_2026-08-31.tsv",
            ]
        ],
    }
    manifest_path = TABLES / f"MGD_V3_ANALYSIS_MANIFEST_{DATE_TAG}.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(manifest_path)
    print(json.dumps({key: value for key, value in manifest.items() if key not in {"output_files", "input_files"}}, indent=2))


if __name__ == "__main__":
    main()
