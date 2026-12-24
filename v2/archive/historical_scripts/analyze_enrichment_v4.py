from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd


import os
ROOT = Path(os.environ["MGD_LEGACY_ROOT"])
MGD = ROOT / "15_MGD_CoreBranch_BiologyDirect"
UPGRADE = MGD / "02_analysis" / "pure_comp_upgrade_2026-08-31"
BASE_TABLES = UPGRADE / "results" / "tables"
V3_TABLES = UPGRADE / "results" / "tables_v3"
OUT = UPGRADE / "results" / "tables_v4"
OUT.mkdir(parents=True, exist_ok=True)

DATE = "2026-09-01"
PRIMARY = ["aging", "Awat2_loss", "Hsd3b6_loss", "UVB", "clinical_MGD"]
REGULATORY = [
    "androgen_by_inflammation",
    "GLI2_activation",
    "KROX20_18H",
    "KROX20_42H",
    "KROX20_66H",
    "MR_by_UVB",
]
CLASS_ORDER = [
    "innate_neuroimmune",
    "interferon_positive_control",
    "adaptive_immune",
    "lipid_metabolism",
    "secretion_proteostasis_ER",
    "epithelial_barrier_wound",
    "mitochondrial_oxidative",
    "sensory_neuron_injury",
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_tsv(frame: pd.DataFrame, name: str) -> Path:
    path = OUT / name
    frame.to_csv(path, sep="\t", index=False, lineterminator="\n")
    return path


def bh_adjust(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    order = np.argsort(values)
    ranked = values[order]
    adjusted = ranked * len(values) / np.arange(1, len(values) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def cosine(left: np.ndarray, right: np.ndarray) -> float:
    denominator = float(np.linalg.norm(left) * np.linalg.norm(right))
    if denominator == 0:
        return np.nan
    return float(np.dot(left, right) / denominator)


def term_atlas() -> list[Path]:
    effects = pd.read_csv(
        V3_TABLES / f"MGD_PRIMARY_TERM_EFFECTS_V3_{DATE}.tsv", sep="\t"
    )
    blocks: list[pd.DataFrame] = []
    for profile, block in effects.groupby("profile_label", sort=False):
        block = block.copy()
        standard_deviation = block["term_effect"].std(ddof=0)
        block["within_profile_term_z"] = (
            block["term_effect"] - block["term_effect"].mean()
        ) / standard_deviation
        block["direction"] = np.where(
            block["within_profile_term_z"] > 0,
            "positive",
            np.where(block["within_profile_term_z"] < 0, "negative", "zero"),
        )
        blocks.append(block)
    atlas = pd.concat(blocks, ignore_index=True)
    atlas["profile_label"] = pd.Categorical(
        atlas["profile_label"], categories=PRIMARY, ordered=True
    )
    atlas = atlas.sort_values(["module_class", "term", "profile_label"]).reset_index(drop=True)
    atlas["profile_label"] = atlas["profile_label"].astype(str)

    summaries: list[dict[str, object]] = []
    for (term, module_class), block in atlas.groupby(["term", "module_class"], sort=False):
        positive = int((block["within_profile_term_z"] > 0).sum())
        negative = int((block["within_profile_term_z"] < 0).sum())
        if positive >= 4:
            pattern = "recurrent_positive"
        elif negative >= 4:
            pattern = "recurrent_negative"
        elif positive >= 2 and negative >= 2:
            pattern = "heterogeneous"
        else:
            pattern = "context_limited"
        values = block["within_profile_term_z"].to_numpy(dtype=float)
        summaries.append(
            {
                "term": term,
                "module_class": module_class,
                "positive_families": positive,
                "negative_families": negative,
                "sign_concordance_fraction": max(positive, negative) / len(PRIMARY),
                "median_within_profile_term_z": float(np.median(values)),
                "minimum_within_profile_term_z": float(np.min(values)),
                "maximum_within_profile_term_z": float(np.max(values)),
                "between_family_range": float(np.ptp(values)),
                "descriptive_pattern": pattern,
            }
        )
    summary = pd.DataFrame(summaries).sort_values(
        ["descriptive_pattern", "sign_concordance_fraction", "between_family_range"],
        ascending=[True, False, False],
    )
    return [
        write_tsv(atlas, f"MGD_TERM_ATLAS_V4_{DATE}.tsv"),
        write_tsv(summary, f"MGD_TERM_CONCORDANCE_V4_{DATE}.tsv"),
    ]


def regulatory_alignment_audit() -> list[Path]:
    profiles = pd.read_csv(
        V3_TABLES / f"MGD_DUAL_AXIS_CLASS_PROFILES_V3_{DATE}.tsv", sep="\t"
    )
    matrix = profiles.pivot(
        index="profile_label", columns="module_class", values="within_profile_z"
    ).reindex(PRIMARY + REGULATORY)[CLASS_ORDER]
    permutations = np.asarray(list(itertools.permutations(range(len(CLASS_ORDER)))), dtype=int)

    audit_rows: list[dict[str, object]] = []
    loo_rows: list[dict[str, object]] = []
    best_rows: list[dict[str, object]] = []
    for regulator in REGULATORY:
        regulatory_vector = matrix.loc[regulator].to_numpy(dtype=float)
        permuted = regulatory_vector[permutations]
        permuted_norms = np.linalg.norm(permuted, axis=1)
        pair_rows: list[dict[str, object]] = []
        for family in PRIMARY:
            primary_vector = matrix.loc[family].to_numpy(dtype=float)
            observed = cosine(regulatory_vector, primary_vector)
            null = (permuted @ primary_vector) / (
                permuted_norms * np.linalg.norm(primary_vector)
            )
            exact_p = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
            loo_values: list[float] = []
            for omitted_index, omitted_class in enumerate(CLASS_ORDER):
                keep = np.arange(len(CLASS_ORDER)) != omitted_index
                value = cosine(regulatory_vector[keep], primary_vector[keep])
                loo_values.append(value)
                loo_rows.append(
                    {
                        "regulatory_profile": regulator,
                        "primary_family": family,
                        "omitted_class": omitted_class,
                        "cosine_similarity_7class": value,
                    }
                )
            loo_array = np.asarray(loo_values)
            pair_rows.append(
                {
                    "regulatory_profile": regulator,
                    "primary_family": family,
                    "cosine_similarity_8class": observed,
                    "class_label_permutation_exact_two_sided_p": exact_p,
                    "LOO_class_min_cosine": float(np.min(loo_array)),
                    "LOO_class_median_cosine": float(np.median(loo_array)),
                    "LOO_class_max_cosine": float(np.max(loo_array)),
                    "LOO_class_same_sign_fraction": float(
                        np.mean(np.sign(loo_array) == np.sign(observed))
                    ),
                }
            )
        audit_rows.extend(pair_rows)

        for omitted_index, omitted_class in enumerate(CLASS_ORDER):
            keep = np.arange(len(CLASS_ORDER)) != omitted_index
            similarities = {
                family: cosine(
                    regulatory_vector[keep], matrix.loc[family].to_numpy(dtype=float)[keep]
                )
                for family in PRIMARY
            }
            best_family = max(similarities, key=similarities.get)
            best_rows.append(
                {
                    "regulatory_profile": regulator,
                    "omitted_class": omitted_class,
                    "best_matching_primary_family": best_family,
                    "best_cosine_similarity_7class": similarities[best_family],
                }
            )

    audit = pd.DataFrame(audit_rows)
    audit["BH_qvalue_30_alignment_tests"] = bh_adjust(
        audit["class_label_permutation_exact_two_sided_p"].to_numpy()
    )
    audit["LOO_class_sign_stable"] = audit["LOO_class_same_sign_fraction"] == 1.0
    loo = pd.DataFrame(loo_rows)
    best = pd.DataFrame(best_rows)
    best_summary = (
        best.groupby(
            ["regulatory_profile", "best_matching_primary_family"], as_index=False
        )
        .size()
        .rename(columns={"size": "best_match_count_across_8_omissions"})
    )
    return [
        write_tsv(audit, f"MGD_REGULATORY_ALIGNMENT_AUDIT_V4_{DATE}.tsv"),
        write_tsv(loo, f"MGD_REGULATORY_ALIGNMENT_LOO_CLASS_V4_{DATE}.tsv"),
        write_tsv(best, f"MGD_REGULATORY_BEST_MATCH_LOO_CLASS_V4_{DATE}.tsv"),
        write_tsv(best_summary, f"MGD_REGULATORY_BEST_MATCH_STABILITY_V4_{DATE}.tsv"),
    ]


def clinical_gene_boundary() -> list[Path]:
    genes = pd.read_csv(
        V3_TABLES / f"GSE17822_AGE_SEX_CORRECTED_GENE_EFFECTS_V3_{DATE}.tsv",
        sep="\t",
    )
    selected = pd.concat(
        [genes.nlargest(12, "statistic"), genes.nsmallest(12, "statistic")],
        ignore_index=True,
    )
    selected["direction"] = np.where(selected["statistic"] > 0, "positive", "negative")
    summary = pd.DataFrame(
        [
            {
                "tested_genes": len(genes),
                "genes_BH_q_below_0_05": int((genes["padj"] < 0.05).sum()),
                "minimum_gene_level_BH_q": float(genes["padj"].min()),
                "interpretation": "no individual gene survived genome-wide BH correction; pathway enrichment is the supported clinical level",
            }
        ]
    )
    return [
        write_tsv(selected, f"GSE17822_TOP_DIRECTIONAL_GENES_V4_{DATE}.tsv"),
        write_tsv(summary, f"GSE17822_GENE_MULTIPLICITY_BOUNDARY_V4_{DATE}.tsv"),
    ]


def main() -> None:
    outputs: list[Path] = []
    outputs.extend(term_atlas())
    outputs.extend(regulatory_alignment_audit())
    outputs.extend(clinical_gene_boundary())
    manifest = {
        "analysis_version": "v4",
        "date": DATE,
        "new_analyses": [
            "30-term cross-family descriptive sign-concordance atlas",
            "exact 8-class label-permutation audit for regulatory-to-etiology cosine alignment",
            "leave-one-class-out alignment and best-match stability",
            "clinical gene-level multiplicity boundary",
        ],
        "caveats": [
            "term effects are standardized within profile before cross-family display because source effect scales differ",
            "class-label permutation is an alignment-specificity audit, not randomized biological inference",
            "gene-level clinical results do not survive genome-wide BH correction",
        ],
        "outputs": [
            {"path": str(path), "sha256": sha256(path), "rows": len(pd.read_csv(path, sep="\t"))}
            for path in outputs
        ],
    }
    manifest_path = OUT / f"MGD_V4_ANALYSIS_MANIFEST_{DATE}.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(manifest_path)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
