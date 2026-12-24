#!/usr/bin/env python3
"""Run the outcome-blind frozen Phase 0.5 module panel on all core contrasts."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import gseapy
import numpy as np
import pandas as pd


SEED = 20260825
PERMUTATIONS = 1000


CONTRAST_ROLE = {
    ("GSE17822", "MGD_vs_normal_sex_adjusted"): "primary_disease_or_injury",
    ("GSE111496", "LPS_LBP_vs_control_without_androgen"): "primary_disease_or_injury",
    ("GSE111496", "androgen_by_LPS_LBP_interaction"): "paired_modifier",
    ("GSE291177", "UVB_vs_control_in_WT"): "primary_disease_or_injury",
    ("GSE291177", "transgene_by_UVB_interaction"): "paired_modifier",
    ("GSE185613", "high_fat_vs_control_9h"): "mixed_tissue_boundary",
    ("GSE185613", "high_fat_vs_control_15h"): "mixed_tissue_boundary",
    ("GSE185613", "high_fat_vs_control_21h"): "mixed_tissue_boundary",
    ("GSE166784", "Hsd3b6KO_vs_WT"): "primary_disease_or_injury",
    ("GSE274496", "GLI2_transgene_vs_WT"): "primary_disease_or_injury",
    ("GSE208297", "AireKO_vs_WT"): "primary_disease_or_injury",
    ("GSE208297", "AireKO_PBS_vs_WT"): "paired_disease_reference",
    ("GSE208297", "lacripep_vs_PBS"): "paired_counterfactual",
    ("GSE292547", "6h_vs_baseline"): "primary_disease_or_injury",
    ("GSE292547", "18h_vs_baseline"): "primary_disease_or_injury",
    ("GSE295860", "duct_ligation_day0_vs_uninjured_day0"): "primary_disease_or_injury",
    ("GSE295860", "LF127_vs_AntiGFP_day1"): "paired_counterfactual",
    ("GSE295860", "LF127_vs_AntiGFP_day5"): "paired_counterfactual",
    ("GSE295860", "LF127_vs_AntiGFP_day7"): "paired_counterfactual",
    ("GSE292450", "18h_contralateral_vs_baseline_contralateral"): "primary_disease_or_injury",
    ("GSE292450", "18h_ipsilateral_vs_baseline_ipsilateral"): "primary_disease_or_injury",
    ("GSE292450", "18h_ipsilateral_vs_contralateral"): "paired_spatial_difference",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_gmt(path: Path) -> dict[str, list[str]]:
    gene_sets: dict[str, list[str]] = {}
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            gene_sets[parts[0]] = parts[2:]
    return gene_sets


def main() -> int:
    if len(sys.argv) != 4:
        raise SystemExit("usage: run_frozen_module_prerank.py PHASE0_5_DIR EFFECT_MANIFEST OUT_DIR")
    base = Path(sys.argv[1]).resolve()
    manifest_path = Path(sys.argv[2]).resolve()
    output_dir = Path(sys.argv[3]).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    gmt_path = base / "metadata" / "FROZEN_GENE_SETS_V1_2026-08-25.gmt"
    index_path = base / "metadata" / "FROZEN_GENE_SET_INDEX_V1_2026-08-25.tsv"
    gene_sets = load_gmt(gmt_path)
    index = pd.read_csv(index_path, sep="\t")
    term_to_class = index.set_index("term")["module_class"].to_dict()
    manifest = pd.read_csv(manifest_path, sep="\t")

    all_results: list[pd.DataFrame] = []
    rank_qc: list[dict[str, object]] = []
    for row in manifest.itertuples(index=False):
        key = (str(row.dataset), str(row.contrast))
        if key not in CONTRAST_ROLE:
            raise KeyError(f"contrast role not frozen for {key}")
        effect_path = Path(row.path)
        frame = pd.read_csv(effect_path, sep="\t")
        rank = frame[["gene", "statistic", "effect"]].copy()
        rank["gene"] = rank["gene"].astype(str).str.upper()
        rank["statistic"] = pd.to_numeric(rank["statistic"], errors="coerce")
        rank["effect"] = pd.to_numeric(rank["effect"], errors="coerce").fillna(0)
        rank = rank.replace([np.inf, -np.inf], np.nan).dropna()
        rank = rank[rank["gene"].ne("")].drop_duplicates("gene")
        rank = rank.sort_values(
            ["statistic", "effect", "gene"], ascending=[False, False, True], kind="mergesort"
        )
        if rank["statistic"].nunique() < 100:
            raise ValueError(f"rank degeneracy in {key}")
        # Some low-information genes have exactly tied statistics (often zero).
        # Break exact ties deterministically by effect then symbol using a
        # sub-numerical-scale offset, avoiding implementation-dependent order.
        tied_gene_count = int(rank["statistic"].duplicated(keep=False).sum())
        jitter_unit = max(1.0, float(rank["statistic"].abs().max())) * 1e-12
        monotone_offset = ((len(rank) - 1) / 2 - np.arange(len(rank))) * jitter_unit
        rank["rank_score"] = rank["statistic"].to_numpy() + monotone_offset
        if rank["rank_score"].duplicated().any():
            raise ValueError(f"rank-score ties remain after deterministic break in {key}")

        run_dir = output_dir / "gseapy_details" / f"{row.dataset}__{row.contrast}"
        result = gseapy.prerank(
            rnk=rank[["gene", "rank_score"]],
            gene_sets=gene_sets,
            min_size=10,
            max_size=500,
            permutation_num=PERMUTATIONS,
            weight=1.0,
            ascending=False,
            threads=2,
            seed=SEED,
            outdir=str(run_dir),
            no_plot=True,
            verbose=False,
        ).res2d.copy()
        result = result.rename(
            columns={
                "Term": "term",
                "ES": "ES",
                "NES": "NES",
                "NOM p-val": "nominal_pvalue",
                "FDR q-val": "fdr_qvalue",
                "FWER p-val": "fwer_pvalue",
                "Tag %": "tag_fraction",
                "Gene %": "rank_fraction",
                "Lead_genes": "leading_edge_genes",
            }
        )
        result.insert(0, "contrast_role", CONTRAST_ROLE[key])
        result.insert(0, "contrast", row.contrast)
        result.insert(0, "perturbation_family", row.perturbation_family)
        result.insert(0, "tissue", row.tissue)
        result.insert(0, "dataset", row.dataset)
        result["module_class"] = result["term"].map(term_to_class)
        result["direction"] = np.where(pd.to_numeric(result["NES"]) > 0, "UP", "DOWN")
        result["fdr_lt_0_05"] = pd.to_numeric(result["fdr_qvalue"]) < 0.05
        result["fdr_lt_0_10"] = pd.to_numeric(result["fdr_qvalue"]) < 0.10
        all_results.append(result)
        rank_qc.append(
            {
                "dataset": row.dataset,
                "contrast": row.contrast,
                "contrast_role": CONTRAST_ROLE[key],
                "ranked_gene_count": len(rank),
                "exact_tied_gene_count_before_deterministic_break": tied_gene_count,
                "statistic_min": rank["statistic"].min(),
                "statistic_median": rank["statistic"].median(),
                "statistic_max": rank["statistic"].max(),
                "tested_gene_set_count": len(result),
                "fdr_lt_0_05_count": int(result["fdr_lt_0_05"].sum()),
                "fdr_lt_0_10_count": int(result["fdr_lt_0_10"].sum()),
                "effect_sha256": sha256(effect_path),
            }
        )
        print(f"completed {row.dataset} {row.contrast}: {len(result)} sets")

    combined = pd.concat(all_results, ignore_index=True)
    combined_path = output_dir / "FROZEN_MODULE_PRERANK_RESULTS_2026-08-25.tsv"
    combined.to_csv(combined_path, sep="\t", index=False)
    qc_path = output_dir / "FROZEN_MODULE_PRERANK_RANK_QC_2026-08-25.tsv"
    pd.DataFrame(rank_qc).to_csv(qc_path, sep="\t", index=False)
    run_manifest = {
        "random_seed": SEED,
        "permutations": PERMUTATIONS,
        "gseapy": gseapy.__version__,
        "rank_metric": "gene-level model statistic",
        "exact_tie_break": "effect descending then gene ascending; monotone statistic offset max_abs_stat*1e-12",
        "min_size": 10,
        "max_size": 500,
        "weight": 1.0,
        "multiple_testing": "GSEA FDR across the frozen 30-set panel within each contrast",
        "contrast_count": len(manifest),
        "result_rows": len(combined),
        "gmt_sha256": sha256(gmt_path),
        "index_sha256": sha256(index_path),
        "effect_manifest_sha256": sha256(manifest_path),
        "script_sha256": sha256(Path(__file__)),
        "results_sha256": sha256(combined_path),
        "rank_qc_sha256": sha256(qc_path),
    }
    (output_dir / "FROZEN_MODULE_PRERANK_RUN_MANIFEST_2026-08-25.json").write_text(
        json.dumps(run_manifest, indent=2), encoding="utf-8"
    )
    print(json.dumps(run_manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
