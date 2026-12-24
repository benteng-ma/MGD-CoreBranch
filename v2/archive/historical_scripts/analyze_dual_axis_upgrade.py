from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
import tarfile
from pathlib import Path

import gseapy
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy import stats
from statsmodels.stats.multitest import multipletests


import os
ROOT = Path(os.environ["MGD_LEGACY_ROOT"])
MGD = ROOT / "15_MGD_CoreBranch_BiologyDirect"
UPGRADE = MGD / "02_analysis" / "pure_comp_upgrade_2026-08-31"
RAW = UPGRADE / "data" / "raw"
EXTRACTED = UPGRADE / "data" / "extracted"
RESULTS = UPGRADE / "results"
TABLES = RESULTS / "tables"
EFFECTS = TABLES / "gene_effects"
DETAILS = RESULTS / "gseapy_details"
for directory in (TABLES, EFFECTS, DETAILS):
    directory.mkdir(parents=True, exist_ok=True)

PHASE = ROOT / "00_Cross_Project_Integration" / "osfu_redesign_preflight_2026-08-25" / "phase0_5"
GMT = PHASE / "metadata" / "FROZEN_GENE_SETS_V1_2026-08-25.gmt"
INDEX = PHASE / "metadata" / "FROZEN_GENE_SET_INDEX_V1_2026-08-25.tsv"
C2 = PHASE / "results" / "tables" / "pure_comp_c2" / "C2_CONTRAST_CLASS_EFFECTS_2026-08-27.tsv"
C4 = PHASE / "results" / "tables" / "pure_comp_c4" / "C4_CELLTYPE_CLASS_RESPONSE_EFFECTS_2026-08-27.tsv"
C4_TERM = PHASE / "results" / "tables" / "pure_comp_c4" / "C4_CELLTYPE_TERM_RESPONSE_EFFECTS_2026-08-27.tsv"
EXISTING_GSEA = PHASE / "results" / "tables" / "module_prerank_extended" / "FROZEN_MODULE_PRERANK_RESULTS_2026-08-25.tsv"
GSE291177_TPM = PHASE / "data" / "raw" / "GSE291177" / "GSE291177_tpm_counts.txt.gz"

SEED = 20260831
PERMUTATIONS = 1000
PRIMARY_PROFILES = {
    ("GSE274498", "aged_vs_young"): "aging",
    ("GSE261036", "Awat2KO_vs_WT"): "Awat2_loss",
    ("GSE166784", "Hsd3b6KO_vs_WT"): "Hsd3b6_loss",
    ("GSE291177", "UVB_vs_control_in_WT"): "UVB",
    ("GSE17822", "MGD_vs_normal_sex_adjusted"): "clinical_MGD",
}
REGULATORY_PROFILES = {
    ("GSE274496", "GLI2_transgene_vs_WT"): "GLI2_activation",
    ("GSE291177", "transgene_by_UVB_interaction"): "MR_by_UVB",
    ("GSE111496", "androgen_by_LPS_LBP_interaction"): "androgen_by_inflammation",
}
DEFENSE_CLASSES = ["innate_neuroimmune", "interferon_positive_control", "adaptive_immune"]
FATE_CLASSES = [
    "lipid_metabolism",
    "secretion_proteostasis_ER",
    "epithelial_barrier_wound",
    "mitochondrial_oxidative",
]
PREEXISTING_PANELS = {
    "locked_inflammatory_defense_10": [
        "CXCL5", "CXCL1", "CXCL2", "CCL20", "SLPI", "S100A8", "IFITM1", "IFITM3", "IL1RN", "LCN2"
    ],
    # These two panels were already used in the outcome-blind MG spatial-localization analysis.
    "lipogenic_meibocyte_7": ["SCD", "SCD2", "FASN", "ELOVL3", "PLIN2", "PPARG", "AWAT2"],
    "ductal_epithelial_5": ["KRT5", "KRT14", "KRT19", "KRT8", "KRT18"],
}
SOURCE_URLS = {
    "GSE277020_raw_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277020/suppl/GSE277020_raw_counts.txt.gz",
    "GSE277020_tpm_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277020/suppl/GSE277020_tpm_counts.txt.gz",
    "GSE288952_18H_ExpressionBrowser.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288952/suppl/GSE288952_18H_ExpressionBrowser.txt.gz",
    "GSE288952_42H_ExpressionBrowser.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288952/suppl/GSE288952_42H_ExpressionBrowser.txt.gz",
    "GSE288952_66H_ExpressionBrowser.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288952/suppl/GSE288952_66H_ExpressionBrowser.txt.gz",
    "GSE289069_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289069/suppl/GSE289069_RAW.tar",
    "filelist.txt": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289069/suppl/filelist.txt",
    "PMC12798751_supplementaryFiles.zip": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12798751/supplementaryFiles",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def write_input_manifest() -> pd.DataFrame:
    rows = []
    for path in sorted(RAW.rglob("*")):
        if not path.is_file():
            continue
        rows.append(
            {
                "dataset_or_record": path.parent.name,
                "file_name": path.name,
                "local_path": str(path),
                "source_url": SOURCE_URLS.get(path.name, ""),
                "access_date": "2026-08-31",
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
                "raw_input_policy": "read_only",
            }
        )
    manifest = pd.DataFrame(rows)
    manifest.to_csv(UPGRADE / "data" / "MGD_DUAL_AXIS_UPGRADE_INPUT_MANIFEST_2026-08-31.tsv", sep="\t", index=False)
    return manifest


def bh(values: pd.Series | np.ndarray) -> np.ndarray:
    x = np.asarray(values, dtype=float)
    out = np.full(len(x), np.nan)
    valid = np.isfinite(x)
    if valid.any():
        out[valid] = multipletests(x[valid], method="fdr_bh")[1]
    return out


def load_gmt() -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    with GMT.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            sets[fields[0]] = [gene.upper() for gene in fields[2:] if gene]
    return sets


def audit_uvb_sample_reuse() -> pd.DataFrame:
    old = pd.read_csv(GSE291177_TPM, sep="\t", dtype=str)
    old_sample_cols = [c for c in old.columns if c.startswith(("C_WT_", "U_WT_"))]
    old_values = old[old_sample_cols].apply(
        lambda column: pd.to_numeric(column.str.replace(",", ".", regex=False), errors="coerce")
    )
    old_values.index = old["Gene"].astype(str).str.upper()
    old_values = old_values.groupby(level=0).mean()

    new_path = RAW / "GSE277020" / "GSE277020_tpm_counts.txt.gz"
    # The source is comma-delimited but some unquoted gene descriptions contain commas.
    # Parse the stable symbol at the left edge and the seven numeric sample fields at the right edge.
    parsed_rows = []
    with gzip.open(new_path, "rt", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\r\n").split(",")
        new_sample_cols = [c for c in header if c.startswith(("C_WT_", "U_WT_"))]
        for line in handle:
            parts = line.rstrip("\r\n").split(",")
            if len(parts) < len(new_sample_cols) + 2:
                continue
            parsed_rows.append([parts[0], *parts[-len(new_sample_cols):]])
    new = pd.DataFrame(parsed_rows, columns=["Gene", *new_sample_cols])
    new_values = new[new_sample_cols].apply(pd.to_numeric, errors="coerce")
    new_values.index = new["Gene"].astype(str).str.upper()
    new_values = new_values.groupby(level=0).mean()

    common_samples = sorted(set(old_sample_cols) & set(new_sample_cols))
    common_genes = sorted(set(old_values.index) & set(new_values.index))
    rows: list[dict[str, object]] = []
    for sample in common_samples:
        a = old_values.loc[common_genes, sample]
        b = new_values.loc[common_genes, sample]
        valid = a.notna() & b.notna()
        delta = (a[valid] - b[valid]).abs()
        rows.append(
            {
                "comparison": "GSE291177_vs_GSE277020",
                "sample": sample,
                "common_gene_count": int(valid.sum()),
                "pearson_r": stats.pearsonr(a[valid], b[valid]).statistic,
                "spearman_rho": stats.spearmanr(a[valid], b[valid]).statistic,
                "maximum_absolute_TPM_difference": float(delta.max()),
                "median_absolute_TPM_difference": float(delta.median()),
                "identical_sample_identifier": True,
            }
        )
    rows.append(
        {
            "comparison": "dataset_level",
            "sample": "ALL_WT_SAMPLES",
            "common_gene_count": len(common_genes),
            "pearson_r": np.nan,
            "spearman_rho": np.nan,
            "maximum_absolute_TPM_difference": np.nan,
            "median_absolute_TPM_difference": np.nan,
            "identical_sample_identifier": set(old_sample_cols) == set(new_sample_cols),
            "GSE291177_WT_sample_count": len(old_sample_cols),
            "GSE277020_sample_count": len(new_sample_cols),
            "common_sample_count": len(common_samples),
            "independence_decision": "SAME_WT_LIBRARIES_NOT_AN_INDEPENDENT_TRANSCRIPTOMIC_VALIDATION",
        }
    )
    output = pd.DataFrame(rows)
    output.to_csv(TABLES / "UVB_DATASET_DEPENDENCE_AUDIT_2026-08-31.tsv", sep="\t", index=False)
    return output


def parse_krox20_timepoint(path: Path, timepoint: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    frame = pd.read_csv(path, sep="\t", dtype=str)
    symbol = frame["Name"].astype(str).str.upper().str.strip()
    lfc_col = next(c for c in frame if c.endswith(" - Log fold change"))
    p_col = next(c for c in frame if c.endswith(" - P-value"))
    fdr_col = next(c for c in frame if c.endswith(" - FDR p-value"))
    max_col = next(c for c in frame if c.endswith(" - Max group means"))
    lfc = pd.to_numeric(frame[lfc_col].replace("#N/A", np.nan), errors="coerce")
    pvalue = pd.to_numeric(frame[p_col].replace("#N/A", np.nan), errors="coerce")
    padj = pd.to_numeric(frame[fdr_col].replace("#N/A", np.nan), errors="coerce")
    max_mean = pd.to_numeric(frame[max_col].replace("#N/A", np.nan), errors="coerce")
    p_for_z = pvalue.clip(lower=1e-300, upper=1)
    statistic = np.sign(lfc.fillna(0)) * stats.norm.isf(p_for_z / 2)
    effect = pd.DataFrame(
        {
            "dataset": "GSE288952",
            "tissue": "human_IHMGEC",
            "perturbation_family": "KROX20_differentiation",
            "contrast": f"KROX20_vs_GFP_{timepoint}",
            "gene": symbol,
            "effect": lfc,
            "se": np.nan,
            "statistic": statistic,
            "pvalue": pvalue,
            "padj": padj,
            "baseMean_proxy": max_mean,
            "method": "source_timepoint_differential_table_signed_normal_statistic",
        }
    )
    effect = effect.replace([np.inf, -np.inf], np.nan).dropna(subset=["gene", "effect", "statistic"])
    effect = effect[effect["gene"].ne("")].sort_values("baseMean_proxy", ascending=False).drop_duplicates("gene")

    tpm_cols = [c for c in frame if c.endswith(" - TPM")]
    tpm = frame[tpm_cols].apply(pd.to_numeric, errors="coerce")
    tpm.index = symbol
    tpm = tpm.loc[tpm.index != ""].groupby(level=0).mean()
    tpm.columns = [c.replace(" (GE) - TPM", "") for c in tpm.columns]
    return effect, tpm


def run_krox20_gene_effects() -> tuple[list[pd.DataFrame], pd.DataFrame]:
    effects: list[pd.DataFrame] = []
    all_tpm: list[pd.DataFrame] = []
    for timepoint in ("18H", "42H", "66H"):
        path = RAW / "GSE288952" / f"GSE288952_{timepoint}_ExpressionBrowser.txt.gz"
        effect, tpm = parse_krox20_timepoint(path, timepoint)
        effect_path = EFFECTS / f"GSE288952__KROX20_vs_GFP_{timepoint}.tsv"
        effect.to_csv(effect_path, sep="\t", index=False)
        effects.append(effect)
        all_tpm.append(tpm)
    shared = sorted(set.intersection(*(set(frame.index) for frame in all_tpm)))
    expression = pd.concat([frame.loc[shared] for frame in all_tpm], axis=1)
    expression.to_csv(TABLES / "GSE288952_KROX20_TPM_MATRIX_2026-08-31.tsv", sep="\t")
    return effects, expression


def run_krox20_gsea(effects: list[pd.DataFrame]) -> pd.DataFrame:
    gene_sets = load_gmt()
    term_to_class = pd.read_csv(INDEX, sep="\t").set_index("term")["module_class"].to_dict()
    outputs: list[pd.DataFrame] = []
    for effect in effects:
        contrast = str(effect["contrast"].iloc[0])
        rank = effect[["gene", "statistic", "effect"]].copy()
        rank = rank.sort_values(["statistic", "effect", "gene"], ascending=[False, False, True], kind="mergesort")
        jitter = max(1.0, float(rank["statistic"].abs().max())) * 1e-12
        rank["rank_score"] = rank["statistic"].to_numpy() + ((len(rank) - 1) / 2 - np.arange(len(rank))) * jitter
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
            outdir=str(DETAILS / contrast),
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
        result.insert(0, "contrast", contrast)
        result.insert(0, "dataset", "GSE288952")
        result["module_class"] = result["term"].map(term_to_class)
        outputs.append(result)
    combined = pd.concat(outputs, ignore_index=True)
    combined.to_csv(TABLES / "GSE288952_KROX20_FROZEN_MODULE_GSEA_2026-08-31.tsv", sep="\t", index=False)
    class_summary = (
        combined.assign(NES=pd.to_numeric(combined["NES"], errors="coerce"))
        .groupby(["dataset", "contrast", "module_class"], as_index=False)
        .agg(
            median_NES=("NES", "median"),
            mean_NES=("NES", "mean"),
            term_count=("term", "size"),
            minimum_fdr=("fdr_qvalue", lambda x: pd.to_numeric(x, errors="coerce").min()),
        )
    )
    class_summary.to_csv(TABLES / "GSE288952_KROX20_CLASS_TRAJECTORY_2026-08-31.tsv", sep="\t", index=False)
    return class_summary


def sample_module_scores(expression: pd.DataFrame) -> pd.DataFrame:
    log_tpm = np.log2(expression + 0.1)
    gene_sets = load_gmt()
    term_to_class = pd.read_csv(INDEX, sep="\t").set_index("term")["module_class"].to_dict()
    term_rows = []
    for timepoint in ("18H", "42H", "66H"):
        columns = [column for column in log_tpm if column.startswith(timepoint.lower().replace("H", "h"))]
        sub = log_tpm[columns]
        row_sd = sub.std(axis=1, ddof=1).replace(0, np.nan)
        z = sub.sub(sub.mean(axis=1), axis=0).div(row_sd, axis=0)
        for term, genes in gene_sets.items():
            mapped = sorted(set(genes) & set(z.index))
            values = z.loc[mapped].mean(axis=0)
            for sample, score in values.items():
                term_rows.append(
                    {
                        "sample": sample,
                        "timepoint": timepoint,
                        "vector": "KROX20" if "Krox20" in sample else "GFP",
                        "term": term,
                        "module_class": term_to_class[term],
                        "mapped_gene_count": len(mapped),
                        "term_score": score,
                    }
                )
    term_frame = pd.DataFrame(term_rows)
    term_frame.to_csv(TABLES / "GSE288952_KROX20_SAMPLE_TERM_SCORES_2026-08-31.tsv", sep="\t", index=False)
    class_frame = (
        term_frame.groupby(["sample", "timepoint", "vector", "module_class"], as_index=False)["term_score"]
        .median()
        .rename(columns={"term_score": "class_score"})
    )
    class_frame.to_csv(TABLES / "GSE288952_KROX20_SAMPLE_CLASS_SCORES_2026-08-31.tsv", sep="\t", index=False)

    comparisons = []
    for (timepoint, module_class), block in class_frame.groupby(["timepoint", "module_class"]):
        a = block.loc[block["vector"].eq("KROX20"), "class_score"].to_numpy()
        b = block.loc[block["vector"].eq("GFP"), "class_score"].to_numpy()
        comparisons.append(
            {
                "timepoint": timepoint,
                "module_class": module_class,
                "KROX20_mean": a.mean(),
                "GFP_mean": b.mean(),
                "mean_difference": a.mean() - b.mean(),
                "welch_t": stats.ttest_ind(a, b, equal_var=False).statistic,
                "welch_pvalue": stats.ttest_ind(a, b, equal_var=False).pvalue,
                "n_per_group": len(a),
            }
        )
    compare = pd.DataFrame(comparisons)
    compare["BH_qvalue_24_tests"] = bh(compare["welch_pvalue"])
    compare.to_csv(TABLES / "GSE288952_KROX20_SAMPLE_CLASS_CONTRASTS_2026-08-31.tsv", sep="\t", index=False)
    return compare


def exact_two_sided_group_difference(values: pd.Series, labels: pd.Series) -> tuple[float, float]:
    values = np.asarray(values, dtype=float)
    labels = np.asarray(labels, dtype=str)
    treated_n = int((labels == "KROX20").sum())
    observed = values[labels == "KROX20"].mean() - values[labels == "GFP"].mean()
    from itertools import combinations

    null = []
    indices = np.arange(len(values))
    for treated in combinations(indices, treated_n):
        mask = np.zeros(len(values), dtype=bool)
        mask[list(treated)] = True
        null.append(values[mask].mean() - values[~mask].mean())
    pvalue = np.mean(np.abs(null) >= abs(observed) - 1e-12)
    return float(observed), float(pvalue)


def krox20_preexisting_panel_analysis(expression: pd.DataFrame, effects: list[pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    log_tpm = np.log2(expression + 0.1)
    score_rows = []
    for timepoint in ("18H", "42H", "66H"):
        columns = [column for column in log_tpm if column.startswith(timepoint.lower().replace("H", "h"))]
        sub = log_tpm[columns]
        row_sd = sub.std(axis=1, ddof=1).replace(0, np.nan)
        z = sub.sub(sub.mean(axis=1), axis=0).div(row_sd, axis=0)
        for panel_name, genes in PREEXISTING_PANELS.items():
            mapped = sorted(set(genes) & set(z.index))
            scores = z.loc[mapped].mean(axis=0)
            for sample, value in scores.items():
                score_rows.append(
                    {
                        "sample": sample,
                        "timepoint": timepoint,
                        "vector": "KROX20" if "Krox20" in sample else "GFP",
                        "panel": panel_name,
                        "mapped_genes": len(mapped),
                        "panel_score": value,
                    }
                )
    scores = pd.DataFrame(score_rows)
    scores.to_csv(TABLES / "GSE288952_KROX20_PREEXISTING_PANEL_SAMPLE_SCORES_2026-08-31.tsv", sep="\t", index=False)
    comparisons = []
    for (timepoint, panel), block in scores.groupby(["timepoint", "panel"]):
        difference, exact_p = exact_two_sided_group_difference(block["panel_score"], block["vector"])
        comparisons.append(
            {
                "timepoint": timepoint,
                "panel": panel,
                "mapped_genes": int(block["mapped_genes"].iloc[0]),
                "KROX20_mean": block.loc[block["vector"].eq("KROX20"), "panel_score"].mean(),
                "GFP_mean": block.loc[block["vector"].eq("GFP"), "panel_score"].mean(),
                "mean_difference": difference,
                "exact_two_sided_pvalue_20_assignments": exact_p,
            }
        )
    comparison_frame = pd.DataFrame(comparisons)
    comparison_frame["BH_qvalue_9_tests"] = bh(comparison_frame["exact_two_sided_pvalue_20_assignments"])
    comparison_frame.to_csv(TABLES / "GSE288952_KROX20_PREEXISTING_PANEL_CONTRASTS_2026-08-31.tsv", sep="\t", index=False)

    core_rows = []
    core = set(PREEXISTING_PANELS["locked_inflammatory_defense_10"])
    for effect in effects:
        block = effect[effect["gene"].isin(core)].copy()
        core_rows.extend(block[["contrast", "gene", "effect", "statistic", "pvalue", "padj", "baseMean_proxy"]].to_dict("records"))
    core_frame = pd.DataFrame(core_rows)
    core_frame.to_csv(TABLES / "GSE288952_KROX20_LOCKED_CORE_GENE_EFFECTS_2026-08-31.tsv", sep="\t", index=False)
    return scores, comparison_frame, core_frame


def matched_random_core_panels(effects: list[pd.DataFrame], iterations: int = 10_000) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    core = set(PREEXISTING_PANELS["locked_inflammatory_defense_10"])
    rows = []
    for effect in effects:
        frame = effect.dropna(subset=["baseMean_proxy", "effect"]).copy()
        frame = frame[frame["baseMean_proxy"] > 0].copy()
        frame["abundance_bin"] = pd.qcut(np.log1p(frame["baseMean_proxy"]), q=10, labels=False, duplicates="drop")
        core_frame = frame[frame["gene"].isin(core)].copy()
        pools = {
            int(bin_id): group.loc[~group["gene"].isin(core), "gene"].tolist()
            for bin_id, group in frame.groupby("abundance_bin")
        }
        effect_map = frame.set_index("gene")["effect"].to_dict()
        observed = core_frame["effect"].mean()
        bin_requirements = core_frame["abundance_bin"].astype(int).value_counts().to_dict()
        random_means = []
        for _ in range(iterations):
            selected = []
            for bin_id, required in bin_requirements.items():
                pool = pools[int(bin_id)]
                selected.extend(rng.choice(pool, size=required, replace=False).tolist())
            random_means.append(np.mean([effect_map[gene] for gene in selected]))
        random_means = np.asarray(random_means, dtype=float)
        rows.append(
            {
                "contrast": effect["contrast"].iloc[0],
                "mapped_core_genes": len(core_frame),
                "observed_mean_log_fold_change": observed,
                "matched_random_iterations": iterations,
                "matched_random_mean": random_means.mean(),
                "matched_random_sd": random_means.std(ddof=1),
                "observed_empirical_percentile": np.mean(random_means < observed),
                "empirical_two_sided_pvalue": (1 + np.sum(np.abs(random_means) >= abs(observed))) / (iterations + 1),
            }
        )
    output = pd.DataFrame(rows)
    output.to_csv(TABLES / "GSE288952_KROX20_CORE_MATCHED_RANDOM_PANEL_AUDIT_2026-08-31.tsv", sep="\t", index=False)
    return output


def annotated_peak_genes(member_text: str, p_threshold: float = 0.01, distance: int = 10_000) -> set[str]:
    from io import StringIO

    frame = pd.read_csv(StringIO(member_text), sep="\t")
    frame = frame[pd.to_numeric(frame["P-value"], errors="coerce") <= p_threshold]
    genes: set[str] = set()
    for _, row in frame.iterrows():
        for annotation_col, distance_col in (("5' annotation", "5' distance"), ("3' annotation", "3' distance")):
            annotation = str(row.get(annotation_col, "")).strip().upper()
            dist = pd.to_numeric(row.get(distance_col), errors="coerce")
            if not annotation or annotation == "NAN" or not np.isfinite(dist) or abs(float(dist)) > distance:
                continue
            annotation = re.sub(r"^GENE:", "", annotation)
            if annotation.startswith("ENSG"):
                continue
            if re.fullmatch(r"[A-Z0-9._-]+", annotation):
                genes.add(annotation)
    return genes


def chip_target_analysis(effects: list[pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame]:
    tar_path = RAW / "GSE289069" / "GSE289069_RAW.tar"
    member_sets: dict[str, set[str]] = {}
    with tarfile.open(tar_path, "r") as archive:
        for member in archive.getmembers():
            if not member.isfile() or "Annotated" not in member.name:
                continue
            extracted = archive.extractfile(member)
            if extracted is None:
                continue
            with gzip.GzipFile(fileobj=extracted) as handle:
                text = handle.read().decode("utf-8", errors="replace")
            member_sets[member.name] = annotated_peak_genes(text)
    krox_names = sorted(name for name in member_sets if "Krox20" in name)
    control_names = sorted(name for name in member_sets if "GFP" in name or "blank-H3" in name)
    replicated = set.intersection(*(member_sets[name] for name in krox_names)) if krox_names else set()
    control_union = set.union(*(member_sets[name] for name in control_names)) if control_names else set()
    specific = replicated - control_union
    membership_rows = []
    for gene in sorted(set.union(*(member_sets.values()))):
        membership_rows.append(
            {
                "gene": gene,
                "KROX20_rep1": gene in member_sets[krox_names[0]] if len(krox_names) > 0 else False,
                "KROX20_rep2": gene in member_sets[krox_names[1]] if len(krox_names) > 1 else False,
                "replicated_KROX20_proximal": gene in replicated,
                "present_in_control_peak_gene_set": gene in control_union,
                "high_confidence_KROX20_specific_proximal": gene in specific,
            }
        )
    membership = pd.DataFrame(membership_rows)
    membership.to_csv(TABLES / "GSE289069_KROX20_PROXIMAL_TARGET_MEMBERSHIP_2026-08-31.tsv", sep="\t", index=False)

    enrichment_rows = []
    for effect in effects:
        universe = set(effect["gene"])
        targets = specific & universe
        for direction in ("UP", "DOWN"):
            if direction == "UP":
                de = set(effect.loc[(effect["padj"] < 0.05) & (effect["effect"] > 0), "gene"])
            else:
                de = set(effect.loc[(effect["padj"] < 0.05) & (effect["effect"] < 0), "gene"])
            a = len(targets & de)
            b = len(targets - de)
            c = len((universe - targets) & de)
            d = len((universe - targets) - de)
            odds, pvalue = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
            enrichment_rows.append(
                {
                    "contrast": effect["contrast"].iloc[0],
                    "direction": direction,
                    "tested_genes": len(universe),
                    "specific_proximal_targets_tested": len(targets),
                    "DE_genes": len(de),
                    "overlap": a,
                    "odds_ratio": odds,
                    "fisher_one_sided_pvalue": pvalue,
                }
            )
    enrichment = pd.DataFrame(enrichment_rows)
    enrichment["BH_qvalue_6_tests"] = bh(enrichment["fisher_one_sided_pvalue"])
    enrichment.to_csv(TABLES / "GSE289069_KROX20_DIRECT_TARGET_ENRICHMENT_2026-08-31.tsv", sep="\t", index=False)
    return membership, enrichment


def lipidomics_summary() -> tuple[pd.DataFrame, pd.DataFrame]:
    path = EXTRACTED / "PMC12798751" / "iovs-67-1-14_s007.xlsx"
    workbook = load_workbook(path, read_only=True, data_only=True)
    sheet = workbook.active
    rows = list(sheet.iter_rows(values_only=True))
    frame = pd.DataFrame(rows[1:], columns=rows[0])
    for column in ("pval", "UVB_avg", "UVB_sd", "non-UVB_avg", "non-UVB_sd"):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame = frame.dropna(subset=["name", "UVB_avg", "non-UVB_avg"])
    frame["lipid_class"] = frame["name"].astype(str).str.extract(r"^\s*([A-Za-z]+(?:-[IVX]+)?)", expand=False).str.upper()
    frame["log2_UVB_to_control_ratio"] = np.log2((frame["UVB_avg"] + 1e-12) / (frame["non-UVB_avg"] + 1e-12))
    frame["BH_qvalue"] = bh(frame["pval"])
    frame.to_csv(TABLES / "GSE277020_UVB_LIPID_SPECIES_EFFECTS_2026-08-31.tsv", sep="\t", index=False)

    summaries = []
    for lipid_class, block in frame.groupby("lipid_class"):
        positive = int((block["log2_UVB_to_control_ratio"] > 0).sum())
        n = int(block["log2_UVB_to_control_ratio"].notna().sum())
        summaries.append(
            {
                "lipid_class": lipid_class,
                "species_count": n,
                "median_log2_UVB_to_control_ratio": block["log2_UVB_to_control_ratio"].median(),
                "IQR_log2_ratio": block["log2_UVB_to_control_ratio"].quantile(0.75) - block["log2_UVB_to_control_ratio"].quantile(0.25),
                "positive_species_count": positive,
                "negative_species_count": n - positive,
                "sign_test_pvalue": stats.binomtest(positive, n=n, p=0.5).pvalue if n else np.nan,
                "BH_significant_species_count": int((block["BH_qvalue"] < 0.05).sum()),
            }
        )
    summary = pd.DataFrame(summaries)
    summary["BH_qvalue_across_lipid_classes"] = bh(summary["sign_test_pvalue"])
    summary.to_csv(TABLES / "GSE277020_UVB_LIPID_CLASS_SUMMARY_2026-08-31.tsv", sep="\t", index=False)
    return frame, summary


def extract_profile_rows(krox_class: pd.DataFrame) -> pd.DataFrame:
    c2 = pd.read_csv(C2, sep="\t")
    c4 = pd.read_csv(C4, sep="\t")
    existing = pd.read_csv(EXISTING_GSEA, sep="\t")
    rows = []

    # Two cell-resolved primary perturbations use MG-epithelial library-level class effects.
    for key, family in PRIMARY_PROFILES.items():
        dataset, contrast = key
        if dataset in {"GSE274498", "GSE261036"}:
            block = c4[(c4["dataset"] == dataset) & (c4["comparison"] == contrast) & (c4["celltype"] == "MG_epithelial")]
            for item in block.itertuples(index=False):
                rows.append(
                    {
                        "dataset": dataset,
                        "contrast": contrast,
                        "profile_label": family,
                        "profile_role": "primary_MGD_etiology",
                        "module_class": item.module_class,
                        "class_effect": item.class_response_effect,
                        "effect_scale": "cell_resolved_library_level_class_score_difference",
                        "inference_tier": item.inference_tier,
                    }
                )
        else:
            block = c2[(c2["dataset"] == dataset) & (c2["contrast"] == contrast)]
            for item in block.itertuples(index=False):
                rows.append(
                    {
                        "dataset": dataset,
                        "contrast": contrast,
                        "profile_label": family,
                        "profile_role": "primary_MGD_etiology",
                        "module_class": item.module_class,
                        "class_effect": item.median_NES,
                        "effect_scale": "median_frozen_term_NES",
                        "inference_tier": "dataset_level_rank_enrichment",
                    }
                )

    for key, label in REGULATORY_PROFILES.items():
        dataset, contrast = key
        block = existing[(existing["dataset"] == dataset) & (existing["contrast"] == contrast)].copy()
        block["NES"] = pd.to_numeric(block["NES"], errors="coerce")
        block = block.groupby("module_class", as_index=False)["NES"].median()
        for item in block.itertuples(index=False):
            rows.append(
                {
                    "dataset": dataset,
                    "contrast": contrast,
                    "profile_label": label,
                    "profile_role": "regulatory_projection",
                    "module_class": item.module_class,
                    "class_effect": item.NES,
                    "effect_scale": "median_frozen_term_NES",
                    "inference_tier": "dataset_level_rank_enrichment",
                }
            )

    for contrast, block in krox_class.groupby("contrast"):
        for item in block.itertuples(index=False):
            rows.append(
                {
                    "dataset": "GSE288952",
                    "contrast": contrast,
                    "profile_label": contrast.replace("KROX20_vs_GFP_", "KROX20_"),
                    "profile_role": "regulatory_projection",
                    "module_class": item.module_class,
                    "class_effect": item.median_NES,
                    "effect_scale": "median_frozen_term_NES",
                    "inference_tier": "human_IHMGEC_timepoint_rank_enrichment",
                }
            )

    profiles = pd.DataFrame(rows)
    # Standardize classes within a profile to make cell-resolved score differences and NES comparable only as geometry.
    profiles["within_profile_z"] = profiles.groupby(["dataset", "contrast"])["class_effect"].transform(
        lambda x: (x - x.mean()) / x.std(ddof=0) if x.std(ddof=0) > 0 else 0.0
    )
    profiles.to_csv(TABLES / "MGD_DUAL_AXIS_CLASS_PROFILES_2026-08-31.tsv", sep="\t", index=False)

    coordinates = []
    for keys, block in profiles.groupby(["dataset", "contrast", "profile_label", "profile_role", "effect_scale", "inference_tier"]):
        values = block.set_index("module_class")["within_profile_z"]
        coordinates.append(
            {
                "dataset": keys[0],
                "contrast": keys[1],
                "profile_label": keys[2],
                "profile_role": keys[3],
                "effect_scale": keys[4],
                "inference_tier": keys[5],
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
    coordinate_frame.to_csv(TABLES / "MGD_DUAL_AXIS_COORDINATES_2026-08-31.tsv", sep="\t", index=False)
    return profiles, coordinate_frame


def evaluate_frozen_gates(profiles: pd.DataFrame, coordinates: pd.DataFrame) -> pd.DataFrame:
    primary = profiles[profiles["profile_role"] == "primary_MGD_etiology"]
    wide_raw = primary.pivot(index="profile_label", columns="module_class", values="class_effect")
    innate_positive = int((wide_raw["innate_neuroimmune"] > 0).sum())
    fate_range = wide_raw[FATE_CLASSES].max(axis=0) - wide_raw[FATE_CLASSES].min(axis=0)
    fate_mixed = {c: bool((wide_raw[c] > 0).any() and (wide_raw[c] < 0).any()) for c in FATE_CLASSES}
    coord_primary = coordinates[coordinates["profile_role"] == "primary_MGD_etiology"]
    gates = [
        {
            "gate": "recurrent_innate_defense_direction",
            "criterion": "positive in at least 4 of 5 primary etiologic families",
            "observed": f"{innate_positive}/5 positive",
            "pass": innate_positive >= 4,
        },
        {
            "gate": "context_dependent_epithelial_fate",
            "criterion": "at least two fate classes show mixed directions across primary families",
            "observed": "; ".join(f"{c}={fate_mixed[c]}" for c in FATE_CLASSES),
            "pass": sum(fate_mixed.values()) >= 2,
        },
        {
            "gate": "two_dimensional_occupancy",
            "criterion": "primary profiles occupy both signs on epithelial-fate axis and span >=1.0 z units",
            "observed": f"min={coord_primary['epithelial_fate_axis'].min():.3f}; max={coord_primary['epithelial_fate_axis'].max():.3f}",
            "pass": bool(
                coord_primary["epithelial_fate_axis"].min() < 0
                and coord_primary["epithelial_fate_axis"].max() > 0
                and coord_primary["epithelial_fate_axis"].max() - coord_primary["epithelial_fate_axis"].min() >= 1.0
            ),
        },
    ]
    gate_frame = pd.DataFrame(gates)
    gate_frame.to_csv(TABLES / "MGD_DUAL_AXIS_FROZEN_GATE_SCORECARD_2026-08-31.tsv", sep="\t", index=False)
    fate_range.rename("raw_effect_range").to_csv(TABLES / "MGD_PRIMARY_FATE_CLASS_RANGE_2026-08-31.tsv", sep="\t")
    return gate_frame


def primary_term_effect_matrix() -> pd.DataFrame:
    c4_term = pd.read_csv(C4_TERM, sep="\t")
    existing = pd.read_csv(EXISTING_GSEA, sep="\t")
    existing["NES"] = pd.to_numeric(existing["NES"], errors="coerce")
    rows = []
    for (dataset, contrast), family in PRIMARY_PROFILES.items():
        if dataset in {"GSE274498", "GSE261036"}:
            block = c4_term[
                (c4_term["dataset"] == dataset)
                & (c4_term["comparison"] == contrast)
                & (c4_term["celltype"] == "MG_epithelial")
            ]
            for item in block.itertuples(index=False):
                rows.append(
                    {
                        "dataset": dataset,
                        "contrast": contrast,
                        "profile_label": family,
                        "term": item.term,
                        "module_class": item.module_class,
                        "term_effect": item.term_response_effect,
                        "effect_scale": "cell_resolved_library_level_term_score_difference",
                    }
                )
        else:
            block = existing[(existing["dataset"] == dataset) & (existing["contrast"] == contrast)]
            for item in block.itertuples(index=False):
                rows.append(
                    {
                        "dataset": dataset,
                        "contrast": contrast,
                        "profile_label": family,
                        "term": item.term,
                        "module_class": item.module_class,
                        "term_effect": item.NES,
                        "effect_scale": "term_NES",
                    }
                )
    output = pd.DataFrame(rows)
    output.to_csv(TABLES / "MGD_PRIMARY_TERM_EFFECTS_FOR_STABILITY_2026-08-31.tsv", sep="\t", index=False)
    return output


def gate_metrics_from_class_matrix(class_matrix: pd.DataFrame) -> dict[str, object]:
    innate_positive = int((class_matrix["innate_neuroimmune"] > 0).sum())
    fate_mixed_count = sum(
        bool((class_matrix[column] > 0).any() and (class_matrix[column] < 0).any()) for column in FATE_CLASSES
    )
    standardized = class_matrix.apply(
        lambda row: (row - row.mean()) / row.std(ddof=0) if row.std(ddof=0) > 0 else row * 0,
        axis=1,
    )
    fate_axis = standardized[FATE_CLASSES].median(axis=1)
    recurrence_threshold = math.ceil(0.8 * len(class_matrix))
    recurrence_pass = innate_positive >= recurrence_threshold
    branch_pass = fate_mixed_count >= 2
    occupancy_pass = bool(
        fate_axis.min() < 0 and fate_axis.max() > 0 and fate_axis.max() - fate_axis.min() >= 1.0
    )
    return {
        "family_count": len(class_matrix),
        "innate_positive_count": innate_positive,
        "recurrence_threshold": recurrence_threshold,
        "mixed_fate_class_count": fate_mixed_count,
        "fate_axis_min": fate_axis.min(),
        "fate_axis_max": fate_axis.max(),
        "fate_axis_range": fate_axis.max() - fate_axis.min(),
        "recurrence_pass": recurrence_pass,
        "branch_pass": branch_pass,
        "occupancy_pass": occupancy_pass,
        "all_three_pass": recurrence_pass and branch_pass and occupancy_pass,
    }


def term_bootstrap_and_leave_one_family_out(iterations: int = 10_000) -> tuple[pd.DataFrame, pd.DataFrame]:
    term_effects = primary_term_effect_matrix()
    rng = np.random.default_rng(SEED)
    profile_labels = list(PRIMARY_PROFILES.values())
    module_classes = sorted(term_effects["module_class"].unique())
    grouped = {
        (profile, module_class): block["term_effect"].dropna().to_numpy(dtype=float)
        for (profile, module_class), block in term_effects.groupby(["profile_label", "module_class"])
    }
    bootstrap_rows = []
    for iteration in range(iterations):
        matrix = pd.DataFrame(index=profile_labels, columns=module_classes, dtype=float)
        for profile in profile_labels:
            for module_class in module_classes:
                values = grouped[(profile, module_class)]
                matrix.loc[profile, module_class] = np.median(rng.choice(values, size=len(values), replace=True))
        metrics = gate_metrics_from_class_matrix(matrix)
        metrics["iteration"] = iteration + 1
        bootstrap_rows.append(metrics)
    bootstrap = pd.DataFrame(bootstrap_rows)
    summary = pd.DataFrame(
        [
            {
                "iterations": iterations,
                "recurrence_pass_fraction": bootstrap["recurrence_pass"].mean(),
                "branch_pass_fraction": bootstrap["branch_pass"].mean(),
                "occupancy_pass_fraction": bootstrap["occupancy_pass"].mean(),
                "all_three_pass_fraction": bootstrap["all_three_pass"].mean(),
                "median_innate_positive_families": bootstrap["innate_positive_count"].median(),
                "median_mixed_fate_classes": bootstrap["mixed_fate_class_count"].median(),
                "median_fate_axis_range": bootstrap["fate_axis_range"].median(),
            }
        ]
    )
    summary.to_csv(TABLES / "MGD_DUAL_AXIS_TERM_BOOTSTRAP_SUMMARY_2026-08-31.tsv", sep="\t", index=False)

    observed_matrix = term_effects.pivot_table(
        index="profile_label", columns="module_class", values="term_effect", aggfunc="median"
    )
    loo_rows = []
    for omitted in observed_matrix.index:
        metrics = gate_metrics_from_class_matrix(observed_matrix.drop(index=omitted))
        metrics["omitted_family"] = omitted
        loo_rows.append(metrics)
    loo = pd.DataFrame(loo_rows)
    loo.to_csv(TABLES / "MGD_DUAL_AXIS_LEAVE_ONE_FAMILY_OUT_2026-08-31.tsv", sep="\t", index=False)
    return summary, loo


def non_mg_specificity_geometry() -> pd.DataFrame:
    c2 = pd.read_csv(C2, sep="\t")
    primary = c2[c2["contrast_role"] == "primary_disease_or_injury"].copy()
    primary["context"] = np.where(primary["tissue"].eq("MG"), "MG_or_HMGEC", "non_MG_ocular")
    primary["within_profile_z"] = primary.groupby(["dataset", "contrast"])["median_NES"].transform(
        lambda x: (x - x.mean()) / x.std(ddof=0) if x.std(ddof=0) > 0 else 0.0
    )
    rows = []
    for keys, block in primary.groupby(["dataset", "contrast", "tissue", "perturbation_family", "context"]):
        values = block.set_index("module_class")["within_profile_z"]
        rows.append(
            {
                "dataset": keys[0],
                "contrast": keys[1],
                "tissue": keys[2],
                "perturbation_family": keys[3],
                "context": keys[4],
                "defense_axis": values.reindex(DEFENSE_CLASSES).median(),
                "epithelial_fate_axis": values.reindex(FATE_CLASSES).median(),
            }
        )
    output = pd.DataFrame(rows)
    output.to_csv(TABLES / "OCULAR_CONTEXT_DUAL_AXIS_SPECIFICITY_2026-08-31.tsv", sep="\t", index=False)
    return output


def main() -> None:
    input_manifest = write_input_manifest()
    dependence = audit_uvb_sample_reuse()
    effects, expression = run_krox20_gene_effects()
    krox_class = run_krox20_gsea(effects)
    sample_contrasts = sample_module_scores(expression)
    panel_scores, panel_contrasts, core_gene_effects = krox20_preexisting_panel_analysis(expression, effects)
    matched_random = matched_random_core_panels(effects)
    chip_membership, chip_enrichment = chip_target_analysis(effects)
    lipid_species, lipid_classes = lipidomics_summary()
    profiles, coordinates = extract_profile_rows(krox_class)
    gates = evaluate_frozen_gates(profiles, coordinates)
    bootstrap_summary, leave_one_out = term_bootstrap_and_leave_one_family_out()
    specificity = non_mg_specificity_geometry()

    manifest = {
        "analysis_date": "2026-08-31",
        "seed": SEED,
        "gsea_permutations": PERMUTATIONS,
        "python": __import__("sys").version,
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "scipy": __import__("scipy").__version__,
        "gseapy": gseapy.__version__,
        "frozen_gmt_sha256": sha256(GMT),
        "frozen_index_sha256": sha256(INDEX),
        "source_dependence_decision": dependence.iloc[-1].get("independence_decision"),
        "krox20_effect_rows": int(sum(len(x) for x in effects)),
        "krox20_class_rows": len(krox_class),
        "krox20_sample_contrast_rows": len(sample_contrasts),
        "krox20_preexisting_panel_score_rows": len(panel_scores),
        "krox20_preexisting_panel_contrast_rows": len(panel_contrasts),
        "krox20_core_gene_effect_rows": len(core_gene_effects),
        "krox20_matched_random_rows": len(matched_random),
        "chip_membership_rows": len(chip_membership),
        "chip_enrichment_rows": len(chip_enrichment),
        "lipid_species_rows": len(lipid_species),
        "lipid_class_rows": len(lipid_classes),
        "dual_axis_profile_rows": len(profiles),
        "dual_axis_coordinate_rows": len(coordinates),
        "frozen_gate_pass_count": int(gates["pass"].sum()),
        "frozen_gate_count": len(gates),
        "term_bootstrap_iterations": int(bootstrap_summary["iterations"].iloc[0]),
        "term_bootstrap_all_three_pass_fraction": float(bootstrap_summary["all_three_pass_fraction"].iloc[0]),
        "leave_one_family_out_all_three_pass_count": int(leave_one_out["all_three_pass"].sum()),
        "specificity_profile_count": len(specificity),
        "raw_input_file_count": len(input_manifest),
        "script_sha256": sha256(Path(__file__)),
    }
    path = RESULTS / "MGD_DUAL_AXIS_UPGRADE_RUN_MANIFEST_2026-08-31.json"
    path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
