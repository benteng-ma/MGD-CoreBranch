# GSE17822 clinical profile sensitivity analysis

This directory tests the influence of each human specimen on an exploratory model comparison. The experimental profiles stay fixed. The 12 overlapping subsets are sensitivity checks in the original cohort and furnish no independent clinical validation.

## Reproduce the analysis from bundled inputs

Use Python 3.13.11 and the versions in requirements.txt. The reference run used 64-bit Windows and the NumPy 2.5.1 wheel. From this directory, in a clean environment, run the commands below. To preserve the supplied results, write to different folders.

    python -m pip install -r requirements.txt
    python run_clinical.py --output replay_original
    python run_clinical.py --constant-qc --output replay_qc
    python summarize.py replay_original replay_qc
    python check_numerics.py --output replay_numerics.json

Compare the two folders with results and qc, respectively. No network access is required after installing dependencies. The software may warn of ties in the preranked statistics. The archived calculation is deliberately sensitive to floating-point effects. The original path checks the full cohort against archived values before proceeding. If the check fails, inspect the environment and use check_numerics.py to diagnose the discrepancy. Do not adapt the threshold. The constant-filtered analysis has a separate output directory and can be run independently.

## Inputs

The source was the public GEO series [GSE17822](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17822), on platform [GPL6947](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6947). The series matrix and platform annotation were used as deposited. Study-level provenance and SHA-256 hashes appear in input/source_hashes.json.

The optional preparation script takes a source directory with data/raw/GSE17822/GSE17822_series_matrix.txt.gz, data/raw/platform_annotations/GPL6947.annot.gz, and the archived metadata files named in the script. It also requires the archived tables_v3 folder and observed_distances.tsv from the profile comparison. This optional upstream step uses the original archive structure. The compact inputs supplied here are sufficient for the participant omissions.

    python prepare_inputs.py --phase PATH_TO_PHASE --tables PATH_TO_TABLES_V3 --comparisons PATH_TO_OBSERVED_DISTANCES_TSV --dest new_input

Probes were matched to the first annotation for each probe ID. Gene symbols were uppercased and empty or ambiguous entries containing triple slashes or a semicolon were excluded. Log2(signal + 1) was averaged across probes for each retained symbol. This operation acts on individual samples, so subsetting the resulting matrix is equivalent to deleting the relevant sample before probe collapse. The complete matrix has 19,593 rows and 12 columns.

- input/expression.npz contains processed log-expression, symbols, coded sample labels, disease status, sex coding and age. The public GEO sample keys, ages, sex and disease groups were cross-checked using the raw series matrix, the archived metadata and the original sample table. C1 through C6 denote controls and M1 through M6 denote cases in the order of their respective columns in the source matrix. No identity linkage, clinical severity imputation or inference of group membership from order was performed. The sample group labels came from metadata.
- input/frozen.gmt and input/term_classes.tsv encode the fixed 30 pathways and eight classes.
- input/reference.npz, ref_gsea.tsv, ref_profiles.tsv, ref_axes.tsv and ref_ranks.tsv provide the archived checks. The four fixed experimental profiles are taken from ref_profiles.tsv.

## Computation

For the full cohort and each of the 12 omissions, fit gene-wise ordinary least squares on disease status, sex, an intercept and age centered within the retained cohort. All 13 designs had rank four. Two-sided t tests use eight residual degrees of freedom in the full sample and seven in each omission. Use the Benjamini–Hochberg procedure on the 19,593 original gene rows.

The archived calculation in results reproduces the historical procedure. Exactly constant expression rows have no estimable ordinary t statistic. In the archived calculation tiny numerical residuals yielded nonzero, implementation-dependent statistics for these rows. The complete cohort contains 1,492 such rows. The original software produced a common t of approximately 0.689. A separate NumPy 2.3.5 environment produced approximately 2.165 for the same constant rows. The JSON files named numeric_check_numpy_* record the diagnosis. The only nonconstant gene with a discrepancy greater than 1e-10 had a difference of approximately 3.46e-10, reflecting a very small expression range. The archived calculation is retained for transparency.

The qc analysis identifies constant rows independently in each fit using exact equality of the maximum and minimum expression. Assign them a neutral t of zero and P of one by convention, retaining all 19,593 rows in the BH denominator. Exclude those rows only from the enrichment rankings. No low-variance threshold is applied to variable genes. The two analyses retain the same sample definitions, four experimental profiles and 30 pathway names.

Order the input by descending disease t statistic and then gene symbol. GSEApy can reorder equal statistics during its own sorting step. Use preranked enrichment with 1,000 permutations, weight 1, gene-set sizes from 5 to 500, one thread and seed 20260831. No jitter is added. As in the archived analysis, the median of the normalized enrichment scores (NES) within a response class defines its signed effect. Center and scale the eight class effects using their within-profile mean and population standard deviation. The defense axis is the median of the standardized innate, adaptive and interferon classes. The epithelial fate axis is the median of the standardized lipid, barrier, secretion and mitochondrial classes. The sensory class contributes to standardization and to the eight-class profile.

Compute Euclidean distances to the clinical profile within each representation. Smaller distances rank first, with average ranks in the event of exact ties. There were no tied model distances in these data. Distances on different scales should not be compared numerically. The two axes here represent a clinical contrast across the cohort and are distinct from the previously reported regression on participant-level pathway scores.

## Files in each result directory

- loo_fits.tsv contains group sizes, gene-level multiplicity results, constant-row checks, duplicate-statistic fractions, and two clinical coordinates.
- loo_terms.tsv contains all 390 pathway results. A reported empirical enrichment q of zero reflects finite permutations.
- loo_classes.tsv contains the eight raw clinical class medians and standardized coordinates in all 13 fits.
- loo_ranks.tsv contains both distances, both ranks and the eight-class cosine for every model in every fit.
- loo_rank_summary.tsv and loo_class_summary.tsv summarize omissions only, excluding the full-cohort row. Direction counts refer to median NES signs, not pathway significance.
- replay_checks.json records versions and diagnostic checks. The original run also checks all full-cohort gene statistics, enrichment estimates, class profiles, axes and rankings against the archive.

The full cohort and nine of the 12 omissions gave the UVB model rank 1 on two axes and rank 4 on eight classes in both analyses. Removing C2 or C3 gave ranks 3 and 3. Removing M1 gave ranks 3 and 1. Other model rankings and some class signs were sensitive to constant-row handling. The original full-cohort minimum gene-level adjusted P was 0.942195 and the constant-corrected minimum was 1. No gene reached BH q below 0.05 in any fit of either analysis. None of these analyses adjusts for the surgical indications or establishes clinical prediction.

