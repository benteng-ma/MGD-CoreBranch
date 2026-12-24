# Matched pathway resampling for the comparison of MGD models

This exploratory sensitivity analysis was added on 24 December 2026 after inspection of the observed model ranks. The question was how often a model ranked nearest to the clinical reference on two axes and farthest across eight response classes in the same draw of pathways.

## Reproduction

The original run used Python 3.13.11 and NumPy 2.3.5 on Windows. Run from this directory with assertions enabled. No network access is needed.

    python matched_resampling.py --output replay
    python verify_draws.py --results replay

The first script uses NumPy. The second uses the standard library to check input and output hashes and independently reconstruct the 80,000 model distances from recorded pathway indices. To verify the archived output directly, run the second script without arguments. It writes a verification record in the checked directory.

## Data and checks

The four input tables dated 1 September 2026 are copies of the archived derived tables. The input observed_distances.tsv records the previous model comparison. Only its observed ranks and distances are used. Input files are checked by SHA-256 before analysis. All five primary contexts have the same 30 unique class and pathway keys. No clinical records or new datasets are added.

Full-panel checks compare 40 class medians, 40 standardized class values, 10 coordinates, 30 pairwise metrics and 16 model-to-clinical distances and ranks with the archived estimates. All 136 values agreed within 1e-10. Rank 1 means the smallest Euclidean distance to the GSE17822 clinical profile among aging, Awat2 loss, Hsd3b6 loss and wild-type rat UVB exposure. Ranks are compared within each representation. The absolute distance scales differ.

## Resampling

1. Sort classes lexicographically, then pathway names within each class. Each draw samples 3, 5, 4, 2, 4, 4, 5 and 3 pathway indices with replacement in the eight sorted classes, respectively. Each class keeps its original size. The same selected pathways, with the same multiplicities, are used for all five contexts. NumPy default_rng uses PCG64 with seed 20260831. The loop proceeds by iteration and then by class. The original independent resampling procedure is unchanged in the historical analyses.
2. Take the median of the selected term effects within each context and class. Center and scale the eight class medians separately in each context using the population standard deviation. Record an invalid draw if a context cannot be standardized.
3. Compute the defense coordinate as the median of the standardized innate, interferon and adaptive immune values. The fate coordinate is the median of the standardized lipid, barrier, secretory and mitochondrial values. The sensory class contributes to scaling and to the full eight-class profile. Compute Euclidean distances to the clinical profile in both representations using the same draw. Rankings describe sensitivity to the representation, including the grouping and weighting of the classes.
4. Distances within 1e-10 of one another are considered tied. Tied models receive lower and upper rank bounds. Only an unambiguous rank enters a strict marginal count or transition. Invalid draws would receive zero rank bounds. All 10,000 iterations were valid, and no ties occurred. The transition tables contain all combinations for all four models.

## Reading the files

- baseline_checks.tsv and observed_ranks.tsv report the original-profile checks and observed rankings.
- term_keys.tsv maps one-based class identifiers and zero-based within-class indices to the frozen pathway names. draws.tsv contains each of the 30 selected indices for every iteration. The header c1_draw2 means the second selection in class 1.
- draw_ranks.tsv contains four rows per draw, with both distances and both sets of rank bounds. draw_status.tsv records failures and ties.
- transitions.tsv contains the four 4-by-4 tables. marginals.tsv gives the rank frequencies within each representation. Fractions use all 10,000 draws.
- summary.tsv gives the count for strict first place on two axes, strict fourth place across eight classes and their joint occurrence. The columns fraction_if_first and fraction_if_fourth condition on the corresponding marginal event. They have different denominators from fraction_all.
- provenance.json records software and checksums. verification.json reports the independent recalculation from the archived draws.

## Interpretation

UVB ranked first on two axes in 3,822 draws and fourth across eight classes in 8,105 draws. Both occurred together in 3,113 of 10,000 draws (31.13%). Among draws with UVB first on the two axes, it ranked fourth in 3,113 of 3,822 (81.45%). This conditional fraction should always be labeled with its denominator. Across eight classes, UVB was nearest in 47 draws (0.47%). Hsd3b6 loss and aging were nearest in 4,617 and 4,218 draws, respectively.

The earlier two-axis estimate of 3,880 out of 10,000 arose from separate pathway sampling in each context. The present matched analysis answers a different question. The original 80% reference concerned the two-axis framework and is unrelated to these descriptive rank frequencies. Gene sets overlap, and all donors, libraries, effect estimates and class definitions were held fixed. Draws express sensitivity to pathway composition. They provide no new independent observations or patient-level validation.

