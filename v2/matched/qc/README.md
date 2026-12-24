# Numerical sensitivity check for the matched pathway analysis

This check changes one input to the matched pathway analysis. It substitutes the 30 full-sample clinical normalized enrichment scores (NES) from the clinical constant-gene sensitivity analysis. All four model profiles, class assignments, term indices and iteration order are fixed. The clinical input uses exactly constant genes with P = 1 for the original gene-level multiple-testing family and excludes them from the enrichment ranking. The unmodified outputs in the parent directory remain available.

## Running the check

Keep the parent matched directory, including its inputs and results, intact. From this directory run the following command using Python and NumPy.

    python -B recheck_matched.py --output replay
    python -B verify_qc.py --results replay

The optional argument --import-full accepts the directory containing the four constant-gene clinical tables loo_terms.tsv, loo_ranks.tsv, loo_classes.tsv and loo_fits.tsv. It rebuilds the bundled full-panel inputs from rows with run equal to Full. This step is unnecessary for a standard replay. No individual omission is used here, and no new random numbers are generated.

The code first reproduces the original 10,000 matched pathway draws and checks every model's observed distance and rank bounds against the stored draw-level files. It then replaces the clinical column by class and term name. The corrected full-panel class medians, standardized class values, defense and fate coordinates, model distances and model ranks must agree with the corresponding clinical output within 1e-10. Original experimental class medians, standardized values and coordinates remain unchanged through all 10,000 draws.

Read the parent README for definitions of the rank frequencies and handling of ties. The table same_draw_comparison.tsv counts strict two-axis-first to eight-class-fourth transitions under both versions, only the original, only the numerical check, or neither, using the same draw identifier. These two versions use the same participants, pathways and draws. Report sensitivity of the findings to numerical handling without describing the second version as an independent confirmation.

The full-panel model ranks were unchanged. Under the constant-gene check UVB ranked first on the two axes in 3,879 draws, fourth across the eight classes in 8,077 and both in 3,132. The joint frequency was 31.32%, compared with 31.13% under the original procedure. Of the 10,000 matched draws, 2,942 showed the first-to-fourth transition under both procedures, 171 only in the original analysis and 190 only in the numerical check. The separate standard-library verifier reconstructed all 80,000 distances and checked model ranks and transition counts using the archived indices.

