# Figure 9 and graphical abstract

These data figures draw on eight small tables from the analysis archive. Keep this directory intact. Run the following command in a writable copy.

    python render.py

Use Python 3 with NumPy, pandas, Matplotlib, Pillow and Arial (regular and bold). See export.json for the exact versions and SHA-256 checksums used for the archived release. For light previews, add `--preview`. The script verifies the SHA-256 checksum of each input and checks the full ranks, omissions, joint counts, denominators and clinical gene result before drawing. It also checks text boundaries and intersections.

The vector PDFs have embedded TrueType fonts. The SVG files require Arial. Each RGB TIFF was exported with LZW compression at 600 dpi. The corresponding PNGs have the same raster values. The graphical abstract was designed at 130 mm width. The delivery checks in validation.json refer to the original export. The preferred production files are the separate PDFs.

## Inputs and interpretation

Source paths in sources.json are relative to the analysis archive. This script supersedes the earlier layout of Figure 9 in art/render.py. Figure S8 still uses the earlier script. Rendering uses Matplotlib to pair multiple rankings with a joint-frequency matrix and align the same summary values across the two outputs. Neither a model fit nor a new resampling run is performed during rendering.

- **A** uses the original pairwise distances. Rank 1 indicates the shortest Euclidean distance to the human profile *within* a representation. Distances cannot be compared between representations.
- **B** shows medians of normalized enrichment scores (NES) in the wild-type rat UVB comparison and the age- and sex-adjusted human comparison. Values precede within-profile scaling. The legend distinguishes the diamond for UVB from the circle for human MGD. Endpoints with very similar scores are offset vertically to avoid overlap. The class profiles and the clinical estimates in loo_classes.tsv agree within numerical tolerance.
- **C** uses loo_ranks.tsv. The full cohort is followed by six separate control omissions (C1–C6) and six separate MGD omissions (M1–M6). Purple bold labels indicate omissions that changed the UVB rank pair. The 12 fits overlap. They do not represent additional participants.
- **D** uses transitions.tsv and summary.tsv. Rows correspond to ranks on two axes and columns to ranks across eight classes in the same draw. The interior cells share the frequency scale of Figure S8. The margins report totals independent of that color scale. All percentages have a denominator of 10 000 shared pathway draws. The outline marks the original rank pair (3113 draws, 31.13%). The last column of rank values totals 8105 draws (81.05%) with UVB ranked fourth regardless of its rank on two axes.

The graphical abstract selects four of eight classes to illustrate agreement and discordance in the signs of the original scores. Its selected classes are lipid metabolism, innate immunity, epithelial barrier and wound repair, and secretion and protein homeostasis. Orange and blue distinguish positive and negative values, respectively. These are descriptive transcriptomic comparisons. In the 12-person cohort, no gene met the Benjamini–Hochberg threshold of 0.05. The clinical statement and counts use loo_fits.tsv. The pathway count uses term_classes.tsv. The full-cohort analysis here uses the original gene ranks. Figure S9 gives the sensitivity analysis excluding genes that are constant across samples from pathway ranking.

The scripts do not generate or manipulate primary experimental images. All marks are drawn from the archived tables and study metadata. The graphical abstract reuses the numerical inputs in a separate layout.
