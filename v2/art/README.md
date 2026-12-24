# Figures 9 and S8

Use Python with NumPy, pandas, Matplotlib, Pillow and Arial. The exact drawing environment, font checksum and exported file checksums are in export.json. From the directory containing this file, run

    python render.py

The script verifies the input checksums in sources.json, then writes both figures to output in four formats. Each RGB TIFF has LZW compression at 600 dpi and matches the corresponding RGB PNG. PDF and SVG exports use vector geometry. The SVG requires Arial. Add --preview for compact PNGs only.

Matplotlib was used for custom rank charts, paired columns and jointly scaled heatmaps driven by the same reproducible tables. No generative images or model fitting are involved in the drawing script. The included input directory is sufficient for plotting.

## Inputs and panel definitions

The two original profile TSV files have their original version dates. Full-sample distances in Figure 9A are ranked within each representation. The data shown in Figure 9B are class medians of normalized enrichment scores before centering and scaling. These are directional summaries. They are not tests of cross-species differences.

The clinical tables loo_ranks.tsv and loo_classes.tsv supply Figure 9C and Figure S8C. Full denotes the original cohort. C1 to C6 identify one control omission per analysis. M1 to M6 identify one MGD omission per analysis. The paired columns Two and Eight show ranks on two axes and across eight classes, respectively. The same omission labels apply to both panels. Each contrast uses the remaining specimens. Omission fits overlap and cannot be interpreted as independent clinical studies.

The joint tables transitions.tsv and summary.tsv supply Figure 9D and Figure S8D–F. These panels share a frequency scale. Rows represent the rank on two axes and columns the rank across eight classes for the same draw. Each cell gives the count and percentage of all 10,000 draws. Rank 1 is nearest to the clinical profile. The orange border marks the observed UVB rank pair. The same resampled pathway terms and multiplicities were used in all five profiles within each draw.

In Figure S8A, two_axis_resample_ranks.tsv instead describes earlier draws in which terms were sampled independently in each context and class. Figure S8B uses class_omission_ranks.tsv with seven fixed standardized coordinates retained in turn. These earlier sensitivity checks are distinct from the joint rank analysis.

All new TSVs are copies of the corresponding clinical or matched analysis outputs. Earlier pairwise and class tables and both earlier sensitivity tables are identified as old in the source manifest. All results are descriptive.

