# Figure S9

Run python render.py with Arial, NumPy, pandas, Pillow and Matplotlib installed. Exact drawing versions and font and file checksums are recorded in export.json. The script verifies the supplied TSV files via sources.json. The input tables are byte-identical copies of the corresponding analysis outputs. Matplotlib was used for the custom dot placement and aligned side-by-side summaries. The drawing script performs no model fitting and uses no generative imagery.

The output directory contains vector PDF and SVG and matching 600 dpi RGB PNG and LZW TIFF files. Use --preview for a compact PNG.

## Interpretation

In the filtered clinical analysis, expression values constant across all retained samples were removed from gene rankings for enrichment. The test of individual genes retained all genes for multiple-testing correction. The WT UVB reference was fixed.

Panel A uses the eight clinical class medians in the filtered analysis, alongside the original wild-type UVB class medians. Each small circle represents one omitted participant. Overlapping values are separated vertically. Horizontal positions are not adjusted. The omission sets overlap and provide no independent cohort.

Panel B shows frequencies for the two matched analyses. Both used 10,000 draws with shared terms across contexts. The three columns show rank one in two dimensions, rank four across eight classes and the two ranks occurring together in the same draw. All denominators are 10,000.

Panel C uses the union of pathways with full-cohort GSEA FDR q below 0.05 under the original or filtered analysis. Four pathways meet the criterion under both. Displayed q values below 0.001 include empirical estimates of zero. All 30 pathways per analysis are available in the included clinical term tables. These FDR values concern pathways, not class medians or single genes.

