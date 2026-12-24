# Reproducing the model comparisons

Use an unpacked copy of the v2 directory. Run `python verify.py` here before generating new files. The checker compares SHA-256 values for the distributed files. It allows extra output files. Use the commands in each module's README from that module directory, with assertions enabled. The resampling and clinical analyses require separate Python environments.

## Analysis order

1. Read [sensitivity_scope.md](sensitivity_scope.md) for the exploratory questions. The August plan in archive predates the December sensitivity work. Statements of intent in the historical plan do not establish that its criteria were met.
2. Run [clinical](clinical/README.md) with Python 3.13.11 and the versions in clinical/requirements.txt, including NumPy 2.5.1. The inputs include the deposited GSE17822 signals after processing, study codes, group, age and sex for the adjusted models, the fixed gene sets and reference tables. The workflow fits the full cohort and each omission, repeats the fits with explicit treatment of constant genes and retains the original gene testing family. Differences across numerical libraries may affect tied ranks. Keep the original numerical checks enabled.
3. Run [matched](matched/README.md) and [matched/qc](matched/qc/README.md) with NumPy 2.3.5. Use separate output folders. Each verification script reconstructs distances from the saved indices. The paired ranks must be read from the same draw. These draws quantify pathway sensitivity and do not increase the number of participants.
4. Run [audit](audit/README.md) for the earlier comparisons. Its resampling scheme answers a different question. The inputs for these comparisons are bundled. Historical paths in provenance files identify the source at the time of extraction.
5. Use derived_tables for earlier pathway, gene, lipid, spatial and regulatory summaries. Where versions coexist, the V3 age- and sex-adjusted clinical results and V4 multiplicity checks supersede the earlier unadjusted summaries for interpretation. The outputs in clinical/results and clinical/qc distinguish the original fit from the constant-gene sensitivity analysis.

## Figure sources

Figure_Provenance.json identifies the plotting sources and the original export hashes. The graphics themselves are outside this software release. Run individual renderers from a working copy. Font availability, package versions and export metadata can affect file hashes.

| Figure | Source |
|---|---|
| 1, 2, 5 | art18/render.py |
| 3, 6, 7, S2–S4 | archive/historical_scripts/replot_eight_class_displays.py |
| 4 | earlier_art/render.py |
| 8 | art8/render.py |
| 9 and graphical abstract | art9/render.py |
| S1, S5, S6 | archive/historical_scripts/make_enriched_figures_v4.py |
| S7, S8, S9 | supp/draw_S7.py, art/render.py, s9/render.py |

The older Figure 9 layouts in earlier_art and art are superseded. The Figure 8 plotting table keeps only the group indicator and two coordinates. The original and reduced table checksums are in art8/sources.json. The frozen panel index and manifest in archive document the exact gene sets in clinical/input/frozen.gmt.

## Scope and sources

The core clinical, matched and profile replay workflows start from bundled inputs. The archive/historical_scripts directory documents earlier extraction, enrichment and plotting steps. Rebuilding those steps requires original source data, prior workbooks and the historical folder structure. For scripts using MGD_LEGACY_ROOT, set that environment variable to a working copy of the historical project root and inspect input and output paths before running. The full workbooks and submission files are excluded. Paths in source maps may name files from that earlier workspace. No installation script downloads missing inputs.

The following public studies contributed to the work. Consult the linked records for design, sample provenance, original publications and reuse conditions.

[GSE274498](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274498) · [GSE261036](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261036) · [GSE166784](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166784) · [GSE291177](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291177) · [GSE17822](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17822) · [GSE277020](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277020) · [GSE288952](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288952) · [GSE289069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289069) · [GSE111496](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111496) · [GSE274496](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274496) · [GSE274497](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274497) · [GSE185613](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185613)

Rat lipid results are derived from [Zhu et al., 2026, A Novel Rat Model for Human Meibomian Gland Dysfunction and Ocular Rosacea](https://pmc.ncbi.nlm.nih.gov/articles/PMC12798751/). See archive/public_input_manifest.tsv and clinical/input/source_hashes.json for input provenance and [LICENSES.md](../LICENSES.md) for attribution.
