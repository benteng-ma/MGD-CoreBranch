# Clinical profile comparison and sensitivity checks

This package reproduces the descriptive comparison of four experimental contexts with clinical meibomian gland dysfunction (MGD). It uses four aggregate tables saved on 1 September 2026. The comparison of ranks and the two sensitivity checks were added on 24 December 2026 after inspection of the observed profiles. They are exploratory. They do not change the original response classes, effect estimates or study eligibility criteria.

## Running the audit

Python 3.10 or later with the standard library is sufficient. From this folder, run

```text
python reproduce_profile_audit.py --output reproduced_tables
```

The script resolves the input relative to its own location. Without an output argument it writes to the adjacent `tables` directory. An optional `--source` argument accepts the original `Supplementary_Results_04.zip`, its extracted root or the extracted `tables_v3` directory. All four input members must be byte-identical to the archived originals. If the compact input is missing, pass the original source through `--source` and add `--make-bundle` to create the compact ZIP. No downloads, additional packages or random draws are required.

## Input and scope

The compact file `input/clinical_profile_inputs.zip` contains four unmodified tables from `derived_tables/tables_v3/` in the original results archive. The SHA-256 of that original ZIP was `c58582f326ed47986a864b33310f5e41b9492d79337bbbf17e0f9ea4d6c092b3`. Member names, sizes and digests are listed in `tables/input_manifest.tsv`. Aggregate inputs contain no participant records. This is a check of archived profile summaries and does not reprocess expression measurements.

The four comparisons use aging (GSE274498), Awat2 loss (GSE261036), Hsd3b6 loss (GSE166784) and wild-type UVB exposure (GSE291177). The clinical reference is the age- and sex-adjusted profile of six MGD specimens and six surgical controls in GSE17822. The reference was already included in the five-context analysis. GSE277020 and GSE291177 share the same wild-type transcriptomic libraries.

## Definitions and outputs

- `observed_distances.tsv` gives results for the four experimental contexts. Within each context, the eight class effects were centered and divided by their population standard deviation. The original effects are on different scales across studies. The defense coordinate is the median of the standardized innate, interferon and adaptive immune class values. The epithelial-fate coordinate is the median of the standardized barrier, lipid, mitochondrial and secretion class values. The sensory class contributes to the eight-class profile and its standardization. The script verifies both coordinates against the archived coordinate table. It then checks the two- and eight-dimensional Euclidean distances and eight-dimensional cosine similarity for all ten pairs against the stored values underlying Table S7. Numerical tolerances are 1e-10 for absolute and relative comparisons. Rank 1 means the smallest distance to clinical MGD within the representation under consideration. Rank 4 means the largest. Distances in different dimensions have different scales.
- `uvb_clinical_classes.tsv` lists all eight median normalized enrichment scores (NES) for wild-type UVB and clinical MGD alongside the within-profile standardized values used for distances. A class median gives direction and does not itself supply a class-level significance test.
- `two_axis_resample_ranks.tsv` reports the four rank counts for each experimental context. Within each archived iteration, the script uses the clinical and all four experimental coordinates from that iteration. It sorts the four Euclidean distances to the clinical profile. The original resampling units were pathway terms within each context and class. The counts reflect sensitivity to pathway composition. They do not represent animal or patient resampling. All 10,000 archived iterations were complete.
- `class_omission_ranks.tsv` reports four distances and ranks for each of the eight single-class omissions. The same class is omitted from every observed profile. The remaining seven coordinates keep the original eight-class standardization. The calculation does not recenter, rescale or refit the profiles. Each omission removes one component of the distance, while the original standardization still reflects all eight classes. All observed and resampled rank comparisons were free of ties.

## Interpretation

Wild-type UVB ranked nearest to clinical MGD on the two observed summary axes and farthest in the observed eight-class comparison. It was nearest in 3,880 of 10,000 archived two-axis draws. Hsd3b6 loss was nearest in 3,108, aging in 1,670 and Awat2 loss in 1,342. UVB ranked fourth in five of the eight seven-class comparisons. After omission of the barrier, interferon or secretion class, it ranked third and Awat2 loss ranked fourth.

The two sensitivity checks vary different inputs. The archived draws contain only two coordinates per context. They cannot establish how often the full rank reversal recurs in jointly resampled two- and eight-dimensional representations. These counts do not estimate clinical utility, independent replication or the probability that a model is optimal. Species, tissue preparation, measurement platform and sample size may contribute to apparent differences.

The script was checked with Python 3.13.11. Replaying it with the compact inputs from a different working directory produced the same five TSVs byte for byte as the run using the original ZIP.
