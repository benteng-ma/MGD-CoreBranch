# MGD dual-axis pure-computational upgrade: frozen specification v1

Date frozen: 2026-08-31 (Asia/Shanghai)  
Status: frozen before inspection of GSE288952, GSE289069 and the UVB-model supplementary lipidomic files  
Purpose: replace a gene-panel-centred Core-Branch narrative with a quantitative, falsifiable perturbation-response topology while retaining the true experimental unit.

## 1. Primary scientific question

Do etiologically distinct meibomian-gland perturbations occupy a reproducible two-axis response topology consisting of:

1. a recurrent inflammatory/defence axis; and
2. a context-dependent epithelial-fate axis spanning lipid differentiation, ductal/progenitor expansion, keratinisation/barrier change and structural remodelling?

The analysis will additionally test whether experimental regulators (MR/UVB interaction, GLI2 activation, KROX20 time-course and androgen/LPS interaction) alter one axis selectively or change coupling between the axes.

## 2. Claims that are not authorised

- No universal fixed-gene MGD signature.
- No causal mechanism from observational public data.
- No use of cells, nuclei or spatial spots as biological replicates.
- No claim that ocular rosacea, UVB exposure or whole-eyelid diet effects are identical to clinical MGD.
- No claim that published lipidomics and transcriptomics came from the same animals unless sample identifiers prove pairing.
- No claim that a source paper's published KROX20-Notch1 or MR-S100A9 discovery is newly discovered here.
- No replacement of failed or heterogeneous axes after results are observed.

## 3. Dataset roles and dependence groups

### Primary MGD/disease-or-injury families

- Aging MG: GSE274498; two pooled libraries per age. Library/pool is the unit.
- Awat2 loss: GSE261036; three pooled WT libraries and one pooled KO library. Directional/state-resolved evidence only.
- Hsd3b6 loss: GSE166784; two pooled libraries per genotype. Pool is the unit.
- Rat eyelid UVB: GSE291177 WT contrast. GSE277020 will be audited for sample overlap and will not be counted as independent if it contains the same WT animals/libraries.
- Clinical human MGD: GSE17822; six patients and six controls, with age/sex adjustment as available.

### Human epithelial inducibility and regulatory anchors

- GSE111496: LPS/LBP main effect and DHT-by-LPS/LBP interaction in IHMGECs.
- GSE288952: KROX20 versus GFP in IHMGECs at 18, 42 and 66 hours; three biological replicates per vector/time stratum. The uninfected sample is descriptive and excluded from replicated contrasts.
- GSE289069: KROX20 ChIP-seq. Used only for orthogonal target-enrichment/localisation; not treated as a disease contrast.
- GSE274496: GLI2 activation in laser-captured MG; three mice per group.
- GSE291177: full genotype-by-UVB factorial analysis, retaining WT and P1.hMR groups.

### Context and specificity controls

- GSE274497: one normal MG spatial section; descriptive localisation only.
- GSE185613: whole-eyelid mixed-tissue/circadian boundary audit; excluded from formal MG confirmation.
- Previously frozen non-MG ocular-surface families from the OSFU phase-0.5 analysis may be used only as a specificity-control panel. Related contrasts are collapsed to one equal-weight perturbation-family effect before comparison.
- UVB-model public lipidomics from the source study may test transcriptome-to-lipid-class directional correspondence. It is an orthogonal assay but not independent if derived from the same study, and not paired unless identifiers prove pairing.

## 4. Frozen program dictionary

### Prior benchmark

- The previously locked 10-gene inflammatory-defence panel is retained unchanged: CXCL5, CXCL1, CXCL2, CCL20, SLPI, S100A8, IFITM1, IFITM3, IL1RN and LCN2.

### Broad response classes

- Reuse without alteration the 30-term, eight-class GMT frozen on 2026-08-25 in the OSFU phase-0.5 analysis. For the MGD manuscript, the prespecified relevant classes are innate/neuroimmune, interferon positive control, lipid metabolism, epithelial barrier/wound, secretion/proteostasis/ER and mitochondrial/oxidative. Adaptive immune and sensory-neuron classes remain negative/context controls rather than candidate leads.

### Epithelial-fate interpretation

- Proliferation/stem, keratinisation/barrier and lipid-differentiation directions will be interpreted using prespecified Hallmark/GO terms and a small literature-anchored MG marker display. Marker displays are explanatory and do not replace program-level tests.
- A marker set derived in one dataset may be projected to another dataset, but the derivation dataset cannot count as its validation.

## 5. Quantitative analyses

### A. Family-level response landscape

1. Estimate signed gene-level effects within every eligible contrast without pooling raw expression across datasets.
2. Run preranked enrichment with the frozen GMT and fixed random seed 20260831.
3. Collapse terms to class-level median signed NES within contrast, then collapse related contrasts within perturbation family so each family contributes equal weight.
4. A recurrent class requires positive direction in at least four of five primary disease/injury families and a positive equal-family median. Exact family sign-flip P values and bootstrap confidence intervals will be reported but not used to hide low power.
5. A context-dependent branch class requires both positive and negative family directions or a between-family range of at least 1.5 NES units, plus an absolute class effect of at least 0.5 in at least two families.

### B. Perturbation topology

1. Construct the contrast-by-class signed-NES matrix using only eligible classes with required term coverage.
2. Fit a PCA/orthogonal embedding on primary MGD/disease-or-injury families only; regulatory and human epithelial contrasts are projected without refitting.
3. Evaluate loading and family-position stability by 10,000 bootstrap resamples of terms within class and leave-one-family-out analysis.
4. A named axis is released only when its sign/interpretation is retained in at least 80% of bootstrap/leave-one-family fits. Otherwise results remain an unlabelled response embedding.

### C. Core-versus-fate coupling

1. For datasets with replicated sample-level expression, calculate prespecified defence and epithelial-fate module scores at the sample level after within-gene standardisation restricted to that dataset.
2. Estimate perturbation effects and, where the design permits, interaction effects. Correlation between axes is exploratory unless based on at least eight independent biological samples and robust to leave-one-sample-out analysis.
3. GSE261036 and single-section spatial data cannot contribute inferential coupling statistics.

### D. Cell and anatomical localisation

1. Reuse the evidence-unit-aware C4 framework: pseudobulk within library-by-cell-type; at least 30 cells per unit; library/pool remains the unit.
2. Quantify baseline localisation and within-cell-type direction of the defence and epithelial-fate classes in GSE274498 and GSE261036.
3. Separate cell-intrinsic score changes from cell-composition changes. With one Awat2-KO pool, both remain directional.
4. GSE274497 spatial correlations are descriptive sanity checks from one section and cannot establish disease localisation.

### E. Regulatory perturbation triangulation

- GSE291177: test UVB, P1.hMR genotype and genotype-by-UVB interaction on module scores; interaction is primary for regulatory amplification/attenuation.
- GSE111496: retain the restricted-permutation LPS/LBP main effect and DHT-by-LPS/LBP interaction.
- GSE288952: test KROX20 versus GFP separately at 18, 42 and 66 hours and test a vector-by-time trend using replicated samples only.
- GSE274496: test GLI2 versus control at the animal level.
- At least two independent regulators must shift the epithelial-fate axis reproducibly for a regulatory-triangulation claim. Otherwise they remain separate contextual perturbations.

### F. Orthogonal assay checks

- GSE289069 ChIP-seq: test enrichment of peak-associated genes in frozen response classes using the reported/mappable tested-gene universe. Enrichment indicates genomic occupancy association, not functional causality.
- UVB lipidomics: test direction at lipid-class level against prespecified transcriptomic lipid/secretion effects. If cohorts are unpaired, report only cross-cohort directional concordance and never sample-level correlation.

### G. Specificity and null analyses

1. Compare equal-family MG effects with the frozen non-MG ocular-surface specificity panel.
2. Test whether inflammatory recurrence is generic and whether coupling to lipid/epithelial-fate effects is MG-enriched.
3. For the 10-gene panel, generate expression/detection-matched random panels within each analyzable dataset; report the empirical percentile of the observed module effect. Random panels are generated with seed 20260831 and are not redrawn after results.
4. Preserve discordant and null datasets in figures and tables.

## 6. Multiple testing and evidence labels

- Benjamini-Hochberg adjustment is applied within each prespecified analysis family.
- Exact permutation is used when the complete allocation space is tractable.
- Small pooled-library datasets are labelled directional/low-power even when nominal P values exist.
- Evidence labels: replicated disease/injury, replicated regulatory perturbation, human epithelial inducibility, patient correspondence, descriptive cell/spatial localisation, mixed-tissue boundary.

## 7. Release gates

The upgraded manuscript may retain a dual-axis central claim only if all conditions hold:

1. At least one inflammatory/defence class meets the recurrent-family rule.
2. At least one epithelial-fate class meets the context-dependent branch rule.
3. The two-axis interpretation is stable in at least 80% of bootstrap/leave-one-family fits.
4. Cell/anatomical analysis shows interpretable epithelial localisation without pseudoreplication.
5. At least one replicated human epithelial or patient dataset projects consistently with its declared evidence role.
6. Negative specificity and boundary results are retained.

The stronger regulatory-coupling claim additionally requires at least two independent regulatory perturbations with interpretable and statistically supported effects. If this fails, the manuscript will report a response topology without claiming shared upstream regulation.

## 8. Planned manuscript architecture if gates pass

1. Evidence-unit-aware multi-etiology MG atlas.
2. Quantitative separation of recurrent defence and epithelial-fate heterogeneity.
3. Cell-state and spatial localisation of both axes.
4. Human/rat projection and disease correspondence.
5. Regulatory perturbation map (MR, androgen, GLI2, KROX20).
6. Orthogonal lipidomic/ChIP support and explicit boundaries.
7. Evidence-calibrated dual-axis model.

## 9. Reproducibility requirements

- Raw public inputs remain read-only.
- All new downloads receive URL, access date, byte size and SHA-256 records.
- Scripts, parameters, random seeds, intermediate tables, final tables and figures are stored under `02_analysis/pure_comp_upgrade_2026-08-31/`.
- The previously submitted Scientific Reports package remains frozen under submission history and is never overwritten.
