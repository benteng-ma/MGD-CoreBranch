# Clinical contrasts in Figure 8

Run `python render.py` with the versions recorded in export.json and Arial available. Eight input tables are preserved as supplied. The score table retains only the group and the two plotted coordinates. The script verifies SHA-256 against sources.json, creates an output directory and writes an embedded-font PDF, an SVG, a 600 dpi PNG and a 600 dpi RGB TIFF.

A uses all 12 original participant-level scores with the previously fitted age- and sex-adjusted P values. The small horizontal displacement separates participants and has no biological meaning. The short lines are arithmetic group means. B pairs the two median NES estimates by class. C selects 12 of 30 terms by absolute original NES and then matches the alternative estimates by exact name. Its ordering is by signed original NES. Full precision FDR values are included in the two term files. The first four rows are shaded because they meet q < 0.05 under both procedures. D uses the original extreme t statistics. Both halves have the same absolute scale. No gene passed the genome-wide adjustment.

The input data and both procedures are described in clinical/README.md in the parent folder. This script plots existing results. It performs no new statistical tests.
