# MGD-CoreBranch

**Pathway choice shapes comparisons of experimental models with human meibomian gland dysfunction**

Benteng Ma and Baihua Chen

[Version 2.0.0](https://github.com/benteng-ma/MGD-CoreBranch/releases/tag/v2.0.0) · [Version DOI 10.5281/zenodo.25608038](https://doi.org/10.5281/zenodo.25608038) · [All archived versions](https://doi.org/10.5281/zenodo.22042997) · [Reproduction guide](v2/README.md)

## What changed in version 2

This release examines whether four experimental models resemble the same human gland profiles when the comparison uses two summary axes or eight response classes. It contains analysis scripts, selected derived data, figure sources, reference outputs and verification scripts. Start in [v2](v2/README.md). The analyses reuse published data.

In the full cohort, rat ultraviolet B injury ranked closest to the clinical profile on two axes and farthest across eight classes. The same change from first to fourth occurred in nine of 12 participant omissions and 31.13% of 10,000 matched pathway draws. The latter percentage counts both rankings within each draw. The recurrence estimate of 75.3% comes from a separate resampling question and falls below the 80% benchmark. No human gene passed the 5% false discovery threshold after adjustment for age and sex. The comparisons are exploratory and cannot establish clinical prediction or a universal response.

## Where to start

- [Clinical fits](v2/clinical/README.md) cover the full cohort, omissions and exactly constant genes.
- [Matched pathway draws](v2/matched/README.md) compare both rankings on identical sampled terms. [The sensitivity check](v2/matched/qc/README.md) reuses those draws with the alternative clinical scores.
- [Earlier comparisons](v2/audit/README.md) use separate draws and class omissions.
- [Attribution and reuse](LICENSES.md) explains the scope of the software license and the original data terms.

## Earlier versions

The original top-level scripts, results, source data, environment and external analyses support [version 1.1.0](https://doi.org/10.5281/zenodo.22042998). The root MANIFEST.csv and SHA256SUMS.txt describe that earlier release. See its [original documentation](https://github.com/benteng-ma/MGD-CoreBranch/blob/v1.1.0/README.md) for the historical scope. Version 2 has a [separate checksum file](v2/SHA256SUMS.txt). Cite the version used in your work.
