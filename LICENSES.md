# Licenses and source attribution

Original software in this repository is distributed under the [MIT license](LICENSE_CODE.txt). The software license shown on Zenodo applies to that code. Original documentation and author-created analysis material are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) to the extent that the authors hold those rights.

## Data sources

Reuse of third-party data and source-derived files remains subject to the original terms and attribution requirements, including files in source_data, v2/clinical/input and the figure inputs. Please cite the source studies and the software release when reusing these materials. The [version 2 guide](v2/README.md) links the relevant GEO records and the publication supplying rat lipid results. The processed clinical signals and model covariates originate from [GSE17822](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17822). See the [historical documentation](https://github.com/benteng-ma/MGD-CoreBranch/blob/v1.1.0/README.md) for earlier modules.

## Gene sets

The 30 selected sets in v2/clinical/input/frozen.gmt use the Enrichr libraries MSigDB_Hallmark_2020 and GO_Biological_Process_2025 via GSEApy 1.1.9. The analysis uses uppercase human gene symbols, a selected subset of terms and eight author-defined class labels. The index and retrieval manifest in v2/archive identify each set. The following acknowledgments apply to their respective sources.

- [MSigDB Hallmark](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H). Copyright © 2004–2025 Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California. [MSigDB license terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- [Gene Ontology Consortium](https://geneontology.org/). [Citation and attribution policy](https://geneontology.org/docs/go-citation-policy/) and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- [Enrichr libraries](https://maayanlab.cloud/Enrichr/#libraries) and [GSEApy](https://gseapy.readthedocs.io/) supplied the library interface and retrieval tools.
