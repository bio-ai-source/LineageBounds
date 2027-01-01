# Data sources

No new primary data were generated. The compact inputs in this package were derived from the following public deposits, whose terms of use continue to apply.

| Data | Source | Used for |
| --- | --- | --- |
| Protein reporters, 291 series | Ma et al. 2021, [doi:10.1038/s41592-021-01216-1](https://doi.org/10.1038/s41592-021-01216-1); [Zenodo 4737593](https://doi.org/10.5281/zenodo.4737593) | `atlas/`, `lineage_trees/` |
| Promoter reporters, 260 series | Murray et al. 2012, [doi:10.1101/gr.131920.111](https://doi.org/10.1101/gr.131920.111); [EPIC](https://epic.gs.washington.edu/) | `epic/`, `lineage_trees/` |
| Single-cell RNA of *C. elegans* embryos | Packer et al. 2019, [doi:10.1126/science.aax1971](https://doi.org/10.1126/science.aax1971); [GSE126954](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126954) | `atlas/`, `tissue_checks/`, `transcriptome/`, `shared/` |
| Gene Ontology and *C. elegans* annotation of 21 May 2026 | [Gene Ontology Consortium](https://geneontology.org/), CC BY 4.0 | `transcriptome/` |
| NANOG in mouse embryonic stem cells | Arekatla et al. 2024, [doi:10.1038/s41467-024-52069-z](https://doi.org/10.1038/s41467-024-52069-z); [ETH Research Collection](https://doi.org/10.3929/ethz-b-000688864) | `systems/` |
| Barcoded mouse hematopoietic progenitors | Weinreb et al. 2020, [doi:10.1126/science.aaw3381](https://doi.org/10.1126/science.aaw3381); [GSE140802](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140802), sample GSM4185642 | `barcoding/` |
| p53 in HCT116 cells | Chakrabarti et al. 2018, [doi:10.1038/s41467-018-07788-5](https://doi.org/10.1038/s41467-018-07788-5) | `systems/` |

## Rebuild the inputs

Place the downloaded files in one folder `RAW`. Every script verifies SHA-256 digests before use.

    python -B atlas/rebuild_inputs.py RAW            # protein and RNA inputs; downloads missing files
    python -B epic/build_landmarks.py --archive EPIC.zip
    python -B lineage_trees/build_traces.py ma.zip EPIC.zip
    python -B transcriptome/build_inputs.py RAW      # also needs wb.gaf.gz and go-basic.obo
    python -B barcoding/build_clones.py RAW

| File | SHA-256 |
| --- | --- |
| `Time_series_expression_dataset.zip` (Zenodo 4737593, saved as `ma.zip`) | 9f7f9ffbf99fafecfcc43c4fc1a097ffede75b255ef7d838eb02e320cfc746af |
| `zipped_CD_Files.zip` (EPIC, saved as `EPIC.zip`) | 52015788daf133b320efb17b360aa93c988bfbd12b8d27ce3657cf989ca2d163 |
| `GSE126954_cell_annotation.csv.gz` | 9e4b1e7ca80b903bb06f0cc764790dd9845b91e923b38d6a47ca1b31b4fe30e9 |
| `GSE126954_gene_annotation.csv.gz` | c258ebe332000f14b47937ee5eabd59463fb3b4759fce4c87a1bbe75f2396ef5 |
| `GSE126954_gene_by_cell_count_matrix.txt.gz` | 84bef5c0e6a7f0f00cd240617dcf1c2ca9f0b2a6fcada91292ce172410eb902e |
| `GSM4185642_stateFate_inVitro_metadata.txt.gz` | d98f67d01aa5d9aa3f8000466d6bf19bdb0596ecdc3eb7ef896b6f6ff49b55a2 |
| `GSM4185642_stateFate_inVitro_clone_matrix.mtx.gz` | 3ec9c54e9b1b53697f2a247609014c903e6670cc28a5cf0d8016810a101a7148 |
| `wb.gaf.gz` | bda92f6642cc68a16e485ba32eb5890320855895185b9cbcd448f52cf698fed2 |
| `go-basic.obo` | b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc |

The metadata of the EPIC series were read from the experiment pages of the portal (`epic/getmeta.py`, `epic/extract_meta.py`). Five of 260 pages were unavailable. The mammalian data in `systems/cells.csv.gz` were extracted from the per-cell tables of the two studies (`systems/build_cells.py`). The LineageOT couplings can be recomputed in a separate environment (`estimators/requirements-lineageot.txt`, `estimators/lineageot_couplings.py`).

## RNA example in Supplemental Note S3

`shared/pal_hlh.py` uses the same GSE126954 expression matrix (`transcriptome/inputs/lineage_counts.npz`), landmark roster (`atlas/inputs/reporter_landmarks.csv.gz`) and annotation map (`atlas/results/rna_mapping.csv`) as the full RNA analysis. The two genes are *pal-1* (WBGene00003912) and *hlh-1* (WBGene00001948). The example uses RNA calls throughout and does not combine promoter or protein reporter signals with those calls.

## Molecular schematics and reporter records

Figure 1A summarizes the PAL-1 and HLH-1 regulatory elements described by Lei et al. (2009), doi:10.1242/dev.030668. The reporter transgene follows Murray et al. (2008), doi:10.1038/nmeth.1228. The nuclear projections in Figure 1B use measured positions. The assignment of C branches to the muscle and epidermal modules in Figure 1E,F follows Yanai et al. (2008), doi:10.1038/msb.2008.6. The barcoding design in Figure 2F follows Weinreb et al. (2020), doi:10.1126/science.aaw3381. The ephrin–Eph interaction in Figure 3E follows George et al. (1998), doi:10.1016/S0092-8674(00)81131-9, and Chin-Sang et al. (1999), doi:10.1016/S0092-8674(00)81675-X. The AWA and ASG sisters in Figure 4F follow Sulston et al. (1983), doi:10.1016/0012-1606(83)90201-4, and the [cell lineage annotations](https://dulab.genetics.ac.cn/TF-atlas/Cell.html). The expression context follows Melkman and Sengupta (2005), doi:10.1242/dev.01788. All schematics are original vector drawings. The quantitative panels use the EPIC, protein-reporter and GSE126954 inputs listed above. The ALR-1 trees use the RW10757 and SYS139 time series. The sister comparison uses independent reporter recordings and lineage-mapped RNA annotations.
