# SenFinder-Primate

SenFinder-Primate scores cellular senescence from bulk RNA-seq gene-level expected counts. This research release (`2.0.0-research-candidate.2`) uses a frozen logistic elastic-net model with 18 predictors. It was developed using 114 archived human libraries and 22 early-passage or senescent fibroblast libraries from seven primate species.

## Quick start

Clone or download this repository. From its root, run the synthetic example with Python 3.9 or later. The script uses only the Python standard library.

```sh
python3 senfinder_primate.py --species Ma --input examples/example.genes.results
```

The expected TSV output is in [examples/expected.tsv](examples/expected.tsv). To score your own sample, replace the input path and set `--species` to the code for the reference used for quantification. Redirect standard output to a file if desired.

## Input and output

Provide one RSEM gene-level TSV (`*.genes.results`) per run. The script reads the `gene_id` and `expected_count` columns. Use the gene identifiers emitted by the matching RSEM reference and the original expected counts, including measured zeros. The model requires 9,612 gene IDs, covering 9,610 normalization genes and the 18 predictors. Additional rows and columns are allowed. Missing required IDs, duplicate IDs, negative or nonfinite counts, and invalid normalization factors cause an error. Use gene-level expected counts in their original units.

Output is a TSV header and one result row.

| Column | Meaning |
| --- | --- |
| `sample_id` | Input filename, including its extension |
| `species` | Species code used to look up reference gene IDs |
| `senescence_score` | Uncalibrated model score between 0 and 1 |
| `senescence_call` | `Yes` when the score is at least 0.50, otherwise `No` |

## Supported species and reference versions

| `--species` | Species | Genome assembly | NCBI transcript annotation |
| --- | --- | --- | --- |
| `Hu` | Human (*Homo sapiens*) | GRCh38.p14 · `GCF_000001405.40` | `GCF_000001405.40-RS_2025_08` |
| `Ch` | Chimpanzee (*Pan troglodytes*) | mPanTro3-v2.1_pri · `GCF_028858775.2` | `GCF_028858775.2-RS_2026_05` |
| `Bo` | Bonobo (*Pan paniscus*) | mPanPan1-v2.1_pri · `GCF_029289425.2` | `GCF_029289425.2-RS_2026_05` |
| `Go` | Gorilla (*Gorilla gorilla*) | mGorGor1-v2.1_pri · `GCF_029281585.2` | `GCF_029281585.2-RS_2025_04` |
| `Ba` | Olive baboon (*Papio anubis*) | Panubis1.0 · `GCF_008728515.1` | Annotation Release 104 |
| `Rh` | Rhesus macaque (*Macaca mulatta*) | T2T-MMU8v2.0 · `GCF_049350105.2` | `GCF_049350105.2-RS_2025_08` |
| `Ma` | Common marmoset (*Callithrix jacchus*) | calJac240_pri · `GCF_049354715.1` | `GCF_049354715.1-RS_2025_12` |

These assembly and annotation combinations were used to build the references for quantification. The human RSEM reference used the primary assembly FASTA and corresponding primary GTF. The species code selects the native gene IDs in the [frozen mapping](model/required-gene-map.tsv). Check the assembly and annotation against your quantification records. The script can check required IDs in the TSV, while reference provenance comes from those records.

## Scoring and evaluation

Each library is normalized separately against the frozen training reference using a median-ratio size factor. The script applies log1p to the normalized predictor counts, centers and scales them using the frozen parameters, and transforms the elastic-net linear predictor to a 0–1 score. All supported species use the same parameters and cutoff. The frozen assets and their checksums are in [model/](model/).

The release script reproduced all 184 historical calls from the frozen model, covering 136 training libraries and 48 additional unlabeled libraries. The largest absolute score difference was below 1e-11. Performance on independently labeled samples remains to be assessed for this frozen model. The score is intended for research on cellular senescence.
