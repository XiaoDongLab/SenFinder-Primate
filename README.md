# SenFinder-Primate

SenFinder-Primate predicts whether a bulk RNA-seq sample has a gene expression profile associated with cellular senescence. It takes one RSEM gene-level results file and returns a score and a `Yes` or `No` call. The model supports the seven primate references listed below.

**Version** `1.0.0`

**Updated date**: 2026.11.29

**Citation**: Hannim Jung, et al., Transcriptomic signatures distinguish replicatively senescent fibroblasts across primate species. In preparation.

## License

SenFinder-Primate is licensed under the [GNU Affero General Public License, version 3 or later](LICENSE).

## Requirements

Python 3.9 or later. The model files are included in this repository, and no extra Python packages are required.

## Usage

### 1. Prepare your input

Use the `*.genes.results` file from RSEM for one bulk RNA-seq sample. Quantify the sample with the matching genome assembly and transcript annotation in the [reference table](#supported-species-and-reference-versions).

The script reads the `gene_id` and `expected_count` columns. Here are the first few rows of the [marmoset example](examples/example.genes.results).

| gene_id | expected_count |
| --- | ---: |
| NAT1 | 0.0 |
| AAMP | 26.5 |

Give the script the full RSEM file, including its header. Use the original expected counts, including decimal values and measured zeros. Leave the gene IDs as RSEM reports them.

### 2. Run SenFinder-Primate

Clone the repository and try the included synthetic sample.

```sh
git clone https://github.com/XiaoDongLab/SenFinder-Primate.git
cd SenFinder-Primate
python3 senfinder_primate.py --species Ma --input examples/example.genes.results
```

To score your own file, replace `Ma` with the code for your sample's reference and replace the example path with your RSEM output. The following command scores a human sample and saves the result as a TSV.

```sh
python3 senfinder_primate.py --species Hu --input my_sample.genes.results > my_sample.prediction.tsv
```

### 3. Read the result

The script returns one row per run. The marmoset example gives the result below.

| sample_id | species | senescence_score | senescence_call |
| --- | --- | ---: | --- |
| example.genes.results | Ma | 0.9402293859954338 | Yes |

The sample ID comes from the input filename. A score of **0.50 or higher** gives `Yes`, meaning the model predicts senescence. A lower score gives `No`. The score is an uncalibrated model output on a 0–1 scale.

If the script reports missing gene IDs, check the species code and the genome assembly and annotation used for quantification. Use the complete RSEM results file and keep missing IDs distinct from measured zeros.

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

For human samples, use the primary GRCh38.p14 FASTA and corresponding primary GTF. The script checks that the required gene IDs are present. Use your RSEM reference records to confirm the assembly and annotation versions.

## About the model

SenFinder-Primate uses an 18-gene elastic-net model trained on 114 archived human libraries and 22 libraries from early-passage and senescent fibroblasts across seven primate species. This release is for research use. The script reproduced the frozen calls for 136 training libraries and 48 unlabeled libraries. Performance on independently labeled samples remains to be assessed for this frozen model.

## Release notes

**2026.11.29**: release version 1.0.0.
