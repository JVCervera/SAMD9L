# Germline variation and somatic adaptation in SAMD9L-associated disease

Reproducibility files for the *Leukemia* Letter by Alessandro Liquori and José Cervera, manuscript 26-LEU-1887, version 39.

| File | Contents |
| --- | --- |
| [SAMD9L_Reproducibility.zip](SAMD9L_Reproducibility.zip) | The exact archive supplied with the manuscript. It contains the analysis code, curated tables, source data for the figures, software requirements, reference results and verification report. |
| [SAMD9L_AlphaGenome_aisladas_v39.ipynb](SAMD9L_AlphaGenome_aisladas_v39.ipynb) | Runs all isolated germline and acquired allele predictions in one session with an AlphaGenome API key. |
| [exports_manifest.json](exports_manifest.json) | File order, byte counts and SHA-256 checksums for the four original AlphaGenome exports and their distribution parts. |
| [RIGHTS.md](RIGHTS.md) | Data sources and attribution. |

## Reproduce the analyses

Download and extract the [v39 release source ZIP](https://github.com/JVCervera/SAMD9L/archive/refs/tags/v39.zip). From the extracted repository directory, unpack the manuscript archive.

```sh
python -m zipfile -e SAMD9L_Reproducibility.zip .
```

Open `SAMD9L_Reproducibility/README.md` for software setup and analysis instructions. The default analysis starts from the supplied processed inputs. The four source exports are needed for an additional replay from the original model predictions.

## Rebuild the four original AlphaGenome exports

From the same repository directory, run the command below with Python 3.12. The script reads the numbered ZIP parts in place and verifies each file and each reconstructed export against its SHA-256 checksum.

```sh
python restore_exports.py
```

The resulting `alphagenome_exports/` directory contains the unified isolated-allele export and the three paired exports (gene-centred predictions, matched RNA and paired chromatin). Each has the original filename and bytes used for the manuscript. After installing the dependencies listed in the analysis README, run the full replay from the repository directory.

```sh
python SAMD9L_Reproducibility/reproduce.py --alphagenome-exports alphagenome_exports --output reproduced_full
```
