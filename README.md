Advancing skin tumor diagnostics with DNA methylation-based classification
================

R scripts for the training and the validation of the DNA methylation-based skin tumor
classifier. The classifier is a Random Forest with a calibration model. It assigns a DNA
methylation array profile to one of 51 methylation classes.

#### Data

The raw data (IDAT files) are available via controlled access in the German Human
Genome-Phenome Archive (GHGA) under the accession
[GHGA.26.5HP.1](https://data.ghga.de/study/GHGA.26.5HP.1):

| Dataset | Accession | Arrays |
|---|---|---|
| reference set | GHGA.26.5HP.1.DS.I2F | 1,588 |
| validation set | GHGA.26.5HP.1.DS.QMF | 274 |

Download the IDAT files into the folder `./idats`. The file names are `<uuid>_Grn.idat` and
`<uuid>_Red.idat`. `annotation/samples.csv` gives the set and the methylation class or the
diagnosis of each array.

#### Requirements

``` r
BiocManager::install(c("minfi", "limma", "IlluminaHumanMethylation450kmanifest",
                       "IlluminaHumanMethylationEPICmanifest"))
remotes::install_github("mwsill/IlluminaHumanMethylationEPICv2manifest")
install.packages(c("randomForest", "glmnet", "doParallel", "jsonlite"))
```

- `minfi` must be a version that reads EPICv2 arrays.
- The EPICv2 manifest must be the package from `mwsill`, not the Bioconductor package with the
  same name.
- The scripts need Linux or macOS and approximately 64 GB of memory.

#### Scripts

Run the scripts from the folder of the repository, in this sequence. `ntrees` and `cores` are
set at the top of each script.

| Script | Step |
|---|---|
| `get_annotation.R` | optional: reads `annotation/samples.csv` from the public GHGA metadata |
| `preprocessing.R` | NOOB normalization, batch effect adjustment for the array type and the material, beta values |
| `training.R` | feature selection and training of the final Random Forest on the reference set |
| `cross_validation.R` | 5 x 5 nested cross-validation with the feature selection inside each outer fold |
| `calibration.R` | calibration models and cross-validation results |
| `validation.R` | prediction of the validation set |

The results are stored in `./results` and `./CV`.

#### License

MIT License, see `LICENSE`.
