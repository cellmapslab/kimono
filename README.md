# KiMONo

Knowledge guided multi-level network inference.

The tutorial can be found at [https://cellmapslab.github.io/kimono/](https://cellmapslab.github.io/kimono/).

## About
KiMONo is a network inference tool for multi-omics datasets.
The multi-omics network is calculated by sparse-group-LASSO regression and can incorporate prior biological information such as protein-protein interactions.

For each feature (node) of the prior network, KiMONo trains one regression model that predicts the feature from the features connected to it in the prior network. All models are then combined into one network.

Reference: [Ogris et al., 2021, Scientific Reports](https://www.nature.com/articles/s41598-021-85544-4)

## Installation

KiMONo depends on the Bioconductor package `impute`. Install it first:

```R
install.packages("BiocManager")
BiocManager::install("impute")
```

### GitHub installation

```R
install.packages("remotes")
remotes::install_github("cellmapslab/kimono")
library(kimono)
```

### Local installation

1. Clone the repository:
```sh
git clone https://github.com/cellmapslab/kimono.git
```

2. Install KiMONo in R and load the package:
```R
install.packages("yourpath/kimono/", repos = NULL, type = "source")
library(kimono)
```

### CentOS: oem
CentOS needs a different version of RcppArmadillo:
```R
install.packages("RcppArmadillo", repos = "https://rcppcore.github.io/drat")
```

## Quick start

```R
library(kimono)

# one data.table per layer: samples in rows (same order in every layer), features in columns
input_data <- list(gene = gene_expression, protein = proteome, phenotype = phenotype)

# prior knowledge: each row is a pair of features known to be related
prior_network <- create_prior_network(rbind(gene_protein_mapping, gene_gene_mapping))

network <- kimono(input_data, prior_network, core = 2, infer_missing_prior = TRUE)

to_igraph(network) %>% plot_kimono(title = "KiMONo network")
```

The prior mapping needs the columns `A`, `B`, `layer_A` and `layer_B`. Use `load_mapping()` to add the layer columns to a two column mapping.

## Methods

| `method` | description | input |
|---|---|---|
| `sgl` (default) | sparse group lasso, features grouped by layer | complete data (samples / features with missing values are removed per model) |
| `galasso` | grouped adaptive lasso over multiply imputed data | `imputed_data` from `ngMice()` |
| `salasso` | stacked adaptive elastic net over multiply imputed data | `imputed_data` from `ngMice()` |

`knn_imputation()` imputes missing values with k nearest neighbours; its output can be used with `sgl`.
With `sel_iterations > 0`, `kimono()` runs stability selection with the sparse group lasso.

## Output

`kimono()` returns one row per target and predictor:

* **target** / **target_layer** - the feature predicted by the model and its layer
* **predictor** / **predictor_layer** - a feature used in the model and its layer (`(Intercept)` for the intercept)
* **value** - effect size of the predictor on the target
* **r_squared** - model performance
* **mse** - model error

## Development

Run the tests with

```R
devtools::test()
```

or `R CMD check`. The test that runs `kimono()` on several cores loads the installed version of the package; when testing with `devtools::test()` it is skipped unless `KIMONO_TEST_PARALLEL=true` is set after installing the current version.
