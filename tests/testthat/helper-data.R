# Simulated multi-omics data with a known structure:
#   protein m  <- gene_A
#   protein n  <- gene_B - gene_C
#   phenotype z <- gene_A + gene_B
make_example <- function(n = 100, seed = 1){
  set.seed(seed)
  gene <- matrix(stats::rnorm(n * 5), n, dimnames = list(NULL, paste0("gene_", LETTERS[1:5])))
  protein <- cbind(
    m = 2 * gene[, "gene_A"] + stats::rnorm(n, sd = 0.3),
    n = gene[, "gene_B"] - gene[, "gene_C"] + stats::rnorm(n, sd = 0.3),
    o = stats::rnorm(n),
    p = stats::rnorm(n),
    q = stats::rnorm(n)
  )
  phenotype <- data.table::data.table(z = gene[, "gene_A"] + gene[, "gene_B"] + stats::rnorm(n, sd = 0.5))

  input_data <- list(gene = data.table::as.data.table(gene),
                     protein = data.table::as.data.table(protein),
                     phenotype = phenotype)

  gene_gene <- data.frame(A = c("gene_A", "gene_B", "gene_C", "gene_D"),
                          B = c("gene_B", "gene_C", "gene_D", "gene_E"),
                          layer_A = "gene", layer_B = "gene")
  gene_protein <- data.frame(A = c("gene_A", "gene_B", "gene_C", "gene_D", "gene_E"),
                             B = c("m", "n", "n", "o", "p"),
                             layer_A = "gene", layer_B = "protein")
  prior_map <- rbind(gene_gene, gene_protein)

  list(input_data = input_data,
       prior_map = prior_map,
       prior_network = create_prior_network(prior_map))
}

# remove a fraction of the values of some layers
add_missingness <- function(input_data, layers, fraction = 0.05, seed = 1){
  set.seed(seed)
  for (layer in layers) {
    dat <- as.matrix(input_data[[layer]])
    dat[sample(length(dat), round(length(dat) * fraction))] <- NA
    input_data[[layer]] <- data.table::as.data.table(dat)
  }
  input_data
}

# run quietly: kimono prints progress to stdout
quietly <- function(expr) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(expr))
  out
}
