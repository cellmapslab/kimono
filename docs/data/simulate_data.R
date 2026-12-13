# Simulates the fictional example data of the KiMONo tutorial.
# Run from the docs/ directory: Rscript data/simulate_data.R
#
# True relations (used to generate the data):
#   gene_C    <- gene_A
#   gene_D    <- gene_B
#   gene_E    <- gene_C
#   protein m <- gene_A
#   protein n <- gene_B, gene_C (negative)
#   protein o <- gene_D
#   protein p <- gene_E
#   protein q    no relation
#   phenotype z  three groups, driven by gene_B and protein o
#
# The prior network contains most of the true relations, misses one (gene_C -> gene_E)
# and contains a few relations that are not in the data (gene_A - gene_B, gene_A - q, gene_E - q, gene_C - m).

set.seed(2021)
n <- 100

gene_A <- rnorm(n)
gene_B <- rnorm(n)
gene_C <- 0.8 * gene_A + rnorm(n, sd = 0.6)
gene_D <- 0.8 * gene_B + rnorm(n, sd = 0.6)
gene_E <- 0.7 * gene_C + rnorm(n, sd = 0.7)

m <- 0.9 * gene_A + rnorm(n, sd = 0.5)
n_protein <- 0.7 * gene_B - 0.6 * gene_C + rnorm(n, sd = 0.5)
o <- 0.8 * gene_D + rnorm(n, sd = 0.5)
p <- 0.7 * gene_E + rnorm(n, sd = 0.6)
q <- rnorm(n)

phenotype_score <- gene_B + o + rnorm(n, sd = 0.7)
z <- cut(phenotype_score, quantile(phenotype_score, c(0, 1/3, 2/3, 1)), labels = c("A", "B", "C"), include.lowest = TRUE)

samples <- paste0("Sample_", seq_len(n))

# expression like values (positive, different scales); kimono scales every feature internally
expression <- data.frame(sample = samples,
                         gene_A = 10 + 3 * gene_A, gene_B = 50 + 10 * gene_B, gene_C = 8 + 2 * gene_C,
                         gene_D = 15 + 4 * gene_D, gene_E = 6 + 2 * gene_E)
proteome <- data.frame(sample = samples, m = 2 * m, n = 2 * n_protein, o = 2 * o, p = 2 * p, q = 2 * q)
phenotype <- data.frame(sample = samples, z = as.character(z))

# store the samples in a different order in each file, the tutorial matches them
write.csv(expression, "data/expression.csv", row.names = FALSE, quote = FALSE)
write.csv(proteome[sample(n), ], "data/proteome.csv", row.names = FALSE, quote = FALSE)
write.csv(phenotype[sample(n), ], "data/phenotype.csv", row.names = FALSE, quote = FALSE)

mapping_expr <- data.frame(A = c("gene_A", "gene_B", "gene_C", "gene_A"),
                           B = c("gene_C", "gene_D", "gene_E", "gene_B"),
                           layer_A = "gene", layer_B = "gene")
mapping_expr_prot <- data.frame(A = c("gene_A", "gene_B", "gene_C", "gene_D", "gene_E", "gene_A", "gene_E", "gene_C"),
                                B = c("m", "n", "n", "o", "p", "q", "q", "m"),
                                layer_A = "gene", layer_B = "protein")
# gene_C -> gene_E is true but deliberately missing from the prior
mapping_expr <- mapping_expr[!(mapping_expr$A == "gene_C" & mapping_expr$B == "gene_E"), ]

write.csv(mapping_expr, "data/mapping_expr.csv", row.names = FALSE, quote = FALSE)
write.csv(mapping_expr_prot, "data/mapping_expr_prot.csv", row.names = FALSE, quote = FALSE)
