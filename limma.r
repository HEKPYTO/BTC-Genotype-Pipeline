options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("limma", quietly = TRUE)) BiocManager::install("limma", update = FALSE, ask = FALSE)

library(limma)

data <- read.csv("GSE211627_numeric_genotypes.csv", check.names = FALSE)
snp_info <- data[, 1:5] 
genotype_matrix <- as.matrix(data[, 6:ncol(data)])
rownames(genotype_matrix) <- snp_info$ID

keep <- rowSums(!is.na(genotype_matrix[, 1:9])) >= 4 & 
        rowSums(!is.na(genotype_matrix[, 10:17])) >= 4
genotype_filtered <- genotype_matrix[keep, ]
snp_info_filtered <- snp_info[keep, ]

groups <- factor(c(rep("BTC", 9), rep("HD", 8)))
design <- model.matrix(~0 + groups)
colnames(design) <- c("BTC", "HD")
fit <- lmFit(genotype_filtered, design)
contrast.matrix <- makeContrasts(BTCvsHD = BTC - HD, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

results <- topTable(fit2, coef = "BTCvsHD", number = Inf, genelist = snp_info_filtered)
write.csv(results, "limma_output.csv", row.names = FALSE)
cat("R Analysis Complete. Results saved to limma_output.csv\n")