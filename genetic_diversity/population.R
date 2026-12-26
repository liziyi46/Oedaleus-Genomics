# Based on 02_Schmid_population_diversity_FINAL.R and 03_Schmid_pairwise_FST_FINAL.R.
library(adegenet)
library(hierfstat)
source("hobs.R")
set.seed(20260827)
gi <- vcfR2genind(vcf, return.alleles = TRUE)
indNames(gi) <- samples

population <- function(groups, prefix, pairwise = TRUE) {
    n <- table(groups)
    keep <- !is.na(groups) & groups != "" & groups %in% names(n[n >= 4])
    pop_data <- gi[keep, ]
    pop(pop_data) <- factor(groups[keep])
    hf <- genind2hierfstat(pop_data)
    valid <- rep(TRUE, ncol(hf) - 1)
    for (g in unique(hf[, 1])) {
        missing <- is.na(hf[hf[, 1] == g, -1, drop = FALSE])
        valid <- valid & colMeans(missing) <= 0.70
    }
    hf <- hf[, c(TRUE, valid), drop = FALSE]
    stats <- basic.stats(hf, diploid = TRUE)
    richness <- allelic.richness(hf, diploid = TRUE)
    matrices <- list(Hobs = stats$Ho, Hexp = stats$Hs, Ar = richness$Ar)
    labels <- colnames(stats$Ho)
    result <- data.frame(Population = labels, n = as.integer(n[labels]))
    se <- function(x) {
        x <- x[is.finite(x)]
        sd(x) / sqrt(length(x))
    }
    for (metric in names(matrices)) {
        x <- matrices[[metric]][, labels, drop = FALSE]
        result[[metric]] <- colMeans(x, na.rm = TRUE)
        result[[paste0(metric, "_SE")]] <- apply(x, 2, se)
        write_tsv(x, paste0(prefix, "_", metric, "_locus.tsv"))
    }
    write_tsv(result, paste0(prefix, "_summary.tsv"))
    if (pairwise) {
        fst <- pairwise.WCfst(hf, diploid = TRUE)
        table <- data.frame(Population = rownames(fst), fst, check.names = FALSE)
        write_tsv(table, paste0(prefix, "_pairwise_FST.tsv"))
    }
}
population(individual$Lineage, "SCHMID_lineage", FALSE)
population(individual$Country, "SCHMID_country")
population(ifelse(cnmn, individual$Region, NA_character_), "SCHMID_CNMN_regions")
