# Rscript prda.R prepared prepared/site_PCs_MAF_only.csv results
library(data.table)
library(vegan)
library(robust)
library(qvalue)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3, dir.exists(args[3]))
prep <- args[1]
out <- args[3]
climate <- read.csv(file.path(prep, "environment_2021_sites.csv"), row.names = "site_id")
pcs <- read.csv(args[2], row.names = "site_id")
bio <- c("BIO3", "BIO5", "BIO6", "BIO8", "BIO13", "BIO18")

path <- file.path(prep, "matrix_2021_site_median.tsv.gz")
freq <- fread(cmd = paste("gzip -dc --", shQuote(path)), check.names = FALSE)
sites <- names(freq)[-1]
stopifnot(names(freq)[1] == "variant_id", !anyDuplicated(freq$variant_id),
          !anyDuplicated(sites), setequal(sites, rownames(climate)),
          setequal(sites, rownames(pcs)))
X <- cbind(as.data.frame(scale(climate[sites, bio])), pcs[sites, c("PC1", "PC2", "PC3")])
Y <- t(as.matrix(freq[, -1, with = FALSE]))
colnames(Y) <- freq$variant_id
rm(freq)
invisible(gc())
stopifnot(identical(rownames(X), rownames(Y)), all(is.finite(as.matrix(X))),
          all(is.finite(Y)), min(Y) >= 0, max(Y) <= 1)

fit <- rda(Y ~ BIO3 + BIO5 + BIO6 + BIO8 + BIO13 + BIO18 +
           Condition(PC1 + PC2 + PC3), data = X)
eig <- fit$CCA$eig
stopifnot(length(eig) >= 2)
write.csv(data.frame(axis = names(eig), percent = 100 * eig / sum(eig)),
          file.path(out, "constrained_axes.csv"), row.names = FALSE)
write.csv(scores(fit, display = "lc", choices = 1:2, scaling = 2), file.path(out, "sites.csv"))
write.csv(scores(fit, display = "bp", choices = 1:2, scaling = 2), file.path(out, "arrows.csv"))
write.csv(as.data.frame(RsquareAdj(fit)), file.path(out, "r_squared.csv"), row.names = FALSE)

# rdadapt (Capblancq & Forester): robust distances on the first two constrained axes.
loadings <- apply(fit$CCA$v[, 1:2, drop = FALSE], 2, scale)
d <- covRob(loadings, distance = TRUE, na.action = na.omit, estim = "pairwiseGK")$dist
lambda <- median(d) / qchisq(0.5, df = 2)
stopifnot(is.finite(lambda), lambda > 0, length(d) == ncol(Y))
p <- pchisq(d / lambda, df = 2, lower.tail = FALSE)
stopifnot(all(is.finite(p)))
tests <- data.table(variant_id = colnames(Y), p.value = p, q.value = qvalue(p)$qvalues)
tests[, official_hit := p.value < 0.01 / .N]
fwrite(tests, file.path(out, "all_snp_tests.tsv.gz"), sep = "\t", compress = "gzip")
fwrite(tests[official_hit == TRUE], file.path(out, "official_candidate_snps.tsv"), sep = "\t")
