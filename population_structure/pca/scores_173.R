meta <- read.csv("data/location.cleaned.all.csv", colClasses = "character")
x <- read.table("pca173.eigenvec", colClasses = c("character", "character", rep("numeric", 20)))
names(x) <- c("FID", "sample", paste0("PC", 1:20))
meta$sample <- trimws(meta$sample)
stopifnot(nrow(x) == 173, !anyDuplicated(x$sample), !anyDuplicated(meta$sample),
          setequal(x$sample, meta$sample))
x$country <- meta$country[match(x$sample, meta$sample)]
panel <- "^(A[1-9]|BA1|C[12]|D[1-5]|E([1-9]|10)|N_[0-9]+)$"
x$broad_group <- ifelse(grepl(panel, x$sample), "CNMN", "EU")
e <- scan("pca173.eigenval", quiet = TRUE)
stopifnot(length(e) == 20, all(is.finite(e)), sum(e) > 0, !anyNA(x$country))
pct <- 100 * e / sum(e)
write.table(x, "scores173.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(PC = 1:20, eigenvalue = e, percent_of_top20 = pct),
            "variance173.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
