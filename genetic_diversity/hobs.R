library(vcfR)
vcf <- read.vcfR("data/none.mind50.geno20.nomaf.vcf.gz", verbose = FALSE)
samples <- colnames(vcf@gt)[-1]
gt <- extract.gt(vcf, element = "GT", as.numeric = FALSE)
stopifnot(nrow(gt) == 13009, ncol(gt) == 173, !anyDuplicated(samples))
meta <- read.csv("data/location.cleaned.all.csv", colClasses = "character")
stopifnot(!anyDuplicated(meta$sample))
meta <- meta[match(samples, meta$sample), ]
stopifnot(identical(samples, meta$sample), !anyNA(meta$country), all(nzchar(meta$country)))

called <- !is.na(gt) & gt != "./." & gt != ".|." & gt != "."
het <- matrix(gt %in% c("0/1", "1/0", "0|1", "1|0"), nrow = nrow(gt))
cnmn <- meta$country %in% c("China", "Mongolia")
individual <- data.frame(sample = samples, N_called = colSums(called),
    N_heterozygous = colSums(het), Hobs = colSums(het) / colSums(called),
    Country = meta$country, Region = meta$Location, Lineage = ifelse(cnmn, "CNMN", "EU"))
stopifnot(all(is.finite(individual$Hobs)))
write_tsv <- function(x, name) write.table(x, name, sep = "\t", quote = FALSE, row.names = FALSE)
write_tsv(individual, "Schmid_individual_Hobs_173.tsv")
