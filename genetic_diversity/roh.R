source("hobs.R")
bim <- read.table("roh.bim", colClasses = "character", quote = "", comment.char = "")
fam <- read.table("roh.fam", colClasses = "character", quote = "", comment.char = "")
stopifnot(nrow(gt) == nrow(bim), identical(fam$V2, samples))
spans <- tapply(as.numeric(bim$V4), bim$V1, function(x) diff(range(x)) + 1)
genome_bp <- sum(spans)
if (genome_bp != 5949866259) warning("BIM span differs from the archived denominator")
write_tsv(data.frame(CHR = names(spans), bp = as.vector(spans)), "chromosome_spans.tsv")

hom <- read.table("roh.hom", header = TRUE, colClasses = c(IID = "character", CHR = "character"))
stopifnot(all(hom$IID %in% samples))
hom$bp <- abs(hom$POS2 - hom$POS1) + 1
hom$Mb <- hom$bp / 1e6
hom$bin <- cut(hom$Mb, c(-Inf, 1.25, 1.5, 2, Inf), right = FALSE,
               labels = c("1-1.25 Mb", "1.25-1.5 Mb", "1.5-2 Mb", ">=2 Mb"))
classes <- aggregate(cbind(N_ROH = rep(1, nrow(hom)), total_ROH_Mb = hom$Mb),
                     list(roh_bin = hom$bin), sum)
write_tsv(classes, "ROH_class_counts.tsv")
chr <- vcf@fix[, "CHROM"]
pos <- as.numeric(vcf@fix[, "POS"])
summarize_roh <- function(i) {
    seg <- hom[hom$IID == samples[i], ]
    inside <- rep(FALSE, length(pos))
    for (j in seq_len(nrow(seg))) {
        bounds <- range(seg$POS1[j], seg$POS2[j])
        inside <- inside | (chr == seg$CHR[j] & pos >= bounds[1] & pos <= bounds[2])
    }
    in_n <- sum(called[, i] & inside)
    out_n <- sum(called[, i] & !inside)
    in_het <- sum(het[, i] & inside)
    out_het <- sum(het[, i] & !inside)
    data.frame(N_ROH = nrow(seg), ROH_bp = sum(seg$bp), ROH_Mb = sum(seg$Mb),
        mean_ROH_Mb = if (nrow(seg)) mean(seg$Mb) else 0,
        max_ROH_Mb = if (nrow(seg)) max(seg$Mb) else 0, FROH = sum(seg$bp) / genome_bp,
        N_SNP_positions_in_ROH = sum(inside), N_called_outside_ROH = out_n,
        N_het_outside_ROH = out_het, Hobs_outside_ROH = if (out_n) out_het / out_n else NA_real_,
        N_called_inside_ROH = in_n, N_het_inside_ROH = in_het,
        Hobs_inside_ROH = if (in_n) in_het / in_n else NA_real_)
}
d <- cbind(individual, do.call(rbind, lapply(seq_along(samples), summarize_roh)))
names(d)[2:4] <- c("N_called_all", "N_het_all", "Hobs_all")
d$Hobs_delta_outside_minus_all <- d$Hobs_outside_ROH - d$Hobs_all
write_tsv(d, "individual_ROH_FROH_Hobs_FINAL.tsv")
