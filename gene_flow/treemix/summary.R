args <- commandArgs(trailingOnly = TRUE)
panel <- args[1]
stopifnot(panel %in% c("eurasia", "cnmn"))
runs <- expand.grid(replicate = 1:10, m = 0:7)
runs$prefix <- sprintf("m%d_rep%d", runs$m, runs$replicate)
runs$loglik <- vapply(runs$prefix, function(prefix) {
    x <- read.table(file.path(panel, paste0(prefix, ".llik")), header = FALSE)
    as.numeric(x[nrow(x), 7])
}, numeric(1))
stopifnot(all(is.finite(runs$loglik)))
best <- do.call(rbind, lapply(split(runs, runs$m), function(x) {
    i <- which.max(x$loglik)
    data.frame(m = x$m[i], mean_loglik = mean(x$loglik), sd_loglik = sd(x$loglik),
               best_rep = x$replicate[i], best_loglik = x$loglik[i], best_prefix = x$prefix[i])
}))

if (length(args) == 2) {
    opt <- read.delim(args[2])
    names(opt)[match(TRUE, tolower(names(opt)) %in% c("m", "migration", "migration_edges"))] <- "m"
    names(opt)[grep("delta", names(opt), ignore.case = TRUE)[1]] <- "Deltam"
} else {
    opt <- OptM::optM(folder = panel, method = "Evanno")
}
valid <- subset(opt, is.finite(m) & is.finite(Deltam))
stopifnot(nrow(valid) > 0)
best$selected <- best$m == valid$m[which.max(valid$Deltam)]
write.table(best, file.path(panel, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(valid, file.path(panel, "optm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
