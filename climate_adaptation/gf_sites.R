# Pilot for GF4: GF_NTREE=100 GF_BIOS=BIO3,BIO5,BIO6,BIO8 Rscript gf_sites.R prepared gf 87
library(gradientForest)
args <- commandArgs(TRUE)
prep <- args[1]
out <- args[2]
group <- args[3]
stopifnot(group %in% c("87", "206"))
trees <- as.integer(Sys.getenv("GF_NTREE", "200"))
bios <- strsplit(Sys.getenv("GF_BIOS", "BIO3,BIO5,BIO6,BIO8,BIO13,BIO18"), ",")[[1]]
base <- read.csv(file.path(prep, "environment_2021_sites.csv"), check.names = FALSE)
freq <- read.csv(file.path(out, "GF_SNP_site_frequency.csv"), check.names = FALSE)
stopifnot(trees >= 10, !anyDuplicated(base$site_id), !anyDuplicated(freq$site_id),
          setequal(freq$site_id, base$site_id), nrow(base) == if (group == "87") 26 else 74)
base <- base[match(freq$site_id, base$site_id), ]
S <- freq[-1]
X <- base[bios]
train <- data.frame(X, S, check.names = FALSE)
stopifnot(ncol(S) >= 10, all(is.finite(as.matrix(train))), all(vapply(S, sd, numeric(1)) > 0))
set.seed(20261019)
gf <- gradientForest(train, predictor.vars = bios, response.vars = names(S),
                     ntree = trees, compact = TRUE)
saveRDS(gf, file.path(out, "gradientForest_model.rds"))
now <- as.matrix(predict(gf, newdata = X, extrap = FALSE))
stopifnot(nrow(now) == nrow(base), all(is.finite(now)), max(abs(now)) >= 1e-12)

# Optional fourth argument: directory of future site climate tables.
if (length(args) == 4) {
  files <- list.files(args[4], paste0("^CHELSA_", group, "_sites_.*[.]csv$"), full.names = TRUE)
  stopifnot(length(files) > 0)
  offsets <- lapply(files, function(f) {
    future <- read.csv(f, check.names = FALSE)
    stopifnot(!anyDuplicated(future$site_id), all(base$site_id %in% future$site_id))
    xf <- future[match(base$site_id, future$site_id), bios, drop = FALSE]
    stopifnot(all(is.finite(as.matrix(xf))))
    v <- as.matrix(predict(gf, newdata = xf, extrap = FALSE))
    stopifnot(identical(dim(v), dim(now)), all(is.finite(v)))
    outside <- vapply(bios, function(b) xf[[b]] < min(X[[b]]) | xf[[b]] > max(X[[b]]),
                      logical(nrow(xf)))
    data.frame(base[c("site_id","Latitude","Longitude")], projected_local_offset = sqrt(rowSums((v-now)^2)),
               climate_variables_outside_training_range = rowSums(outside), future_file = basename(f))
  })
  write.csv(do.call(rbind, offsets), file.path(out, "site_offsets.csv"), row.names = FALSE)
}
