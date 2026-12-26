# Rscript gf_projection.R gf/gradientForest_model.rds prepared/environment_2021_sites.csv
library(gradientForest)
library(terra)
library(RANN)
args <- commandArgs(TRUE)
pilot <- readRDS(args[1])
v4 <- c("BIO3","BIO5","BIO6","BIO8")
v6 <- c(v4,"BIO13","BIO18")
X4 <- as.data.frame(pilot$X)[v4]
Y <- as.data.frame(pilot$Y)
stopifnot(nrow(X4) == nrow(Y), nrow(Y) >= 10, all(is.finite(as.matrix(cbind(X4, Y)))))
Y <- Y[vapply(Y, sd, numeric(1)) > 1e-10]
stopifnot(ncol(Y) >= 10)
ids <- names(Y)
names(Y) <- paste0("SNP_", seq_len(ncol(Y)))
audit <- read.csv(file.path(dirname(args[1]), "GF_SNP_observation_audit.csv"))
stopifnot(!anyDuplicated(audit$gf_column), all(ids %in% audit$gf_column))
write.csv(data.frame(response = names(Y), gf_column = ids, variant_id = audit$variant_id[match(ids, audit$gf_column)]),
          "GF_training_SNP_IDs.csv", row.names = FALSE)
training <- list(GF4 = X4)
if (length(args) == 2) {
  six <- unique(read.csv(args[2])[v6])
  stopifnot(all(is.finite(as.matrix(six))))
  index <- vapply(seq_len(nrow(X4)), function(i) {
    ok <- rep(TRUE, nrow(six))
    for (v in v4) {
      a <- X4[[v]][i]
      ok <- ok & abs(six[[v]] - a) <= max(1e-5, 1e-5 * abs(a))
    }
    if (sum(ok) != 1) stop("Ambiguous match for site ", i)
    which(ok)
  }, integer(1))
  stopifnot(!anyDuplicated(index))
  training$GF6 <- six[index, ]
}

climate <- function(prefix, vars) {
  r <- rast(file.path("climate", paste0(prefix, "_", vars, ".tif")))
  names(r) <- vars
  stopifnot(ncell(r) == 7560)
  r
}

transform_grid <- function(gf, train, raster) {
  x <- as.data.frame(values(raster))
  good <- complete.cases(x)
  novel <- !good
  for (v in names(train))
    novel <- novel | x[[v]] < min(train[[v]]) | x[[v]] > max(train[[v]])
  z <- matrix(NA_real_, nrow(x), ncol(x))
  if (any(good)) {
    p <- predict(gf, newdata = x[good, , drop = FALSE], extrap = FALSE)
    z[good, ] <- as.matrix(p)[, names(train), drop = FALSE]
  }
  list(z = z, novel = novel)
}

# Nearest transformed climate, using eligible cells only.
distance <- function(from, to, neighbors = NULL) {
  d <- rep(NA_real_, nrow(from$z))
  i <- which(!from$novel)
  j <- which(!to$novel)
  if (!length(i) || !length(j)) return(d)
  if (is.null(neighbors)) {
    fit <- nn2(to$z[j, , drop = FALSE], from$z[i, , drop = FALSE], k = 1, eps = 0)
    d[i] <- fit$nn.dists[,1]
  } else for (k in i) {
    idx <- neighbors[k, ]
    idx <- idx[idx > 0]
    idx <- idx[!to$novel[idx]]
    if (length(idx)) {
      diff <- sweep(to$z[idx, , drop = FALSE], 2, from$z[k, ], "-")
      d[k] <- min(sqrt(rowSums(diff^2)))
    }
  }
  d
}

base <- climate("current_1981-2010", v4)
xy <- xyFromCell(base, seq_len(ncell(base))) * pi / 180
lon <- xy[,1]
lat <- xy[,2]
xyz <- 6371 * cbind(cos(lat)*cos(lon), cos(lat)*sin(lon), sin(lat))
chord <- 2 * 6371 * sin(500 / (2 * 6371))
neighbors <- nn2(xyz, xyz, k = 1100, searchtype = "radius", radius = chord + 1e-7, eps = 0)$nn.idx
stopifnot(all(rowSums(neighbors > 0) < ncol(neighbors)))
gcms <- c("GFDL-ESM4","IPSL-CM6A-LR","MPI-ESM1-2-HR","MRI-ESM2-0","UKESM1-0-LL")
results <- list()
for (model in names(training)) {
  X <- training[[model]]
  set.seed(20261021)
  gf <- gradientForest(data.frame(X, Y, check.names = FALSE), predictor.vars = names(X),
                       response.vars = names(Y), ntree = 500, trace = FALSE)
  saveRDS(gf, paste0(model, ".rds"))
  base <- climate("current_1981-2010", names(X))
  raw <- values(base)
  for (v in names(X)) {
    limits <- range(raw[,v], na.rm = TRUE)
    stopifnot(all(is.finite(limits)), max(X[[v]]) >= limits[1], min(X[[v]]) <= limits[2])
  }
  current <- transform_grid(gf, X, base)
  for (ssp in c("ssp126","ssp370")) for (period in c("2041-2070","2071-2100")) {
    files <- character()
    for (gcm in gcms) {
      id <- paste(gcm, ssp, period, sep = "_")
      future <- climate(id, names(X))
      stopifnot(compareGeom(base, future))
      target <- transform_grid(gf, X, future)
      novel <- current$novel | target$novel
      local <- sqrt(rowSums((current$z - target$z)^2))
      masked <- replace(local, novel, NA_real_)
      maps <- list(local_raw = local, local_non_novel_only = masked, climate_novelty_mask = as.numeric(novel),
                   forward_unlimited_non_novel = distance(current, target),
                   reverse_unlimited_non_novel = distance(target, current),
                   forward_500km_non_novel = distance(current, target, neighbors),
                   reverse_500km_non_novel = distance(target, current, neighbors))
      for (name in names(maps)) {
        file <- paste0(paste(model, id, name, sep = "_"), ".tif")
        writeRaster(setValues(base[[1]], maps[[name]]), file, datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")
        if (name == "local_non_novel_only") files <- c(files, file)
      }
      results[[length(results)+1]] <- data.frame(model, gcm, ssp, period, n_all = length(local),
        n_novel = sum(novel), novel_fraction = mean(novel), local_non_novel_mean = mean(masked, na.rm = TRUE),
        local_non_novel_median = median(masked, na.rm = TRUE),
        forward_unlimited_mean = mean(maps[[4]], na.rm = TRUE), reverse_unlimited_mean = mean(maps[[5]], na.rm = TRUE),
        forward_500km_mean = mean(maps[[6]], na.rm = TRUE), reverse_500km_mean = mean(maps[[7]], na.rm = TRUE))
    }
    stack <- rast(files)
    prefix <- paste(model, ssp, period, sep = "_")
    writeRaster(app(stack, mean, na.rm = TRUE), paste0(prefix, "_local_mean_across_GCM.tif"))
    writeRaster(app(stack, function(x) if (sum(is.finite(x)) > 1) sd(x, na.rm = TRUE) else NA_real_),
                paste0(prefix, "_local_sd_across_GCM.tif"))
    writeRaster(app(stack, function(x) sum(is.finite(x))), paste0(prefix, "_number_of_valid_GCMs.tif"))
  }
}
write.csv(do.call(rbind, results), "MULTI_GCM_4vs6_summary.csv", row.names = FALSE)
