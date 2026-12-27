#!/usr/bin/env Rscript
options(warn = 1, stringsAsFactors = FALSE)

ROOT <- "data"
DATA_TAG <- "maf05_drop_lt3"
INPUT_PREFIX <- file.path(ROOT, "maf05_drop_lt3")
METADATA_FILE <- file.path(ROOT, "location.cleaned.all.csv")
TABLE_DIR <- "."
RAW_PREFIX <- DATA_TAG
RAW_FILE <- paste0(RAW_PREFIX, ".raw")
SIGMA_VALUES <- c(0.2, 0.5, 1, 2, 5)
NUMBER_OF_PCS <- 20
KLFDA_R <- 3
KLFDA_KNN <- 2
N_PERMUTATIONS <- 100000
REGION_ORDER <- c("China", "France", "Greece", "Italy", "Mongolia", "Portugal", "Spain", "Switzerland",
    "Turkey")

required_packages <- c("KLFDAPC", "vegan", "PCAviz", "adegenet")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, quietly = TRUE,
    FUN.VALUE = logical(1))]
if (length(missing_packages) > 0) {
    stop("缺少R包：", paste(missing_packages, collapse = ", "))
}
for (extension in c("bed", "bim", "fam")) {
    input_file <- paste0(INPUT_PREFIX, ".", extension)
    if (!file.exists(input_file)) {
        stop("缺少输入文件：", input_file)
    }
}
if (!file.exists(METADATA_FILE)) {
    stop("缺少元数据文件：", METADATA_FILE)
}

plink_binary <- Sys.which("plink")
if (!nzchar(plink_binary)) {
    stop("当前环境中找不到 plink。")
}
plink_status <- system2(command = plink_binary, args = c("--bfile", INPUT_PREFIX, "--allow-extra-chr",
    "--recode", "A", "--out", RAW_PREFIX), stdout = FALSE, stderr = "")
if (plink_status != 0 || !file.exists(RAW_FILE)) stop("PLINK conversion failed")

fam_data <- utils::read.table(paste0(INPUT_PREFIX, ".fam"), header = FALSE, stringsAsFactors = FALSE)
sample_ids <- trimws(as.character(fam_data$V2))
geodata <- utils::read.csv(METADATA_FILE, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
colnames(geodata) <- trimws(colnames(geodata))
required_source_columns <- c("sample", "country", "Location", "Longitude", "Latitude")
missing_source_columns <- setdiff(required_source_columns, colnames(geodata))
if (length(missing_source_columns) > 0) {
    stop("中欧地理文件缺少列：", paste(missing_source_columns, collapse = ", "))
}
geodata$sample <- trimws(as.character(geodata$sample))
geodata$country <- trimws(as.character(geodata$country))
geodata$location <- trimws(as.character(geodata$Location))
geodata$longitude <- as.numeric(geodata$Longitude)
geodata$latitude <- as.numeric(geodata$Latitude)
geodata$lab <- geodata$country
if (anyDuplicated(geodata$sample)) {
    stop("地理文件中存在重复样本名。")
}
missing_samples <- setdiff(sample_ids, geodata$sample)
if (length(missing_samples) > 0) {
    stop("以下遗传样本在地理文件中不存在：", paste(missing_samples, collapse = ", "))
}
geodata <- geodata[match(sample_ids, geodata$sample), , drop = FALSE]
stopifnot(all(sample_ids == geodata$sample))
unknown_groups <- setdiff(unique(geodata$lab), REGION_ORDER)
if (length(unknown_groups) > 0) {
    stop("未知分组：", paste(unknown_groups, collapse = ", "))
}
POP <- factor(geodata$lab, levels = REGION_ORDER)

genotypes <- adegenet::read.PLINK(file = RAW_FILE, quiet = TRUE)
genotypes <- adegenet::tab(genotypes, NA.method = "mean")
if (nrow(genotypes) != length(sample_ids)) {
    stop("基因型样本数与FAM样本数不一致：", nrow(genotypes), " versus ", length(sample_ids))
}
if (!is.null(rownames(genotypes)) && all(sample_ids %in% rownames(genotypes))) {
    genotypes <- genotypes[sample_ids, , drop = FALSE]
}
if (anyNA(genotypes)) {
    stop("填补后仍存在缺失基因型。")
}
var_genotypes <- apply(genotypes, 2, stats::var)
genotypes <- genotypes[, is.finite(var_genotypes) & var_genotypes != 0, drop = FALSE]
pca_result <- stats::prcomp(scale(genotypes), center = TRUE, scale. = TRUE)
pca_scores <- as.data.frame(pca_result$x)
if (ncol(pca_scores) < NUMBER_OF_PCS) {
    stop("PCA结果少于", NUMBER_OF_PCS, "个主成分。")
}
normalize <- function(x) {
    return((x - min(x))/(max(x) - min(x)))
}
pcanorm <- apply(pca_scores[, seq_len(NUMBER_OF_PCS), drop = FALSE], 2, normalize)
summary_results <- list()

for (sigma_value in SIGMA_VALUES) {
  sigma_label <- gsub("\\.", "p", as.character(sigma_value))
  kmat <- KLFDAPC::kmatrixGauss(as.matrix(pcanorm), sigma = sigma_value)
  klfdapc <- KLFDAPC::KLFDA(kmat, y = POP, r = KLFDA_R, knn = KLFDA_KNN)

  # Yrot contains transformed sampling coordinates.
  klfdapc_sigma <- vegan::protest(X = klfdapc$Z[, 1:2], Y = geodata[, c("longitude", "latitude")], scores = "sites",
      permutations = N_PERMUTATIONS)
  cor_pc1_long <- stats::cor.test(klfdapc_sigma$Yrot[, 1], geodata$longitude)
  cor_pc2_lat <- stats::cor.test(klfdapc_sigma$Yrot[, 2], geodata$latitude)
  cor_pc2_long <- stats::cor.test(klfdapc_sigma$Yrot[, 2], geodata$longitude)
  cor_pc1_lat <- stats::cor.test(klfdapc_sigma$Yrot[, 1], geodata$latitude)
  direct_score <- abs(unname(cor_pc1_long$estimate)) + abs(unname(cor_pc2_lat$estimate))
  swapped_score <- abs(unname(cor_pc2_long$estimate)) + abs(unname(cor_pc1_lat$estimate))
  if (swapped_score > direct_score) {
      longitude_axis <- "PC2"
      latitude_axis <- "PC1"
  } else {
      longitude_axis <- "PC1"
      latitude_axis <- "PC2"
  }
  klfdapc_prot <- data.frame(longitude = geodata$longitude, latitude = geodata$latitude, lab = POP, PC1 = klfdapc_sigma$Yrot[,
      1], PC2 = klfdapc_sigma$Yrot[, 2])
  klfdapc_sigmag <- PCAviz::pcaviz(dat = klfdapc_prot)
  fit1_formula <- stats::as.formula(paste("longitude ~", longitude_axis))
  fit2_formula <- stats::as.formula(paste("latitude ~", latitude_axis))
  fit1 <- stats::lm(fit1_formula, data = klfdapc_sigmag$data)
  fit2 <- stats::lm(fit2_formula, data = klfdapc_sigmag$data)
  mu1 <- stats::coef(fit1)[["(Intercept)"]]
  mu2 <- stats::coef(fit2)[["(Intercept)"]]
  b1 <- stats::coef(fit1)[[longitude_axis]]
  b2 <- stats::coef(fit2)[[latitude_axis]]
  klfdapc_map_obj <- PCAviz::pcaviz_translate(PCAviz::pcaviz_scale(klfdapc_sigmag, scale = c(b1, b2),
      dims = c(longitude_axis, latitude_axis)), a = c(mu1, mu2), dims = c(longitude_axis, latitude_axis))
  klfdapc_map_df <- as.data.frame(klfdapc_map_obj$data)
  scaled_long_test <- stats::cor.test(klfdapc_map_df[[longitude_axis]], geodata$longitude)
  scaled_lat_test <- stats::cor.test(klfdapc_map_df[[latitude_axis]], geodata$latitude)
  output_coordinates <- data.frame(grouping_scenario = "drop_lt3", sample = geodata$sample, location = geodata$location,
      lab = geodata$lab, country = geodata$country, longitude = geodata$longitude, latitude = geodata$latitude,
      PC1 = klfdapc_map_df$PC1, PC2 = klfdapc_map_df$PC2)
  utils::write.table(output_coordinates, file = file.path(TABLE_DIR, paste0(DATA_TAG, "_sigma", sigma_label,
      "_projected_coordinates.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

  result_one_sigma <- data.frame(data_tag = DATA_TAG, grouping_scenario = "drop_lt3", sigma = sigma_value, status = "PASS",
      top_pcs = NUMBER_OF_PCS, r = KLFDA_R, knn = KLFDA_KNN, permutations = N_PERMUTATIONS, procrustes_m12_squared = unname(klfdapc_sigma$ss),
      procrustes_correlation = unname(klfdapc_sigma$t0), procrustes_p_value = unname(klfdapc_sigma$signif),
      PC1_longitude_correlation = unname(cor_pc1_long$estimate), PC1_longitude_p_value = cor_pc1_long$p.value,
      PC2_latitude_correlation = unname(cor_pc2_lat$estimate), PC2_latitude_p_value = cor_pc2_lat$p.value,
      PC2_longitude_correlation = unname(cor_pc2_long$estimate), PC2_longitude_p_value = cor_pc2_long$p.value,
      PC1_latitude_correlation = unname(cor_pc1_lat$estimate), PC1_latitude_p_value = cor_pc1_lat$p.value,
      longitude_axis = longitude_axis, latitude_axis = latitude_axis, mu1 = mu1, mu2 = mu2, b1 = b1,
      b2 = b2, scaled_longitude_correlation = unname(scaled_long_test$estimate), scaled_longitude_p_value = scaled_long_test$p.value,
      scaled_latitude_correlation = unname(scaled_lat_test$estimate), scaled_latitude_p_value = scaled_lat_test$p.value,
      message = "Completed", stringsAsFactors = FALSE)
  summary_results[[sigma_label]] <- result_one_sigma
}

summary_table <- do.call(rbind, summary_results)
summary_file <- file.path(TABLE_DIR, paste0(DATA_TAG, "_KLFDAPC_sigma_parameter_summary.tsv"))
utils::write.table(summary_table, file = summary_file, sep = "\t", quote = FALSE, row.names = FALSE,
    na = "NA")
