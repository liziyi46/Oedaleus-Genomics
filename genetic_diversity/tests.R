d <- read.delim("individual_ROH_FROH_Hobs_FINAL.tsv")
write_tsv <- function(x, name) write.table(x, name, sep = "\t", quote = FALSE, row.names = FALSE)
metrics <- c("Hobs_all", "Hobs_outside_ROH", "FROH")
countries <- unique(d$Country)
eligible <- countries[table(d$Country)[countries] >= 4]
by_country <- function(g) {
    x <- d[d$Country == g, ]
    row <- data.frame(Country = g, n = nrow(x))
    for (metric in metrics) {
        y <- na.omit(x[[metric]])
        row[[paste0("mean_", metric)]] <- mean(y)
        row[[paste0("median_", metric)]] <- median(y)
        row[[paste0("se_", metric)]] <- sd(y) / sqrt(length(y))
    }
    row$mean_delta_outside_minus_all <- mean(x$Hobs_delta_outside_minus_all, na.rm = TRUE)
    row
}
rows <- function(x, fun) do.call(rbind, lapply(x, fun))
write_tsv(rows(countries, by_country), "country_ROH_FROH_Hobs_summary_FINAL.tsv")

global <- rows(metrics, function(m) {
    rows(c("primary_n4", "all_countries"), function(scope) {
        x <- if (scope == "primary_n4") d[d$Country %in% eligible, ] else d
        test <- kruskal.test(x[[m]], x$Country)
        data.frame(metric = m, scope = scope, statistic = unname(test$statistic),
                   df = unname(test$parameter), p_raw = test$p.value)
    })
})
write_tsv(global, "global_country_KruskalWallis_FINAL.tsv")

rank_sum <- function(metric, groups, pair) {
    x <- na.omit(d[[metric]][groups == pair[1]])
    y <- na.omit(d[[metric]][groups == pair[2]])
    test <- wilcox.test(x, y, exact = FALSE, alternative = "two.sided")
    data.frame(metric, comparison = paste(pair, collapse = "_vs_"), n_group1 = length(x),
               n_group2 = length(y), statistic_W = unname(test$statistic), p_raw = test$p.value)
}
contrasts <- rows(metrics, function(m) {
    rbind(rank_sum(m, d$Lineage, c("CNMN", "EU")), rank_sum(m, d$Country, c("China", "Mongolia")))
})
write_tsv(contrasts, "two_group_Wilcoxon_FINAL.tsv")
pairs <- rows(metrics, function(m) {
    x <- rows(combn(eligible, 2, simplify = FALSE), function(pair) rank_sum(m, d$Country, pair))
    x$p_adj_BH <- p.adjust(x$p_raw, "BH")
    x
})
write_tsv(pairs, "pairwise_country_Wilcoxon_BH_FINAL.tsv")

paired <- rows(c("Overall", eligible), function(g) {
    x <- d[g == "Overall" | d$Country == g, c("Hobs_outside_ROH", "Hobs_all")]
    x <- na.omit(x)
    test <- wilcox.test(x[[1]], x[[2]], paired = TRUE, exact = FALSE, alternative = "two.sided")
    data.frame(group = g, n_pairs = nrow(x), median_Hobs_all = median(x[[2]]),
        median_Hobs_outside_ROH = median(x[[1]]), median_delta = median(x[[1]] - x[[2]]),
        statistic_V = unname(test$statistic), p_raw = test$p.value)
})
paired$p_adj_BH_country <- c(NA_real_, p.adjust(paired$p_raw[-1], "BH"))
write_tsv(paired, "paired_Hobs_all_vs_outsideROH_FINAL.tsv")
