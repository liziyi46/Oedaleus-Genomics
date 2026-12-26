library(ggplot2)
x <- read.delim("scores173.tsv")
pct <- read.delim("variance173.tsv")$percent_of_top20
stopifnot(nrow(x) == 173, length(pct) == 20)
label <- function(k) sprintf("PC%d (%.2f%% of first 20 PCs)", k, pct[k])
p <- ggplot(x, aes(PC1, PC2, shape = broad_group, fill = country)) +
    geom_point(size = 3.2, alpha = 0.9, colour = "black", stroke = 0.3) +
    scale_shape_manual(values = c(CNMN = 21, EU = 24)) +
    labs(x = label(1), y = label(2), shape = "Dataset", fill = "Country") +
    theme_bw(base_size = 12, base_family = "Arial") + theme(panel.grid = element_blank())
ggsave("PCA173.pdf", p, width = 10, height = 7, device = cairo_pdf)
ggsave("PCA173.png", p, width = 10, height = 7, dpi = 600)
