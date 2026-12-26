# Rscript plots/treemix.R eurasia plotting_funcs.R
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2, args[1] %in% c("eurasia", "cnmn"))
panel <- args[1]
source(args[2])  # TreeMix plotting_funcs.R, requires RColorBrewer
eu <- panel == "eurasia"
d <- read.delim(file.path(panel, "optm.tsv"))
names(d)[tolower(names(d)) %in% c("m", "migration", "migration_edges")] <- "m"
names(d)[tolower(names(d)) %in% c("deltam", "delta_m", "delta.m")] <- "Deltam"
stopifnot(all(c("m", "Deltam") %in% names(d)))
d <- d[is.finite(d$Deltam), ]
d <- d[order(d$m), ]
m <- d$m[which.max(d$Deltam)]
runs <- read.delim(file.path(panel, "summary.tsv"))
stem <- function(k) {
  r <- runs$best_rep[runs$m == k]
  stopifnot(length(r) == 1, is.finite(r))
  file.path(panel, sprintf("m%d_rep%d", k, r))
}
stopifnot(length(m) == 1, m == (if (eu) 4 else 3))
final <- stem(m)

graph <- function(main = FALSE) {
  invisible(capture.output(plot_tree(final, cex = if (main) 0.914 else 0.73,
    disp = 0.003, plus = 0.018, arrow = 0.045, mbar = FALSE, scale = !main,
    plotmig = TRUE, lwd = if (main) 0.95 else 1.1)))
  u <- par("usr")
  y <- function(p) u[3] + p * diff(u[3:4])
  x <- function(p) u[2] + p * diff(u[1:2])
  par(xpd = NA)
  col <- colorRampPalette(c("yellow", "orange", "red"))(100)
  yy <- y(seq(0.49, 0.76, length.out = 101))
  rect(x(0.035), yy[-101], x(0.075), yy[-1], col = col, border = NA)
  rect(x(0.035), y(0.49), x(0.075), y(0.76), lwd = 0.7)
  text(x(0.02), y(0.79), "Migration\nweight", adj = c(0, 0), cex = 0.75)
  text(x(0.09), y(c(0.49, 0.76)), c("0", "0.5"), adj = 0, cex = 0.8)
  if (main) {
    se <- read.table(paste0(final, ".covse.gz"), header = TRUE)
    ends <- x(0.12) + c(-5, 5) * mean(rowMeans(se))
    segments(ends[1], y(0.24), ends[2], y(0.24))
    segments(ends, y(0.23), ends, y(0.25))
    text(mean(ends), y(0.175), "10 s.e.", cex = 0.8)
  }
  par(xpd = FALSE)
}

optm <- function() {
  plot(d$m, d$Deltam, type = "b", pch = 19, xaxt = "n", ylim = c(0, 1.15 * max(d$Deltam)),
       xlab = "Migration edges (m)", ylab = expression(Delta*m))
  axis(1, at = d$m)
  abline(v = m, lty = 2, col = "grey40")
  text(m, max(d$Deltam), paste("m =", m), pos = 4, offset = 0.6)
}

for (kind in c("TreeMix", "OptM")) {
  cairo_pdf(file.path(panel, paste0(kind, ".pdf")), 60/25.4, 55/25.4, family = "Arial", pointsize = 7.33)
  par(mai = c(0.32, 0.36, 0.07, 0.37), mgp = c(1.62, 0.49, 0), tcl = -0.22, las = 1)
  if (kind == "TreeMix") graph(TRUE) else optm()
  dev.off()
}

pops <- if (eu) c("Algeria", "Portugal", "Spain", "France", "Switzerland", "Italy",
                  "Croatia", "Greece", "Turkey", "Mongolia", "China") else
  c("MN_West", "MN_Central", "MN_South", "MN_East", "CN_West", "CN_CentralWest",
    "CN_Central", "CN_North", "CN_Northeast", "CN_East")
order_file <- tempfile()
writeLines(pops, order_file)
cairo_pdf(file.path(panel, if (eu) "S9.pdf" else "S10.pdf"), 183/25.4, 165/25.4, family = "Arial", pointsize = 10)
layout(matrix(1:4, 2, byrow = TRUE))
par(mar = c(4, 1, 3.2, 1))
invisible(capture.output(plot_tree(stem(0), cex = 0.73, disp = 0.003, plus = 0.018,
                                   mbar = FALSE, plotmig = FALSE, scale = TRUE, lwd = 1.1)))
title("a  Maximum-likelihood tree (m = 0)")
par(mar = c(6.6, 6.6, 3.2, 1))
invisible(capture.output(plot_resid(final, order_file, cex = 0.62, usemax = TRUE)))
title(sprintf("b  Residual fit from final graph (m = %d)", m))
par(mar = c(4.2, 1, 3.2, 5.5))
graph()
title(sprintf("c  TreeMix graph (m = %d)", m))
par(mar = c(4.6, 4.6, 3.2, 1.2))
optm()
title("d  OptM model selection")
invisible(dev.off())
unlink(order_file)
