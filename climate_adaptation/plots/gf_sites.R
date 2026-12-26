# Rscript plots/gf_sites.R gf
out <- commandArgs(TRUE)[1]
d <- read.csv(file.path(out, "site_offsets.csv"))
pal <- colorRampPalette(c("#2878B5", "#FEE08B", "#D73027"))(100)
for (f in unique(d$future_file)) {
  x <- d[d$future_file == f, ]
  off <- x$projected_local_offset
  ind <- 1L + floor(99 * off / max(1e-12, max(off)))
  png(file.path(out, sub("[.]csv$", ".png", basename(f))), width = 1800, height = 1300, res = 180)
  plot(x$Longitude, x$Latitude, pch = 21, bg = pal[ind], col = "#222222", cex = 1.5,
       xlab = "Longitude", ylab = "Latitude", main = sub("[.]csv$", "", f))
  legend("topright", c("low relative offset", "high relative offset"),
         pt.bg = pal[c(1, 100)], pch = 21, bty = "n")
  dev.off()
}
