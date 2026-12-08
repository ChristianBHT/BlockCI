# Figure for presentation_no.tex: original, rotated and permuted X against Z,
# each with its own least-squares line. Run from the paper/ folder:
#   Rscript fig_rotasjon.R
source("../R/utils.R")   # rotate_X() and permute_X(), as used by the tests

set.seed(1)
e <- c(-0.6, -0.4, -0.8, 2.6, -0.5, -0.7, -0.3, -0.6, -0.8, 0.2, -0.5, 3.1, -0.7, -0.4,
       -0.6, -0.2, -0.8, -0.5, 2.2, -0.6, -0.3, -0.7, 0.4, -0.5, -0.8, 2.8, -0.4, -0.6,
       0.1, -0.7)                                   # skewed deviations
n <- length(e)
Z <- (seq_len(n) - 0.5) / n
X <- 1 + 8 * Z + e

panels <- list("Original X" = X,
               "Rotert"     = drop(rotate_X(matrix(X), matrix(Z))),
               "Permutert"  = drop(permute_X(matrix(X))))
ylim <- range(unlist(panels))

cairo_pdf("fig_rotasjon.pdf", width = 8.4, height = 3.4)
par(mfrow = c(1, 3), mar = c(3, 3, 2, 0.5), mgp = c(1.6, 0.5, 0), cex = 0.9)
for (name in names(panels)) {
  v <- panels[[name]]
  fit <- lm(v ~ Z)
  plot(Z, v, type = "n", ylim = ylim, xlab = "Z", ylab = "X", main = name, las = 1)
  segments(Z, fitted(fit), Z, v, col = "grey70")
  abline(fit, col = "#D85A30", lwd = 2)
  points(Z, v, pch = 19, col = "#378ADD")
  legend("topleft", bty = "n",
         legend = paste("Stigning:", format(round(coef(fit)[2], 1), nsmall = 1, decimal.mark = ",")))
}
invisible(dev.off())
