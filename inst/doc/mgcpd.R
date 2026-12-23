## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE, comment = "#>",
  fig.width = 7, fig.height = 4.5, dpi = 120, fig.align = "center"
)

## ----example-data-------------------------------------------------------------
library(mgcpd)
data("mgcpd_example")
dim(mgcpd_example$data)
mgcpd_example$true_tau

## ----fit----------------------------------------------------------------------
set.seed(27)
fit <- mgcpd(mgcpd_example$data, permutation_seed = 123)
fit
summary(fit)

## ----index--------------------------------------------------------------------
positions <- seq.int(fit$n0, fit$n1)
stopifnot(length(positions) == length(fit$T_all))
stopifnot(fit$tau == positions[which.max(fit$T_all)])

## ----scan-plot, fig.cap="Joint MGCPD scan for the teaching example. Red: estimated split; grey: generating split."----
plot(fit)
abline(v = mgcpd_example$true_tau, col = "grey50", lty = 3)
legend("topright", legend = c("Estimated split", "Generating split"),
       col = c("firebrick", "grey50"), lty = c(2, 3), bty = "n")

## ----custom-------------------------------------------------------------------
set.seed(27)
custom <- mgcpd(
  as.data.frame(mgcpd_example$data),
  s = c(1, 3), distance = "euclidean", k = 6,
  rho = 0.2, scan_range = c(0.2, 0.8)
)
summary(custom)

## ----distances----------------------------------------------------------------
x <- mgcpd_example$data
d <- lapply(1:4, function(s) dist(x^s, method = "manhattan"))
set.seed(27)
fit_d <- mgcpd(distances = d, permutation_seed = 123)
identical(fit_d$T_all, fit$T_all)
c(fit_d$tau, fit_d$pval, fit$pval)

## ----graphs-------------------------------------------------------------------
knn_graph <- function(D, k = 5) {
  D <- as.matrix(D)
  diag(D) <- Inf
  A <- matrix(0, nrow(D), ncol(D))
  for (i in seq_len(nrow(D))) A[i, order(D[i, ])[seq_len(k)]] <- 1
  pmax(A, t(A))
}
g <- list(knn_graph(dist(x)), knn_graph(dist(x, method = "manhattan")))
fit_g <- mgcpd(graphs = g, nperm = 199L, permutation_seed = 1L)
fit_g

## ----permutation--------------------------------------------------------------
set.seed(27)
perm <- mgcpd(
  mgcpd_example$data,
  calibration = "permutation",
  nperm = 49L,
  permutation_seed = 123
)
summary(perm)
stopifnot(identical(perm$T_all, fit$T_all))
stopifnot(
  perm$pval ==
    (1 + perm$permutation$exceedances) / (perm$permutation$nperm + 1)
)

## ----adaptive-----------------------------------------------------------------
set.seed(1)
x <- matrix(rt(200 * 20, df = 5), nrow = 200) / sqrt(5 / 3)
set.seed(2)
big <- mgcpd(x, ndraws = 200L, spectral_seed = 7)
summary(big)
c(big$lambda_max_K, big$threshold, big$n_retained)
set.seed(2)
tail_only <- mgcpd(x, calibration = "ws")
stopifnot(identical(tail_only$T_all, big$T_all))
c(adaptive = big$pval, ws = tail_only$pval)

## ----citation-----------------------------------------------------------------
citation("mgcpd")

