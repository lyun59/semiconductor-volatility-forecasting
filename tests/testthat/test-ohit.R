# Reference implementation of OHIT with plain lm() refits: slow but obviously correct.
ohit_bruteforce <- function(y, X, criterion = "HDBIC", K_max = NULL) {
  n <- nrow(X); p <- ncol(X)
  if (is.null(K_max)) K_max <- min(p, floor(5 * sqrt(n / log(p))))
  rss_of <- function(J) sum(stats::lm.fit(cbind(1, X[, J, drop = FALSE]), y)$residuals^2)
  Xc <- sweep(X, 2, colMeans(X))
  J <- integer(0); rss <- numeric(0); r <- y - mean(y)
  for (k in seq_len(K_max)) {
    score <- abs(drop(crossprod(Xc, r))) / sqrt(colSums(Xc^2))
    score[J] <- -Inf
    J <- c(J, which.max(score))
    fit <- stats::lm.fit(cbind(1, X[, J, drop = FALSE]), y)
    r <- fit$residuals
    rss <- c(rss, sum(r^2))
  }
  w <- switch(criterion, HDBIC = log(n), HDAIC = 2, HDHQ = 2.01 * log(log(n)))
  hdic <- n * log(rss / n) + seq_len(K_max) * w * log(p)
  k_hat <- which.min(hdic)
  Jk <- J[seq_len(k_hat)]
  if (k_hat == 1) return(Jk)
  keep <- vapply(seq_len(k_hat), function(l) {
    n * log(rss_of(Jk[-l]) / n) + (k_hat - 1) * w * log(p) > hdic[k_hat]
  }, logical(1))
  Jk[keep]
}

sim_sparse <- function(n, p, beta, rho = 0.5, seed = 1) {
  set.seed(seed)
  Z <- matrix(stats::rnorm(n * p), n, p)
  X <- sqrt(1 - rho) * Z + sqrt(rho) * stats::rnorm(n) # equicorrelated predictors
  colnames(X) <- paste0("x", seq_len(p))
  y <- drop(X[, seq_along(beta)] %*% beta) + stats::rnorm(n)
  list(y = y, X = X)
}

test_that("fast OHIT matches the brute-force lm() implementation exactly", {
  for (seed in 1:15) {
    for (crit in c("HDBIC", "HDAIC")) {
      d <- sim_sparse(300, 40, c(0.6, -0.5, 0.4, 0.15, -0.1), seed = seed)
      fast <- ohit(d$y, d$X, criterion = crit)$selected
      slow <- ohit_bruteforce(d$y, d$X, criterion = crit)
      expect_identical(sort(fast), sort(slow), info = paste("seed", seed, crit))
    }
  }
})

test_that("exact trimming RSS equals brute force; the course shortcut does not", {
  set.seed(42)
  n <- 504
  X <- matrix(stats::rnorm(n * 4), n, 4)
  X[, 3] <- X[, 3] + 0.8 * X[, 1]
  X[, 4] <- X[, 4] - 0.6 * X[, 2] + 0.5 * X[, 1]
  y <- drop(X %*% c(0.3, -0.2, 0.25, 0.15)) + stats::rnorm(n)
  brute <- vapply(1:4, function(l) sum(stats::lm.fit(cbind(1, X[, -l]), y)$residuals^2), 0)

  Xc <- sweep(X, 2, colMeans(X)); qx <- qr(Xc); R <- qr.R(qx)
  beta <- drop(backsolve(R, crossprod(qr.Q(qx), y - mean(y))))
  exact <- sum(qr.resid(qx, y - mean(y))^2) + beta^2 / rowSums(backsolve(R, diag(4))^2)
  expect_equal(exact, brute, tolerance = 1e-8)

  shortcut <- trim_rss_gram_schmidt_shortcut(y, X)
  expect_equal(shortcut[4], brute[4], tolerance = 1e-8)       # right for the last variable
  expect_gt(max(abs(shortcut[1:3] - brute[1:3])), 1)          # wrong for the others
})

test_that("OHIT-HDBIC recovers a sparse support in high dimensions (p > n)", {
  hits <- vapply(1:20, function(seed) {
    d <- sim_sparse(400, 600, c(1.5, -1.2, 1, -0.9, 0.8), rho = 0.3, seed = seed)
    setequal(ohit(d$y, d$X, criterion = "HDBIC")$selected, 1:5)
  }, logical(1))
  expect_gte(mean(hits), 0.9)
})

test_that("include_null lets OHIT select nothing on pure noise", {
  empties <- vapply(1:20, function(seed) {
    set.seed(seed)
    X <- matrix(stats::rnorm(504 * 58), 504, 58)
    length(ohit(stats::rnorm(504), X, criterion = "HDBIC", include_null = TRUE)$selected) == 0
  }, logical(1))
  expect_gte(mean(empties), 0.9)
  # the paper's definition (k >= 1) always returns at least one variable
  set.seed(1)
  X <- matrix(stats::rnorm(504 * 58), 504, 58)
  expect_length(ohit(stats::rnorm(504), X, criterion = "HDBIC")$selected, 1)
})

test_that("constant and duplicated columns are handled", {
  d <- sim_sparse(200, 10, c(1, -1), seed = 3)
  X <- cbind(d$X, const = 1, dup = d$X[, 1])
  s <- ohit(d$y, X)
  expect_false("const" %in% s$names)
  expect_true(all(c("x1", "x2") %in% s$names) || all(c("dup", "x2") %in% s$names))
})
