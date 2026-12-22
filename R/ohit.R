#' OHIT: Orthogonal Greedy Algorithm + High-Dimensional Information Criterion + Trimming
#'
#' Three-step sparse variable selection of Ing & Lai (2011, Statistica Sinica 21, 1473-1513):
#'
#'   1. OGA   - greedy forward selection. At step k choose the column with the largest
#'              normalised inner product with the current residual,
#'                  j_k = argmax_j |x_j' r_{k-1}| / ||x_j||,
#'              then project y onto the span of all selected columns.
#'   2. HDIC  - choose the path length
#'                  k_hat = argmin_k  n log(sigma2_k) + k * w_n * log(p),
#'              with w_n = log(n) (HDBIC), 2 (HDAIC) or 2.01 log log n (HDHQ).
#'   3. Trim  - keep a selected variable only if removing it increases HDIC:
#'                  keep j_l  iff  HDIC(J_hat \ {j_l}) > HDIC(J_hat).
#'
#' Implementation notes
#' * The OGA projection is maintained with an incremental Gram-Schmidt QR (re-orthogonalised
#'   once, "twice is enough"), X_J = Q R, so each greedy step costs O(n k), not a new lm().
#' * The trimming step needs the RSS of the model *without* variable l. Dropping the l-th
#'   Gram-Schmidt basis vector q_l is NOT the same thing unless l is the last selected
#'   variable (the later q's were orthogonalised against x_l). We use the exact identity
#'       RSS_{-l} = RSS_J + beta_l^2 / [(X_J' X_J)^{-1}]_{ll},
#'   where beta = R^{-1} Q'y and (X_J'X_J)^{-1} = R^{-1} R^{-T}; tests/test_ohit.R checks it
#'   against brute-force lm() fits.
#'
#' @param y numeric response (length n).
#' @param X numeric matrix of candidate predictors (n x p), ideally with column names.
#' @param K_max maximum number of OGA steps; default min(p, floor(5 * sqrt(n / log p)))
#'   as suggested by Ing & Lai (2011).
#' @param criterion "HDBIC" (default, as in Ing & Lai), "HDAIC" or "HDHQ".
#' @param include_null if TRUE, the empty model (k = 0) is also a candidate in step 2, so the
#'   procedure may select nothing. Ing & Lai minimise over k >= 1 (the default here).
#' @return list with `selected` (column indices), `names`, `k_hat`, the OGA `path`, the
#'   `hdic` values along the path, and the `criterion` used.
ohit <- function(y, X, K_max = NULL, criterion = c("HDBIC", "HDAIC", "HDHQ"),
                 include_null = FALSE) {
  criterion <- match.arg(criterion)
  X <- as.matrix(X)
  y <- as.numeric(y)
  n <- nrow(X)
  p <- ncol(X)
  stopifnot(length(y) == n, n > 2, p >= 1)
  if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(p))
  if (is.null(K_max)) K_max <- min(p, floor(5 * sqrt(n / log(max(p, 2)))))
  K_max <- max(1L, min(K_max, p, n - 2L))

  # Centre (no scaling: OGA normalises by ||x_j|| explicitly)
  yc <- y - mean(y)
  Xc <- sweep(X, 2, colMeans(X))
  xnorm <- sqrt(colSums(Xc^2))
  available <- xnorm > 1e-10 * max(xnorm, 1e-300) # drop constant columns

  Q <- matrix(0, n, K_max)
  R <- matrix(0, K_max, K_max)
  path <- integer(0)
  rss <- numeric(0)
  resid <- yc
  k <- 0L

  # ---- Step 1: OGA -----------------------------------------------------------------
  while (k < K_max && any(available)) {
    cand <- which(available)
    score <- abs(drop(crossprod(Xc[, cand, drop = FALSE], resid))) / xnorm[cand]
    j <- cand[which.max(score)]
    available[j] <- FALSE

    v <- Xc[, j]
    r_col <- numeric(0)
    if (k > 0) {
      Qk <- Q[, seq_len(k), drop = FALSE]
      c1 <- drop(crossprod(Qk, v)); v <- v - drop(Qk %*% c1)
      c2 <- drop(crossprod(Qk, v)); v <- v - drop(Qk %*% c2)
      r_col <- c1 + c2
    }
    vn <- sqrt(sum(v^2))
    if (vn < 1e-8 * xnorm[j]) next # numerically collinear with the selected set: skip it

    k <- k + 1L
    Q[, k] <- v / vn
    if (k > 1) R[seq_len(k - 1), k] <- r_col
    R[k, k] <- vn
    resid <- resid - Q[, k] * sum(Q[, k] * resid)
    path <- c(path, j)
    rss <- c(rss, sum(resid^2))
  }

  K <- length(path)
  w_n <- switch(criterion, HDBIC = log(n), HDAIC = 2, HDHQ = 2.01 * log(log(n)))
  pen <- w_n * log(p)
  empty <- list(selected = integer(0), names = character(0), k_hat = 0L, path = path,
                hdic = numeric(0), criterion = criterion)
  if (K == 0) return(empty)

  # ---- Step 2: HDIC along the OGA path ---------------------------------------------------
  hdic <- n * log(pmax(rss, .Machine$double.xmin) / n) + seq_len(K) * pen
  k_hat <- which.min(hdic)
  if (include_null) {
    hdic0 <- n * log(max(sum(yc^2), .Machine$double.xmin) / n)
    if (hdic0 <= hdic[k_hat]) {
      empty$hdic <- hdic
      return(empty)
    }
  }
  J <- path[seq_len(k_hat)]

  # ---- Step 3: Trim (exact leave-one-out RSS) ----------------------------------------
  keep <- rep(TRUE, k_hat)
  if (k_hat > 1) {
    idx <- seq_len(k_hat)
    Rk <- R[idx, idx, drop = FALSE]
    beta <- backsolve(Rk, drop(crossprod(Q[, idx, drop = FALSE], yc)))
    Rinv <- backsolve(Rk, diag(k_hat))
    v_ll <- rowSums(Rinv^2) # diag of (X_J' X_J)^{-1}
    rss_minus <- rss[k_hat] + beta^2 / v_ll
    hdic_minus <- n * log(rss_minus / n) + (k_hat - 1) * pen
    keep <- hdic_minus > hdic[k_hat]
  }
  sel <- J[keep]

  list(selected = sel, names = colnames(X)[sel], k_hat = k_hat, path = path,
       hdic = hdic, criterion = criterion)
}

#' The trimming rule as implemented in the original course version (kept only so that the
#' test-suite can document the difference): it treats "drop variable l" as "drop the l-th
#' Gram-Schmidt basis vector", i.e. RSS_{-l} = RSS_J + (q_l' y)^2.
trim_rss_gram_schmidt_shortcut <- function(y, X) {
  X <- sweep(as.matrix(X), 2, colMeans(as.matrix(X)))
  yc <- as.numeric(y) - mean(y)
  qrX <- qr(X)
  Q <- qr.Q(qrX)
  rss_full <- sum(qr.resid(qrX, yc)^2)
  rss_full + drop(crossprod(Q, yc))^2
}
