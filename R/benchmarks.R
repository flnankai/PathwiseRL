.ky_basis <- function(times, k) {
    u <- (times - times[1L]) / (times[length(times)] - times[1L] + 1)
    knots <- c(rep(0, 3L), seq(0, 1, length.out = k - 2L), rep(1, 3L))
    splines::splineDesign(knots, u, ord = 4L)
}

.ky_tau <- function(y, times, multiplier) {
    spacing <- diff(times)
    adjacent <- spacing == min(spacing)
    keep <- adjacent[-1L] & adjacent[-length(adjacent)]
    if (!any(keep)) stop("No consecutive triples for median realized variance.")
    n <- length(y)
    v <- abs(y)
    a <- v[seq_len(n - 2L)]
    b <- v[seq_len(n - 2L) + 1L]
    c <- v[seq_len(n - 2L) + 2L]
    med <- pmax(pmin(a, b), pmin(pmax(a, b), c))
    multiplier * sqrt(pi / (6 - 4 * sqrt(3) + pi) * n * mean(med[keep]^2))
}

.ky_statistics <- function(x, y, basis) {
    k <- ncol(basis)
    p <- ncol(x)
    bands <- rep(list(matrix(numeric(), 0, 0)), 4L * k)
    diagonal <- array(0, c(k, k, p))
    score <- matrix(0, p, k)
    for (a in seq_len(k)) {
        active <- basis[, a] != 0
        xx <- x[active, , drop = FALSE]
        left <- basis[active, a]
        score[, a] <- crossprod(xx, y[active] * left)
        for (b in a:min(k, a + 3L)) {
            weight <- left * basis[active, b]
            use <- weight != 0
            xb <- xx[use, , drop = FALSE]
            gram <- crossprod(xb, xb * weight[use])
            bands[[4L * (a - 1L) + b - a + 1L]] <- gram
            diagonal[a, b, ] <- diagonal[b, a, ] <- diag(gram)
        }
    }
    transform <- lapply(seq_len(p), function(j) backsolve(chol(diagonal[, , j]), diag(k)))
    list(bands = bands, score = score, transform = transform)
}

.simulation_ky <- function(dx, dy, dt, n_basis, effective_penalty) {
    times <- seq_along(dy)
    basis <- .ky_basis(times, n_basis)
    ss <- .ky_statistics(dx, dy, basis)
    coef <- .ky_coefficients(ss$bands, ss$score, ss$transform,
                             effective_penalty, .ky_tau(dy, times, 0.05), 500L)
    path <- tcrossprod(basis, coef)
    list(path = path, support = attr(coef, "support"),
         integrated = colSums(path) * dt)
}

.ted_dantzig <- function(g, s, penalty) {
    p <- length(s)
    if (max(abs(s)) <= penalty) return(numeric(p))
    a <- cbind(g, -g)
    lp <- highs::highs_solve(L = rep(1, 2L * p), lower = rep(0, 2L * p),
                             upper = rep(Inf, 2L * p), A = rbind(a, -a),
                             lhs = rep(-Inf, 2L * p), rhs = c(s, -s) + penalty)
    if (lp$status_message != "Optimal") stop("TED Dantzig LP: ", lp$status_message)
    beta <- lp$primal_solution[seq_len(p)] - lp$primal_solution[p + seq_len(p)]
    if (max(abs(g %*% beta - s)) > penalty + 1e-6) {
        stop("TED Dantzig solution violates its constraints.")
    }
    beta
}

.ted_precision <- function(x, guard = FALSE) {
    p <- ncol(x)
    m <- nrow(x)
    eig <- eigen(crossprod(x) / m, symmetric = TRUE)
    ranks <- 0:min(8L, p - 1L, m - 2L)
    residual <- rev(cumsum(rev(eig$values)))[ranks + 1L] / p
    ic <- log(pmax(residual, 1e-15)) + ranks * (p + m) / (p * m) * log(p * m / (p + m))
    selected <- seq_len(ranks[which.min(ic)])
    vectors <- eig$vectors[, selected, drop = FALSE]
    low <- tcrossprod(sweep(vectors, 2L, eig$values[selected], "*"), vectors)
    e <- x - tcrossprod(x %*% vectors, vectors)
    cov <- crossprod(e) / m
    theta <- pmax(crossprod(e^2) / m - cov^2, 0)
    cutoff <- (1 / sqrt(p) + sqrt(log(p) / m)) * sqrt(theta)
    target <- if (guard) 0.001 * mean(x^2) else 0
    guarded_attempts <- 0L
    attempts <- if (guard) 0:100 else 0:59
    for (i in attempts) {
        sparse <- sign(cov) * pmax(abs(cov) - 1.25^i * cutoff, 0)
        diag(sparse) <- diag(cov)
        est <- low + sparse
        smallest <- min(eigen(est, symmetric = TRUE, only.values = TRUE)$values)
        if (smallest <= 1e-10 * max(mean(diag(est)), 1e-15)) next
        if (smallest >= target) return(chol2inv(chol(est)))
        if (guarded_attempts == 12L) {
            diag(est) <- diag(est) + target - smallest
            return(chol2inv(chol(est)))
        }
        guarded_attempts <- guarded_attempts + 1L
    }
    stop("TED could not construct a positive definite POET covariance.")
}

.ted_beta <- function(x, y, penalty, guard = FALSE) {
    gram <- crossprod(x) / nrow(x)
    score <- c(crossprod(x, y)) / nrow(x)
    beta <- .ted_dantzig(gram, score, penalty)
    c(beta + .ted_precision(x, guard) %*% (score - gram %*% beta))
}

.benchmark_sd <- function(x) sqrt(colMeans(sweep(x, 2L, colMeans(x), "-")^2))

.simulation_ted <- function(dx, dy, dt, c_lambda, c_h) {
    n <- length(dy)
    p <- ncol(dx)
    window <- floor(sqrt(n))
    segments <- split(seq_len(n), (seq_len(n) - 1L) %/% window)
    log_rate <- log(p)^1.5
    coefficients <- vapply(segments, function(rows) {
        x <- dx[rows, , drop = FALSE]
        y <- dy[rows]
        sx <- .benchmark_sd(x)
        sy <- sqrt(mean((y - mean(y))^2))
        if (min(sx, sy) <= 0) stop("Constant return in a TED window.")
        z <- sweep(sweep(x, 2L, colMeans(x), "-"), 2L, sx, "/")
        .ted_beta(z, (y - mean(y)) / sy, c_lambda * n^(-0.25) * log_rate) * sy / sx
    }, numeric(p))
    path <- t(coefficients[, rep(seq_along(segments), lengths(segments)), drop = FALSE])
    average <- colMeans(path)
    scale <- sqrt(mean((dy - mean(dy))^2)) / .benchmark_sd(dx)
    keep <- abs(average / scale) >= c_h * n^(-0.5) * log_rate
    list(path = path, support = keep, integrated = average * (n * dt) * keep)
}
