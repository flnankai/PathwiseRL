# Fit clipping and the FF6 projection using the designated training rows.
.benchmark_training <- function(x, y, blocks, train, clip) {
    values <- cbind(x[train, , drop = FALSE], y[train])
    median <- apply(values, 2L, stats::median)
    spread <- 1.4826 * apply(abs(sweep(values, 2L, median, "-")), 2L, stats::median)
    spread[spread <= 0 | spread < 0.01 * .benchmark_sd(values)] <- Inf
    if (!is.null(clip)) {
        for (j in seq_along(median)) {
            values[, j] <- pmin(pmax(values[, j], median[j] - clip * spread[j]),
                                median[j] + clip * spread[j])
        }
    }
    values <- sweep(values, 2L, colMeans(values), "-")
    controls <- which(startsWith(colnames(x), "ff__"))
    if (length(controls) != 6L) stop("Expected six named FF6 controls.")
    candidates <- setdiff(seq_len(ncol(x)), controls)
    xy <- values[, c(candidates, ncol(values)), drop = FALSE]
    projections <- list()
    for (block in unique(blocks)) {
        rows <- which(blocks[train] == block)
        qr_fit <- qr(values[rows, controls, drop = FALSE], tol = 1e-12)
        if (qr_fit$rank < length(controls)) stop("Unidentified FF6 training projection.")
        projections[[as.character(block)]] <- qr.coef(qr_fit, xy[rows, , drop = FALSE])
        xy[rows, ] <- qr.resid(qr_fit, xy[rows, , drop = FALSE])
    }
    list(x = xy[, seq_along(candidates), drop = FALSE], y = xy[, ncol(xy)],
         controls = controls, candidates = candidates, projections = projections)
}

.restore_controls <- function(path, x, split, blocks) {
    out <- matrix(0, nrow(x), ncol(x), dimnames = list(NULL, colnames(x)))
    out[, split$candidates] <- path
    for (block in unique(blocks)) {
        rows <- which(blocks == block)
        projection <- split$projections[[as.character(block)]]
        conditional <- tcrossprod(path[rows, , drop = FALSE],
                                  projection[, seq_len(ncol(path)), drop = FALSE])
        out[rows, split$controls] <- -sweep(conditional, 2L,
                                            projection[, ncol(projection)], "-")
    }
    out
}

.empirical_windows <- function(times, width, train) {
    bins <- (times - times[1L]) %/% width
    end <- c(which(diff(bins) != 0), length(times))
    windows <- list()
    start <- 1L
    for (last in end) {
        if (sum(train[start:last]) < 12L) next
        windows[[length(windows) + 1L]] <- start:last
        start <- last + 1L
    }
    j <- length(windows)
    if (!j) stop("TED requires at least 12 training returns.")
    if (start <= length(times)) windows[[j]] <- c(windows[[j]], start:length(times))
    windows
}

.empirical_benchmarks <- function(x, y, blocks, times, train, case, study,
                                  budgets, clip = 5) {
    file <- system.file("empirical", "benchmark_tuning.csv", package = "PathwiseRL",
                        mustWork = TRUE)
    rules <- utils::read.csv(file, stringsAsFactors = FALSE)
    rules <- rules[rules$case == case & rules$study == study & rules$budget %in% budgets, ]
    if (nrow(rules) != 2L * length(unique(budgets))) stop("Missing empirical tuning settings.")
    split <- .benchmark_training(x, y, blocks, train, clip)
    out <- list(KY = list(), TED = list())
    rules_ky <- rules[rules$method == "KY", ]
    tau <- .ky_tau(split$y, times[train], 0.01)
    for (k in unique(rules_ky$n_basis)) {
        basis <- .ky_basis(times, k)
        stats <- .ky_statistics(split$x, split$y, basis[train, , drop = FALSE])
        cell <- rules_ky[rules_ky$n_basis == k, ]
        for (penalty in unique(cell$penalty)) {
            coef <- .ky_coefficients(stats$bands, stats$score, stats$transform,
                                     penalty, tau, 10000L)
            path <- .restore_controls(tcrossprod(basis, coef), x, split, blocks)
            keep <- seq_len(ncol(x)) %in% c(split$controls, split$candidates[rowSums(abs(coef)) > 0])
            fit <- list(path = path, support = stats::setNames(keep, colnames(x)), raw_path = path)
            for (b in cell$budget[cell$penalty == penalty]) out$KY[[as.character(b)]] <- fit
        }
    }
    rules_ted <- rules[rules$method == "TED", ]
    sx <- .benchmark_sd(split$x)
    sy <- .benchmark_sd(matrix(split$y, ncol = 1L))
    if (min(sy, sx) <= 0) stop("Constant training return in TED.")
    zx <- sweep(split$x, 2L, sx, "/")
    zy <- split$y / sy
    pos <- cumsum(train)
    log_rate <- log(ncol(zx))^1.5
    for (width in unique(rules_ted$window)) {
        windows <- .empirical_windows(times, width, train)
        sizes <- lengths(windows)
        rows <- rep(seq_along(sizes), sizes)
        cell <- rules_ted[rules_ted$window == width, ]
        for (constant in unique(cell$c_lambda)) {
            beta <- vapply(windows, function(w) {
                w <- pos[w[train[w]]]
                .ted_beta(zx[w, , drop = FALSE], zy[w],
                          constant * sum(train)^(-0.25) * log_rate, guard = TRUE)
            }, numeric(ncol(zx)))
            average <- drop(beta %*% (sizes / length(y)))
            physical <- t(beta * (sy / sx))[rows, , drop = FALSE]
            raw <- .restore_controls(physical, x, split, blocks)
            for (i in which(cell$c_lambda == constant)) {
                # The archived cap threshold can be one floating-point unit
                # above an excluded value. Recompute the cap from this fit.
                rate <- sum(train)^(-0.5) * log_rate
                mag <- abs(average)
                allowed <- cell$budget[i] - length(split$controls)
                base <- cell$base_c_h[i]
                th <- if (is.na(base)) cell$c_h[i] else base
                keep <- mag >= th * rate
                if (!is.na(base) && allowed < length(keep)) {
                    keep <- keep & mag > sort(mag, decreasing = TRUE)[allowed + 1L]
                }
                masked <- physical
                masked[, !keep] <- 0
                support <- seq_len(ncol(x)) %in% c(split$controls, split$candidates[keep])
                out$TED[[as.character(cell$budget[i])]] <- list(
                    path = .restore_controls(masked, x, split, blocks),
                    raw_path = raw, support = stats::setNames(support, colnames(x)))
            }
        }
    }
    out
}
