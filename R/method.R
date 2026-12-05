# Statistics used by the full-sample fit and by each within-block CV fold.
# X and y contain increments. Their common division by sqrt(dt) in the
# Python implementation cancels when lambda is expressed in increment units.
.prl_blocks <- function(x, y, k, offsets, covariance = FALSE) {
    p <- ncol(x)
    nb <- nrow(x) %/% k
    pil <- d <- score <- matrix(0, nb, p, dimnames = list(NULL, colnames(x)))
    if (covariance) {
        vars <- pil
        cov_sum <- matrix(0, p, p)
    }
    for (i in seq_len(nb)) {
        idx <- (i - 1L) * k + offsets
        xx <- x[idx, , drop = FALSE]
        yy <- y[idx]
        qr_x <- qr(xx)
        if (qr_x$rank < p) {
            stop("Rank-deficient design in block ", i,
                 " (", length(offsets), " observations in this fit).")
        }
        pil[i, ] <- qr.coef(qr_x, yy)
        d[i, ] <- colSums(xx^2)
        score[i, ] <- c(crossprod(xx, yy))
        if (covariance) {
            rss <- sum(qr.resid(qr_x, yy)^2)
            inverse <- chol2inv(qr.R(qr_x))
            order_original <- order(qr_x$pivot)
            cov_i <- inverse[order_original, order_original, drop = FALSE] *
                (rss / (length(offsets) - p))
            vars[i, ] <- diag(cov_i)
            cov_sum <- cov_sum + cov_i
        }
    }
    out <- list(pilot = pil, diagonal = d, score = score)
    if (covariance) {
        out$variances <- vars
        out$cov_sum <- cov_sum
    }
    out
}

.prl_parts <- function(blocks, adaptive, norm_floor, weight_floor) {
    energy <- colSums(blocks$pilot^2)
    w <- if (adaptive) 1 / pmax(energy, weight_floor) else rep(1, length(energy))
    partial <- blocks$diagonal * blocks$pilot
    deletion <- sqrt(colSums(partial^2)) / w
    list(diagonal = blocks$diagonal, partial = partial, weights = w,
         norms = pmax(sqrt(energy), norm_floor), deletion = deletion,
         anchor = max(deletion, sqrt(colSums(blocks$score^2)) / w))
}

.prl_update <- function(parts, lambda) {
    denom <- sweep(parts$diagonal, 2L, lambda * parts$weights / parts$norms, "+")
    estimates <- parts$partial / denom
    estimates[, parts$deletion <= lambda] <- 0
    estimates
}

.prl_grid <- function(parts) {
    grid <- sort(unique(c(parts$anchor * exp(seq(0, log(1e-5), length.out = 60L)),
                          parts$deletion * (1 + 1e-8))), decreasing = TRUE)
    if (length(grid) < 100L) {
        grid <- sort(unique(c(grid, grid[1L] * exp(seq(0, log(1e-5), length.out = 100L)))),
                     decreasing = TRUE)
    }
    grid
}

.prl_cv <- function(x, y, k, folds, full, adaptive, norm_floor, weight_floor, scale, grid_cap) {
    if (length(folds) != 1L || !is.numeric(folds) || !is.finite(folds) ||
        folds < 2 || folds != floor(folds) || k %/% folds <= ncol(x)) {
        stop("Each contiguous validation fold must contain more rows than factors.")
    }
    sizes <- rep(k %/% folds, folds) + (seq_len(folds) <= k %% folds)
    groups <- rep(seq_len(folds), sizes)
    grid <- if (is.null(grid_cap)) .prl_grid(full) else {
        anchor <- max(sqrt(colSums(full$partial^2)))
        anchor * grid_cap * exp(seq(0, log(1e-5), length.out = 100L))
    }
    bulk <- stats::median(full$deletion)
    losses <- matrix(0, folds, length(grid))
    centered <- if (is.null(grid_cap)) losses else NULL
    ratios <- numeric(folds)
    for (f in seq_len(folds)) {
        train <- .prl_blocks(x, y, k, which(groups != f))
        validate <- .prl_blocks(x, y, k, which(groups == f))
        parts <- .prl_parts(train, adaptive, norm_floor, weight_floor)
        if (bulk == 0 && max(grid) > 0) {
            stop("The median full-sample deletion score is zero. Supply a fixed lambda.")
        }
        ratios[f] <- if (max(grid) == 0) 1 else stats::median(parts$deletion) / bulk
        target <- sweep(validate$pilot, 2L, scale, "*")
        for (j in seq_along(grid)) {
            fitted <- sweep(.prl_update(parts, grid[j] * ratios[f]), 2L, scale, "*")
            losses[f, j] <- sum((fitted - target)^2) / nrow(fitted)
            if (is.null(grid_cap)) {
                centered[f, j] <- (sum(fitted^2) - 2 * sum(fitted * target)) / nrow(fitted)
            }
        }
    }
    loss <- colMeans(losses)
    if (any(!is.finite(loss))) stop("Non-finite coefficient-validation loss.")
    selection_loss <- if (is.null(grid_cap)) colMeans(centered) else loss
    if (any(!is.finite(selection_loss))) stop("Non-finite coefficient-validation criterion.")
    best <- which.min(selection_loss)
    list(grid = grid, loss = loss, fold_loss = losses, fold_ratio = ratios,
         index = best, lambda = grid[best], selection_loss = selection_loss)
}

.prl_tree <- function(nb) {
    first <- last <- depth <- integer(2L * nb - 1L)
    first[1L] <- 1L
    last[1L] <- nb
    count <- 1L
    for (i in seq_along(first)) {
        size <- last[i] - first[i] + 1L
        if (size > 1L) {
            mid <- first[i] + size %/% 2L - 1L
            kids <- count + 1:2
            first[kids] <- c(first[i], mid + 1L)
            last[kids] <- c(mid, last[i])
            depth[kids] <- depth[i] + 1L
            count <- count + 2L
        }
    }
    data.frame(first = first, last = last, depth = depth)
}

.prl_evidence <- function(pilot, vars, critical, radius) {
    tree <- .prl_tree(nrow(pilot))
    p <- ncol(pilot)
    means <- errors <- matrix(0, nrow(tree), p, dimnames = list(NULL, colnames(pilot)))
    for (i in seq_len(nrow(tree))) {
        idx <- tree$first[i]:tree$last[i]
        means[i, ] <- colMeans(pilot[idx, , drop = FALSE])
        errors[i, ] <- sqrt(colSums(vars[idx, , drop = FALSE])) / length(idx)
    }
    if (!is.null(critical)) {
        bounds <- critical * errors
    } else if (is.matrix(radius)) {
        if (!identical(dim(radius), dim(means))) stop("radius must match the interval-by-factor dimensions.")
        bounds <- radius
    } else {
        if (!is.numeric(radius) || !(length(radius) %in% c(1L, nrow(tree)))) {
            stop("Supply a scalar, one radius per dyadic interval, or an interval-by-factor matrix.")
        }
        bounds <- matrix(rep_len(radius, nrow(tree)), nrow(tree), p)
    }
    if (!is.numeric(bounds) || anyNA(bounds) || any(bounds < 0)) {
        stop("Interval radii must be nonnegative numbers or Inf.")
    }
    list(intervals = tree, mean = means, se = errors, radius = bounds,
         certified = colSums(abs(means) > bounds) > 0L)
}

pathwise_rl <- function(x, y, block_size, dt = 1 / nrow(x),
                        method = c("RL", "ARL"), lambda = NULL,
                        critical = NULL, radius = NULL, standardize = NULL,
                        folds = 3L, norm_floor = 1e-6, weight_floor = 1e-10,
                        grid_cap = NULL) {
    method <- match.arg(method)
    adaptive <- method == "ARL"
    x <- as.matrix(x)
    if (!is.numeric(x) || !ncol(x) || !nrow(x) || any(!is.finite(x))) {
        stop("x must be a finite numeric matrix of observed factor increments.")
    }
    if (!is.numeric(y) || !(is.null(dim(y)) || identical(dim(y), c(nrow(x), 1L))) ||
        length(y) != nrow(x) || any(!is.finite(y))) {
        stop("y must contain one finite response increment per row of x.")
    }
    y <- as.numeric(y)
    k <- block_size
    if (length(k) != 1L || !is.numeric(k) || !is.finite(k) || k != floor(k) ||
        k <= ncol(x) || k > nrow(x) || nrow(x) %% k != 0L) {
        stop("block_size must exceed the number of factors and divide the number of increments.")
    }
    scalar <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z)
    if (!scalar(dt) || dt <= 0 || !scalar(norm_floor) || norm_floor <= 0 ||
        !scalar(weight_floor) || weight_floor <= 0) {
        stop("dt, norm_floor, and weight_floor must be positive finite scalars.")
    }
    if (!is.null(lambda) && (!scalar(lambda) || lambda < 0)) stop("lambda must be finite and nonnegative.")
    if (!is.null(grid_cap) && (!scalar(grid_cap) || grid_cap <= 0 || !is.null(lambda))) {
        stop("grid_cap requires a positive finite multiplier and automatic penalty selection.")
    }
    if (!is.null(critical) && (!scalar(critical) || critical < 0)) stop("critical must be nonnegative and finite.")
    if (adaptive && (is.null(critical) == is.null(radius))) {
        stop("ARL needs exactly one of critical and radius. Use radius = Inf for the global screen alone.")
    }
    if (!adaptive && (!is.null(critical) || !is.null(radius))) stop("Local supplementation is available with ARL.")
    if (is.null(standardize)) standardize <- !adaptive
    if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) {
        stop("standardize must be TRUE or FALSE.")
    }
    if (is.null(colnames(x))) colnames(x) <- paste0("X", seq_len(ncol(x)))
    scale <- stats::setNames(rep(1, ncol(x)), colnames(x))
    if (standardize) {
        # Population SD, matching numpy.std in the archived implementation.
        sx <- sqrt(colMeans(sweep(x, 2L, colMeans(x), "-")^2))
        sy <- sqrt(mean((y - mean(y))^2))
        if (any(sx == 0) || sy == 0) stop("Zero standard deviation. Use standardize = FALSE.")
        x <- sweep(x, 2L, sx, "/")
        y <- y / sy
        scale <- sy / sx
    }
    blocks <- .prl_blocks(x, y, k, seq_len(k), covariance = TRUE)
    parts <- .prl_parts(blocks, adaptive, norm_floor, weight_floor)
    cv <- NULL
    if (is.null(lambda)) {
        cv <- .prl_cv(x, y, k, folds, parts, adaptive, norm_floor, weight_floor, scale, grid_cap)
        lambda <- cv$lambda
    }
    path <- sweep(.prl_update(parts, lambda), 2L, scale, "*")
    global_support <- colSums(path != 0) > 0L
    pilot <- sweep(blocks$pilot, 2L, scale, "*")
    evidence <- NULL
    supplement <- global_support & FALSE
    if (adaptive) {
        evidence <- .prl_evidence(pilot, sweep(blocks$variances, 2L, scale^2, "*"), critical, radius)
        supplement <- !global_support & evidence$certified
        path[, supplement] <- pilot[, supplement, drop = FALSE]
    }
    duration <- k * dt
    cov_int <- blocks$cov_sum * tcrossprod(scale) * duration^2
    dimnames(cov_int) <- list(colnames(x), colnames(x))
    structure(list(method = method, path = path, pilot = pilot, support = colSums(path != 0) > 0L,
                   global_support = global_support, supplemented = supplement,
                   integrated = colSums(path) * duration, covariance = cov_int,
                   block_size = k, dt = dt, lambda = lambda, weights = parts$weights,
                   standardize = standardize, cv = cv, evidence = evidence),
              class = "pathwise_rl")
}

integrated_contrast <- function(fit, contrast, level = 0.95) {
    if (!inherits(fit, "pathwise_rl") || fit$method != "ARL") {
        stop("Supply a fitted ARL model for integrated-loading inference.")
    }
    if (!is.numeric(contrast) || !is.null(dim(contrast)) ||
        length(contrast) != length(fit$integrated) || any(!is.finite(contrast)) ||
        !any(contrast != 0)) stop("Supply one finite contrast weight per factor, including at least one nonzero weight.")
    if (!is.null(names(contrast))) {
        nm <- names(fit$integrated)
        if (anyDuplicated(nm) || anyDuplicated(names(contrast)) || !setequal(names(contrast), nm)) {
            stop("Named contrast weights must identify each unique fitted factor exactly once.")
        }
        contrast <- contrast[nm]
    }
    if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
        stop("level must lie strictly between zero and one.")
    }
    estimate <- sum(contrast * fit$integrated)
    se <- sqrt(max(0, sum(contrast * (fit$covariance %*% contrast))))
    margin <- stats::qnorm((1 - level) / 2, lower.tail = FALSE) * se
    data.frame(estimate = estimate, std.error = se, conf.low = estimate - margin,
               conf.high = estimate + margin, level = level)
}
