.emp_product <- function(grams, path) {
    ans <- path
    for (i in seq_along(grams)) ans[i, ] <- grams[[i]] %*% path[i, ]
    ans
}

.emp_newton <- function(grams, score, path, penalty, gradient, radius, objective) {
    active <- which(radius > 0)
    if (!length(active)) return(path)
    b <- path[, active, drop = FALSE]
    curv <- penalty[active] / radius[active]
    grad <- gradient[, active, drop = FALSE] + sweep(b, 2L, curv, "*")
    low_rank <- sweep(b, 2L, sqrt(curv)/radius[active], "*")
    m <- length(active)
    inv_g <- grad
    inv_u <- vector("list", nrow(b))
    schur <- diag(1, m)
    for (i in seq_len(nrow(b))) {
        M <- grams[[i]][active, active, drop = FALSE]
        diag(M) <- diag(M) + curv
        inv <- chol2inv(chol(M))
        inv_g[i, ] <- inv %*% grad[i, ]
        inv_u[[i]] <- sweep(inv, 2L, low_rank[i, ], "*")
        schur <- schur - sweep(inv_u[[i]], 1L, low_rank[i, ], "*")
    }
    correction <- chol2inv(chol((schur+t(schur))/2)) %*% colSums(low_rank*inv_g)
    direction <- -inv_g
    for (i in seq_len(nrow(b))) direction[i, ] <- direction[i, ] - inv_u[[i]] %*% correction
    deriv <- sum(grad*direction)
    if (!is.finite(deriv) || deriv >= 0) return(path)
    prior <- objective(path)
    for (step in 2^-(0:34)) {
        candidate <- path
        candidate[, active] <- b + step*direction
        if (objective(candidate) <= prior + 1e-4*step*deriv) return(candidate)
    }
    path
}

.empirical_paths <- function(grams, scores, pilot, weights, lambdas, refined = TRUE,
                             max_sweeps = 12000L) {
    d <- t(vapply(grams, diag, numeric(ncol(pilot))))
    dim(d) <- dim(pilot)
    anchored <- d*pilot
    ols_norm <- sqrt(sum(pilot^2))
    base <- max(sqrt(colSums(scores^2)), 1e-12)
    floor <- 1e-10
    update <- function(partial, norms, penalty) {
        b <- partial/sweep(d, 2L, penalty/pmax(norms,floor), "+")
        b[, sqrt(colSums(partial^2)) <= penalty] <- 0
        b
    }
    first <- lapply(lambdas, function(lam) update(anchored, sqrt(colSums(pilot^2)), lam*weights))
    ans <- vector("list", length(lambdas))
    accepted <- logical(length(lambdas))
    current <- pilot
    if (refined) for (j in order(lambdas, decreasing = TRUE)) {
        penalty <- lambdas[j]*weights
        objective <- function(b) sum(b*(.5*.emp_product(grams,b)-scores)) + sum(penalty*sqrt(colSums(b^2)))
        starts <- list(current, pilot, first[[j]])
        current <- if (lambdas[j] == 0) pilot else if (all(sqrt(colSums(scores^2)) <= penalty)) {
            pilot*0
        } else starts[[which.min(vapply(starts, objective, numeric(1)))]]
        sweeps <- 0L
        repeat {
            gradient <- .emp_product(grams,current)-scores
            r <- sqrt(colSums(current^2))
            mapped <- update(d*current-gradient, r, penalty)
            active <- r>0
            residual <- pmax(sqrt(colSums(gradient^2))-penalty, 0)
            if (any(active)) residual[active] <- sqrt(colSums((gradient[,active,drop=FALSE] +
                sweep(current[,active,drop=FALSE],2L,penalty[active]/r[active],"*"))^2))
            converged <- max(residual)/base <= 1e-9 &&
                sqrt(sum((mapped-current)^2))/max(sqrt(sum(current^2)),ols_norm,1e-12) <= 1e-9
            if (converged || sweeps >= max_sweeps) break
            # The archived Newton solver allows 200 rounds of ten coordinate
            # sweeps, then uses coordinate descent for its remaining budget.
            if (sweeps && sweeps <= 2000L) {
                current <- tryCatch(.emp_newton(grams,scores,current,penalty,gradient,r,objective),
                                    error = function(e) current)
            }
            batch <- min(if (sweeps < 2000L) 10L else 50L, max_sweeps - sweeps)
            current <- .emp_coordinate(grams,scores,current,penalty,batch)
            sweeps <- sweeps + batch
        }
        accepted[j] <- converged && all(r[active] >= floor)
        ans[[j]] <- current
    }
    list(first = first, refined = ans, accepted = accepted)
}
