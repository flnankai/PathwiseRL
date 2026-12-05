# Generate the one-month factor and response increments and the integrated
# first two moments of each active loading over every five-second observation.
.simulation_generate <- function(p, study, index) {
    inference <- study == "inference"
    dimension <- match(p, c(100L, 150L))
    seed <- if (inference) 3200000000 + index else {
        1300000000 + 100000 * dimension + 10000 * (match(study, c("strong", "pulse", "null")) - 1L) + index
    }
    streams <- lapply(0:6, function(child) .np_stream(seed, child))
    uniform <- function(size, low, high) low + (high - low) * .np_uniform(streams[[1L]], size)
    n_fine <- 491400L
    n <- n_fine %/% 5L
    dt <- 5 * (1 / n_fine)
    active <- if (inference) p else floor(log(p))
    kx <- uniform(p, 2, 8)
    tx <- uniform(p, .01, .09)
    eta <- sqrt(kx * tx * uniform(p, .1, .9))
    mu <- uniform(p, .01, .08)
    tb <- numeric(p)
    tb[1L] <- uniform(1L, .80, 1.75)
    for (j in seq.int(2L, active)) {
        sign <- if (.np_bounded(streams[[1L]], 2L) == 0L) -1 else 1
        tb[j] <- sign * uniform(1L, .40, .75)
    }
    if (active < p) tb[(active + 1L):p] <- uniform(p - active, -.2, .8)
    tb <- tb[seq_len(active)] * .15
    kb <- c(1, uniform(p - 1L, 2, 8))[seq_len(active)]
    sig <- c(.5, uniform(p - 1L, .2, .9))[seq_len(active)] * .15
    rho <- uniform(p, -.8, -.1) * .125
    h <- diag(p)
    for (j in seq_len(p - 1L)) {
        factors <- seq.int(j + 1L, p)
        h[j, factors] <- h[factors, j] <- uniform(p - j, .01, .79)
    }
    factor_vol <- chol(stats::cov2cor(crossprod(h)))
    pars <- list(kx = kx, tx = tx, eta = eta, mu = mu, kb = kb, tb = tb, sig = sig, rho = rho)
    state <- list(vx = tx, vz = .04, beta = tb, cumulative_x = numeric(p), cumulative_y = log(100))
    pulse <- numeric()
    if (study %in% c("pulse", "null")) {
        tree <- .prl_tree(n %/% 585L)
        candidates <- which(tree$depth == 5)
        interval <- candidates[1L + .np_bounded(streams[[7L]], length(candidates))]
        pulse <- c((tree$first[interval] - 1L) * 585 * dt, tree$last[interval] * 585 * dt,
                   if (study == "pulse") .6 else 0)
    }
    x <- matrix(0, n, p)
    y <- numeric(n)
    first <- second <- matrix(0, n, active)
    chunk <- 8190L
    for (start in seq.int(0L, n_fine - 1L, by = chunk)) {
        size <- min(chunk, n_fine - start)
        normal <- function(j, cols) matrix(.np_normal(streams[[j]], size * cols), nrow = size,
                                          ncol = cols, byrow = TRUE)
        values <- .simulation_advance(start, 1 / n_fine, pars, state, pulse,
                                      normal(2L, p) %*% factor_vol, normal(3L, p), normal(4L, active),
                                      .np_normal(streams[[5L]], size), .np_normal(streams[[6L]], size))
        idx <- start %/% 5L + seq_len(size %/% 5L)
        x[idx, ] <- values$dx
        y[idx] <- values$dy
        first[idx, ] <- values$first
        second[idx, ] <- values$second
        state <- values$state
    }
    truth <- seq_len(p) <= active
    if (study == "null") truth[4L] <- FALSE
    list(x = x, y = y, dt = dt, truth = truth, first = first, second = second)
}
