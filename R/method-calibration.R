calibrate_arl_critical <- function(maxima, level = 0.95, inflation = 1.15) {
    if (!is.numeric(maxima) || !is.null(dim(maxima)) || !length(maxima) ||
        any(!is.finite(maxima)) || any(maxima < 0)) {
        stop("Supply one finite, nonnegative maximum per independent calibration sample.")
    }
    if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
        stop("level must lie strictly between zero and one.")
    }
    if (!is.numeric(inflation) || length(inflation) != 1L ||
        !is.finite(inflation) || inflation < 1) stop("inflation must be finite and at least one.")
    rank <- ceiling((length(maxima) + 1) * level)
    if (rank > length(maxima)) {
        stop("Too few independent maxima for this level. The required order statistic exceeds the sample size.")
    }
    critical <- inflation * sort(maxima, partial = rank)[rank]
    if (!is.finite(critical)) stop("The inflated order statistic is outside the finite numeric range.")
    unname(critical)
}

arl_theory_radius <- function(n, p, block_size, envelopes, dt = 1 / n, alpha = n^(-1/3)) {
    integer_size <- function(x) {
        is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == floor(x)
    }
    if (!integer_size(n) || !integer_size(p) || !integer_size(block_size) ||
        p >= block_size || n %% block_size != 0) {
        stop("Supply positive integer sizes with p < block_size and n divisible by block_size.")
    }
    if (!is.numeric(dt) || length(dt) != 1L || !is.finite(dt) || dt <= 0 ||
        !is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
        stop("dt must be positive and finite, and alpha must lie strictly between zero and one.")
    }
    keys <- c("K_beta", "K_spot", "K_mu", "K_muZ", "K_sigmaZ", "theta_2", "theta_3", "R_p")
    if (!is.numeric(envelopes) || anyDuplicated(names(envelopes)) ||
        !setequal(names(envelopes), keys) || any(!is.finite(envelopes)) ||
        any(envelopes < 0) || any(envelopes[c("theta_2", "theta_3", "R_p")] <= 0)) {
        stop("Supply all eight named, finite model envelopes. theta_2, theta_3 and R_p must be positive.")
    }
    e <- as.list(envelopes)
    tree <- .prl_tree(n / block_size)
    h <- block_size * dt
    q <- log(128) + 2 * log(p) + log(n) - log(alpha)
    F_n <- function(z) z * (16 * sqrt(q / block_size) + 8 * q / block_size)
    b_beta <- e$K_beta * h + sqrt(2 * e$K_beta * h * q)
    b_c <- e$K_spot * (h + sqrt(2 * h * q))
    B <- 2 * e$R_p * b_beta
    a_x <- sqrt(2 * e$theta_2 * dt * q)
    a_z <- e$K_sigmaZ * sqrt(2 * dt * q)
    design_term <- F_n(e$theta_2) + 2 * e$K_mu * a_x + e$K_mu^2 * dt
    C_c <- design_term + b_c
    lhs <- e$theta_3 * p * C_c
    if (lhs > 0.5) {
        return(rep(Inf, nrow(tree)))
    }
    C_s <- F_n(e$K_sigmaZ * sqrt(e$theta_2))
    C_d <- e$K_muZ * a_x + e$K_mu * a_z + e$K_mu * e$K_muZ * dt
    C_t <- B * design_term
    buffer <- 2 * e$theta_3^2 * p * C_c * C_s +
        2 * e$theta_3 * (C_d + C_t + B * (b_c + C_c))
    x_i <- log(8) + log(p) - log(alpha) + tree$depth * log(2) + 2 * log1p(tree$depth)
    scaled <- x_i / ((tree$last - tree$first + 1) * block_size)
    e$theta_3 * e$K_sigmaZ * sqrt(e$theta_2) * (16 * sqrt(scaled) + 8 * scaled) + buffer
}
