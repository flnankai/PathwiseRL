library(PathwiseRL)

# Fixed increment arrays. Reference values come from the authors' Python
# one-step implementation with the formal three-fold coefficient-CV rule.
t <- 0:95
x <- cbind(a = t %% 7 - 3, b = (5*t + 1) %% 11 - 5, c = (t^2 + 2) %% 13 - 6)
y <- 0.4*x[, 1] + (t %/% 24 - 1)*x[, 2]/7 + 0.2*((3*t) %% 10 - 4)
rl <- pathwise_rl(x, y, 24)
arl <- pathwise_rl(x, y, 24, method = "ARL", critical = 2.5)
near <- function(x, y) max(abs(x - y)) < 1e-10
stopifnot(near(rl$lambda, 1.5544691458179134),
          near(arl$lambda, 0.44362288825498686),
          near(rl$integrated, c(.406342345719490, .0677055309155167, .0181390218113331)),
          near(arl$integrated, c(.421188797856846, .0694786394817221, .0217080080010726)),
          near(arl$path[1, ], c(.462613206111220, -.153889685328545, .0190723185925546)))
capped <- pathwise_rl(x, y, 24, grid_cap = .03)
stopifnot(length(capped$cv$grid) == 100L, near(capped$cv$grid[100]/capped$cv$grid[1], 1e-5),
          identical(capped$cv$selection_loss, capped$cv$loss))
# The path-selection study removes each validation target's squared norm
# before choosing a penalty. The integrated-inference study keeps it.
for (cv in list(rl$cv, arl$cv)) {
    offset <- cv$loss - cv$selection_loss
    stopifnot(offset[1L] > 0, near(offset, offset[1L]),
              cv$index == which.min(cv$selection_loss))
}

f <- pathwise_rl(x, y, 24, method = "ARL", lambda = 1e12, radius = 0)
stopifnot(identical(f$path, f$pilot), all(f$supplemented))
V <- matrix(0, 3, 3)
for (i in seq_len(4)) {
    idx <- ((i-1)*24+1):(i*24)
    ols <- lm.fit(x[idx, ], y[idx])
    stopifnot(near(ols$coefficients, f$pilot[i, ]))
    V <- V + solve(crossprod(x[idx, ]))*sum(ols$residuals^2)/21*(24/96)^2
}
w <- c(b = 1, a = -1, c = 0)
out <- integrated_contrast(f, w)
v <- w[colnames(x)]
stopifnot(near(V, f$covariance), near(out$std.error, sqrt(crossprod(v, V %*% v))))
stopifnot(near(calibrate_arl_critical(1000:1), 951 * 1.15),
          inherits(try(calibrate_arl_critical(1:3), silent = TRUE), "try-error"))
e <- c(K_beta = 0, K_spot = 0, K_mu = 0, K_muZ = 0, K_sigmaZ = 1,
       theta_2 = 1, theta_3 = 1, R_p = 1)
stopifnot(all(is.infinite(arl_theory_radius(96, 3, 24, e))))
r <- arl_theory_radius(30000000, 1, 10000000, e)
stopifnot(length(r) == 5, all(is.finite(r)), r[1] < r[2], r[2] < r[4])

# A two-factor quadratic with a known group-KKT solution. The inactive
# coordinate's score residual is strictly inside the penalty ball.
G <- matrix(c(2,.5,.5,1.5),2,2)
b <- c(.4,-.7)
score <- cbind(2*b + .2*b/sqrt(sum(b*b)), .5*b + c(.03,-.04))
pilot <- t(solve(G,t(score)))
grid <- PathwiseRL:::.empirical_paths(list(G,G),score,pilot,c(1,1),.2)
stopifnot(grid$accepted, near(grid$refined[[1]][,1],b),
          all(grid$refined[[1]][,2] == 0))
