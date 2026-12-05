\name{calibrate_arl_critical}
\alias{calibrate_arl_critical}
\alias{arl_theory_radius}
\title{Calibrate ARL supplementary local screening}
\usage{
calibrate_arl_critical(maxima, level = 0.95, inflation = 1.15)

arl_theory_radius(n, p, block_size, envelopes, dt = 1 / n,
                 alpha = n^(-1/3))
}
\arguments{
\item{maxima}{One maximum absolute studentized interval mean per independent
null calibration sample, over the prespecified interval family and null factors.
Use calibration samples representative of the intended null design.}
\item{level}{Calibration quantile between zero and one.}
\item{inflation}{Finite multiplier of at least one. The paper uses 1.15.}
\item{n, p, block_size}{Total number of increments, factor dimension and
number of increments per complete block.}
\item{envelopes}{Numeric vector of deterministic bounds named
\code{K_beta}, \code{K_spot}, \code{K_mu}, \code{K_muZ}, \code{K_sigmaZ},
\code{theta_2}, \code{theta_3}, and \code{R_p}. These correspond to the
paper's loading drift and covariance bound, spot-process characteristic
bound, regressor drift bound, residual drift bound, residual volatility
bound, maximum-entry spot covariance bound, inverse spot covariance row-sum
norm bound, and path-support size bound.}
\item{dt}{Time per increment.}
\item{alpha}{Error probability in the paper's deterministic bound.
The proposition takes an inverse power of \code{n}.}
}
\description{
Compute a critical multiplier from independently calibrated maxima, or compute
the paper's simultaneous interval radii directly from known model envelopes.
}
\details{
For \eqn{m} independent maxima, the calibration function multiplies the
\eqn{\lceil (m+1)\,\mathrm{level}\rceil}{ceiling((m+1) * level)}th
smallest maximum by \code{inflation}. In the main path-selection study this
is observation 951 of 1,000. A level requiring order \eqn{m+1} produces an
error. Empirical critical values are specific to the calibration design.

The theoretical function implements the explicit common remainder and
interval radii in the appendix on simultaneous error bounds. If the
deterministic inverse-Gram condition
\eqn{\vartheta_3 p C_{c,n}\le 1/2}{theta_3 * p * C_c <= 1/2} fails, all
radii are infinite and no interval certifies a factor. Finite radii use the
model bounds supplied by the caller. Their coverage requires the paper's
assumptions.
}
\value{
\code{calibrate_arl_critical} returns one scalar for the \code{critical}
argument of \code{pathwise_rl}. \code{arl_theory_radius} returns one
bound per dyadic interval in breadth-first order for its \code{radius}
argument.
}
\examples{
calibrate_arl_critical(c(1.2, 1.4, 1.1, 1.7, 2.0), level = 0.8)
}
\seealso{\code{\link{pathwise_rl}}}
