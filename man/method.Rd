\name{pathwise_rl}
\alias{pathwise_rl}
\title{Estimate blockwise loading paths from observed increments}
\usage{
pathwise_rl(x, y, block_size, dt = 1 / nrow(x),
            method = c("RL", "ARL"), lambda = NULL,
            critical = NULL, radius = NULL, standardize = NULL,
            folds = 3L, norm_floor = 1e-6, weight_floor = 1e-10,
            grid_cap = NULL)
}
\arguments{
\item{x}{Numeric matrix of synchronized, equally spaced factor increments,
in time order, with one factor per column. Column names label the estimates.}
\item{y}{Numeric vector of response increments at the same times.}
\item{block_size}{Number of consecutive increments per block. Supply complete
blocks. The size must exceed the number of factors and each block design
must have full column rank.}
\item{dt}{Time between observations. The default gives the sample unit horizon.
Use the same time units as the desired integrated loadings.}
\item{method}{\code{"RL"} uses a common penalty. \code{"ARL"} uses inverse
pilot-energy weights and supplementary local screening.}
\item{lambda}{Fixed, nonnegative penalty; \code{NULL} selects it by
coefficient cross-validation. Penalties correspond to unaveraged
cross-products of the supplied increments after any SD scaling. For the
archived Python code that divides both sides by the square root of
\code{dt}, this equals its internal penalty multiplied by \code{dt}.}
\item{critical}{Nonnegative, design-calibrated simultaneous critical value for
ARL. The radius is this value times the interval OLS standard error.}
\item{radius}{Alternative ARL bounds in original coefficient units.
Supply a nonnegative scalar, a vector of length \eqn{2N-1} for \eqn{N}
blocks, or an interval-by-factor matrix. The dyadic tree is in breadth-first
order, left child first; each left child has the floor of half its parent's
block count. \code{Inf} gives the global adaptive screen alone. Specify
exactly one of \code{critical} and \code{radius} for ARL.}
\item{standardize}{Divide each factor and the response by its full-sample
population standard deviation without centering. The default does this for
RL and uses original increments for ARL, matching the path-selection study.}
\item{folds}{Number of contiguous validation folds within each block.
Each training and validation design must have more observations than factors
and full rank. Used only when \code{lambda = NULL}.}
\item{norm_floor}{Positive lower bound for the pilot path norm in the shrinkage denominator.}
\item{grid_cap}{Optional positive multiplier for the integrated-inference study grid. With automatic tuning, this uses 100 geometrically spaced penalties from this multiplier times the maximum unweighted OLS partial-score norm down to one hundred-thousandth of that value.}
\item{weight_floor}{Positive lower bound for pilot path energy when computing adaptive weights.}
}
\description{
Implements the paper's one-step realized LASSO (RL) and adaptive realized
LASSO (ARL). Each pilot is an uncentered block regression without an intercept.
Each group comprises one factor's entire path across the blocks.
}
\details{
Let \eqn{d_{iv}} be the sum of squared increments of factor \eqn{v} in
block \eqn{i} on the working scale, and let \eqn{b_{iv}} be its full OLS
pilot. The partial score is \eqn{g_{iv}=d_{iv}b_{iv}}. A path passes the
global screen if its score norm exceeds \eqn{\lambda w_v}. For a passing
path, the one-step coefficient is \eqn{g_{iv}/(d_{iv}+\lambda w_v/q_v)},
where \eqn{q_v} is the pilot path norm bounded below by \code{norm_floor}.
ARL uses the reciprocal of pilot path energy bounded below in the
denominator by \code{weight_floor}. For a globally excluded factor, ARL
restores its entire OLS pilot if any absolute interval mean exceeds its
supplied radius. Select a critical value for the simultaneous maximum across
the relevant intervals and factors in the intended design.

Cross-validation compares training-fold one-step coefficients with
full-model validation-fold OLS coefficients in original units. The grid
contains logarithmic penalties and the coordinate-deletion breakpoints.
Each fold rescales the penalty by the ratio of training and full-sample
median deletion scores. The largest penalty attaining the minimum loss
is preferred. Local supplementation occurs after tuning.
}
\value{
A list of class \code{pathwise_rl}. \code{path} and \code{pilot} are
block-by-factor matrices in original units. \code{support},
\code{global_support}, and \code{supplemented} are logical vectors.
\code{integrated} multiplies the column sums of \code{path} by block duration.
\code{covariance} is the covariance estimate for these integrals on their
original scale, formed by summing blockwise inverse Gram matrices times
OLS residual mean squares and squared block duration. Residual mean squares
use the simulation implementation's residual degrees of freedom.
\code{weights}, \code{lambda}, \code{method}, \code{standardize},
\code{dt} and \code{block_size} describe the fit. \code{cv} is
\code{NULL} for a fixed penalty, otherwise it gives the descending grid,
mean and fold squared-error losses, penalty ratios, winning index and penalty.
\code{cv$selection_loss} gives the criterion used to choose the index.
The default path-selection grid subtracts the fold-specific validation
target squared norm. This constant leaves the theoretical minimizers
unchanged but can affect floating-point ties. The capped inference grid
uses the full squared-error loss.
\code{evidence} is \code{NULL} for RL; for ARL it contains inclusive
block endpoints and depth, interval means, standard errors, radii and
factor-level certification indicators.
}
\examples{
x <- cbind(market = rep(c(-1, 1, 1, -1), 6),
           style = rep(c(1, 1, -1, -1), 6))
y <- 0.4 * x[, 1] + rep(c(0.2, 0, -0.2), each = 8) * x[, 2]
fit <- pathwise_rl(x, y, block_size = 8, lambda = 0.5)
fit$path
fit$integrated
# A supplied simultaneous bound in coefficient units
arl <- pathwise_rl(x, y, block_size = 8, method = "ARL",
                   lambda = 2, radius = 0.15)
arl$supplemented
}
\seealso{\code{\link{calibrate_arl_critical}}, \code{\link{integrated_contrast}}}

