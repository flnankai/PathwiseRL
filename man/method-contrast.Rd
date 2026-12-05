\name{integrated_contrast}
\alias{integrated_contrast}
\title{Inference for a prespecified contrast of integrated ARL loadings}
\usage{
integrated_contrast(fit, contrast, level = 0.95)
}
\arguments{
\item{fit}{An adaptive fit returned by \code{pathwise_rl(..., method = "ARL")}.}
\item{contrast}{A nonzero numeric vector with one entry per factor. Unnamed
entries follow column order. Named entries are matched to factor names.}
\item{level}{Two-sided confidence level.}
}
\description{
Forms the contrast of integrated loading estimates and a normal interval
using the OLS plug-in covariance and finite-sample degrees-of-freedom
adjustment used in the paper's inference study.
}
\details{
The paper's integrated-loading limit is for fixed total dimension, a
prespecified contrast on active paths, and its stated sampling, block-size
and undersmoothing conditions. Choosing the contrast from the fitted support
does not provide this prespecification.
}
\value{
One-row data frame containing the estimate, standard error,
lower and upper confidence limits, and confidence level.
}
\seealso{\code{\link{pathwise_rl}}}
