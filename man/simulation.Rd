\name{reproduce_simulation}
\alias{reproduce_simulation}
\title{Recompute the Monte Carlo Tables and Figures}
\description{Replays the Monte Carlo experiments in R and Rcpp using the manuscript's
data-generating process, tuning parameters and original seed indices.}
\usage{
reproduce_simulation(output_dir,
  study = c("all", "strong", "pulse", "null", "inference"),
  p = c(100L, 150L), start = 0L, count = NULL, workers = 1L)
}
\arguments{
\item{output_dir}{Directory in which to save the final CSV summaries and PDF figures.
An existing file of the same name is overwritten.}
\item{study}{One of \code{"all"}, \code{"strong"} (persistent signals),
\code{"pulse"} (transient signals), \code{"null"} (null target), or
\code{"inference"} (integrated loading confidence intervals).}
\item{p}{Selection-study dimensions, 100 or 150 or both. The inference study
always uses four coordinates.}
\item{start}{First replication index, starting from zero.}
\item{count}{Number of replications per selected dimension and scenario.
The default runs from \code{start} through the final manuscript index.}
\item{workers}{Number of worker processes. The default runs sequentially.
Allow enough memory for one complete dataset and fit per worker.}

}
\details{
Strong and pulse designs use 1,000 replications per dimension. The null
design uses 200 per dimension. The inference study uses 2,000 draws with
shared OLS plug-in standard errors. Each study uses 491,400 Euler steps
and 98,280 increments. Selection uses blocks of 585 and inference uses blocks of 36.
The selection study uses six methods for strong and pulse signals and four
methods for null-target inclusion. Table means and Monte Carlo standard
errors (sample standard deviations divided by the square root of the number of
draws) are saved in their original units. For a single draw the sample standard
deviation and its associated Monte Carlo standard error are undefined.

The default computes all four studies and can take substantial
time and memory. With multiple workers, independent replications for all selected
studies and dimensions share one dynamically scheduled queue. The parent process
checks and summarizes the returned records before writing the tables and figures.
The generator uses seven component-specific random streams and left-endpoint
Euler updates. Formal seeds equal 1,300,000,000 plus 100,000 times the dimension
index (1 or 2), 10,000 times the scenario index (0, 1 or 2) and the replication
index. Inference uses 3,200,000,000 plus the replication index. Independent radius
calibration and comparator pilot tuning enter through the frozen values in the
manuscript. Formal replications
are accumulated in memory. A dimension or replication subset is identified
in the filename. A full replay writes four numeric tables and Appendix H's
two studentized inference plots.
}
\value{Invisibly, the paths of the final CSV and PDF files.}
\examples{
\dontrun{
reproduce_simulation("mc-results")
}
}
