\name{reproduce_empirical}
\alias{reproduce_empirical}
\alias{prepare_empirical_data}
\title{Prepare Minute Returns and Refit the Empirical Studies}
\description{
Download the source stock prices and factor returns, reconstruct annual panels,
and fit the monthly tracking and local exposure models from the panel data.
}
\usage{
prepare_empirical_data(data_dir, action = c("prepare", "download", "check"),
                       workers = 1L)
reproduce_empirical(output_dir, data_dir, study = c("all", "monthly", "local"),
                    workers = 1L, monthly_calibration = c("bootstrap", "published"))
}
\arguments{
\item{data_dir}{Directory in which to store verified raw data and annual RDS panels.}
\item{action}{\code{"download"} retrieves and verifies raw files. \code{"prepare"}
also constructs the panels. \code{"check"} checks the raw and prepared files offline.}
\item{workers}{Number of workers for factor downloads and independent stock-month fits.
With both studies selected, monthly and local fits share a dynamically scheduled
queue and return their results to the parent process.}
\item{output_dir}{New directory in which to save the empirical tables and figures.}
\item{study}{Choose monthly return tracking, local certification, or both studies.}
\item{monthly_calibration}{Reconstruct the 999 Gaussian multiplier vectors per stock-month with the
original seed and draw order. The alternative \code{"published"} reuses the
152 recorded critical values and skips drawing the monthly multipliers.}
}
\details{
Preparation uses the optional R package \pkg{arrow} or \pkg{nanoparquet} to read 63 Parquet files.
The first download requires Internet access. The manifest includes SHA256 checksums
for the five extracted price files, their source archive and the 63 factor files.
The trading calendar is verified against the archived annual date-array hashes.
Each annual RDS contains \code{days}, \code{x} (day by 390 minutes by 272 factors)
and \code{y} (day by 390 minutes by five assets). \code{check} validates their
R-specific hashes recorded during preparation. After an interruption,
\code{prepare} reuses verified annual panels and builds the missing or damaged years.

Monthly tracking uses a 30-trading-day history and checks the paper's
158-factor library on 152 usable stock-months. The one-step and refined ARL
and RL fits use frozen 2017 tuning rules. The KY and TED fits use the
saved winning tuning settings for each case and cap. Their coefficients are
re-estimated. The plots display estimates and factor counts across common caps.

Local certification compares model support on the discovery and verification
samples. Coverage and omission risk are evaluated for the manuscript's fixed
exposure list. Each reference exposure must be confirmed and have a finite
risk estimate before the tables are written. The machine-readable results distributed with the package can
be viewed independently of the source downloads.
}
\value{The normalized data directory (\code{prepare_empirical_data}) or
output directory (\code{reproduce_empirical}), returned invisibly.}
\references{
EQUIML version 5, \url{https://www.kaggle.com/datasets/manognap2505/equiml/versions/5}.
Saketh Aleti, High-Frequency Factor Zoo, \url{https://www.sakethaleti.com/data}.
}
\examples{
system.file("empirical", "download_sources.json", package = "PathwiseRL")
\dontrun{
prepare_empirical_data("minute-data")
prepare_empirical_data("minute-data", action = "check")
reproduce_empirical("monthly-results", "minute-data", study = "monthly")
reproduce_empirical("local-results", "minute-data", study = "local")
}
}
