\name{paper_results}
\alias{paper_results}
\title{Read the manuscript tables and locate the figures}
\usage{paper_results(item = NULL)}
\arguments{\item{item}{A displayed number such as \code{"Table 1"} or
\code{"Figure H.1"}, or its manuscript LaTeX label. Omit to list all items.}}
\description{Looks up the reference results supplied with the December 2026
manuscript and supplement. This is an offline lookup.}
\value{With no arguments, a data frame giving the number, LaTeX label, title
and filename for each reference item. A table lookup returns a data frame.
A figure lookup returns the local path to the submitted PDF.}
\details{Simulation means and Monte Carlo standard errors use the original
unscaled units. Multiply a probability by 100 for a percentage. Multiply
path and target mean squared errors by 1000 and energy mean squared errors
by 100000 to match the display in Tables 1 and 2. In Table H.1 multiply bias,
error standard deviation, mean standard error and interval length by 1000.
Empirical centered R-squared is already in percentage points. Tables J.1 and
J.2 report frozen settings from the replication archive.}
\examples{
paper_results()
subset(paper_results("Table 1"), p == 100 & method == "RL")
paper_results("fig:H-qq")
}
