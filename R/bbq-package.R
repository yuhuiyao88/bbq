#' bbq: Detecting Changes in Time Series with Bayesian Quantile Regression
#'
#' Detect changes in a time series by fitting the lower quartile, median and
#' upper quartile together. Use the median to track location and the
#' interquartile range to track spread.
#'
#' Use \code{\link{bbq}} for the full analysis. To run individual steps, use
#' \code{\link{bbqDesign}}, \code{\link{bbqTune}}, \code{\link{bbqFit}} and
#' \code{\link{bbqDetect}}. Plot results with \code{\link{plotQuantileProcess}},
#' \code{\link{plotQSSProcess}} and \code{\link{plotGammaHeatmap}}.
#'
#' @importFrom stats dbeta dgamma dnorm plogis
#' @importFrom utils globalVariables
#' @keywords internal
"_PACKAGE"

# Column names used inside ggplot2 aesthetics.
globalVariables(c("block", "fill_val", "stat", "lo", "hi", "mid", "q1", "q3",
                         "med", "x", "y", "src"))
