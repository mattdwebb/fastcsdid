\name{fit_csdid_moments_point}
\alias{fit_csdid_moments_point}
\title{Coefficient-only evaluation of prepared CSDID moments}
\usage{
fit_csdid_moments_point(moments,
  control_group = c("never", "not_yet"), aggregation = "simple",
  inference = c("none", "jackknife"),
  est_method = c("none", "reg", "ipw", "dr"),
  ps_fit = c("warm_start", "standard"), jackknife_method = "refit",
  jackknife_support = c("changing", "fixed"))
}
\arguments{
\item{moments}{An object returned by \code{collapse_rcs}.}
\item{control_group}{Never-treated or not-yet-treated controls.}
\item{aggregation}{Requested aggregation types; defaults to the simple ATT.}
\item{inference}{No inference, or complete exact-refit cluster deletions.}
\item{est_method}{No adjustment, regression, IPW, or doubly robust estimation.}
\item{ps_fit}{Propensity starting strategy; every child model converges fully.}
\item{jackknife_method}{Must be \code{"refit"}; approximate deletions are not supported by this interface.}
\item{jackknife_support}{Allow changing identified support, or require fixed support.}
}
\value{A \code{fastcsdid} object with \code{influence} and \code{vcov} equal to \code{NULL}.}
\description{
Uses the same estimation and support rules as \code{fit_csdid_moments}, while
omitting analytical influence functions and covariance matrices. Nuisance
models, overlap decisions and aggregation weights are recomputed for the
supplied assignment. Native inference requires \code{fit_csdid_moments}.
}
