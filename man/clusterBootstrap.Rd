\name{clusterBootstrap}
\alias{clusterBootstrap}
\title{Cluster bootstrap inference for Gaussian graphical models}
\usage{clusterBootstrap(dat, sample.id = "sample.id", cluster.id = "cluster.id", boot.size = 1000, cluster.sample.ratio = 1, replace = TRUE, alpha = 0.05, rho = 0)}
\arguments{
\item{dat}{Data frame containing identifiers and numeric network variables.}
\item{sample.id}{Sample ID column name.}
\item{cluster.id}{Cluster ID column name.}
\item{boot.size}{Number of bootstrap replicates.}
\item{cluster.sample.ratio}{Fraction of clusters sampled per replicate.}
\item{replace}{Whether to resample clusters with replacement.}
\item{alpha}{Adjusted p-value cutoff.}
\item{rho}{Vector of partial-correlation thresholds in [0,1).}
}
\description{Estimates partial correlations and uses a cluster bootstrap to estimate Fisher-Z standard deviations for network edge tests.}
\value{Named list with \code{rho}, \code{num.edges}, \code{num.nodes}, \code{u}, \code{p.cor.mat}, \code{adj.mat.rho}, \code{pval.mat.rho}, \code{S.mat}, \code{K.mat}, \code{bootstrap.sd}, and \code{valid.bootstraps}.}
\details{For nonzero \code{rho}, the original tail-area formula is retained for compatibility; its calibration requires further study. The selected graph is not a refitted sparse precision matrix.}
\examples{
set.seed(42)
d <- data.frame(sample.id=1:120, cluster.id=rep(1:40,each=3),
                x=rnorm(120), y=rnorm(120), z=rnorm(120))
fit <- clusterBootstrap(d, boot.size=50, rho=c(0,0.1))
fit$num.nodes
fit$u
}
