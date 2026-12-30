# clusterGGM

Cluster-bootstrap edge inference for Gaussian graphical models.

## Install from local source

```r
install.packages("clusterGGM_0.1.0.tar.gz", repos = NULL, type = "source")
library(clusterGGM)
```

## Example

```r
set.seed(42)
dat <- data.frame(sample.id = 1:150,
                  cluster.id = rep(1:50, each = 3),
                  PRS1 = rnorm(150), PRS2 = rnorm(150), PRS3 = rnorm(150))
fit <- clusterBootstrap(dat, boot.size = 200, rho = c(0, 0.05, 0.1))
fit$num.nodes
fit$u
fit$num.edges
fit$adj.mat.rho[["0.05"]]
fit$S.mat
fit$K.mat
```

## Important statistical notes

- `u` is the pooled column-mean vector, not a family-specific estimate.
- `K.mat` is the inverse pooled sample covariance matrix, not a sparse precision matrix refitted under the selected adjacency.
- Family resampling captures cluster uncertainty but does not change the pooled covariance point estimator.
- The nonzero-`rho` p-value calculation follows the original code; validate its type-I error properties before relying on it for composite-null inference.
- For high-dimensional data (number of nodes near or exceeding number of rows), a regularized precision estimator is needed.
- Bootstrap statistics retain the original sample-size-dependent Fisher-Z scaling; for varying bootstrap sample sizes, consider a fixed-scale statistic or an explicitly studentized approach.
- The DESCRIPTION maintainer email is a placeholder; replace it before public release.
