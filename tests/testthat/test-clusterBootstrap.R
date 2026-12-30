test_that("network summary dimensions and means are correct", {
  set.seed(123)
  d <- data.frame(sample.id=1:120, cluster.id=rep(1:40,each=3),
                  a=rnorm(120), b=rnorm(120), c=rnorm(120))
  fit <- clusterBootstrap(d, boot.size=25, rho=c(0, 0.1))
  expect_equal(fit$num.nodes, 3L)
  expect_equal(fit$u, colMeans(d[, c("a", "b", "c")]))
  expect_length(fit$num.edges, 2)
  expect_equal(dim(fit$adj.mat.rho[[1]]), c(3L,3L))
  expect_equal(fit$p.cor.mat, t(fit$p.cor.mat))
  expect_equal(diag(fit$p.cor.mat), rep(1,3))
  expect_equal(fit$K.mat %*% fit$S.mat, diag(3), tolerance=1e-8, ignore_attr=TRUE)
})
