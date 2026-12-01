skip_if_not_installed("anndataR")

make_h5ad <- function(X) {
  f <- withr::local_tempfile(fileext = ".h5ad", .local_envir = parent.frame())
  ad <- anndataR::AnnData(
    X = X,
    obs = data.frame(row.names = paste0("c", 1:6), ct = factor(c("a", "b", "a", NA, "b", "a"))),
    var = data.frame(row.names = paste0("g", 1:5)),
    obsm = list(spatial = matrix(1:12, 6))
  )
  anndataR::write_h5ad(ad, f, mode = "w")
  f
}

set.seed(1)
X <- Matrix::rsparsematrix(6, 5, 0.5)
dimnames(X) <- list(paste0("c", 1:6), paste0("g", 1:5))

test_that("read_h5ad_genes matches full X for csc, csr and dense", {
  for (m in list(X, as(X, "RsparseMatrix"), as.matrix(X))) {
    f <- make_h5ad(m)
    full <- read_h5ad_counts(f)
    expect_equal(as.matrix(full), t(as.matrix(X)))
    g <- read_h5ad_genes(f, c("g4", "g2"), chunk_size = 3)
    expect_equal(g, as.matrix(X)[, c("g4", "g2")])
  }
})

test_that("obs decodes categoricals and adds coords", {
  obs <- read_h5ad_obs(make_h5ad(X))
  expect_equal(as.character(obs$ct), c("a", "b", "a", NA, "b", "a"))
  expect_equal(obs$y, 7:12)
  expect_equal(unname(read_h5ad_obsm(make_h5ad(X), "spatial", columns = 2)[, 1]), 7:12)
})

test_that("legacy __categories columns decode", {
  f <- withr::local_tempfile(fileext = ".h5ad")
  rhdf5::h5createFile(f)
  rhdf5::h5createGroup(f, "obs")
  rhdf5::h5createGroup(f, "obs/__categories")
  rhdf5::h5write(c("c1", "c2", "c3"), f, "obs/_index")
  rhdf5::h5write(c(1L, 0L, -1L), f, "obs/ct")
  rhdf5::h5write(c("a", "b"), f, "obs/__categories/ct")
  expect_equal(as.character(read_h5ad_obs(f)$ct), c("b", "a", NA))
})
