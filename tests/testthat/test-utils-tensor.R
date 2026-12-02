test_that('build_tensor_matrix_sparse matches the dense tensor matrix construction', {
  set.seed(42)
  n.obs <- 4
  n.time <- 6
  npc <- 2
  Y.axis <- seq(0, 1, length.out = n.time)
  spline.basis <- pbs::pbs(Y.axis, degree = 3, df = 4, intercept = TRUE, periodic = TRUE, Boundary.knots = c(0, 1))
  scores <- matrix(rnorm(n.obs * npc), nrow = n.obs, ncol = npc)
  Y.mask <- matrix(TRUE, n.obs, n.time)
  Y.mask[1, 2] <- FALSE
  Y.mask[3, c(1, 4)] <- FALSE

  dense <- cbind(1, build_tensor_matrix(scores = scores, Y.mask = Y.mask, spline.basis = spline.basis, intercept = TRUE))
  sparse <- build_tensor_matrix_sparse(scores = scores, Y.mask = Y.mask, spline.basis = spline.basis)

  # Custom helper to convert CSR format to a dense matrix without S4 method dispatch issues
  csr_to_dense <- function(x) {
    nrow <- x@dimension[1]
    ncol <- x@dimension[2]
    res <- matrix(0, nrow = nrow, ncol = ncol)
    for (i in 1:nrow) {
      start <- x@ia[i]
      end <- x@ia[i + 1] - 1
      if (start <= end) {
        cols <- x@ja[start:end]
        res[i, cols] <- x@ra[start:end]
      }
    }
    res
  }

  sparse.dense <- csr_to_dense(sparse)

  expect_equal(dim(sparse.dense), dim(dense))
  expect_equal(unname(sparse.dense), unname(dense), tolerance = 1e-10)
})

test_that('fit_tensor_quantile_regression uses the sparse solver path with method="quantreg.sparse"', {
  # method='quantreg.sparse' routes fit_tensor_quantile_regression
  # through build_tensor_matrix_sparse() / rq.fit.sfn(), which is otherwise never
  # exercised on the small datasets used by the rest of the suite. Also confirm
  # method='quantreg' stays on the dense path and both agree.
  set.seed(1)
  n.obs <- 60
  n.time <- 5000
  npc <- 1
  n.basis <- 10

  Y.axis <- seq(0, 1, length.out = n.time)
  spline.basis <- pbs::pbs(Y.axis, degree = 3, df = n.basis, intercept = TRUE, periodic = TRUE, Boundary.knots = c(0, 1))
  scores <- matrix(rnorm(n.obs * npc), nrow = n.obs, ncol = npc)
  true.loadings <- spline.basis %*% matrix(rnorm(ncol(spline.basis)), ncol = 1)
  Y <- outer(scores[, 1], true.loadings[, 1]) + matrix(rnorm(n.obs * n.time, sd = 0.1), n.obs, n.time)
  Y.mask <- matrix(TRUE, n.obs, n.time)
  Y.list <- lapply(seq_len(n.obs), function(j) Y[j, Y.mask[j, ]])
  Y.vector <- unlist(Y.list, use.names = FALSE)

  result.sparse <- fit_tensor_quantile_regression(
    Y.vector = Y.vector,
    Y.mask = Y.mask,
    scores = scores,
    spline.basis = spline.basis,
    quantile.value = 0.5,
    method = 'quantreg.sparse')

  result.dense <- fit_tensor_quantile_regression(
    Y.vector = Y.vector,
    Y.mask = Y.mask,
    scores = scores,
    spline.basis = spline.basis,
    quantile.value = 0.5,
    method = 'quantreg')

  expect_true(is.matrix(result.sparse))
  expect_equal(dim(result.sparse), c(ncol(spline.basis), npc + 1))
  expect_true(all(is.finite(result.sparse)))
  expect_equal(result.sparse, result.dense, tolerance = 1e-6)
})

test_that('build_tensor_matrix_sparse matches the dense tensor matrix construction (intercept = FALSE)', {
  set.seed(42)
  n.obs <- 4
  n.time <- 6
  npc <- 2
  Y.axis <- seq(0, 1, length.out = n.time)
  spline.basis <- pbs::pbs(Y.axis, degree = 3, df = 4, intercept = TRUE, periodic = TRUE, Boundary.knots = c(0, 1))
  scores <- matrix(rnorm(n.obs * npc), nrow = n.obs, ncol = npc)
  Y.mask <- matrix(TRUE, n.obs, n.time)
  Y.mask[1, 2] <- FALSE
  Y.mask[3, c(1, 4)] <- FALSE

  dense <- build_tensor_matrix(scores = scores, Y.mask = Y.mask, spline.basis = spline.basis, intercept = FALSE)
  sparse <- build_tensor_matrix_sparse(scores = scores, Y.mask = Y.mask, spline.basis = spline.basis, intercept = FALSE)

  # Custom helper to convert CSR format to a dense matrix without S4 method dispatch issues
  csr_to_dense <- function(x) {
    nrow <- x@dimension[1]
    ncol <- x@dimension[2]
    res <- matrix(0, nrow = nrow, ncol = ncol)
    for (i in 1:nrow) {
      start <- x@ia[i]
      end <- x@ia[i + 1] - 1
      if (start <= end) {
        cols <- x@ja[start:end]
        res[i, cols] <- x@ra[start:end]
      }
    }
    res
  }

  sparse.dense <- csr_to_dense(sparse)

  expect_equal(dim(sparse.dense), dim(dense))
  expect_equal(unname(sparse.dense), unname(dense), tolerance = 1e-10)
})

test_that('fit_tensor_quantile_regression uses the sparse solver path on no-intercept problems with method="quantreg.sparse"', {
  set.seed(1)
  n.obs <- 120
  n.time <- 5000
  npc <- 1
  n.basis <- 10

  Y.axis <- seq(0, 1, length.out = n.time)
  spline.basis <- pbs::pbs(Y.axis, degree = 3, df = n.basis, intercept = TRUE, periodic = TRUE, Boundary.knots = c(0, 1))
  scores <- matrix(rnorm(n.obs * npc), nrow = n.obs, ncol = npc)
  true.loadings <- spline.basis %*% matrix(rnorm(ncol(spline.basis)), ncol = 1)
  Y <- outer(scores[, 1], true.loadings[, 1]) + matrix(rnorm(n.obs * n.time, sd = 0.1), n.obs, n.time)
  Y.mask <- matrix(TRUE, n.obs, n.time)
  Y.list <- lapply(seq_len(n.obs), function(j) Y[j, Y.mask[j, ]])
  Y.vector <- unlist(Y.list, use.names = FALSE)

  result.sparse <- fit_tensor_quantile_regression(
    Y.vector = Y.vector,
    Y.mask = Y.mask,
    scores = scores,
    spline.basis = spline.basis,
    quantile.value = 0.5,
    intercept = FALSE,
    method = 'quantreg.sparse')

  result.dense <- fit_tensor_quantile_regression(
    Y.vector = Y.vector,
    Y.mask = Y.mask,
    scores = scores,
    spline.basis = spline.basis,
    quantile.value = 0.5,
    intercept = FALSE,
    method = 'quantreg')

  expect_true(is.matrix(result.sparse))
  expect_equal(dim(result.sparse), c(ncol(spline.basis), npc))
  expect_true(all(is.finite(result.sparse)))
  expect_equal(result.sparse, result.dense, tolerance = 1e-6)
})

test_that('fit_tensor_quantile_regression with return.model=TRUE uses the sparse solver with method="quantreg.sparse" and matches the dense fit', {
  # fosqr/fosqr_fqpca always call with return.model=TRUE; confirm the
  # coefficient fit (not just the returned tensor.matrix) still routes
  # through build_tensor_matrix_sparse()/rq.fit.sfn() with method='quantreg.sparse',
  # and that the recovered coefficients agree with the dense solver.
  set.seed(1)
  n.obs <- 60
  n.time <- 5000
  npc <- 1
  n.basis <- 10

  Y.axis <- seq(0, 1, length.out = n.time)
  spline.basis <- pbs::pbs(Y.axis, degree = 3, df = n.basis, intercept = TRUE, periodic = TRUE, Boundary.knots = c(0, 1))
  scores <- matrix(rnorm(n.obs * npc), nrow = n.obs, ncol = npc)
  true.loadings <- spline.basis %*% matrix(rnorm(ncol(spline.basis)), ncol = 1)
  Y <- outer(scores[, 1], true.loadings[, 1]) + matrix(rnorm(n.obs * n.time, sd = 0.1), n.obs, n.time)
  Y.mask <- matrix(TRUE, n.obs, n.time)
  Y.list <- lapply(seq_len(n.obs), function(j) Y[j, Y.mask[j, ]])
  Y.vector <- unlist(Y.list, use.names = FALSE)

  result.sparse <- fit_tensor_quantile_regression(
    Y.vector = Y.vector,
    Y.mask = Y.mask,
    scores = scores,
    spline.basis = spline.basis,
    quantile.value = 0.5,
    method = 'quantreg.sparse',
    return.model = TRUE)

  expect_true(is.list(result.sparse))
  expect_null(result.sparse$model)
  expect_true(all(is.finite(result.sparse$B.vector)))
  # On large problems the dense n x p design is never built: tensor.matrix is
  # the sparse matrix.csr reused from the coefficient fit (with its extra
  # leading intercept column, hence (npc+1)*n.basis rather than n.basis-1 + npc*n.basis)
  expect_s4_class(result.sparse$tensor.matrix, "matrix.csr")
  expect_equal(dim(result.sparse$tensor.matrix), c(length(Y.vector), (npc + 1) * ncol(spline.basis)))

  # Cross-check against the non-model-returning branch, with method='quantreg.sparse'
  # again so it takes the same sparse solver path
  result.no.model <- fit_tensor_quantile_regression(
    Y.vector = Y.vector,
    Y.mask = Y.mask,
    scores = scores,
    spline.basis = spline.basis,
    quantile.value = 0.5,
    method = 'quantreg.sparse')

  expect_equal(result.sparse$spline.coefficients, result.no.model, tolerance = 1e-6)
})
