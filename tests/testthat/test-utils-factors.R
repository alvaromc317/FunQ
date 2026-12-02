test_that('rotate_factors function works', {
  set.seed(5)
  scores = matrix(rnorm(15), nrow=5)
  intercept = rnorm(6)
  loadings = matrix(rnorm(18), nrow=6)
  results = rotate_factors(scores, loadings, intercept)
  expected_result = readRDS(test_path("fixtures", "rotation_result.rds"))
  expect_equal(round(results$loadings, 4), round(expected_result$loadings, 4))
  expect_equal(round(results$scores, 4), round(expected_result$scores, 4))
  expect_equal(round(results$rotation.matrix, 4), round(expected_result$rotation.matrix, 4))
})

test_that('rotate_factors keeps the fitted values unchanged', {
  set.seed(5)
  for (npc in c(1, 3)) {
    scores <- matrix(rnorm(10 * npc), nrow = 10)
    loadings <- matrix(rnorm(8 * npc), nrow = 8)
    intercept <- rnorm(8)

    with.int <- rotate_factors(scores, loadings, intercept)
    expect_equal(
      sweep(with.int$scores %*% t(with.int$loadings), 2, with.int$intercept, "+"),
      sweep(scores %*% t(loadings), 2, intercept, "+"))
    expect_null(dim(with.int$intercept))
    expect_equal(unname(colMeans(with.int$scores)), rep(0, npc))
    expect_equal(crossprod(with.int$loadings), diag(npc))

    no.int <- rotate_factors(scores, loadings)
    expect_equal(no.int$scores %*% t(no.int$loadings), scores %*% t(loadings))
  }
})
