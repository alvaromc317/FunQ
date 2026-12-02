
test_that('MFQPCA accepts a data.frame with a tf column and group given as a column-name string', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]
  # test_data_mfqpca() always seeds a handful of NAs; wrapping a matrix with
  # scattered NAs as a tfd_reg object emits an informational tidyfun message
  # about interpolation, unrelated to what this test is checking.
  Y.tf <- suppressWarnings(tf::tfd(Y, arg = seq(0, 1, length.out = ncol(Y))))
  df <- data.frame(y = Y.tf, subject = group)
  colnames(df)[1] <- "y"

  results <- suppressWarnings(mfqpca(data = df, group = "subject", colname = "y", npc.between = 1, npc.within = 1, quantile.value = 0.5, seed = 5, verbose = FALSE))
  expect_s3_class(results, "mfqpca_object")
  expect_true(is.matrix(results$loadings.between))
  expect_true(is.matrix(results$loadings.within))
})

test_that('MFQPCA fitted function works', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]
  results <- mfqpca(data=Y, group=group, npc.between = 5, npc.within=5, quantile.value = 0.5)

  variability.between = diag(var(results$scores.between[,-1]))
  pve.between <- cumsum(variability.between) / base::sum(variability.between)
  npc.between.fitted =  min(which(pve.between > 0.1))
  variability.within = diag(var(results$scores.within))
  pve.within <- cumsum(variability.within) / base::sum(variability.within)
  npc.within.fitted =  min(which(pve.within > 0.1))
  scores.between = matrix(results$scores.between.full[,1:npc.between.fitted], ncol=npc.between.fitted)
  scores.within = matrix(results$scores.within[,1:npc.within.fitted], ncol=npc.within.fitted)
  loadings.between = matrix(results$loadings.between[,1:npc.between.fitted], ncol=npc.between.fitted)
  loadings.within = matrix(results$loadings.within[,1:npc.within.fitted], ncol=npc.within.fitted)
  Y.fitted = scores.between %*% t(loadings.between) + scores.within %*% t(loadings.within)
  Y.fitted = sweep(Y.fitted, 2, results$intercept, FUN = "+")
  Yhat <- fitted(object = results, pve.between=0.1, pve.within=0.1)

  expect_equal(Y.fitted, Yhat)
})

test_that('MFQPCA Fitted values works for pve.between=0 and pve.within=0', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]
  results <- mfqpca(data=Y, group=group, npc.between=1, npc.within=1, quantile.value=0.5, seed=1, verbose=FALSE)
  
  # if both are 0, it should just be intercept
  Yhat <- fitted(results, pve.between=0, pve.within=0)
  expect_equal(Yhat[1,1], results$intercept[1])
  
  # Invalid predict calls
  expect_error(fitted.mfqpca_object("not_an_object"), "must be of class mfqpca_object")
})

test_that('MFQPCA error checking works', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]
  
  # check_params
  expect_error(mfqpca(data=Y, group=group, npc.between=-1), "Expected a positive integer number")
  expect_error(mfqpca(data=Y, group=group, npc.within=-1), "Expected a positive integer number")
  expect_error(mfqpca(data=Y, group=group, quantile.value=-0.1), "Expected a float number in \\(0, 1\\)")
  expect_error(mfqpca(data=Y, group=group, periodic="yes"), "Expected a Boolean value")
  expect_error(mfqpca(data=Y, group=group, npc.between=3, npc.within=3, splines.df=2), "Expected an integer number larger or equal than")
  expect_error(mfqpca(data=Y, group=group, npc.between=1, npc.within=1, splines.df=3), "minimum for a cubic spline basis")

  # Curves / subjects with fewer observed points than the components fail early
  Y.sparse <- Y
  Y.sparse[5, -1] <- NA
  Y.sparse[5, 1] <- 0
  expect_error(mfqpca(data=Y.sparse, group=group, npc.between=1, npc.within=2), "Rows 5 have fewer observed points than 'npc.within' \\(2\\)")
  Y.sparse <- Y[-(3:10), ]
  group.sparse <- group[-(3:10)]
  Y.sparse[1:2, -1] <- NA
  Y.sparse[1:2, 1] <- 0
  expect_error(mfqpca(data=Y.sparse, group=group.sparse, npc.between=3, npc.within=1), "Subjects 1 have fewer observed points than 'npc.between' \\(3\\)")
  expect_error(mfqpca(data=Y, group=group, splines.method='invalid'), "Expected 'conquer', 'quantreg' or 'quantreg.sparse'")
  expect_error(mfqpca(data=Y, group=group, tol=-1), "Expected a positive float number")
  expect_error(mfqpca(data=Y, group=group, max.iters=-1), "Expected an integer number >= 2")
  expect_error(mfqpca(data=Y, group=group, seed=-1), "Expected a non-negative integer number or NULL")

  # Data structure checking
  df <- data.frame(a=1:5, b=1:5)
  expect_error(mfqpca(data=df, group="a", colname="b"), "not a 'tf' object")
  expect_error(mfqpca(data=df, group="a"), "not provided as a single string")
  expect_error(mfqpca(data=df, group="a", colname="x"), "does not correspond to any column")
  
  # Group checking
  expect_error(mfqpca(data=Y, group="a string"), "For matrix input, 'group' cannot be a single string")
  expect_error(mfqpca(data=Y, group=rep(1, 1000)), "Length of 'group' \\(1000\\) does not match the number of rows")
})

test_that('MFQPCA works with splines.method="quantreg"', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]

  results <- mfqpca(data=Y, group=group, npc.between=1, npc.within=1, quantile.value=0.5, splines.method="quantreg", seed=5, verbose=FALSE)
  expect_s3_class(results, "mfqpca_object")
  expect_true(is.matrix(results$loadings.between))
  expect_true(is.matrix(results$loadings.within))
})

test_that('MFQPCA splines.method=quantreg.sparse matches splines.method=quantreg', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]

  results.dense <- mfqpca(data=Y, group=group, npc.between=1, npc.within=1, quantile.value=0.5, splines.method="quantreg", seed=5, verbose=FALSE)
  results.sparse <- mfqpca(data=Y, group=group, npc.between=1, npc.within=1, quantile.value=0.5, splines.method="quantreg.sparse", seed=5, verbose=FALSE)
  expect_equal(results.sparse$loadings.between, results.dense$loadings.between, tolerance = 1e-6)
  expect_equal(results.sparse$loadings.within, results.dense$loadings.within, tolerance = 1e-6)
})

test_that('MFQPCA algorithm works for extreme quantiles', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]
  
  results_01 = mfqpca(data=Y, group=group, npc.between=1, npc.within=1, quantile.value=0.01, seed=5, verbose=FALSE)
  expect_true(is.matrix(results_01$loadings.between))
  
  results_99 = mfqpca(data=Y, group=group, npc.between=1, npc.within=1, quantile.value=0.99, seed=5, verbose=FALSE)
  expect_true(is.matrix(results_99$loadings.within))
})

test_that('MFQPCA algorithm predicts new data and errors on invalid newdata', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]
  results <- mfqpca(data=Y, group=group, npc.between=1, npc.within=1, quantile.value=0.5, seed=5, verbose=FALSE)
  
  preds = predict(results, newdata=Y, newdata.group=group)
  expect_true(is.list(preds))
  expect_true(is.matrix(preds$scores.between))
  
  # Invalid predict calls
  expect_error(predict(results, newdata=matrix(NA, nrow=5, ncol=ncol(Y)), newdata.group=group[1:5]), "newdata contains no information")
  expect_error(predict(results, newdata=Y[1:5, seq_len(ncol(Y) / 2)], newdata.group=group[1:5]), "does not match the model")
  group.na <- group; group.na[3] <- NA
  expect_error(mfqpca(data=Y, group=group.na, npc.between=1, npc.within=1), "cannot contain NA")
  expect_error(predict.mfqpca_object("not_an_object", newdata=Y, newdata.group=group), "must be of class mfqpca_object")
})

test_that('MFQPCA plot method returns ggplot object', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]
  results <- mfqpca(data=Y, group=group, npc.between=1, npc.within=1, quantile.value=0.5, seed=5, verbose=FALSE)
  
  p = plot(results, pve.between=0.99, pve.within=0.99)
  expect_true(inherits(p, "ggplot"))
  
  p_zero = plot(results, pve.between=0, pve.within=0)
  expect_true(inherits(p_zero, "ggplot"))
  
  expect_error(plot.mfqpca_object("not_an_object"), "must be of class mfqpca_object")
})

# CROSS VALIDATION PROCESS ----------------------------------------------------

test_that('MFQPCA CV df function works', {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]
  cv_result <- mfqpca_cv_df(data=Y, group=group, npc.between = 5, npc.within=5, quantile.value = 0.5, return.models=F, verbose.mfqpca = FALSE, verbose.cv=F, seed=1)
  expected_result = readRDS(test_path("fixtures", "cv_mfqpca_05.rds"))
  expect_equal(cv_result$error.matrix, expected_result$error.matrix, tolerance=0.01)
})

test_that("mfqpca_cv_df errors on wrong inputs", {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]

  expect_error(mfqpca_cv_df(data=Y, group=group, splines.df.grid=c(5, 8), n.folds=3.5, verbose.cv=FALSE), "must be an integer number")
  expect_error(mfqpca_cv_df(data=Y, group=group, splines.df.grid=c(5, 8), n.folds=2, criteria='invalid'), "Invalid criteria")
  expect_error(mfqpca_cv_df(data=Y, group=group, splines.df.grid=c(5.5, 8), n.folds=2), "must be a positive integer array")
})

test_that("mfqpca_cv_df with criteria rows works, output verbosely, and retains models", {
  data <- test_data_mfqpca()
  Y <- data[[1]]
  group <- data[[2]]

  cv_result = mfqpca_cv_df(data=Y, group=group, quantile.value=0.5, npc.between=1, npc.within=1, splines.df.grid=c(5, 8), n.folds=2, verbose.cv=TRUE, splines.method='conquer', criteria='rows', seed=5, return.models=TRUE)
  expect_true(!is.null(cv_result$error.matrix))
  expect_true(length(cv_result$list.models) > 0)
})
