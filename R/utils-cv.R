
# GENERIC CROSS-VALIDATION FRAMEWORK -------------------------------------------

#' @title Generic cross-validation framework
#' @description Inner engine shared by all the cross-validation drivers: splits the data into folds, loops over a hyper-parameter grid fitting a model per (grid value, fold) pair via \code{fit_fun}, reconstructs the test predictions via \code{reconstruct_fun}, and collects the quantile error matrix.
#' @param Y The \eqn{(N \times T)} matrix of functional data.
#' @param grid Numeric vector of hyper-parameter values to cross-validate.
#' @param n.folds Number of folds to be used on cross validation.
#' @param criteria Criteria used to divide the data. Valid values are \code{'rows'} or \code{'points'}.
#' @param quantile.value The quantile considered.
#' @param fit_fun Function \code{(Y.train, grid.value, train.idx)} returning a fitted model. \code{train.idx} contains the training row indices when \code{criteria='rows'} and is NULL otherwise.
#' @param reconstruct_fun Function \code{(model, Y.test, train.idx)} returning the predicted \eqn{(N \times T)} matrix used to score the fold.
#' @param return.models Should the list of all the models built be returned?
#' @param verbose.cv Boolean indicating verbosity of the cross-validation process.
#' @param seed Seed for the random generator number (used to build the folds).
#' @param grid.label Label prefixing the grid value in verbose messages.
#' @param model.prefix Prefix used to name the stored models (\code{'<prefix>=<i>.fold=<j>'}).
#' @return A list containing the error matrix, the execution time and the list of models.
cv_framework <- function(
    Y,
    grid,
    n.folds,
    criteria,
    quantile.value,
    fit_fun,
    reconstruct_fun,
    return.models = TRUE,
    verbose.cv = TRUE,
    seed = NULL,
    grid.label = 'Degrees of freedom: ',
    model.prefix = 'df_idx')
{
  if(n.folds != floor(n.folds)){stop('n.folds must be an integer number. Value provided: ', n.folds)}
  if(!(criteria %in% c('rows', 'points'))){stop('Invalid criteria. Valid criteria are "rows" and "points". Value provided: ', criteria)}

  start_time <- Sys.time()

  # KFOLDS
  Y.folds <- create_folds(
    Y,
    criteria = criteria,
    folds = n.folds,
    seed = seed)

  # Initialize error storage
  error.matrix <- matrix(-1, nrow = length(grid), ncol = n.folds)
  colnames(error.matrix) <- paste('Fold', seq_len(n.folds))
  list.models <- list()

  # CROSS VALIDATION
  for(i in seq_along(grid))
  {
    start_loop_time <- Sys.time()
    if(verbose.cv){message(grid.label, grid[i], ' ---------------------')}

    for(j in seq_len(n.folds))
    {
      if(verbose.cv){message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '. Fold: ', j)}

      Y.train <- Y.folds$Y.train.list[[j]]
      Y.test <- Y.folds$Y.test.list[[j]]
      train.idx <- if(criteria == 'rows'){Y.folds$train.idx.list[[j]]}else{NULL}

      # Execute model
      model <- fit_fun(Y.train, grid[i], train.idx)

      if(return.models)
      {
        name.model <- paste0(
          model.prefix,
          '=',
          i,
          '.fold=',
          j)
        list.models[[name.model]] <- model
      }

      # Obtain reconstruction and error
      Y.pred <- reconstruct_fun(model, Y.test, train.idx)
      error.matrix[i, j] <- quantile_error(Y = Y.test, Y.pred = Y.pred, quantile.value = quantile.value)
    }

    end_loop_time <-  Sys.time()
    if(verbose.cv){message(
      grid.label,
      grid[i],
      '. Execution completed in: ',
      round(difftime(end_loop_time, start_loop_time, units = "secs"), 3),
      ' seconds.')}
  }

  end_time <- Sys.time()
  execution.time <- difftime(end_time, start_time, units = "secs")
  return(list(
    error.matrix = error.matrix,
    execution.time = execution.time,
    list.models = list.models))
}

# SHARED CV DRIVER HELPERS ------------------------------------------------------

#' @title Clamp a number of components to the available spline degrees of freedom
#' @description Inner helper shared by the CV drivers: warns and truncates a requested number of components (npc/npc.between/npc.within) when it exceeds the degrees of freedom at the current CV grid point.
#' @param npc The requested number of components.
#' @param splines.df Degrees of freedom for the current CV grid point.
#' @param label Name used in the warning message (e.g. \code{'npc'}, \code{'npc.between'}).
#' @return The clamped number of components.
cv_clamp_npc <- function(npc, splines.df, label = 'npc')
{
  if(npc > splines.df)
  {
    warning('The ', label, ' is larger than splines.df\nCurrent splines.df value: ', splines.df, '\nTaking ', label, '=splines.df for this iteration of the Cross-Validation process.')
  }
  min(splines.df, npc)
}

#' @title Select reconstruction scores for a CV fold
#' @description Inner helper shared by the CV drivers: reuses the in-sample scores when \code{criteria='points'} (train and test share the same rows), or calls \code{predict_fun()} to estimate scores on the held-out rows when \code{criteria='rows'}.
#' @param criteria Criteria used to divide the data, \code{'rows'} or \code{'points'}.
#' @param in.sample.scores Scores available from the fitted model (used when \code{criteria='points'}).
#' @param predict_fun Zero-argument function returning test-set scores, called when \code{criteria='rows'}.
#' @return The scores (matrix or list, depending on the caller) to use in the reconstruction.
cv_select_scores <- function(criteria, in.sample.scores, predict_fun)
{
  if(criteria == 'points'){return(in.sample.scores)}
  predict_fun()
}
