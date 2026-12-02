# Fit the tensor-design quantile regression

Inner function to fit the spline coefficients of the alternating
quantile algorithms: one large quantile regression of the vectorised
data on the tensor-product design built from the current scores and the
spline basis.

## Usage

``` r
fit_tensor_quantile_regression(
  Y.vector,
  Y.mask,
  scores,
  spline.basis,
  quantile.value,
  method,
  intercept = TRUE,
  lambda.ridge = 0,
  return.model = FALSE
)
```

## Arguments

- Y.vector:

  vectorised version of Y, the \\(N \times T)\\ matrix of observed time
  instants.

- Y.mask:

  Mask matrix of the same dimensions as Y indicating which observations
  in Y are known.

- scores:

  Matrix of scores (and / or regressors) scaling the spline blocks.

- spline.basis:

  The spline basis matrix.

- quantile.value:

  The quantile considered.

- method:

  Method used in the resolution of the quantile regression model:
  `'conquer'`, `'quantreg'` (dense Frisch-Newton solver) or
  `'quantreg.sparse'` (sparse design with
  [`quantreg::rq.fit.sfn`](https://rdrr.io/pkg/quantreg/man/rq.fit.sfn.html)).
  No-intercept fits with `'conquer'` use the dense `quantreg` solver,
  since `conquer` always fits an intercept.

- intercept:

  Boolean. If TRUE (default) the model contains a functional intercept;
  if FALSE the fit has no intercept of any kind (used by the mfqpca
  within level).

- lambda.ridge:

  Hyper parameter controlling the penalization on the second derivative
  of the splines. Values above 0 enable the penalty
  (`method = 'conquer'` only, intercept models only).

- return.model:

  Boolean. If TRUE, returns a list with the spline coefficient matrix,
  the flat coefficient vector and the tensor design matrix (needed for
  the fosqr variance estimation). The design matrix is a dense base
  matrix, unless `method = 'quantreg.sparse'` was used for the fit, in
  which case it is the sparse
  [`SparseM::matrix.csr`](https://rdrr.io/pkg/SparseM/man/SparseM.ontology.html)
  design used for that fit.

## Value

The matrix of spline coefficients (with `npc + 1` columns when
`intercept=TRUE`, `npc` otherwise), or the extended list when
`return.model=TRUE`.
