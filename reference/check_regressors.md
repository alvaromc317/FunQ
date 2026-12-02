# Checks input regressors

Checks that regressors is a numeric matrix without NA values and formats
it. Constant columns are rejected by the fitting functions, not here, so
that prediction on a single row or a subset works.

## Usage

``` r
check_regressors(regressors)
```

## Arguments

- regressors:

  An \\(N \times P)\\ matrix

## Value

The prepared regressors matrix
