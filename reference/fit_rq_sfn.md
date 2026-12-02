# Fit a sparse quantile regression, growing the Cholesky workspace on failure

[`quantreg::rq.fit.sfn()`](https://rdrr.io/pkg/quantreg/man/rq.fit.sfn.html)'s
default `control` sizing (in particular `tmpmax`, a small multiple of
the number of columns) is reliably too small for the fill-in produced by
this package's tensor-product design, causing it to fail with
`"Increase tmpmax"` even though the problem is otherwise well-posed.
Starting one notch above the default (rather than at it) avoids paying
for a guaranteed-failing first attempt on every sparse fit; the retry
loop still grows further for designs that need more.

## Usage

``` r
fit_rq_sfn(sparse.design, Y.vector, quantile.value, max.attempts = 6)
```

## Arguments

- sparse.design:

  The sparse
  [`SparseM::matrix.csr`](https://rdrr.io/pkg/SparseM/man/SparseM.ontology.html)
  design matrix.

- Y.vector:

  The response vector.

- quantile.value:

  The quantile considered.

- max.attempts:

  Maximum number of buffer-growth retries before giving up.

## Value

The fitted coefficient vector.
