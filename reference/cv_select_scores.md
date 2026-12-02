# Select reconstruction scores for a CV fold

Inner helper shared by the CV drivers: reuses the in-sample scores when
`criteria='points'` (train and test share the same rows), or calls
`predict_fun()` to estimate scores on the held-out rows when
`criteria='rows'`.

## Usage

``` r
cv_select_scores(criteria, in.sample.scores, predict_fun)
```

## Arguments

- criteria:

  Criteria used to divide the data, `'rows'` or `'points'`.

- in.sample.scores:

  Scores available from the fitted model (used when
  `criteria='points'`).

- predict_fun:

  Zero-argument function returning test-set scores, called when
  `criteria='rows'`.

## Value

The scores (matrix or list, depending on the caller) to use in the
reconstruction.
