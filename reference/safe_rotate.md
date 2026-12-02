# Rotation of loadings and scores with fallback

Inner helper shared by the alternating algorithms: calls
[`rotate_factors()`](https://alvaromc317.github.io/FunQ/reference/rotate_factors.md)
and, if it fails, warns and returns the inputs unrotated with an
identity rotation matrix.

## Usage

``` r
safe_rotate(scores, loadings, intercept = NULL, warning.message)
```

## Arguments

- scores:

  Matrix of scores.

- loadings:

  Matrix of loadings.

- intercept:

  Optional population intercept, as in
  [`rotate_factors()`](https://alvaromc317.github.io/FunQ/reference/rotate_factors.md).

- warning.message:

  Warning emitted when the rotation fails.

## Value

The
[`rotate_factors()`](https://alvaromc317.github.io/FunQ/reference/rotate_factors.md)
list plus a logical element `failed`.
