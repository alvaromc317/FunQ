# Plot loading functions with ggplot2

Inner helper shared by the plot methods: draws each column of `curves`
in its own ggplot2 facet, in column order.

## Usage

``` r
plot_loadings(curves, title = "Loading Functions", ncol = 4)
```

## Arguments

- curves:

  Matrix with one row per time point and one column per curve. Column
  names are used as facet labels.

- title:

  Plot title.

- ncol:

  Number of facet columns.

## Value

A ggplot object.
