# Check that every curve (or subject) has enough observed points

Fails early, naming the offending rows or subjects, when any curve has
fewer observed points than the number of components; otherwise the score
regression fails inside the fitting loop with a less informative error.

## Usage

``` r
check_observed_points(Y.mask, npc, name = "npc", group = NULL)
```

## Arguments

- Y.mask:

  Logical \\(N \times T)\\ matrix indicating the observed points.

- npc:

  The required minimum number of observed points.

- name:

  The parameter name used in the error message.

- group:

  Optional grouping vector. If provided, observed points are counted per
  subject instead of per row.

## Value

No return
