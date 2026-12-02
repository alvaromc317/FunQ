# Clamp a number of components to the available spline degrees of freedom

Inner helper shared by the CV drivers: warns and truncates a requested
number of components (npc/npc.between/npc.within) when it exceeds the
degrees of freedom at the current CV grid point.

## Usage

``` r
cv_clamp_npc(npc, splines.df, label = "npc")
```

## Arguments

- npc:

  The requested number of components.

- splines.df:

  Degrees of freedom for the current CV grid point.

- label:

  Name used in the warning message (e.g. `'npc'`, `'npc.between'`).

## Value

The clamped number of components.
