# Plot mfqpca loading functions with ggplot2

S3 method for class 'mfqpca_object'. Given a mfqpca object, plot the
loading functions using ggplot2 facets.

## Usage

``` r
# S3 method for class 'mfqpca_object'
plot(x, pve.between = 0.95, pve.within = 0.95, ...)
```

## Arguments

- x:

  An object output of the mfqpca function.

- pve.between:

  Percentage of explained variability (between 0 and 1) used to select
  the number of between level components plotted. Set to NULL to plot
  all components.

- pve.within:

  Percentage of explained variability (between 0 and 1) used to select
  the number of within level components plotted. Set to NULL to plot all
  components.

- ...:

  Further arguments passed to or from other methods.

## Value

A ggplot object plotting the intercept and the between and within level
MFQPC curves.

## Examples

``` r
n.individuals <- 20
n.repeated <- 10
n.time = 144
N <- n.repeated * n.individuals

group <- rep(1:n.individuals, each=n.repeated)

# Define score values using a normal distribution
c1.vals <- rnorm(n.individuals)
c1.vals <- c1.vals[match(group, unique(group))]
c2.vals <- rnorm(N)

# Define principal components
pcb <- sin(seq(0, 2*pi, length.out = n.time))
pcw <- cos(seq(0, 2*pi, length.out = n.time))

# Generate a data matrix and add missing observations
Y <- c1.vals * matrix(pcb, nrow = N, ncol=n.time, byrow = TRUE) +
c2.vals * matrix(pcw, nrow = N, ncol=n.time, byrow = TRUE) +
matrix(seq(1, 10, length.out=n.time), nrow = N, ncol=n.time, byrow = TRUE)
Y <- Y + matrix(rnorm(N*n.time, 0, 0.4), nrow = N)
Y[sample(N*n.time, as.integer(0.2*N*n.time))] <- NA

results <- mfqpca(
   data = Y, group=group, npc.between = 1, npc.within=1, quantile.value = 0.5,
   periodic=FALSE, seed=1)
plot(results)
```
