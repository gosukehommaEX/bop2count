# bop2count

<!-- badges: start -->
<!-- badges: end -->

`bop2count` computes Bayesian optimal phase II (BOP2) designs for single-group
trials with overdispersed **count** endpoints, such as the number of relapses,
magnetic resonance imaging lesions, exacerbations, or bleeding events. Counts
are modeled as negative binomial, and all operating characteristics (type I
error, power, expected sample size, probability of early termination) are
obtained by **deterministic recursion** rather than trial-level simulation.

The single entry point is `bop2count()`. With `dropout = 0` it gives the complete
follow-up design and returns a fixed integer futility boundary; with
`dropout > 0` it accounts for patient dropout by conditioning the decision on the
realized exposure. Operating characteristics are evaluated by exact recursion in
compiled code in both cases.

## Installation

You can install the development version of `bop2count` from
[GitHub](https://github.com/gosukehommaEX/bop2count) with:

``` r
# install.packages("pak")
pak::pak("gosukehommaEX/bop2count")
```

## Example

A single count endpoint where fewer events is better, with a null rate of 0.8
and an alternative rate of 0.4 per unit of exposure:

``` r
library(bop2count)

res <- bop2count(H0 = 0.8, H1 = 0.4, n = c(15, 10, 10, 10, 10), size = 1)
res
plot(res)
```

Accounting for a 20 percent dropout with the exposure discretized into four
units:

``` r
res_d <- bop2count(H0 = 0.8, H1 = 0.4, n = c(15, 10, 10, 10, 10),
                   size = 1, dropout = 0.2, M = 4)
res_d
```

## References

Zhou, H., Lee, J. J., and Yuan, Y. (2017). BOP2: Bayesian optimal design for
phase II clinical trials with simple and complex endpoints. *Statistics in
Medicine*, 36(21), 3302-3314.
