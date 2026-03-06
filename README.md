
# Ordinal

## Comparison of ordinal outcomes

[![R CMD
Check](https://github.com/zrmacc/Ordinal/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zrmacc/Ordinal/actions/workflows/R-CMD-check.yaml)

Zachary R. McCaw <br> Updated: 2026-03-06

This package provides functions for inference on the difference in
quantiles and probability indices comparing two treatment arms.

# Installation

``` r
devtools::install_github(repo = 'zrmacc/Ordinal')
```

# Examples

Simulated example data.

``` r
library(Ordinal)
arm0 <- as.numeric(rmultinom(n = 1, size = 200, prob = c(0.25, 0.25, 0.25, 0.25)))
arm1 <- as.numeric(rmultinom(n = 1, size = 200, prob = c(0.10, 0.30, 0.30, 0.30)))
names(arm0) = names(arm1) <- paste0('Category ', seq(1:4))
show(arm0)
```

    ## Category 1 Category 2 Category 3 Category 4 
    ##         52         48         53         47

``` r
show(arm1)
```

    ## Category 1 Category 2 Category 3 Category 4 
    ##         25         56         58         61

## Difference in Quantiles

To find a confidence interval and p-value for the difference in medians
(q = 0.5):

``` r
# Confidence interval calculation.
ci <- QuantDiffCI(
  counts0 = arm0,
  counts1 = arm1,
  q = 0.5
)
round(ci, digits = 2)
```

    ## Quantile     Arm1     Arm0    Delta        L        U 
    ##     0.50     2.83     2.50     0.33     0.01     0.65

``` r
# P-value calculation. 
pval <- QuantDiffP(
  counts0 = arm0,
  counts1 = arm1,
  q = 0.5
)
round(pval, digits = 2)
```

    ## Quantile     Arm1     Arm0    Delta        P 
    ##     0.50     2.83     2.50     0.33     0.05

Note that the medians are linearly interpolated between integer bins.

## Difference in Probability Indices

The difference in probability indices is the probability that a random
response from the treatment arm exceeds one from the reference arm,
minus the reverse probability.

To find a confidence interval and p-value for the difference in
probability indices:

``` r
# Confidence interval calculation.
ci <- ProbIndexDiffCI(
  counts0 = arm0,
  counts1 = arm1
)
round(ci, digits = 2)
```

    ##  Arm1  Arm0 Delta     L     U 
    ##  0.45  0.30  0.15  0.04  0.26

``` r
# P-value calculation. 
pval <- ProbIndexDiffP(
  counts0 = arm0,
  counts1 = arm1
)
round(pval, digits = 2)
```

    ##  Arm1  Arm0 Delta     P 
    ##  0.45  0.30  0.15  0.01
