# Introduction

The **Ordinal** package provides functions for comparing two treatment arms when the outcome is ordinal (e.g., severity grades or ordered categories). It supports:

* **Difference in quantiles**: Estimate and test the difference in a chosen quantile (e.g., median) between arms, with linear interpolation between ordinal levels.
* **Difference in probability indices**: Estimate and test the difference in the probability that a random response from one arm exceeds a random response from the other.

Inference is based on the bootstrap (for confidence intervals) and permutation (for p-values), so no distributional assumptions are required beyond the two-arm comparison structure.

# Methods

## Data and notation

Consider two arms (e.g., treatment and reference). In arm $a \in \{0,1\}$, the outcome is ordinal with $K$ levels. Let $n_a$ be the sample size in arm $a$ and $n_{ak}$ the count in level $k$. The vector of counts is $\mathbf{n}_a = (n_{a1}, \ldots, n_{aK})$, with $n_a = \sum_{k=1}^K n_{ak}$.

## Quantiles

The cumulative distribution at the midpoints of the ordinal levels is used to define a continuous quantile. Level $k$ is represented by the midpoint $x_k = k - 0.5$ for $k = 1, \ldots, K$. The CDF is

$$
F_a(x) = \sum_{k: x_k \leq x} \frac{n_{ak}}{n_a}, \quad x \in [0.5, K+0.5].
$$

The $q$-quantile in arm $a$ is

$$
Q_a(q) = \inf\bigl\{ x : F_a(x) \geq q \bigr\}.
$$

The package evaluates $F_a$ by linear interpolation between the $x_k$, so $Q_a(q)$ is a continuous value in $[0.5, K+0.5]$. The **difference in quantiles** is $\Delta_Q = Q_1(q) - Q_0(q)$.

## Probability index

The **probability index** for arm 1 vs arm 0 is the probability that a randomly chosen response from arm 1 is strictly greater than a randomly chosen response from arm 0 (with levels treated as ordered). With independent observations,

$$
\theta = P(Y_1 > Y_0) = \sum_{k=1}^{K} \sum_{\ell > k} p_{1\ell}\, p_{0k},
$$

where $p_{ak} = n_{ak}/n_a$ is the proportion in level $k$ in arm $a$. The **difference in probability indices** is

$$
\Delta_\theta = P(Y_1 > Y_0) - P(Y_0 > Y_1) = 2\theta - 1.
$$

So $\Delta_\theta \in [-1, 1]$, with $\Delta_\theta > 0$ when arm 1 tends to yield higher outcomes than arm 0.

## Bootstrap confidence intervals

For the **quantile difference** $\Delta_Q$:

1. Resample counts in each arm from the observed arm-specific multinomial distribution (same $n_0$, $n_1$).
2. Compute the $q$-quantile in each arm and the difference for each bootstrap replicate.
3. The $(1-\alpha)$ confidence interval is the $\alpha/2$ and $1-\alpha/2$ quantiles of the bootstrap distribution of the difference.

For the **probability index difference** $\Delta_\theta$, the same steps are used, replacing quantiles with the probability index in each arm.

## Permutation p-values

Under the null that the two arms have the same distribution, the arm labels are exchangeable. A permutation test:

1. Pool the two count vectors and redistribute the total $n_0 + n_1$ back into two groups of sizes $n_0$ and $n_1$ using the pooled proportions.
2. Compute the same statistic (quantile difference or probability index difference) on the permuted data.
3. Repeat many times. The two-sided p-value is the proportion of permutation replicates with absolute statistic $\geq |\text{observed}|$, often with a +1 in numerator and denominator to avoid zero p-values.

The package uses this permutation null for both quantile and probability index differences.

# Example

Simulate two arms with different ordinal distributions:


``` r
set.seed(1)
arm0 <- as.numeric(stats::rmultinom(n = 1, size = 200, prob = c(0.25, 0.25, 0.25, 0.25)))
arm1 <- as.numeric(stats::rmultinom(n = 1, size = 200, prob = c(0.10, 0.30, 0.30, 0.30)))
names(arm0) <- names(arm1) <- paste0("Category ", 1:4)
arm0
```

```
## Category 1 Category 2 Category 3 Category 4 
##         52         45         62         41
```

``` r
arm1
```

```
## Category 1 Category 2 Category 3 Category 4 
##         21         59         57         63
```

## Difference in medians

Confidence interval and permutation p-value for the difference in medians ($q = 0.5$):


``` r
ci_quant <- QuantDiffCI(counts0 = arm0, counts1 = arm1, q = 0.5, B = 1000)
round(ci_quant, digits = 3)
```

```
## Quantile     Arm1     Arm0    Delta        L        U 
##    0.500    2.851    2.548    0.302    0.020    0.660
```

``` r
pval_quant <- QuantDiffP(counts0 = arm0, counts1 = arm1, q = 0.5, B = 1000)
round(pval_quant, digits = 3)
```

```
## Quantile     Arm1     Arm0    Delta        P 
##    0.500    2.851    2.548    0.302    0.041
```

## Difference in probability indices

Confidence interval and permutation p-value for the difference in probability indices:


``` r
ci_pi <- ProbIndexDiffCI(counts0 = arm0, counts1 = arm1, B = 1000)
round(ci_pi, digits = 3)
```

```
##  Arm1  Arm0 Delta     L     U 
## 0.465 0.288 0.177 0.056 0.285
```

``` r
pval_pi <- ProbIndexDiffP(counts0 = arm0, counts1 = arm1, B = 1000)
round(pval_pi, digits = 3)
```

```
##  Arm1  Arm0 Delta     P 
## 0.465 0.288 0.177 0.002
```
