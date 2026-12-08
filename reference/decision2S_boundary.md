# Decision Boundary for 2 Sample Designs

The `decision2S_boundary` function defines a 2 sample design (priors,
sample sizes, decision function) for the calculation of the decision
boundary. A function is returned which calculates the critical value of
the first sample \\y\_{1,c}\\ as a function of the outcome in the second
sample \\y_2\\. At the decision boundary, the decision function will
change between 0 (failure) and 1 (success) for the respective outcomes.

## Usage

``` r
decision2S_boundary(prior1, prior2, n1, n2, decision, ...)

# S3 method for class 'betaMix'
decision2S_boundary(prior1, prior2, n1, n2, decision, eps, ...)

# S3 method for class 'normMix'
decision2S_boundary(
  prior1,
  prior2,
  n1,
  n2,
  decision,
  sigma1,
  sigma2,
  eps = 1e-06,
  Ngrid = 5,
  family = NULL,
  offset1 = 0,
  offset2 = offset1,
  ...
)

# S3 method for class 'gammaMix'
decision2S_boundary(prior1, prior2, n1, n2, decision, eps = 1e-06, ...)
```

## Arguments

- prior1:

  Prior for sample 1.

- prior2:

  Prior for sample 2.

- n1, n2:

  Sample size of the respective samples. Sample size `n1` must be
  greater than 0 while sample size `n2` must be greater or equal to 0.

- decision:

  Two-sample decision function to use; see
  [`decision2S`](https://opensource.nibr.com/RBesT/reference/decision2S.md).

- ...:

  Optional arguments.

- eps:

  Support of random variables are determined as the interval covering
  `1-eps` probability mass. Defaults to \\10^{-6}\\.

- sigma1:

  The fixed reference scale of sample 1. If left unspecified, the
  default reference scale of the prior 1 is assumed.

- sigma2:

  The fixed reference scale of sample 2. If left unspecified, the
  default reference scale of the prior 2 is assumed.

- Ngrid:

  Determines density of discretization grid on which decision function
  is evaluated (see below for more details).

- family:

  Optional [`family`](https://rdrr.io/r/stats/family.html) object
  specifying a GLM family and link function (e.g.\\
  [`binomial()`](https://rdrr.io/r/stats/family.html),
  `MASS::negative.binomial(theta)`). When provided, the sampling
  standard deviation of each sample varies with the respective parameter
  value via the family's variance function and link. For the Gaussian
  family `sigma1`/`sigma2` act as the dispersion parameters and must be
  supplied; for all other families they must *not* be given (they are
  determined by the family). Default is `NULL` (constant `sigma1` and
  `sigma2`).

- offset1:

  Numeric scalar added to the linear predictor of sample 1 before
  evaluating the family's variance function. Relevant for
  Poisson/negative-binomial models with log link where
  `offset1 = log(exposure)`. Default is `0`.

- offset2:

  Numeric scalar added to the linear predictor of sample 2; see
  `offset1`. Defaults to `offset1`.

## Value

For one-sided decision functions, returns a function with a single
argument. This function calculates in dependence of the outcome \\y_2\\
in sample 2 the critical value \\y\_{1,c}\\ for which the defined design
will change the decision from 0 to 1 (or vice versa, depending on the
decision function). Where the decision does not depend on the outcome
\\y_1\\ in sample 1, the critical value is `-Inf` or `Inf`, with the
sign chosen such that comparing any \\y_1\\ with it gives this constant
decision. For two-sided decision functions, returns a list with
components `lower_or_equal_than` and `higher_than`, containing the
critical value functions for the lower and upper one-sided decision
boundary components.

## Details

For a 2 sample design the specification of the priors, the sample sizes
and the decision function, \\D(y_1,y_2)\\, uniquely defines the decision
boundary

\$\$D_1(y_2) = \max\_{y_1}\\D(y_1,y_2) = 1\\,\$\$

which is the critical value of \\y\_{1,c}\\ conditional on the value of
\\y_2\\ whenever the decision \\D(y_1,y_2)\\ function changes its value
from 0 to 1 for a decision function with `lower.tail=TRUE` (otherwise
the definition is \\D_1(y_2) = \max\_{y_1}\\D(y_1,y_2) = 0\\\\). The
decision function may change at most at a single critical value for
given \\y\_{2}\\ as only one-sided decision functions are supported.
Here, \\y_2\\ is defined for binary and Poisson endpoints as the
sufficient statistic \\y_2 = \sum\_{i=1}^{n_2} y\_{2,i}\\ and for the
normal case as the mean \\\bar{y}\_2 = 1/n_2 \sum\_{i=1}^{n_2}
y\_{2,i}\\.

## Methods (by class)

- `decision2S_boundary(betaMix)`: Applies for binomial model with a
  mixture beta prior. The calculations use exact expressions. If the
  optional argument `eps` is defined, then an approximate method is used
  which limits the search for the decision boundary to the region of
  `1-eps` probability mass. This is useful for designs with large sample
  sizes where an exact approach is very costly to calculate.

- `decision2S_boundary(normMix)`: Applies for the normal model with
  known standard deviation \\\sigma\\ and normal mixture priors for the
  means. As a consequence from the assumption of a known standard
  deviation, the calculation discards sampling uncertainty of the second
  moment. The function has two extra arguments (with defaults): `eps`
  (\\10^{-6}\\) and `Ngrid` (10). The decision boundary is searched in
  the region of probability mass `1-eps`, respectively for \\y_1\\ and
  \\y_2\\. The continuous decision function is evaluated at a discrete
  grid, which is determined by a spacing with \\\delta_2 =
  \sigma_2/\sqrt{N\_{grid}}\\. Once the decision boundary is evaluated
  at the discrete steps, a spline is used to inter-polate the decision
  boundary at intermediate points. With the default adaptive scheme (see
  option `RBesT.decision2S_boundary` in
  [`RBesT`](https://opensource.nibr.com/RBesT/reference/RBesT-package.md))
  the boundary is evaluated at least once per standard error
  \\\sigma_2/\sqrt{n_2}\\ of the mean of sample 2 (using the reference
  scale \\\sigma_2\\ of prior 2 if `family` is given) wherever it is
  requested and refined further only where it bends, down to the spacing
  \\\delta_2\\. For single component priors with fixed \\\sigma\\ the
  boundary is instead an exact line. Operating characteristics and
  probability of success request the boundary in the regions which hold
  the probability mass `1-eps` of \\y_2\\. The decision is represented
  by a single critical value of \\y_1\\ for each \\y_2\\. If `family` is
  given, then the sampling standard deviation grows without bound for
  extreme outcomes (e.g.\\ response rates close to 0 or 1) such that the
  posterior reverts to the prior there and the decision can change a
  second time along \\y_1\\. This second change is ignored and results
  are inaccurate whenever sample 1 has relevant probability mass at such
  extreme outcomes, which is the case for small expected event counts.
  The normal approximation is questionable in these settings and the
  exact designs for the respective endpoint should be used instead. The
  operating characteristics and the probability of success issue a
  warning if the affected outcomes have a probability of more than
  roughly \\0.005\\. This probability is estimated on a coarse grid of
  outcomes and can differ from the actual error by a multiple.

- `decision2S_boundary(gammaMix)`: Applies for the Poisson model with a
  gamma mixture prior for the rate parameter. The function
  `decision2S_boundary` takes an extra argument `eps` (defaults to
  \\10^{-6}\\) which determines the region of probability mass `1-eps`
  where the boundary is searched for \\y_1\\ and \\y_2\\, respectively.

## See also

Other design2S:
[`decision2S()`](https://opensource.nibr.com/RBesT/reference/decision2S.md),
[`oc2S()`](https://opensource.nibr.com/RBesT/reference/oc2S.md),
[`pos2S()`](https://opensource.nibr.com/RBesT/reference/pos2S.md)

## Examples

``` r

# see ?decision2S for details of example
priorT <- mixnorm(c(1, 0, 0.001), sigma = 88, param = "mn")
priorP <- mixnorm(c(1, -49, 20), sigma = 88, param = "mn")
# the success criteria is for delta which are larger than some
# threshold value which is why we set lower.tail=FALSE
successCrit <- decision2S(c(0.95, 0.5), c(0, 50), FALSE)
# the futility criterion acts in the opposite direction
futilityCrit <- decision2S(c(0.90), c(40), TRUE)

# success criterion boundary
successBoundary <- decision2S_boundary(priorP, priorT, 10, 20, successCrit)
#> Using default prior 1 reference scale 88
#> Using default prior 2 reference scale 88

# futility criterion boundary
futilityBoundary <- decision2S_boundary(priorP, priorT, 10, 20, futilityCrit)
#> Using default prior 1 reference scale 88
#> Using default prior 2 reference scale 88

curve(successBoundary(x), -25:25 - 49, xlab = "y2", ylab = "critical y1")
curve(futilityBoundary(x), lty = 2, add = TRUE)


# hence, for mean in sample 2 of 10, the critical value for y1 is
y1c <- futilityBoundary(-10)

# around the critical value the decision for futility changes
futilityCrit(postmix(priorP, m = y1c + 1E-3, n = 10), postmix(priorT, m = -10, n = 20))
#> Using default prior reference scale 88
#> Using default prior reference scale 88
#> [1] 0
futilityCrit(postmix(priorP, m = y1c - 1E-3, n = 10), postmix(priorT, m = -10, n = 20))
#> Using default prior reference scale 88
#> Using default prior reference scale 88
#> [1] 1
```
