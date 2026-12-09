# Setting Up a Prior: Robustification, ESS, Combination, Elicitation

Use when a prior already exists — MAP-derived or hand-specified — and the task is
to characterize it, protect it, combine it, or build it from elicited summaries.

## Robustification

`robustify(priormix, weight, mean, n = 1, ...)` mixes in a vague component to
protect against prior-data conflict: under conflict the trial data strongly
downweight the MAP component. The `weight` is the prior probability given to
the vague component and is a substantive modelling choice, never one to pick
silently.

**How to settle the weight.** Ask one question — how relevant are the
historical data for the new trial? — with two answers, each with one fixed
value to offer. The range may be quoted, and the user may name another value:

| Relevance | Offer | Usual range | Typical situation |
|---|---|---|---|
| Strong | 20% | 10–20% | Same disease, similar population and study design; consistent historical results |
| Moderate | 50% | 30–50% | A different population (adult to pediatric, say), or a similar but not the same disease (rare diseases, say) |

**How many to evaluate.** Suggest at most three priors side by side: the MAP
prior without robustification, and no more than two robust weights — a low
to medium one and a high one (20% and 50%, unless the user chose others). Do
not propose longer lists of weights.

The second consideration is how much influence the prior should have on this
analysis. An early-phase trial is the sponsor's own risk; for a confirmatory
trial the weight is to be discussed with the health authority. Other weights
are for the user to bring up, not for you to offer.

The weight is the *prior* probability of the vague component; the trial data
re-weight the components. `1 - weight` is therefore **not** the amount
borrowed, which depends on the trial data; the operating characteristics show
it. A higher weight lowers the prior ESS; show that with the weight grid
below once the weight is chosen, not as a way to choose it.

A sensitivity analysis over further weights — moving from the pre-specified
value towards 1 (no borrowing) to find the tipping point at which the
conclusion changes — is done only when the user asks for it; see
[analysis](./analysis.md).

Set `mean` explicitly; `robustify` tells you when it falls back on a default
(`1/2` for beta mixtures, the prior mean for gamma and normal ones):

- **Binary, control arm**: `mean = 0.5`, which makes the vague component the
  uniform `Beta(1, 1)`. Not a question to the user.
- **Normal, control arm**: propose a value near the centre of the MAP prior,
  or a clinically neutral value, for the user to confirm, and pass `sigma`.
- **One-sample test against a fixed value**: that null value.

The vague component must be weakly informative, not flat: about one
observation's worth of information (the default `n = 1`, a unit-information
prior), with its mean chosen explicitly. A normal component with a very large
variance gives practically **no** robustification — the data favour it over the informative
part only under extreme conflict, far too late (Lindley's paradox). Do not widen it "to be safe".

```r
library(RBesT)
map_bin <- mixbeta(c(0.7, 18, 133), c(0.3, 3.5, 15))
rob <- robustify(map_bin, weight = 0.2, mean = 0.5)
print(rob)
```

The beta method uses `n + 1` rather than `n` as the robust component's sample
size, so the default robust part is the uniform `Beta(1, 1)` instead of the
strictly unit-information `Beta(1/2, 1/2)`.

The same for a normal endpoint with known σ, through to the posterior:

```r
sigma_crohn <- 88
map_norm <- mixnorm(c(0.6, -50, 12), c(0.4, -48, 30), sigma = sigma_crohn) # stands in for a MAP prior
rob_norm <- robustify(map_norm, weight = 0.2, mean = -50, sigma = sigma_crohn)
print(rob_norm) # the robust component has standard deviation sigma: one observation
ess(rob_norm, sigma = sigma_crohn)

post_norm <- postmix(rob_norm, m = -42, n = 20) # standard error from sigma(rob_norm)
summary(post_norm)
```

## Record the prior

A prior meant for a trial is pre-specified: write it to a file and continue
with the mixture read back from that file — for the design evaluation as
much as for the final analysis. `digits` makes the precision an explicit
choice; the rounded, restored object *is* the trial prior. Store the MAP
prior and the robust MAP prior. Ask before writing into the user's project,
and where to.

```r
prior_file <- tempfile(fileext = ".json") # in a project: the trial's controlled location
write_mix_json(rob, prior_file, digits = 3, pretty = TRUE)
trial_prior <- read_mix_json(prior_file) # this restored object is the prior of the trial
print(trial_prior)
```

## Effective sample size

The ESS measures how informative a prior is. It is **not** a number of patients
to subtract from, or add to, a sample size or power calculation: what the prior
contributes depends on the control data the trial observes — see
[borrowing-design](./borrowing-design.md).

`ess(mix, method = c("elir", "moment", "morita"))` — `elir` is the default and
the recommended choice. `moment` is conservative; `morita` can be optimistic for
mixtures with many components. Quote the method whenever you quote a number.

```r
library(dplyr)
library(purrr)

tibble(method = c("elir", "moment", "morita")) |>
  mutate(ess = map_dbl(method, \(m) ess(map_bin, method = m)))
ess(rob) # robustification always costs ESS
```

A robustification weight grid makes the trade-off concrete:

```r
tibble(weight = c(0, 0.2, 0.5)) |>
  mutate(ess = map_dbl(weight, \(w) ess(robustify(map_bin, weight = w, mean = 0.5))))
```

To keep the robust priors themselves, fill a named list in a loop. `plot()`
takes one mixture, so several are overlaid by evaluating `dmix()` on a grid:

```r
library(ggplot2)

priors <- list(MAP = map_bin)
for (w in c(0.2, 0.5)) {
  priors[[paste("robust, weight", w)]] <- robustify(map_bin, weight = w, mean = 0.5)
}

## one row per prior: mean and sd from summary(), quantiles from qmix()
tibble(prior = names(priors)) |>
  mutate(
    ess = map_dbl(prior, \(name) ess(priors[[name]])),
    mean = map_dbl(prior, \(name) summary(priors[[name]])[["mean"]]),
    q2.5 = map_dbl(prior, \(name) qmix(priors[[name]], 0.025)),
    q97.5 = map_dbl(prior, \(name) qmix(priors[[name]], 0.975))
  )

theta <- seq(0, 0.6, length.out = 301)
densities <- list()
for (prior in names(priors)) {
  densities[[prior]] <- tibble(theta, density = dmix(priors[[prior]], theta))
}

bind_rows(densities, .id = "prior") |>
  ggplot(aes(theta, density, colour = prior)) +
  geom_line()
```

### ESS on a link scale

Normal mixtures get a `family` argument, so the ESS of a mixture living on a
transformed scale is evaluated in the exponential family it actually belongs to.
This is what you want for a logit-scale prior destined for a brms model:

```r
map_logit <- mixnorm(c(1, logit(0.25), 0.4), sigma = 2)
ess(map_logit, family = binomial)
```

For normal mixtures on their own scale, `sigma` is taken from the mixture; pass
`sigma = ` explicitly when the mixture carries none:

```r
map_rate <- mixnorm(c(1, log(1.8), 0.15), sigma = 1.58)
ess(map_rate, sigma = 1.58)
```

## Combining mixtures

`mixcombine(..., weight, rescale = TRUE)` takes mixtures of the same class:

```r
inf <- mixbeta(c(1, 18, 133))
vague <- mixbeta(c(1, 1, 1))
mixcombine(inf, vague, weight = c(0.8, 0.2))
```

`robustify` is exactly this call with a canonical vague component.

## Building a prior from elicited summaries

Constructors accept alternative parametrizations rather than requiring natural
parameters:

```r
mixbeta(c(1, 0.25, 0.1), param = "ms") # mean and standard deviation
mixbeta(c(1, 0.25, 30), param = "mn") # mean and number of observations
mixnorm(c(1, -50, 20), param = "mn", sigma = 88) # n via s = sigma/sqrt(n)
```

The standalone converters return the natural parameters:

```r
ms2beta(m = 0.25, s = 0.1)
mn2beta(m = 0.25, n = 30)
ms2gamma(m = 1.8, s = 0.4)
mn2gamma(m = 1.8, n = 20, likelihood = "poisson")
```

`msr2mvnorm` does the same for multivariate normals from means, SDs and
correlations.

## Reference scale

Normal mixtures carry a reference σ, and most downstream functions need it:

```r
sigma(map_rate)
sigma(map_rate) <- 1.6
```

A mixture derived from a `gMAP` fit inherits σ only when the fit could estimate
it — for gaussian models that means `weights` was supplied. Otherwise set it by
hand, as above, before any `postmix`, `oc*` or `pos*` call.

## Sanity checks

1. Does `plot(mix)$mix` overlay the sample well? (For `mixfit`/`automixfit` output.)
2. Is the ESS plausible against the number of historical patients and the
   heterogeneity between the studies?
3. Does the robust component sit at the null, and is its weight defensible?

## Next steps

[analysis](./analysis.md) to use the prior on data, [design](./design.md) for
operating characteristics, [borrowing-design](./borrowing-design.md) for the
designs and design priors to consider when the prior goes into a planned trial, [interop](./interop.md) to hand it to brms.
