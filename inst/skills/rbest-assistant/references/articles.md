# Package Articles and Demos

Worked examples that ship with RBesT, with the reasoning behind each step.
Name the matching one when the user wants a full example or the rationale,
and read it before improvising on a topic that the reference files only
touch on.

The articles are at `https://opensource.nibr.com/RBesT/articles/<name>.html`,
next to the function reference. Only `introduction` is installed with the
package (`vignette("introduction", package = "RBesT")`); the others are on
the website only.

| Article | Works through |
|---|---|
| `introduction` | Binary endpoint end to end: MAP prior, mixture fit, ESS, robustification, operating characteristics, final analysis |
| `introduction_normal` | The same for a normal endpoint with known σ, with dual decision criteria and unequal allocation |
| `PoS_interim` | Probability of success at an interim analysis |
| `PoS_codata` | PoS with co-data for time-to-event (log-HR): MAP vs MAC, differential discounting, success of two trials |
| `variances_MAP` | MAP prior for a variance / sampling standard deviation |
| `negbin_interim_futility` | Negative-binomial recurrent events: futility interim, calibrating the threshold, conditional and predictive power |
| `customizing_plots` | Restyling RBesT plots with `bayesplot`/`ggplot2`, own design plots |
| `rbest-assistant` | Installing and using this skill |

Demos, installed with the package (`demo(package = "RBesT")`). Read the
script before running it: `system.file("demo", "<name>.R", package = "RBesT")`
gives its path:

| Demo | Shows |
|---|---|
| `oc2S-tte` | Time-to-event with historical controls: MAP prior for the control event rate and simulated operating characteristics. Experimental in this skill — see [design](./design.md) |
| `oc2S_interim` | Two-stage design with an interim |
| `robustMAP` | The results of Schmidli et al., 2014 |

The source of the `introduction` vignette is installed too:
`system.file("doc", "introduction.Rmd", package = "RBesT")`. The sources of
the other articles are only in the RBesT source repository
(`vignettes/articles/`), which is usually not at hand.
