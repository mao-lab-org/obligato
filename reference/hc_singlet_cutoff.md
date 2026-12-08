# Estimate a high-confidence singlet cutoff

Fits a two-component logit-normal mixture to a score and returns the
score at which the posterior probability of the higher-score component
reaches the requested value.

## Usage

``` r
hc_singlet_cutoff(s, init_class, target_posterior = 0.01)
```

## Arguments

- s:

  Numeric scores in the unit interval.

- init_class:

  Initial component assignments coded as 1 and 2, with at least two
  observations in each component.

- target_posterior:

  Posterior probability used to define the cutoff.

## Value

A list containing `cutoff` and the fitted mixture `fit`.
