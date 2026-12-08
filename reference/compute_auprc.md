# Compute area under a precision-recall curve

Tied scores are evaluated as one threshold, making the result
independent of the input row order. The area is calculated by
trapezoidal integration.

## Usage

``` r
compute_auprc(truth, scores)
```

## Arguments

- truth:

  Logical or binary vector, where one denotes a doublet.

- scores:

  Numeric detection scores; larger values indicate doublets.

## Value

A list with `auprc` and a threshold-level `curve`.
