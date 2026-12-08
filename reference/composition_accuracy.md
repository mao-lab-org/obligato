# Evaluate exact unordered-pair composition accuracy

Missing predictions are counted as incorrect. Balanced accuracy gives
each observed true pair equal weight, irrespective of its number of
cells.

## Usage

``` r
composition_accuracy(pred_A, pred_B, true_A, true_B, lineage = NULL)
```

## Arguments

- pred_A, pred_B:

  Predicted constituent labels.

- true_A, true_B:

  Ground-truth constituent labels.

- lineage:

  Optional stratum label with one value per doublet.

## Value

A list containing per-cell correctness, overall and pair-balanced
accuracy, sample size, and optional stratum accuracies.
