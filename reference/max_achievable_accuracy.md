# Calculate the maximum accuracy permitted by a grouping

The `"vocabulary"` definition asks whether both true types occur in the
decoded group vocabulary. The `"constituent"` definition additionally
requires the two observed constituents to occupy different groups that
decode to the true unordered pair.

## Usage

``` r
max_achievable_accuracy(
  true_A,
  true_B,
  decode,
  group_A = NULL,
  group_B = NULL,
  lineage = NULL,
  definition = c("vocabulary", "constituent")
)
```

## Arguments

- true_A, true_B:

  Ground-truth constituent labels.

- decode:

  Named character vector mapping group identifiers to cell types.

- group_A, group_B:

  Group identifiers for the two constituents; required for
  `definition = "constituent"`.

- lineage:

  Optional stratum label.

- definition:

  Ceiling definition to calculate.

## Value

A list containing the ceiling, definition, denominator, and optional
stratum-specific ceilings.
