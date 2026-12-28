# Changelog

## 0.3.1 — 2026-12-28

Documentation and tests only; the code is that of 0.3.0. The Architecture page cites the published work behind
the weighted standard errors and local bandwidth, says which steps are this package's own, and states how
accurate they are: at wide bandwidths the standard errors come out too large, and at 10,000 pairs the local
bandwidth too wide. New tests compare both with exact answers.

## 0.3.0 — 2026-12-28

`observe_pairs!` takes a `weight` on a `Histogram2D` built with `count_type = Float64`, and
`effective_sample_size` accepts a `Histogram2D`. The standard errors of the conditional estimators and the local
bandwidth now read the per-cell squared weights, where they read the total count before.

Breaking, for a Float-count `Histogram2D`: it has a new field, `squared_weights`; after `scale!` or a weighted
`merge!` its standard errors and local bandwidth differ from 0.2.0, which took the total weight for the sample
size; and a file written by 0.2 or earlier reads its squared weights as unknown, so its standard errors are
`NaN` and `bandwidth` throws, while the estimates at a given bandwidth are unaffected. An integer-count
`Histogram2D` now refuses to `merge!` a Float-count one. Results of integer-count summaries are unchanged.

## 0.2.0 — 2026-12-27

`observe!` takes a `weight` on a `Histogram1D` built with `count_type = Float64`, for averages over uneven
steps, and the new `effective_sample_size` returns the number of equally weighted samples the weighted
ones are worth. The automatic bandwidths, the corrected `var` and `std` and the standard errors now read
that number and the per-bin squared weights, where they read the total count before.

Breaking, for a Float-count `Histogram1D`: it has a new field, `squared_weights`; after `scale!` or a
weighted `merge!` its default bandwidth, standard errors and corrected variance differ from 0.1.2, which
took the total weight for the sample size; and a file written by 0.1 reads its squared weights as unknown,
so those same readouts are `NaN` and `bandwidth` throws, while the mean and a density at a given bandwidth
are unaffected. An integer-count summary now refuses to `merge!` a Float-count one. Results of
integer-count summaries are unchanged. `Histogram2D` does not yet track squared weights.

Fixed: `bandwidth` with `rule = :sj` or `:plugin` works on a GPU summary, and a total below 2 gives the
intended error. The standard errors' docstrings state that they assume independent samples, and `observe!`
says what to do for correlated ones.

## 0.1.2 — 2026-12-21

The `Histogram1D` and `Histogram2D` constructors, the short form and the array-family form, now return a
summary whose type the compiler infers, with or without `accumulator_type` and `count_type`, so the
readouts of a summary built in the caller's code are inferred too; their signatures, defaults and values
are unchanged. The inference test now covers every exported constructor.

## 0.1.1 — 2026-12-21

`density`, `density_standard_error` and `density_with_standard_error` now return a type the compiler
infers, in every form and option, so code that uses their result is compiled rather than dispatched at
run time; their values are unchanged. A new test checks the inference of every exported readout. The
README describes the package as released: it no longer lists the archived Kramers–Moyal estimators,
and it names the expectations, pushforward densities, standard errors and bandwidth selectors.

## 0.1.0 — 2026-10-22

The first release. A stream of samples is folded, once and never stored, into a fixed-size, mergeable
summary — the binned empirical measure `Histogram1D` or the joint `Histogram2D`, accumulated by one
atomic scatter on the CPU or a GPU — and every estimate is read off that summary afterwards: the
marginal density, the conditional mean, variance and expectation, the conditional and transition
densities, expectations and pushforward densities, and the bandwidth selectors, each estimator with its
standard error. Summaries merge, scale and persist to HDF5.
