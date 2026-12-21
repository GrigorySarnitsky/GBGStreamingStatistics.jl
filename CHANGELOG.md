# Changelog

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
