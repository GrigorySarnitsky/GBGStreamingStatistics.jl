# Accumulators — the foundation (universal lower half): the mergeable-monoid accumulator interface.
# The concrete summaries and their KernelAbstractions + Atomix scatter kernels live in `Histograms`.
# Conceptual model and conventions: `docs/ARCHITECTURE.md` (rationale), `CLAUDE.md` (operational rules).

module Accumulators

import Base: merge!

export AbstractAccumulator, observe!, merge!, scale!


"""
    AbstractAccumulator

It is the supertype of every mergeable summary ``T(n\\mathbb{P}_n)`` of the [empirical measure](https://en.wikipedia.org/wiki/Empirical_measure)
``\\mathbb{P}_n`` of an observed stream ``X_1, X_2, \\dots``, which gives a set ``A`` the share of samples in it,
``\\mathbb{P}_n(A) = \\#\\{i : X_i \\in A\\}/n`` (``n`` the number of samples seen).

A summary is finite-dimensional — the ``n`` samples are never stored — mergeable and
scalable (a convex cone over the stream; see [`merge!`](@ref Base.merge!) and [`scale!`](@ref)), and
rich enough that every reported estimator is recoverable from it post hoc, with no second pass over the
data. The summary is accumulated online and is *estimand-agnostic*, independent of what is later
estimated; all smoothing (kernel, bandwidth) is applied post hoc. Concrete summaries ([`Histogram1D`](@ref GBGStreamingStatistics.Histograms.Histogram1D),
[`Histogram2D`](@ref GBGStreamingStatistics.Histograms.Histogram2D)) subtype this.
"""
abstract type AbstractAccumulator end


"""
    observe!(summary::AbstractAccumulator, batch; weight = 1) -> summary

Fold a `batch` of samples (a vector, or on a CPU summary a single sample) into `summary` in place, advancing the accumulated summary
``T(n\\mathbb{P}_n)`` of the empirical measure (see
[`AbstractAccumulator`](@ref GBGStreamingStatistics.Accumulators.AbstractAccumulator)). Accumulation
is estimand-agnostic: it knows nothing of which estimator will later be asked for, nor of the
bandwidth or smoothing kernel, so nothing is recomputed from the raw stream.

The binning is an atomic scatter-add: one [KernelAbstractions](https://github.com/JuliaGPU/KernelAbstractions.jl) + [Atomix](https://github.com/JuliaConcurrent/Atomix.jl) compute kernel — one work-item per
sample — accumulates per bin the count and the power-sums ``S_p`` of the samples' offsets from the bin center
that a [`Histogram1D`](@ref GBGStreamingStatistics.Histograms.Histogram1D) carries, directly into the
preallocated summary. The batch form runs identically on a CPU `Array` and any GPU backend, is
allocation-free up to the kernel launch, and accumulates *wider than the data* (in the element type of the
power-sums, `Float64` by default, never narrowed to the input element type).

# Weighted samples

With `weight` (``\\lambda``), which a `Histogram1D` accepts,
every sample of the batch adds ``\\lambda`` instead of 1 to its bin's count, and ``\\lambda`` times each power of its
offset to the power-sums: the result of accumulating the batch on its own and adding it by a
[`merge!`](@ref Base.merge!) of that weight. With ``\\lambda_i`` the weight of sample ``i``, the summary then
holds the weighted empirical measure, which gives a set ``A`` the share of the total weight that falls in it,

```math
\\mathbb{P}_\\lambda(A) = \\frac{\\sum_i \\lambda_i \\mathbf{1}\\{X_i \\in A\\}}{\\sum_i \\lambda_i} .
```

Use it when samples stand for unequal amounts of what is averaged over. For a time average over uneven
steps, weight each batch by the time it represents, `observe!(summary, values; weight = Δt)`; unweighted,
the average over-counts the periods sampled with short steps. Only the ratios of the weights matter: a
factor common to all of them, such as the unit of time, changes no estimate, bandwidth or standard error.

**The effective sample size.** The automatic bandwidths, the standard errors, and the ``n - 1`` of `var` and
`std` depend on the number of samples. For weighted samples they use

```math
n_{\\mathrm{eff}} = \\frac{\\bigl(\\sum_i \\lambda_i\\bigr)^2}{\\sum_i \\lambda_i^2} ,
```

which the summary keeps up to date and [`effective_sample_size`](@ref GBGStreamingStatistics.Histograms.effective_sample_size) returns. It is the number of equally
weighted samples whose average has the same variance, for independent values of common mean and variance
and weights that do not depend on them (Owen 2013), and it equals ``n`` for equal weights. Where the weights do
depend on the values, as when the time step shortens while ``X`` is large, the standard errors allow for it
bin by bin.

**Correlated samples: the standard error.** Take a density averaged over the duration ``t_{\\mathrm{obs}}`` of a
stationary process ``X(t)``, such as a trajectory. Correlation in time does not change the expected value of
the estimate, but it does change its variance, which for the kernel ``K_h`` is (Castellana & Leadbetter 1986)

```math
\\operatorname{Var}\\hat f_X(x) = \\frac{2}{t_{\\mathrm{obs}}} \\int_0^{t_{\\mathrm{obs}}} \\Bigl(1 - \\frac{s}{t_{\\mathrm{obs}}}\\Bigr)
\\operatorname{Cov}\\bigl[K_h(x - X(0)), K_h(x - X(s))\\bigr]\\,\\mathrm{d}s .
```

The standard errors of this package assume independent samples and do not contain this integral. There are two
ways to account for it:

- *By the correlation time.* For ``t_{\\mathrm{obs}} \\gg \\tau_{\\mathrm{int}}`` the variance is that of
  ``t_{\\mathrm{obs}}/(2\\tau_{\\mathrm{int}})`` independent samples, and of as many from each trajectory when there are
  several independent ones, where ``\\tau_{\\mathrm{int}}`` is the integral over ``s > 0`` of the autocorrelation of the
  quantity averaged (Sokal 1997): ``K_h(x - X(t))`` for the density at ``x``, not ``X(t)`` itself, which is the
  one for the mean. With `n_independent` that number, multiply the standard error by
  `sqrt(effective_sample_size(summary) / n_independent)`. Where the covariance is nowhere negative this errs on
  the cautious side, since it leaves out the factor ``1 - s/t_{\\mathrm{obs}}``.
- *By batch means.* Keep one summary per block of time, all of equal length, and read the density off each at
  the same `h`. The standard deviation of these values over the square root of their number estimates the
  standard error of their average (Flegal & Jones 2010). The blocks must be long compared with the
  correlation time, and both their length and their number must grow with the run for the estimate to converge.

**Correlated samples: the bandwidth.** The automatic bandwidth needs no correction in a long stationary sequence
whose correlation dies out fast enough: the best one for ``n`` independent samples is then also the best for ``n``
correlated ones, to leading order in ``n`` (Hall, Lahiri & Truong 1995). The result is for a growing number of
samples a fixed step apart; it does not cover ever finer steps over a fixed duration.

# Arguments

- `summary` — the summary that receives the samples, updated in place.
- `batch` — the samples, on the same backend as `summary`.
- `weight` — the nonnegative weight of every sample in the batch, one number per call (default `1`); a
  weight other than `1` needs floating-point counts (`count_type = Float64`).

# References

- D. W. Scott (2015), [*Multivariate Density Estimation*](https://doi.org/10.1002/9781118575574), 2nd ed.
- M. D. Cattaneo et al. (2024), [*On binscatter*](https://doi.org/10.1257/aer.20221576) (the local-moment construction, WARPing — weighted averaging of rounded points).
- A. B. Owen (2013), [*Monte Carlo Theory, Methods and Examples*](https://artowen.su.domains/mc/) (no DOI), ch. 9.
- J. V. Castellana & M. R. Leadbetter (1986), [*On smoothed probability density estimation for stationary processes*](https://doi.org/10.1016/0304-4149%2886%2990095-5).
- A. Sokal (1997), [*Monte Carlo Methods in Statistical Mechanics: Foundations and New Algorithms*](https://doi.org/10.1007/978-1-4899-0319-8_6).
- J. M. Flegal & G. L. Jones (2010), [*Batch means and spectral variance estimators in Markov chain Monte Carlo*](https://doi.org/10.1214/09-AOS735).
- P. Hall, S. N. Lahiri & Y. K. Truong (1995), [*On bandwidth choice for density estimation with dependent data*](https://doi.org/10.1214/aos/1034713655).
"""
function observe! end


"""
    merge!(into::AbstractAccumulator, from::AbstractAccumulator; weight = 1) -> into

Combine two summaries into `into`, forming the summary of the concatenated stream — the monoid
operation that makes accumulation additive. For disjoint sample blocks ``\\mathcal{A}`` and ``\\mathcal{B}``,
``T(\\mathcal{A} \\uplus \\mathcal{B}) = T(\\mathcal{A}) \\oplus T(\\mathcal{B})``: accumulation ``T``, which maps a block to
its summary, is a *monoid homomorphism* from sample blocks (under disjoint union ``\\uplus``) to summaries
(under `merge!`, the circled plus), on the unnormalized counts and power-sums — the normalized empirical
measure ``\\mathbb{P}_n`` would reweight, not add. Because compatible summaries share the same binning
(hence the same bin centers), their counts and power-sums simply add elementwise, so `merge!` is exact
and trivially parallel — this is what makes multi-device reduction and time-chunk stitching free.

**The weighted form is the cone.** `merge!(into, from; weight)`, the multiplier `weight` written ``\\lambda``, forms
``\\texttt{into} \\mathrel{+}= \\lambda \\cdot \\texttt{from}``; the default ``\\lambda = 1``
is the plain monoid addition above. Because the unnormalized summary is also scalable
([`scale!`](@ref GBGStreamingStatistics.Accumulators.scale!)), the summaries form a *convex cone*
(closed under nonnegative linear combinations of their counts and power-sums), and the weighted merge realizes the hyperstatistical
parameter-mixture density (superstatistics; Beck & Cohen 2003)

```math
f_X(x) = \\int \\pi(\\theta) f_\\theta(x)\\,\\mathrm{d}\\theta \\approx \\sum_k \\pi_k f_{\\theta_k}(x),
\\qquad \\pi_k = \\pi(\\theta_k) (\\theta_{k+1} - \\theta_k),
```

a superposition, over a slowly varying parameter ``\\theta`` with mixing law ``\\pi(\\theta)``, of the densities of
the samples drawn at each fixed parameter value: keep one summary
``T_k`` per value ``\\theta_k``, then, after the runs, choose ``\\pi(\\theta)`` and
assemble ``\\sum_k (\\pi_k / n(T_k)) T_k`` by weighted `merge!` (the total count ``n(T_k) = \\texttt{sum(T\\_k.counts)}`` normalizes
each component to a probability measure; the conditional and transition estimators, read off a
[`Histogram2D`](@ref GBGStreamingStatistics.Histograms.Histogram2D), then weight each component by its
mass near the conditioning value, being ratios of linear functionals). This is post hoc, like the
bandwidth. The
[`effective_sample_size`](@ref GBGStreamingStatistics.Histograms.effective_sample_size) of a [`Histogram1D`](@ref GBGStreamingStatistics.Histograms.Histogram1D)
stays right; a `Histogram2D` has none yet: its standard errors and local bandwidth read the total as ``n``. A weighted merge (``\\lambda \\ne 1``) requires `into` to have floating-point counts
(built with `count_type = Float64`), as does merging a floating-point `Histogram1D`.

Being intrinsically a finite-sample operation, `merge!` has no population estimand of its own; its
specification is the monoid (and, weighted, the cone) law, tested as *accumulate-then-merge equals
accumulate-together*. Extends `Base.merge!`.

# Arguments

- `into` — the summary that receives the merge, updated in place.
- `from` — the summary folded into `into`; both share one binning (range, bin count, power-sum order), and `from`
  is left unchanged.
- `weight` — the nonnegative weight of `from` in the conic combination (default `1`, the plain monoid
  addition); a weight other than `1` needs floating-point counts in `into`.
"""
merge!(into::AbstractAccumulator, from::AbstractAccumulator; weight = 1) =
  error("merge! is not implemented for $(typeof(into))")


"""
    scale!(summary::AbstractAccumulator, weight) -> summary

Reweight `summary` in place by a nonnegative multiplier `weight`, written ``\\lambda`` — multiply every count and power-sum by it,
giving the summary of the reweighted counting measure ``\\lambda \\cdot n\\mathbb{P}_n`` of the samples
seen. Twice the weight is not twice the
samples: scaling a [`Histogram1D`](@ref GBGStreamingStatistics.Histograms.Histogram1D) changes no estimate, bandwidth or standard error; a
[`Histogram2D`](@ref GBGStreamingStatistics.Histograms.Histogram2D)'s errors and bandwidth change. With
[`merge!`](@ref Base.merge!) this makes the unnormalized summaries a convex cone, not merely a monoid: `scale!` is the scalar action, `merge!`
the addition.

It has two uses:

- **Exponential forgetting** of a non-stationary stream: `scale!(summary, λ)` with
  ``0 < \\lambda < 1`` before folding in the next block down-weights the past geometrically (a
  total weight of ``1/(1-\\lambda)`` equal blocks).
- **Hyperstatistics** uses it as the scalar building block of the
  parameter-mixture density assembled by weighted `merge!` (the estimand and recipe are documented there;
  Beck & Cohen 2003).

It requires floating-point counts (`count_type = Float64`; the default `UInt64` counts cannot hold a
fractional count ``\\lambda n``) and throws an `ArgumentError` otherwise. The value ``\\lambda = 1``
is the identity. Like `merge!`, it is an intrinsically finite-sample operation with no population estimand,
specified by the cone laws (scaling by ``\\lambda`` then by ``\\lambda'`` equals scaling by
``\\lambda\\lambda'``; `scale!` distributes over `merge!`).
"""
function scale! end

end # module Accumulators
