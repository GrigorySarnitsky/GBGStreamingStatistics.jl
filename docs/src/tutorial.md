# Getting started

This tour shows the intended workflow: samples in, statistics out. The architectural spine is

> empirical measure → mergeable summary → post-hoc-smoothed estimator,

and the API follows it directly.

!!! note "Status"
    Everything in this tour is implemented and runnable today, single-node on CPU or GPU. The
    Kramers–Moyal estimators of an SDE's drift and diffusion were built and tested, then archived and
    can be restored; the higher Kramers–Moyal coefficients and the Pawula / Markov diagnostics are
    planned. See the [Architecture](architecture.md) for the design and roadmap.

## The workflow

**1. Allocate a summary.** A [`Histogram1D`](@ref) is a finely binned empirical measure of a scalar
variate ``X`` — the summary every estimator reads. It is fixed-size and lives for the whole run.

```julia
using GBGStreamingStatistics

# a fixed range and bin count: the summary never grows with the stream
summary = Histogram1D(-5.0, 5.0, 1000)
```

To accumulate on a GPU, name the array family first; the summary is then allocated on the device and
[`observe!`](@ref) reads device data where it lies, a whole field array included:

```julia
using AMDGPU   # or CUDA, with CuArray

summary = Histogram1D(ROCArray, -5.0, 5.0, 1000)
observe!(summary, field)   # field a ROCArray; a host summary given it is refused
```

**2. Observe the stream.** Each batch is folded in once with `observe!` and discarded —
the samples are never stored. Accumulation is *estimand-agnostic*: it commits to no estimand, bandwidth,
or kernel.

```julia
# the consumer (the calling code) produces the batches; the package never holds them
for batch in stream
    observe!(summary, batch)
end
```

Where the steps between batches are uneven, weight each by the time it represents (with `count_type = Float64`):

```julia
observe!(summary, batch; weight = Δt)
```

Summaries from independent chunks or devices combine with [`merge!`](@ref) — the monoid
operation that makes parallel accumulation free:

```julia
merge!(summary, other_summary)
```

**3. Estimate, post hoc.** Every reported quantity is a smoothing functional of the one stored
summary — computed after accumulation, at any bandwidth, for any estimand, with no second pass:

```julia
# the normal-reference bandwidth, from the standard deviation of X in the summary
bw = bandwidth(summary)
fX = density(summary, 0.0; h = bw)   # the marginal density estimate f̂_X(0)
```

**4. Form the two-time statistics.** For conditional and transition densities, the consumer forms
lag-labelled pairs ``\bigl(X(t), Y(t+\tau)\bigr)`` of a value and a response one lag later (for a
transition density, the same variate) and bins them with [`observe_pairs!`](@ref) into a
[`Histogram2D`](@ref); keeping the earlier samples and choosing the lags is up to the consumer. Every
estimand is read off the one joint summary:

```julia
# lag labels the summary with the pair lag τ (a record, not a bandwidth)
joint = Histogram2D(-5.0, 5.0, 300, -5.0, 5.0, 300; lag = 1)
for (x_past, y_now) in pairs    # the consumer forms the lagged pairs at lag τ
    observe_pairs!(joint, x_past, y_now)
end

m  = conditional_mean(joint, 0.0; h = 0.3)                     # 𝔼[Y | X = 0]
s2 = conditional_variance(joint, 0.0; h = 0.3)                 # Var(Y | X = 0)
# the conditioning value x = 0.5 precedes y = 0; h_x, h_y are the bandwidths in x, y
pτ = transition_density(joint, 0.5, 0.0; h_x = 0.3, h_y = 0.2)   # p_τ(0 | 0.5)
```

## Where to go next

- The [Architecture](architecture.md) explains *why* this split (estimand-agnostic accumulation,
  post-hoc smoothing) is the load-bearing decision.
- The [API reference](api.md) documents every estimand — the population quantity before the estimator.
