# Expectations — §4.B: the power-sum quadrature readouts, and the recovered marginal moments they
# generalize. A smooth functional of X read straight off the stored power-sums, with no kernel and no
# query point: the recovered moments `mean` / `var` / `std` / `central_moment` (the g = x^p case), the
# expectation 𝔼[g(X)] of a general smooth g, its sampling standard error, and the pushforward density of
# Z = g(X) (`docs/ARCHITECTURE.md` §4.B). All route through the one shared contraction atom `_quadrature`
# — the moments supplying closed-form (binomial) coefficients, the general `expectation` a local
# degree-`order` polynomial interpolant of g (dependency-free; exact on the monomials, so it reduces to
# the shift formula). Pure host-side numerics over the recovered summary.

module Expectations

import Statistics: mean, var, std

using LinearAlgebra: inv, mul!

using ..Histograms: Histogram1D, _bincenter, _order, _host, effective_sample_size
using ..Kernels: gaussian_kernel


export mean, var, std, central_moment,
       expectation, expectation_standard_error, expectation_with_standard_error,
       pushforward_density, pushforward_density_standard_error, pushforward_density_with_standard_error


# --- Power-sum quadrature: the shared atom for every global (non-local) readout ---
# 𝔼[g(X)] = (1/n) Σ_j Σ_{p=0}^{order} a_p(c_j) S_p^(j), with S_0^(j) = n_j and a_p(c_j) the local
# coefficients of the test function's degree-≤order polynomial model about the bin center c_j (a[1] the
# constant, weighting the count; a[p+1] multiplying (x−c_j)^p). `coeffs!(a, c_j)` fills the reused
# length-(order+1) buffer; it is called only on non-empty bins, so g is never probed off the data. The
# recovered moments are the g = x^p / (x−X̄)^p case (closed-form binomial coefficients — the shift
# formula); the general `expectation` supplies interpolation coefficients for a general smooth g. Reads
# the summary to the host first (`_host`: no copy for CPU arrays). Returns 𝔼[g] (NaN for an empty summary).
function _quadrature(summary::Histogram1D, coeffs!)
  order = _order(summary)
  counts = _host(summary.counts)
  S = _host(summary.powersums)
  a = zeros(Float64, order + 1)          # reused per-bin coefficient buffer (a[p+1] ↔ (x−c_j)^p)
  n = 0.0
  acc = 0.0
  @inbounds for j in eachindex(counts)
    n_j = counts[j]
    iszero(n_j) && continue
    n += n_j
    coeffs!(a, _bincenter(summary, j))
    acc += a[1] * n_j                 # p = 0 term: S_0^(j) = n_j
    for p in 1:order
      acc += a[p + 1] * S[p, j]
    end
  end
  return iszero(n) ? NaN : acc / n
end


# The same quadrature with every sample weighted by its squared weight, normalized by their sum — what a
# standard error averages (Owen 2013, eq. 9.9). The power-sums carry the weights to the first power, so a
# sample's λ_i² is read as λ_i times its bin's mean weight Q_j/n_j (Q_j the bin's squared weights): exact when
# the weights are equal within a bin, and otherwise off only by their variation across one bin width.
function _squared_weight_quadrature(summary::Histogram1D, coeffs!)
  order = _order(summary)
  counts = _host(summary.counts)
  S = _host(summary.powersums)
  Q = _host(summary.squared_weights)
  a = zeros(Float64, order + 1)
  total = 0.0
  acc = 0.0
  @inbounds for j in eachindex(counts)
    n_j = counts[j]
    iszero(n_j) && continue
    total += Q[j]
    coeffs!(a, _bincenter(summary, j))
    bin = a[1] * n_j
    for p in 1:order
      bin += a[p + 1] * S[p, j]
    end
    acc += bin * Q[j] / n_j
  end
  return iszero(total) ? NaN : acc / total
end


# Local coefficients of the raw monomial x^p about c_j:
# (c_j + (x − c_j))^p = Σ_k binom(p,k) c_j^{p−k} (x − c_j)^k, so a[k+1] = binom(p,k) c_j^{p−k} for k ≤ p
# (0 above). The g = x^p instance of the quadrature.
function _monomial_coeffs!(a, c_j, p, order)
  fill!(a, 0.0)
  @inbounds for k in 0:min(p, order)
    a[k + 1] = binomial(p, k) * c_j^(p - k)
  end
  return a
end


# Local coefficients of the central monomial (x−X̄)^p (X̄ the argument `mu`) about c_j:
# (c_j − X̄ + (x − c_j))^p, so a[k+1] = binom(p,k)(c_j − X̄)^{p−k}. The g = (x−X̄)^p instance (the shift
# formula for central moments).
function _central_coeffs!(a, c_j, mu, p, order)
  fill!(a, 0.0)
  d = c_j - mu
  @inbounds for k in 0:min(p, order)
    a[k + 1] = binomial(p, k) * d^(p - k)
  end
  return a
end


_sample_mean(summary::Histogram1D) =
  (order = _order(summary); _quadrature(summary, (a, c_j) -> _monomial_coeffs!(a, c_j, 1, order)))

function _sample_central_moment(summary::Histogram1D, p::Integer)
  2 ≤ p ≤ _order(summary) ||
    throw(ArgumentError("central-moment order p must satisfy 2 ≤ p ≤ $(_order(summary)) (got $p)"))
  mu = _sample_mean(summary)
  isnan(mu) && return oftype(mu, NaN)
  order = _order(summary)
  return _quadrature(summary, (a, c_j) -> _central_coeffs!(a, c_j, mu, p, order))
end

_sample_variance(summary::Histogram1D) = _sample_central_moment(summary, 2)
_sample_std(summary::Histogram1D) = sqrt(_sample_variance(summary))


"""
    mean(summary::Histogram1D)

**Estimand.** The estimand is the population mean ``\\mathbb{E}[X]``.

**Estimator.** The estimator is the sample mean ``\\bar X = \\frac{1}{n} \\sum_i X_i``, recovered exactly,
not smoothed, from the per-bin counts and first power-sums by the shift formula, which binomially re-expands
each bin's powers about its center (the power-sums use
the actual ``X_i``, not the bin center; the ``g = x`` case of [`expectation`](@ref
GBGStreamingStatistics.Expectations.expectation)). It extends `Statistics.mean`, and an empty summary gives `NaN`.
"""
mean(summary::Histogram1D) = _sample_mean(summary)


"""
    var(summary::Histogram1D; corrected = true)

**Estimand.** The estimand is the population variance ``\\operatorname{Var}(X) = \\mathbb{E}\\bigl[(X - \\mathbb{E}[X])^2\\bigr]``.

**Estimator.** The estimator is the recovered variance, ``\\bar X`` the recovered mean: with `corrected = false` it is the order-2 central
moment ``\\hat\\sigma_X^2 = \\hat\\mu_2 = \\frac{1}{n} \\sum_i (X_i - \\bar X)^2``, the ``\\hat\\sigma_X`` that
[`bandwidth`](@ref GBGStreamingStatistics.Bandwidth.bandwidth) uses; with the default `corrected = true`
it is the unbiased ``n\\hat\\sigma_X^2/(n-1)`` (`NaN` for ``n \\le 1``) (weighted samples: their
[`effective_sample_size`](@ref GBGStreamingStatistics.Histograms.effective_sample_size)). It extends `Statistics.var`.

# Arguments

- `summary` — the [`Histogram1D`](@ref GBGStreamingStatistics.Histograms.Histogram1D) of ``X``.
- `corrected` — `true` (the default) for the unbiased ``1/(n-1)`` normalization, `false` for ``1/n``.
"""
function var(summary::Histogram1D; corrected::Bool = true)
  m2 = _sample_variance(summary)
  corrected || return m2
  n = effective_sample_size(summary)
  return n > 1 + 1e-8 ? m2 * n / (n - 1) : oftype(m2, NaN)   # a single weighted sample gives 1 only to round-off
end


"""
    std(summary::Histogram1D; corrected = true)

**Estimand.** The estimand is the population standard deviation ``\\sigma_X = \\sqrt{\\operatorname{Var}(X)}``.

**Estimator.** The estimator is the square root of `var`: ``\\hat\\sigma_X = \\sqrt{\\hat\\mu_2}`` with `corrected = false`,
``\\hat\\sigma_X \\sqrt{n/(n-1)}`` with the default `corrected = true`. It extends `Statistics.std`.

# Arguments

- `summary` — the [`Histogram1D`](@ref GBGStreamingStatistics.Histograms.Histogram1D) of ``X``.
- `corrected` — as for `var`: `true` (the default) divides the variance by ``n - 1``, `false` by ``n``.
"""
std(summary::Histogram1D; corrected::Bool = true) = sqrt(var(summary; corrected = corrected))


"""
    central_moment(summary::Histogram1D, p)

**Estimand.** The estimand is the population ``p``-th central moment ``\\mu_p(X) = \\mathbb{E}\\bigl[(X - \\mathbb{E}[X])^p\\bigr]``.

**Estimator.** The estimator is the sample central moment ``\\hat\\mu_p = \\frac{1}{n} \\sum_i (X_i - \\bar X)^p`` (``\\bar X``
the recovered mean), recovered exactly from the power-sums by the shift formula for ``2 \\le p \\le \\texttt{order}``, with `order`
the highest power-sum order the summary stores; any other order throws an `ArgumentError`. The order ``p = 2`` is the uncorrected variance (`var` with `corrected = false`);
even orders recover stably, odd orders (``\\approx 0``) to weaker relative precision. This is the
``g = (x - \\bar X)^p`` case of the power-sum quadrature [`expectation`](@ref
GBGStreamingStatistics.Expectations.expectation), sharing its weighted sum over the power-sums.
"""
central_moment(summary::Histogram1D, p::Integer) = _sample_central_moment(summary, p)


# Chebyshev–Lobatto nodes on [-1, 1] and the inverse of their Vandermonde matrix, for the degree-`order`
# (the argument `order`) local-polynomial model of g on a bin. Uniform bins ⇒ one matrix serves every bin (the nodes are the same
# fixed offsets, scaled by the half-width). Interpolating in the scaled variable s = (x − c_j)/(Δ/2) keeps
# the Vandermonde Δ-independent and well-conditioned at the low orders used here. Called once per readout.
function _interp_matrix(order::Integer)
  nodes = [cos(π * (m - 1) / order) for m in 1:order + 1]              # order+1 Chebyshev–Lobatto points on [-1, 1]
  vandermonde = [nodes[m]^(k - 1) for m in 1:order + 1, k in 1:order + 1]
  return nodes, inv(vandermonde)
end


"""
    expectation(summary::Histogram1D, g)

**Estimand.** The estimand is the population expectation of a smooth functional `g` of ``X``,
``\\mathbb{E}[g(X)] = \\int g(x)  f_X(x)\\,\\mathrm{d}x``.

**Estimator** (power-sum quadrature). From the [`Histogram1D`](@ref
GBGStreamingStatistics.Histograms.Histogram1D) `summary`, whose bin ``j`` (center ``c_j``) carries the
count ``n_j`` and its per-bin power-sums ``S_p^{(j)}`` about the center up to the stored order `order` — the
summed powers of its samples' offsets (with ``S_0^{(j)} = n_j``) —
Taylor-expanding ``g`` about each center gives

```math
\\widehat{\\mathbb{E}}[g(X)] = \\frac{1}{n} \\sum_j \\sum_{p=0}^{\\texttt{order}}
  \\frac{g^{(p)}(c_j)}{p!}  S_p^{(j)} ,
```

which is exact for a polynomial ``g`` of degree ``\\le \\texttt{order}`` (the remainder terminates;
for ``g = x^p`` this is the shift formula behind `mean`, `var` and `central_moment`, the binomial
re-expansion from the bin center to the sample mean) and
``O(\\Delta^{ \\texttt{order}+1})`` in the bin width ``\\Delta`` for a general smooth ``g``. The local
coefficients ``g^{(p)}(c_j)/p!`` are read off a degree-``\\texttt{order}`` polynomial interpolant of ``g``
on each bin, so any callable `g` works; `g` is probed only on non-empty
bins, hence only within the data range. The estimand needs ``g`` smooth on the bin scale and the mass
inside the summary's range. An empty summary gives `NaN`.

The arguments are `summary`, the `Histogram1D` of ``X``, and `g`, the functional to average: any callable
``x \\mapsto g(x)`` (smooth on the bin scale) — the moments are the ``g = x^p`` case (`mean` is
`g = identity`).

```jldoctest
julia> summary = Histogram1D(-4.0, 4.0, 800);

julia> # the g = identity case is the recovered mean 𝔼[X] = 1/3
       observe!(summary, [-1.0, 0.0, 2.0]);

julia> expectation(summary, identity) ≈ mean(summary)
true
```
"""
expectation(summary::Histogram1D, g) = _quadrature(summary, _interpolant_coeffs(summary, g))

# The per-bin coefficients of g's degree-`order` interpolant, as the `coeffs!` of the quadratures.
function _interpolant_coeffs(summary::Histogram1D, g::G) where {G}
  order = _order(summary)
  halfwidth = 0.5 / summary.scale                             # Δ/2 = 0.5 (upper − lower) / nbins
  nodes, vandermonde_inv = _interp_matrix(order)
  gsamples = Vector{Float64}(undef, order + 1)                    # reused g-sample buffer
  scaled = Vector{Float64}(undef, order + 1)                      # reused coefficient buffer (in s)
  invpow = [halfwidth^(-p) for p in 0:order]                      # halfwidth^{-p}: converts s-coeffs → (x − c_j)-coeffs
  return function (a, c_j)
    @inbounds for m in 1:order + 1
      gsamples[m] = g(c_j + nodes[m] * halfwidth)
    end
    mul!(scaled, vandermonde_inv, gsamples)                  # coefficients in s = (x − c_j)/halfwidth
    @inbounds for p in 0:order
      a[p + 1] = scaled[p + 1] * invpow[p + 1]               # a_p = ã_p / halfwidth^p (s → x − c_j)
    end
    return a
  end
end


# The standard error of 𝔼̂[g] = `eg`: √(Σ λ_i²(g(X_i) − 𝔼̂[g])²)/Σ λ_i (Owen 2013, eq. 9.9), the square expanded
# so that both forms are quadratures of g and g². With integer counts every λ_i is 1 and it is
# √((𝔼̂[g²] − 𝔼̂[g]²)/n).
function _expectation_se(summary::Histogram1D, g::G, eg) where {G}
  n = effective_sample_size(summary)
  iszero(n) && return NaN
  square = x -> g(x)^2
  variance = if summary.squared_weights === nothing
    expectation(summary, square) - eg^2
  else
    _squared_weight_quadrature(summary, _interpolant_coeffs(summary, square)) -
      2 * eg * _squared_weight_quadrature(summary, _interpolant_coeffs(summary, g)) + eg^2
  end
  return sqrt(max(variance, zero(variance)) / n)
end


"""
    expectation_standard_error(summary::Histogram1D, g)

**Estimand.** The estimand is the sampling standard error of the estimator `expectation`,
``\\operatorname{SE}\\bigl(\\widehat{\\mathbb{E}}[g(X)]\\bigr) = \\sqrt{\\operatorname{Var}(g(X))/n}`` with
``\\operatorname{Var}(g(X)) = \\mathbb{E}[g(X)^2] - \\mathbb{E}[g(X)]^2``.

**Estimator.** The estimator is ``\\sqrt{(\\widehat{\\mathbb{E}}[g^2] - \\widehat{\\mathbb{E}}[g]^2)/n}``, where both
moments come from the same power-sum quadrature (``\\mathbb{E}[g^2]`` is `expectation` with the smooth integrand
``g^2``) and ``n`` is the sample count. For weighted samples it is the root of
``\\sum_i \\lambda_i^2 (g(X_i) - \\widehat{\\mathbb{E}}[g])^2/(\\sum_i \\lambda_i)^2`` (Owen 2013), with ``\\lambda_i^2`` averaged within
each bin. The samples are taken to be independent; for correlated ones, see
[`observe!`](@ref GBGStreamingStatistics.Accumulators.observe!). This is the plug-in sampling error of the empirical mean of ``g(X)``; it does not include the
``O(\\Delta^{ \\texttt{order}+1})`` quadrature bias, which is separate. An empty summary gives `NaN`.

Arguments: as for [`expectation`](@ref GBGStreamingStatistics.Expectations.expectation).

Reference: A. B. Owen (2013), [*Monte Carlo Theory, Methods and Examples*](https://artowen.su.domains/mc/) (no DOI), ch. 9.
"""
function expectation_standard_error(summary::Histogram1D, g)
  return _expectation_se(summary, g, expectation(summary, g))
end


"""
    expectation_with_standard_error(summary::Histogram1D, g)

Returns the estimate and its standard error from two power-sum quadrature passes (the functional, then
its square) — the `NamedTuple`
``(\\texttt{value}, \\texttt{standard\\_error})``, with `value` the `expectation` ``\\widehat{\\mathbb{E}}[g(X)]`` and `standard_error` its
[`expectation_standard_error`](@ref GBGStreamingStatistics.Expectations.expectation_standard_error). They
describe the same estimator by construction, and ``\\widehat{\\mathbb{E}}[g]`` is computed once and shared.

Arguments: as for [`expectation`](@ref GBGStreamingStatistics.Expectations.expectation).

```jldoctest
julia> using GBGStreamingStatistics

julia> summary = Histogram1D(-8.0, 8.0, 800);

julia> observe!(summary, [-1.0, 0.0, 0.5, 1.0, 2.0]);

julia> r = expectation_with_standard_error(summary, cos);

julia> (r.value isa Float64, r.standard_error > 0)
(true, true)
```
"""
function expectation_with_standard_error(summary::Histogram1D, g)
  eg = expectation(summary, g)
  return (value = eg, standard_error = _expectation_se(summary, g, eg))
end


"""
    pushforward_density(summary::Histogram1D, g, z;
                        kernel = gaussian_kernel, h)

**Estimand.** The estimand is the density of the transformed variable ``Z = g(X)`` under the transform `g`, the *pushforward*
``f_{g(X)}(z) = \\sum_{x: g(x)=z} f_X(x) / |g'(x)|`` (the change-of-variables sum over the preimages
of ``z``).

**Estimator.** The estimator is the kernel density estimate of the pushforward, with the `kernel` scaled to the
bandwidth `h`, written as an expectation and evaluated by
[`expectation`](@ref GBGStreamingStatistics.Expectations.expectation):

```math
\\hat f_{g(X)}(z) = \\frac{1}{n} \\sum_i K_h(g(X_i) - z)
  = \\widehat{\\mathbb{E}}\\bigl[  K_h(g(X) - z)  \\bigr] ,
```

so the composed test function ``x \\mapsto K_h(g(x) - z)`` is smoothed by the power-sum quadrature — no
inverse ``g^{-1}`` and no explicit Jacobian are formed; a non-monotone ``g`` is handled, every preimage
contributing, and a flat spot ``g'(x) = 0`` shows up as an integrable caustic pile-up. For a symmetric `kernel` (``\\int K = 1``) the surviving ``1/h`` makes
``\\int \\hat f_{g(X)}(z)\\,\\mathrm{d}z = 1`` exactly. It needs ``g`` smooth on the bin scale and the bandwidth ``h`` at least of order
``|g'| \\Delta`` (so ``K_h \\circ g`` is resolved across a bin). A vector `z` returns the density curve
over those points.

# Arguments

- `summary` — the [`Histogram1D`](@ref GBGStreamingStatistics.Histograms.Histogram1D) of ``X``.
- `g` — the transform defining ``Z = g(X)`` (any callable, smooth on the bin scale).
- `z` — the point(s) ``z`` at which the pushforward density is evaluated (a scalar, or a vector for the
  curve).
- `kernel` — the ``z``-direction kernel (any callable integrating to one, ``\\int K = 1``; default
  [`gaussian_kernel`](@ref GBGStreamingStatistics.Kernels.gaussian_kernel)).
- `h` — the ``z``-direction bandwidth (``h > 0``), supplied.

Reference: B. W. Silverman (1986), [*Density Estimation for Statistics and Data Analysis*](https://doi.org/10.1201/9781315140919), Chapman & Hall.
"""
function pushforward_density(summary::Histogram1D, g, z::Real;
                             kernel = gaussian_kernel, h::Real)
  h > 0 || throw(ArgumentError("bandwidth h must be positive (got h = $h)"))
  return expectation(summary, x -> kernel((g(x) - z) / h) / h)
end

function pushforward_density(summary::Histogram1D, g, zs::AbstractVector;
                             kernel = gaussian_kernel, h::Real)
  h > 0 || throw(ArgumentError("bandwidth h must be positive (got h = $h)"))
  return [expectation(summary, x -> kernel((g(x) - z) / h) / h) for z in zs]
end


"""
    pushforward_density_standard_error(summary::Histogram1D, g, z;
                                       kernel = gaussian_kernel, h)

**Estimand.** The estimand is the pointwise standard error of the pushforward density `pushforward_density` ``\\equiv f_{g(X)}``,
``\\operatorname{SE}(z) = \\sqrt{\\operatorname{Var}\\hat f_{g(X)}(z)}`` with the two-term kernel-density variance
``\\operatorname{Var}\\hat f_{g(X)}(z) \\approx R(K) f_{g(X)}(z)/(nh) - f_{g(X)}(z)^2/n`` (``R(K) = \\int K^2``).

**Estimator.** Because ``\\hat f_{g(X)}(z) = \\widehat{\\mathbb{E}}[K_h(g(X) - z)]`` is a sample mean of the
composed kernel, its standard error, for independent samples, is the
[`expectation_standard_error`](@ref GBGStreamingStatistics.Expectations.expectation_standard_error) of that
integrand — ``\\sqrt{(\\widehat{\\mathbb{E}}[K_h(g(X)-z)^2] - \\hat f_{g(X)}(z)^2)/n}``, reducing to the
two-term form. A vector `z` returns a vector of standard errors.

Arguments: as for [`pushforward_density`](@ref GBGStreamingStatistics.Expectations.pushforward_density).

"""
function pushforward_density_standard_error(summary::Histogram1D, g, z::Real;
                                            kernel = gaussian_kernel, h::Real)
  h > 0 || throw(ArgumentError("bandwidth h must be positive (got h = $h)"))
  return expectation_standard_error(summary, x -> kernel((g(x) - z) / h) / h)
end

function pushforward_density_standard_error(summary::Histogram1D, g, zs::AbstractVector;
                                            kernel = gaussian_kernel, h::Real)
  h > 0 || throw(ArgumentError("bandwidth h must be positive (got h = $h)"))
  return [expectation_standard_error(summary, x -> kernel((g(x) - z) / h) / h) for z in zs]
end


"""
    pushforward_density_with_standard_error(summary::Histogram1D, g, z;
                                            kernel = gaussian_kernel, h)

Returns the pushforward density `pushforward_density` and its standard error from two quadrature passes
(the composed kernel, then its square) — the `NamedTuple` ``(\\texttt{value}, \\texttt{standard\\_error})``, sharing
the composed-kernel integrand with [`pushforward_density_standard_error`](@ref
GBGStreamingStatistics.Expectations.pushforward_density_standard_error). For a vector `z` it returns a
`NamedTuple` of vectors.

Arguments: as for [`pushforward_density`](@ref GBGStreamingStatistics.Expectations.pushforward_density).

"""
function pushforward_density_with_standard_error(summary::Histogram1D, g, z::Real;
                                                 kernel = gaussian_kernel, h::Real)
  h > 0 || throw(ArgumentError("bandwidth h must be positive (got h = $h)"))
  return expectation_with_standard_error(summary, x -> kernel((g(x) - z) / h) / h)
end

function pushforward_density_with_standard_error(summary::Histogram1D, g, zs::AbstractVector;
                                                 kernel = gaussian_kernel, h::Real)
  h > 0 || throw(ArgumentError("bandwidth h must be positive (got h = $h)"))
  rs = [expectation_with_standard_error(summary, x -> kernel((g(x) - z) / h) / h) for z in zs]
  return (value = [r.value for r in rs], standard_error = [r.standard_error for r in rs])
end


end # module Expectations
