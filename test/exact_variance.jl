# The weighted standard errors and the weighted local bandwidth against answers computed from their definitions.
#
# The weighted forms are this package's own derivations, so nothing here uses them: the variance of an estimate is
# integrated from the law of the weighted pairs, exactly for a finite number of pairs, and the best bandwidth is
# found by searching the mean squared error. The readers are handed the POPULATION summary, whose cells hold the
# expected sums, so that no sampling noise hides a wrong constant.

using Test
using GBGStreamingStatistics
using GBGStreamingStatistics: Histograms
const H = Histograms

_normal(z) = exp(-z^2 / 2) / sqrt(2π)

# The law of the pairs: X ~ N(0, 1), Y | X ~ N(sin(2X), 0.6²), each pair of weight λ(X, Y).
const SPREAD = 0.6
_law(x, y) = _normal(x) * _normal((y - sin(2x)) / SPREAD) / SPREAD

const WEIGHTS = (
  equal = (x, y) -> 1.0,
  on_x = (x, y) -> exp(0.7x),
  on_y = (x, y) -> exp(-0.9y),
  on_both = (x, y) -> 0.2 + (x + y)^2)


# The summary of n pairs with every cell sum at its expected value (3-point Gauss–Legendre in each direction).
function _population_summary(weight, n; nbins_x = 300, nbins_y = 300)
  s = Histogram2D(-6.0, 6.0, nbins_x, -6.0, 6.0, nbins_y; count_type = Float64)
  dx, dy = 12 / nbins_x, 12 / nbins_y
  nodes = ((-sqrt(0.6), 5 / 18), (0.0, 8 / 18), (sqrt(0.6), 5 / 18))
  for j in 1:nbins_y, i in 1:nbins_x
    cell = i + (j - 1) * nbins_x
    x_c, y_c = -6 + (i - 0.5) * dx, -6 + (j - 0.5) * dy
    for (u, a) in nodes, (v, b) in nodes
      ux, uy = u * dx / 2, v * dy / 2
      λ = weight(x_c + ux, y_c + uy)
      mass = n * a * b * dx * dy * _law(x_c + ux, y_c + uy)
      s.counts[cell] += λ * mass
      s.squared_weights[cell] += λ^2 * mass
      for (p, term) in enumerate((ux, uy, ux^2, ux * uy, uy^2))
        s.powersums[p, cell] += λ * term * mass
      end
    end
  end
  return s
end


# The exact mean and variance of Σᵢ bᵢ g(Yᵢ) / Σᵢ bᵢ, b = λ(X, Y) K((X − x)/h), over n independent pairs. With
# φ(t) = 𝔼[e^{−tb}], the identities 1/B = ∫ e^{−tB} dt and 1/B² = ∫ t e^{−tB} dt give
#   𝔼[A/B]     = n ∫ 𝔼[a e^{−tb}] φ^{n−1} dt,
#   𝔼[(A/B)²]  = ∫ t (n 𝔼[a² e^{−tb}] φ^{n−1} + n(n−1) 𝔼[a e^{−tb}]² φ^{n−2}) dt,   a = b g.
# Nothing is expanded in n or in h. `total` is 𝔼[B/B], which must come out 1.
function _exact_ratio(weight, g, x, h, n; dy = 0.02)
  us = range(-7, 7; length = 71); ys = -6:dy:6; ts = range(0, 60; length = 601)
  mass = [step(us) * h * dy * _law(x + h * u, y) for u in us, y in ys]
  b = [weight(x + h * u, y) * _normal(u) for u in us, y in ys]
  b ./= n * sum(mass .* b)                                     # so that 𝔼[B] = 1
  gs = [g(y) for _ in us, y in ys]
  center = sum(mass .* b .* gs) / sum(mass .* b); gs .-= center      # the variance does not see the shift
  total = first_moment = second_moment = 0.0
  for (k, t) in enumerate(ts)
    decay = exp.(-t .* b)
    simpson = step(ts) / 3 * (k in (1, length(ts)) ? 1 : iseven(k) ? 4 : 2)
    log_φ = log1p(sum(mass .* expm1.(-t .* b)))
    Eb = sum(mass .* b .* decay); Ea = sum(mass .* b .* gs .* decay); Ea2 = sum(mass .* (b .* gs) .^ 2 .* decay)
    total += simpson * n * Eb * exp((n - 1) * log_φ)
    first_moment += simpson * n * Ea * exp((n - 1) * log_φ)
    second_moment += simpson * t * (n * Ea2 * exp((n - 1) * log_φ) + n * (n - 1.0) * Ea^2 * exp((n - 2) * log_φ))
  end
  return (; total, mean = center + first_moment, variance = second_moment - first_moment^2)
end


# The local-linear fit's squared bias at x, exact at any h, and its variance to the leading order in 1/n. Neither is
# expanded in h, which is what the plug-in formulas rest on.
function _bias_and_variance(weight, x, h, n)
  dy = 0.02; us = range(-7, 7; length = 141); ys = -6:dy:6
  s = zeros(3); r = zeros(2)
  for u in us, y in ys
    k = weight(x + h * u, y) * _law(x + h * u, y) * _normal(u)
    s .+= k .* (1, u, u^2); r .+= k .* (y, u * y)
  end
  det = s[1] * s[3] - s[2]^2
  β0, β1 = (s[3] * r[1] - s[2] * r[2]) / det, (s[1] * r[2] - s[2] * r[1]) / det
  spread = sum((weight(x + h * u, y) * _normal(u) * (s[3] - s[2] * u) / det * (y - β0 - β1 * u))^2 * _law(x + h * u, y)
               for u in us, y in ys)
  truth = sum(weight(x, y) * _law(x, y) * y for y in ys) / sum(weight(x, y) * _law(x, y) for y in ys)
  return (squared_bias = (β0 - truth)^2, variance = spread / (step(us) * dy * h * n))
end
_mean_squared_error(args...) = sum(_bias_and_variance(args...))
function _best_bandwidth(weight, x, n, lower, upper)
  for _ in 1:40                                                # golden-section search on log h
    a, b = lower * (upper / lower)^0.382, lower * (upper / lower)^0.618
    _mean_squared_error(weight, x, a, n) < _mean_squared_error(weight, x, b, n) ? (upper = b) : (lower = a)
  end
  return sqrt(lower * upper)
end


@testset "weighted standard errors against the exact variance" begin
  # the formulas are leading-order: up to 24% off at the coarsest bandwidth here, they must close in on the exact
  # answer, the tolerance shrinking about as h²
  x = 0.5
  for weight in WEIGHTS, (n, h, tolerance) in ((30_000, 0.2, 0.26), (300_000, 0.1, 0.05), (3_000_000, 0.05, 0.012))
    s = _population_summary(weight, n; nbins_x = 600, nbins_y = 600)
    for (g, standard_error) in (
        (identity, conditional_expectation_standard_error(s, identity, x; h, degree = 0)),
        (y -> (y - 1)^2, conditional_expectation_standard_error(s, y -> (y - 1)^2, x; h, degree = 0)),
        (y -> _normal((y - 0.4) / h) / h, conditional_density_standard_error(s, x, 0.4; h_x = h, h_y = h)))
      exact = _exact_ratio(weight, g, x, h, n; dy = min(0.02, h / 4))
      @test exact.total ≈ 1  atol = 1e-5
      @test standard_error ≈ sqrt(exact.variance)  rtol = tolerance
    end
    @test conditional_expectation_standard_error(s, identity, x; h) ≈ sqrt(_bias_and_variance(weight, x, h, n).variance)  rtol = tolerance
  end
end


@testset "the weighted local bandwidth against a direct search" begin
  # the default pilot narrows only as n^(-1/9), so the plug-in closes in slowly: hence the absurd n
  for weight in WEIGHTS, (n, tolerance) in ((1e8, 0.08), (1e12, 0.01))
    s = _population_summary(weight, n; nbins_x = 600)
    @test bandwidth(s, 0.5) ≈ _best_bandwidth(weight, 0.5, n, 1e-3, 1.0)  rtol = tolerance
  end
end


@testset "a cell's squared-weight power-sums: the error of rescaling" begin
  # smooth weights, λ'/λ = -0.9: the first power-sum of λ² is off by (λ'/λ)(d²/12) of the cell's Σλ², d the cell's width
  for nbins_y in (60, 120, 240)
    d = 12 / nbins_y; n = 1e6
    s = _population_summary(WEIGHTS.on_y, n; nbins_x = 60, nbins_y); squared = H._squared_weight_summary(s)
    true_sums = _population_summary((x, y) -> WEIGHTS.on_y(x, y)^2, n; nbins_x = 60, nbins_y)
    cell = 33 + (nbins_y * 6 ÷ 10) * 60
    @test (true_sums.powersums[2, cell] - squared.powersums[2, cell]) / squared.counts[cell] ≈ -0.9 * d^2 / 12  rtol = 0.02
  end
  # the worst case: one pair of weight κ at one edge of the cell, κ^(3/2) of weight 1 at the other. The error is
  # d (√κ - 1)/(√κ + 1) of Σλ², near the whole width of the cell, so a narrow cell is the only protection
  κ = 100; d = 0.1; edge = 0.05 - 1e-9
  s = Histogram2D(-1.0, 1.0, 1, -1.05, 1.05, 21; count_type = Float64)
  observe_pairs!(s, [0.0], [edge]; weight = κ)
  observe_pairs!(s, zeros(κ * isqrt(κ)), fill(-edge, κ * isqrt(κ)))
  squared = H._squared_weight_summary(s); cell = argmax(s.counts)
  @test s.counts[cell] ≈ κ + κ^1.5                             # one cell holds them all
  error = (κ^2 * edge - κ^1.5 * edge) - squared.powersums[2, cell]
  @test error / squared.counts[cell] ≈ d * (sqrt(κ) - 1) / (sqrt(κ) + 1)  rtol = 1e-6
end
