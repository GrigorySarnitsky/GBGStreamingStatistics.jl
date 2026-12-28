using Test
using GBGStreamingStatistics
using GBGStreamingStatistics: Histograms
using Random, Statistics
include("testoracles.jl"); using .TestOracles
include("testcontracts.jl"); using .TestContracts
const H = Histograms

_float(nbins = 600; kw...) = Histogram1D(-6.0, 6.0, nbins; count_type = Float64, kw...)
_same(a, b) = a.counts ≈ b.counts && a.powersums ≈ b.powersums && a.squared_weights ≈ b.squared_weights

# one weight per sample: `observe!` takes one per call, so the samples go in singly
function _weighted(xs, λs; nbins = 600)
  summary = _float(nbins)
  for (x, λ) in zip(xs, λs)
    observe!(summary, x; weight = λ)
  end
  return summary
end


@testset "weighted observe!" begin
  Random.seed!(1); xs = randn(5_000)
  # accumulating with a weight is a weighted merge! of the batch accumulated alone
  a = _float(); observe!(a, xs; weight = 0.3); observe!(a, 2 .* xs; weight = 1.7)
  b = _float()
  for (batch, λ) in ((xs, 0.3), (2 .* xs, 1.7))
    alone = Histogram1D(-6.0, 6.0, 600); observe!(alone, batch); merge!(b, alone; weight = λ)
  end
  @test _same(a, b)
  # the batch form and the single-sample form agree, on a Float32 batch too
  @test _same(_weighted(xs, fill(0.3, length(xs))), (s = _float(); observe!(s, xs; weight = 0.3); s))
  single = Float32.(xs); s32 = _float(); observe!(s32, single; weight = 0.3)
  @test sum(s32.counts) ≈ 0.3 * count(x -> -6 ≤ x < 6, single)
  # the weighted moments, against the raw data
  λs = rand(length(xs)); w = _weighted(xs, λs); m = sum(λs .* xs) / sum(λs)
  @test mean(w) ≈ m
  @test central_moment(w, 3) ≈ sum(λs .* (xs .- m) .^ 3) / sum(λs)
  # weight 1 is the plain fold; a weight of 0 adds nothing
  plain = Histogram1D(-6.0, 6.0, 600); observe!(plain, xs; weight = 1)
  @test plain.counts == (p = Histogram1D(-6.0, 6.0, 600); observe!(p, xs); p.counts)
  before = deepcopy(a); observe!(a, xs; weight = 0); @test _same(a, before)
  for bad in (-1.0, NaN, Inf)
    @test_throws ArgumentError observe!(a, xs; weight = bad)
    @test_throws ArgumentError observe!(a, 0.3; weight = bad)
  end
  @test_throws ArgumentError observe!(plain, xs; weight = 0.5)      # integer counts hold no weight but 1
  @test_throws ArgumentError observe!(plain, 0.3; weight = 2)
end


@testset "effective sample size" begin
  Random.seed!(2); xs = clamp.(randn(4_000), -5.9, 5.9); λs = rand(4_000)
  w = _weighted(xs, λs)
  @test effective_sample_size(w) ≈ sum(λs)^2 / sum(abs2, λs)
  integer = Histogram1D(-6.0, 6.0, 600); observe!(integer, xs)
  @test integer.squared_weights === nothing
  @test effective_sample_size(integer) === 4000.0
  equal = _float(); observe!(equal, xs; weight = 0.1)
  @test effective_sample_size(equal) ≈ 4000
  @test effective_sample_size(_float()) == 0 && effective_sample_size(Histogram1D(-6.0, 6.0, 600)) == 0

  # accumulate-then-merge equals accumulate-together, three ways; J copies hold J times the samples
  parts = [_weighted(xs[r], λs[r]) for r in (1:1000, 1001:2500, 2501:4000)]
  merged = foldl(merge!, parts; init = _float())
  @test _same(merged, w)
  copies = foldl(merge!, [w, w, w]; init = _float())
  @test effective_sample_size(copies) ≈ 3 * effective_sample_size(w)
  # an integer-count summary merges into a Float-count one with its samples' weights all 1
  @test effective_sample_size(merge!(_float(), integer; weight = 0.2)) ≈ 4000
  # the reverse would drop the squared weights, so it is refused, whole counts or not
  @test_throws ArgumentError merge!(integer, equal)
  @test_throws ArgumentError merge!(integer, _float())
  @test sum(integer.counts) == 4000

  # a mixture Σ (π_k/n_k) T_k has n_eff = 1/Σ(π_k²/n_k)
  T1 = Histogram1D(-6.0, 6.0, 600); observe!(T1, xs[1:1000]); T2 = Histogram1D(-6.0, 6.0, 600); observe!(T2, xs[1001:4000])
  mixture = merge!(merge!(_float(), T1; weight = 0.7 / 1000), T2; weight = 0.3 / 3000)
  @test effective_sample_size(mixture) ≈ 1 / (0.7^2 / 1000 + 0.3^2 / 3000)
  # forgetting by λ per equal block of m tends to m(1 + λ)/(1 − λ)
  forgetting = _float()
  for _ in 1:200
    scale!(forgetting, 0.8); observe!(forgetting, xs[1:500])
  end
  @test effective_sample_size(forgetting) ≈ 500 * 1.8 / 0.2
end


@testset "a common factor of the weights changes no readout" begin
  Random.seed!(3); xs = abs.(randn(20_000)) .+ 0.05; λs = 0.2 .+ rand(20_000)
  w = _weighted(xs, λs); scaled = scale!(deepcopy(w), 1e-4)
  points = [0.2, 0.8, 1.5]
  for rule in (:normal, :sj, :isj, :aic)
    @test bandwidth(scaled; rule) ≈ bandwidth(w; rule)  rtol = 1e-6
  end
  for rule in (:normal, :plugin)
    @test bandwidth(scaled; rule, kernel = gamma_kernel) ≈ bandwidth(w; rule, kernel = gamma_kernel)
  end
  @test var(scaled) ≈ var(w) && std(scaled) ≈ std(w)
  @test density(scaled, points) ≈ density(w, points)
  for kw in ((;), (; degree = 1), (; adaptive = true), (; support = (0.0, Inf)), (; start = gamma_start),
             (; normalize = true), (; binning = :simple))
    @test density_standard_error(scaled, points; kw...) ≈ density_standard_error(w, points; kw...)
  end
  @test expectation_standard_error(scaled, cos) ≈ expectation_standard_error(w, cos)
  @test pushforward_density_standard_error(scaled, abs2, points; h = 0.2) ≈ pushforward_density_standard_error(w, abs2, points; h = 0.2)
end


@testset "equal weights reduce to the unweighted readouts" begin
  Random.seed!(4); xs = randn(5_000)
  integer = Histogram1D(-6.0, 6.0, 600); observe!(integer, xs)
  equal = _float(); observe!(equal, xs; weight = 0.37)
  for rule in (:normal, :sj, :isj, :aic)
    @test bandwidth(equal; rule) ≈ bandwidth(integer; rule)  rtol = 1e-6
  end
  @test var(equal) ≈ var(integer)
  for x in (-1.0, 0.0, 2.0)
    @test density_standard_error(equal, x) ≈ density_standard_error(integer, x)
  end
  @test expectation_standard_error(equal, cos) ≈ expectation_standard_error(integer, cos)
  # one weighted sample is one sample, two are two, whatever round-off does to their weights
  for λ in (0.1, 0.3, 1 / 3, 0.7)
    one_sample = _float(); observe!(one_sample, 0.4; weight = λ)
    @test isnan(var(one_sample)) && isnan(std(one_sample))
    @test_throws ArgumentError bandwidth(one_sample)
    two = _float(); observe!(two, [0.4, 1.1]; weight = λ)
    @test var(two) ≈ var([0.4, 1.1]) && bandwidth(two) > 0
  end
end


@testset "the corrected variance is unbiased under weights" begin
  Random.seed!(5)
  estimates = [var(_weighted(clamp.(randn(6), -5.9, 5.9), 0.1 .+ 2 .* rand(6); nbins = 24)) for _ in 1:40_000]
  @test mean(estimates) ≈ 1  atol = 5 * std(estimates) / sqrt(length(estimates))
end


@testset "standard errors under weights: Monte-Carlo calibration" begin
  # weights unrelated to the value, growing with it, and falling with it; the last two need the squared
  # weights bin by bin (the effective sample size alone misses the spread by up to 1.8 times)
  h = 0.25; x0 = 1.0
  for weight in ((x, u) -> 0.1 + 2u, (x, u) -> exp(0.7x), (x, u) -> exp(-0.7x))
    Random.seed!(6)
    summaries = [(xs = randn(2_000); _weighted(xs, weight.(xs, rand(2_000)))) for _ in 1:600]
    density_pairs = [density_with_standard_error(s, x0; h) for s in summaries]
    @test mean(p.standard_error for p in density_pairs) ≈ std([p.value for p in density_pairs])  rtol = 0.15
    mean_pairs = [expectation_with_standard_error(s, identity) for s in summaries]
    @test mean(p.standard_error for p in mean_pairs) ≈ std([p.value for p in mean_pairs])  rtol = 0.12
    # the pushforward standard error at the identity is the density's, by the other route
    @test pushforward_density_standard_error(summaries[1], identity, x0; h) ≈ density_standard_error(summaries[1], x0; h)  rtol = 0.05
  end
end


@testset "the bandwidth selectors read weighted samples as n_eff of them" begin
  # weights unrelated to the value: each selector agrees, on average over data sets, with its own choice
  # on n_eff unweighted samples. The tolerance is the selector's own scatter: 1 to 6% between data sets, but
  # 20% for `:aic`, whose mean over 400 data sets came out 4 ± 1.6% above
  rng_weights(n) = 0.1 .+ 2 .* rand(n)
  for (rule, kernel, draw, rtol) in ((:normal, gaussian_kernel, randn, 0.02), (:sj, gaussian_kernel, randn, 0.03),
                                     (:isj, gaussian_kernel, randn, 0.05), (:aic, gaussian_kernel, randn, 0.15),
                                     (:plugin, gamma_kernel, n -> randexp(n) .+ randexp(n), 0.04))
    Random.seed!(7)
    weighted = Float64[]; unweighted = Float64[]
    for _ in 1:40
      w = Histogram1D(-8.0, 24.0, 1600; count_type = Float64)
      for (x, λ) in zip(draw(4_000), rng_weights(4_000)); observe!(w, x; weight = λ); end
      p = Histogram1D(-8.0, 24.0, 1600); observe!(p, draw(round(Int, effective_sample_size(w))))
      push!(weighted, bandwidth(w; rule, kernel)); push!(unweighted, bandwidth(p; rule, kernel))
    end
    @test mean(weighted) ≈ mean(unweighted)  rtol = rtol
  end
end


@testset "the estimator contracts hold for weighted summaries" begin
  Random.seed!(8); xs = randn(9_000); λs = exp.(0.5 .* xs)
  full = _weighted(xs, λs)
  merged = foldl(merge!, [_weighted(xs[r], λs[r]) for r in (1:3000, 3001:5000, 5001:9000)]; init = _float())
  points = [-1.0, 0.0, 1.5]
  check_point_estimator((s, x) -> density_standard_error(s, x; h = 0.3), merged, full; points)
  check_standard_error((s, x) -> density_standard_error(s, x; h = 0.3), full; points)
  check_standard_error((s, z) -> pushforward_density_standard_error(s, identity, z; h = 0.3), full; points)
end


# An array that refuses scalar reads, as a device array does under `allowscalar(false)`.
struct NoScalarArray{T,N} <: AbstractArray{T,N}
  data::Array{T,N}
end
Base.size(a::NoScalarArray) = size(a.data)
Base.getindex(::NoScalarArray, ::Int...) = error("scalar read of a device array")
Base.Array(a::NoScalarArray) = copy(a.data)
Base.sum(a::NoScalarArray) = sum(a.data)

@testset "every 1-D readout copies a device summary to the host" begin
  Random.seed!(9); s = _weighted(abs.(randn(5_000)), rand(5_000))
  d = Histogram1D(s.lower, s.upper, s.scale, NoScalarArray(s.counts), NoScalarArray(s.powersums), NoScalarArray(s.squared_weights))
  for rule in (:normal, :sj, :isj, :aic)
    @test bandwidth(d; rule) == bandwidth(s; rule)
  end
  @test bandwidth(d; rule = :plugin, kernel = gamma_kernel) == bandwidth(s; rule = :plugin, kernel = gamma_kernel)
  @test density_standard_error(d, [0.3, 1.0]) == density_standard_error(s, [0.3, 1.0])
  @test expectation_standard_error(d, cos) == expectation_standard_error(s, cos)
  @test var(d) == var(s)
end


# --- the joint summary ---

_joint(n = 120; kw...) = Histogram2D(-6.0, 6.0, n, -6.0, 6.0, n; count_type = Float64, kw...)

function _weighted_pairs(xs, ys, λs; n = 120)
  summary = _joint(n)
  for (x, y, λ) in zip(xs, ys, λs)
    observe_pairs!(summary, [x], [y]; weight = λ)
  end
  return summary
end

# every readout the squared weights enter: (value and standard error) at one point
const _JOINT_READERS = (
  mean = (s, x) -> conditional_expectation_with_standard_error(s, identity, x; h = 0.4),
  functional = (s, x) -> conditional_expectation_with_standard_error(s, y -> cos(2y), x; h = 0.4),
  variance = (s, x) -> conditional_variance_with_standard_error(s, x; h = 0.4),
  density = (s, x) -> conditional_density_with_standard_error(s, x, 0.4; h_x = 0.4, h_y = 0.3),
  pushforward = (s, x) -> conditional_pushforward_density_with_standard_error(s, identity, x, 0.4; h_x = 0.4, h_z = 0.3))


@testset "weighted observe_pairs! and the joint effective sample size" begin
  Random.seed!(21); xs = randn(5_000); ys = 0.5 .* xs .+ randn(5_000)
  a = _joint(); observe_pairs!(a, xs, ys; weight = 0.3); observe_pairs!(a, ys, xs; weight = 1.7)
  b = _joint()
  for (x, y, λ) in ((xs, ys, 0.3), (ys, xs, 1.7))
    alone = Histogram2D(-6.0, 6.0, 120, -6.0, 6.0, 120); observe_pairs!(alone, x, y); merge!(b, alone; weight = λ)
  end
  @test _same(a, b)
  # against the raw pairs
  inside = (abs.(xs) .< 6) .& (abs.(ys) .< 6); xs = xs[inside]; ys = ys[inside]
  λs = rand(length(xs)); w = _weighted_pairs(xs, ys, λs)
  @test sum(w.counts) ≈ sum(λs) && sum(w.squared_weights) ≈ sum(abs2, λs)
  @test effective_sample_size(w) ≈ sum(λs)^2 / sum(abs2, λs)
  @test conditional_mean(w, 0.0; h = 1e6, degree = 0) ≈ sum(λs .* ys) / sum(λs)

  integer = Histogram2D(-6.0, 6.0, 120, -6.0, 6.0, 120); observe_pairs!(integer, xs, ys)
  @test integer.squared_weights === nothing && effective_sample_size(integer) === float(length(xs))
  @test effective_sample_size(_joint()) == 0
  before = deepcopy(a); observe_pairs!(a, xs, ys; weight = 0); @test _same(a, before)
  for bad in (-1.0, NaN, Inf)
    @test_throws ArgumentError observe_pairs!(a, xs, ys; weight = bad)
  end
  @test_throws ArgumentError observe_pairs!(integer, xs, ys; weight = 0.5)
  # an integer-count summary merges into a Float-count one; the reverse would drop the squared weights
  @test effective_sample_size(merge!(_joint(), integer; weight = 0.2)) ≈ length(xs)
  @test_throws ArgumentError merge!(integer, w)
  # accumulate-then-merge equals accumulate-together, three ways
  parts = [_weighted_pairs(xs[r], ys[r], λs[r]) for r in (1:1000, 1001:2500, 2501:length(xs))]
  @test _same(foldl(merge!, parts; init = _joint()), w)
end


@testset "joint readouts: a common factor cancels, and equal weights are no weights" begin
  Random.seed!(22); xs = randn(6_000); ys = sin.(xs) .+ 0.5 .* randn(6_000); λs = 0.2 .+ rand(6_000)
  w = _weighted_pairs(xs, ys, λs); scaled = scale!(deepcopy(w), 1e-4)
  integer = Histogram2D(-6.0, 6.0, 120, -6.0, 6.0, 120); observe_pairs!(integer, xs, ys)
  equal = _joint(); observe_pairs!(equal, xs, ys; weight = 0.37)
  @test effective_sample_size(scaled) ≈ effective_sample_size(w)
  for (a, b) in ((scaled, w), (equal, integer)), x in (-1.0, 0.3, 1.4)
    for reader in _JOINT_READERS
      p, q = reader(a, x), reader(b, x)
      @test p.value ≈ q.value && p.standard_error ≈ q.standard_error
    end
    @test bandwidth(a, x) ≈ bandwidth(b, x)
    @test bandwidth(a, x; pilot_bandwidth = 0.6) ≈ bandwidth(b, x; pilot_bandwidth = 0.6)
  end
  # one weighted pair is one sample, whatever its weight
  one_pair = _joint(); observe_pairs!(one_pair, [0.1], [0.2]; weight = 7.0)
  @test_throws ArgumentError bandwidth(one_pair, 0.1)
end


@testset "joint standard errors against the raw weighted samples" begin
  # the degree-0 plug-in from the pairs themselves: the leverage Σ(λK)²/(ΣλK)² times the mean of (Y − m̂)² near x
  # under the squared weights
  Random.seed!(23); xs = 1.5 .* (2 .* rand(4_000) .- 1); ys = 0.8 .* xs .+ 0.6 .* randn(4_000)
  for weight in ((x, y) -> exp(0.7x), (x, y) -> exp(-0.7y))
    λs = weight.(xs, ys); s = _weighted_pairs(xs, ys, λs; n = 600)
    for x in (-0.5, 0.4)
      K = exp.(-((xs .- x) ./ 0.4) .^ 2 ./ 2); m = sum(λs .* K .* ys) / sum(λs .* K)
      leverage = sum(abs2, λs .* K) / sum(λs .* K)^2
      exact = sqrt(leverage * sum(λs .^ 2 .* K .* (ys .- m) .^ 2) / sum(λs .^ 2 .* K))
      @test conditional_expectation_standard_error(s, identity, x; h = 0.4, degree = 0) ≈ exact  rtol = 0.01
    end
  end
end


@testset "joint standard errors under weights: Monte-Carlo calibration" begin
  # linear mean, so that the fit has no bias to confuse with spread. Weights depending on x or on y are what
  # the effective sample size alone gets wrong, by up to 1.8 times
  x0 = 0.8
  for weight in ((x, y) -> 0.1 + 2rand(), (x, y) -> exp(0.7x), (x, y) -> exp(-0.7x), (x, y) -> exp(0.7y), (x, y) -> exp(-0.7y))
    Random.seed!(24)
    summaries = [(xs = randn(3_000); ys = 0.5 .* xs .+ 0.8 .* randn(3_000); _weighted_pairs(xs, ys, weight.(xs, ys))) for _ in 1:600]
    for reader in _JOINT_READERS
      results = [reader(s, x0) for s in summaries]
      @test mean(r.standard_error for r in results) ≈ std([r.value for r in results])  rtol = 0.15
    end
  end
end


@testset "the local bandwidth counts weighted samples by their squared weights" begin
  # weights unrelated to the pairs: on average the choice on n_eff unweighted pairs
  Random.seed!(25)
  draw(n) = (xs = randn(n); (xs, cos.(2 .* xs) .+ 0.5 .* randn(n)))
  weighted = Float64[]; unweighted = Float64[]
  for _ in 1:60
    w = _weighted_pairs(draw(6_000)..., 0.1 .+ 2 .* rand(6_000)); push!(weighted, bandwidth(w, 0.0))
    p = Histogram2D(-6.0, 6.0, 120, -6.0, 6.0, 120); observe_pairs!(p, draw(round(Int, effective_sample_size(w)))...)
    push!(unweighted, bandwidth(p, 0.0))
  end
  @test mean(weighted) ≈ mean(unweighted)  rtol = 0.03
  # eight copies hold eight times the samples: h* ∝ n_eff^(-1/5) at a fixed pilot
  xs, ys = draw(6_000); s = _joint(); observe_pairs!(s, xs, ys)
  copies = foldl(merge!, fill(s, 8); init = _joint())
  @test bandwidth(copies, 0.0; pilot_bandwidth = 0.3) ≈ 8^(-1 / 5) * bandwidth(s, 0.0; pilot_bandwidth = 0.3)
end


@testset "the estimator contracts hold for weighted joint summaries" begin
  Random.seed!(26); xs = randn(9_000); ys = 0.5 .* xs .+ randn(9_000); λs = exp.(0.5 .* ys)
  full = _weighted_pairs(xs, ys, λs)
  merged = foldl(merge!, [_weighted_pairs(xs[r], ys[r], λs[r]) for r in (1:3000, 3001:5000, 5001:9000)]; init = _joint())
  points = [-1.0, 0.0, 1.2]
  for se in ((s, x) -> conditional_expectation_standard_error(s, cos, x; h = 0.4),
             (s, x) -> conditional_variance_standard_error(s, x; h = 0.4),
             (s, y) -> conditional_density_standard_error(s, 0.3, y; h_x = 0.4, h_y = 0.3),
             (s, z) -> conditional_pushforward_density_standard_error(s, identity, 0.3, z; h_x = 0.4, h_z = 0.3))
    check_point_estimator(se, merged, full; points)
    check_standard_error(se, full; points)
  end
  check_point_estimator((s, x) -> bandwidth(s, x), merged, full; points)
end


@testset "every joint readout copies a device summary to the host" begin
  Random.seed!(27); xs = randn(3_000); s = _weighted_pairs(xs, cos.(xs) .+ randn(3_000), rand(3_000))
  d = Histogram2D(s.lower_x, s.upper_x, s.scale_x, s.lower_y, s.upper_y, s.scale_y, s.n_x, s.n_y, s.lag,
                  NoScalarArray(s.counts), NoScalarArray(s.powersums), NoScalarArray(s.squared_weights))
  for reader in _JOINT_READERS
    @test reader(d, 0.4) == reader(s, 0.4)
  end
  @test bandwidth(d, 0.4) == bandwidth(s, 0.4)
end
