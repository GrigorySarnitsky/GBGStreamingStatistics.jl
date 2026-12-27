using Test
using GBGStreamingStatistics
using Random
include("testoracles.jl"); using .TestOracles

# A small builder: a fresh Float-count Histogram1D over the same data (deterministic, so the cone laws
# can be checked by reconstructing each side rather than copying).
_mk(data; lower = -8.0, upper = 8.0, nbins = 800) =
  (h = Histogram1D(lower, upper, nbins; count_type = Float64); observe!(h, data); h)


@testset "cone: scale! (the scalar action, §10)" begin
  # Float counts are required — the default UInt64 cannot hold a fractional weighted count
  @test_throws ArgumentError scale!(Histogram1D(-8.0, 8.0, 800), 0.5)

  Random.seed!(101)
  summary = _mk(randn(100_000))
  m0, v0u, cm4, n0 = mean(summary), var(summary; corrected = false), central_moment(summary, 4), sum(summary.counts)
  scale!(summary, 3.0)
  # scaling every count by a constant leaves the *normalized* distribution unchanged: the mean and the
  # UNcorrected central moments are exact invariants; the total mass scales by the weight
  @test mean(summary) ≈ m0
  @test var(summary; corrected = false) ≈ v0u
  @test central_moment(summary, 4) ≈ cm4
  @test sum(summary.counts) ≈ 3 * n0
  # the corrected variance too: scaling the weights adds no samples, so its n/(n-1) stays the sample count's
  @test var(summary; corrected = true) ≈ v0u * n0 / (n0 - 1)
  @test effective_sample_size(summary) ≈ n0

  # homogeneity: scale by a then b equals scale by a·b
  Random.seed!(102); d = randn(60_000)
  twostep = _mk(d); scale!(twostep, 2.0); scale!(twostep, 3.0)
  onestep = _mk(d); scale!(onestep, 6.0)
  @test twostep.counts ≈ onestep.counts
  @test twostep.powersums ≈ onestep.powersums
  @test twostep.squared_weights ≈ onestep.squared_weights

  # weight = 1 is the identity
  Random.seed!(103); d = randn(40_000)
  s1 = _mk(d); scale!(s1, 1)
  @test s1.counts == _mk(d).counts
  # (scale! / weighted merge! are in-place broadcasts — their allocation-free audit is in allocations.jl)
end


@testset "cone: weighted merge! (the addition, §10)" begin
  Random.seed!(111); da = randn(50_000); db = randn(40_000) .+ 1.0

  # weight = 1 reduces to the plain monoid merge! — exactly, from the same operands (two accumulations of
  # the same data differ by round-off on more than one thread: the float atomic adds have no fixed order)
  a = _mk(da); b = _mk(db)
  i_w1 = merge!(deepcopy(a), b; weight = 1)
  i_plain = merge!(deepcopy(a), b)
  @test i_w1.counts == i_plain.counts && i_w1.powersums == i_plain.powersums && i_w1.squared_weights == i_plain.squared_weights

  # a weighted merge needs a Float-count `into`
  @test_throws ArgumentError merge!(Histogram1D(-8.0, 8.0, 800), _mk(da); weight = 0.5)
  @test (merge!(Histogram1D(-8.0, 8.0, 800), Histogram1D(-8.0, 8.0, 800); weight = 1); true)  # weight=1 ok on UInt64

  # weighted merge equals scale-then-merge:  into += w·from
  w = 0.37
  lhs = _mk(da); merge!(lhs, _mk(db); weight = w)
  rhs = _mk(da); fb = _mk(db); scale!(fb, w); merge!(rhs, fb)
  @test lhs.counts ≈ rhs.counts && lhs.powersums ≈ rhs.powersums && lhs.squared_weights ≈ rhs.squared_weights

  # distributivity of the scalar action over the addition:  scale(a,w) + scale(b,w) = scale(a+b, w)
  left = _mk(da); scale!(left, w); tb = _mk(db); scale!(tb, w); merge!(left, tb)
  right = _mk(da); merge!(right, _mk(db)); scale!(right, w)
  @test left.counts ≈ right.counts && left.powersums ≈ right.powersums && left.squared_weights ≈ right.squared_weights

  # doubling the weights is not merging a second copy: the counts agree, the number of samples does not
  doubled = _mk(da); n = effective_sample_size(doubled); scale!(doubled, 2.0)
  repeated = _mk(da); merge!(repeated, _mk(da))
  @test doubled.counts ≈ repeated.counts
  @test effective_sample_size(doubled) ≈ n && effective_sample_size(repeated) ≈ 2n
end


@testset "hyperstatistics: the parameter-mixture density P(x) = Σ wₖ fₖ (§10)" begin
  # a two-component Gaussian mixture ½N(−2,1) + ½N(2,1), assembled by weighted merge of per-component
  # summaries — the discrete (and exact) form of the superstatistical superposition
  Random.seed!(121)
  T1 = Histogram1D(-10.0, 10.0, 1000); observe!(T1, randn(200_000) .- 2.0)
  T2 = Histogram1D(-10.0, 10.0, 1000); observe!(T2, randn(200_000) .+ 2.0)
  mix(x; w1 = 0.5) = w1 * gaussian_pdf(x; mu = -2.0) + (1 - w1) * gaussian_pdf(x; mu = 2.0)

  mixture = Histogram1D(-10.0, 10.0, 1000; count_type = Float64)
  merge!(mixture, T1; weight = 0.5 / sum(T1.counts))     # wₖ/Nₖ — each component normalized to a probability measure
  merge!(mixture, T2; weight = 0.5 / sum(T2.counts))
  @test sum(mixture.counts) ≈ 1.0                         # total mass = Σ wₖ
  # the default bandwidth reads the effective sample size, not the total mass 1
  @test effective_sample_size(mixture) ≈ 400_000
  @test bandwidth(mixture; rule = :sj) < 0.2
  @test density(mixture, 2.0; h = bandwidth(mixture; rule = :sj)) ≈ mix(2.0)  atol = 1e-2
  for x in (-3.0, -2.0, 0.0, 2.0, 3.0)
    @test density(mixture, x; h = 0.12) ≈ mix(x)  atol = 1e-2
  end

  # POST-HOC reweighting: the SAME per-component summaries, a different mixing law, no re-accumulation
  M73 = Histogram1D(-10.0, 10.0, 1000; count_type = Float64)
  merge!(M73, T1; weight = 0.7 / sum(T1.counts))
  merge!(M73, T2; weight = 0.3 / sum(T2.counts))
  for x in (-2.0, 0.0, 2.0)
    @test density(M73, x; h = 0.12) ≈ mix(x; w1 = 0.7)  atol = 1e-2
  end

  # equal component sizes ⇒ the bare weights wₖ give the same mixture (Nₖ is then a common factor)
  Mbare = Histogram1D(-10.0, 10.0, 1000; count_type = Float64)
  merge!(Mbare, T1; weight = 0.5); merge!(Mbare, T2; weight = 0.5)
  @test bandwidth(Mbare) ≈ bandwidth(mixture)
  @test density(Mbare, 0.0) ≈ mix(0.0)  atol = 1e-2
end


@testset "hyperstatistics: χ²-superstatistics → Student-t (Beck & Cohen 2003)" begin
  # the canonical superstatistics result: X|β ~ 𝒩(0, 1/β) with the inverse-variance β ~ Gamma(ν/2, 2/ν)
  # has the heavy-tailed Student-t_ν marginal. Pool Gaussians over a β-grid with the Gamma mixing law.
  ν = 5.0
  Random.seed!(131)
  βs = range(0.06, 6.0; length = 60); Δβ = step(βs)
  mixture = Histogram1D(-15.0, 15.0, 3000; count_type = Float64)
  for β in βs
    w = gamma_pdf(β; shape = ν / 2, scale = 2 / ν) * Δβ
    w < 1e-7 && continue
    Tk = Histogram1D(-15.0, 15.0, 3000); observe!(Tk, (1 / sqrt(β)) .* randn(30_000))
    merge!(mixture, Tk; weight = w / sum(Tk.counts))
  end
  @test sum(mixture.counts) ≈ 1.0  atol = 2e-3            # ∫ f(β) dβ = 1

  # recovers the Student-t marginal through the body and into the heavy tail
  for x in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0)
    @test density(mixture, x; h = 0.10) ≈ student_t_pdf(x; nu = ν)  rtol = 5e-2
  end
  # the superstatistical tail is far heavier than any single Gaussian — the signature of the mixture
  @test density(mixture, 4.0; h = 0.10) > 20 * gaussian_pdf(4.0)
end


@testset "exponential forgetting (scale! ∘ observe!, §10)" begin
  # scaling the summary by λ < 1 before folding in the next block down-weights the past geometrically;
  # the recovered mean is then the EXACT λ-weighted mean of the two blocks (the shift formula is exact)
  Random.seed!(141)
  dA = randn(80_000) .- 2.0                          # an "old" regime
  dB = randn(50_000) .+ 3.0                          # a "new" regime
  λ = 0.4
  summary = Histogram1D(-12.0, 12.0, 1200; count_type = Float64)
  observe!(summary, dA); scale!(summary, λ); observe!(summary, dB)
  analytic = (λ * sum(dA) + sum(dB)) / (λ * length(dA) + length(dB))
  @test mean(summary) ≈ analytic  rtol = 1e-10
  @test sum(summary.counts) ≈ λ * length(dA) + length(dB)
end


@testset "Histogram2D cone (scale!, weighted merge!, §10)" begin
  # the joint summary lives in the same cone; the conditional estimators, being ratios of linear
  # functionals, are invariant under a scale! and carry mixture weights automatically
  Random.seed!(151)
  ρ = 0.6
  x = randn(300_000); y = ρ .* x .+ sqrt(1 - ρ^2) .* randn(300_000)
  h2 = Histogram2D(-6.0, 6.0, 120, -6.0, 6.0, 120; count_type = Float64)
  observe_pairs!(h2, x, y)
  m_before = conditional_mean(h2, 1.0; h = 0.3)
  scale!(h2, 5.0)
  @test conditional_mean(h2, 1.0; h = 0.3) ≈ m_before       # ratio of linear functionals — scale cancels
  @test sum(h2.counts) ≈ 5 * 300_000                         # mass scaled

  # the structural cone laws hold cell-wise, exactly as for Histogram1D
  @test_throws ArgumentError scale!(Histogram2D(-6.0, 6.0, 120, -6.0, 6.0, 120), 0.5)
  summary_a = Histogram2D(-6.0, 6.0, 120, -6.0, 6.0, 120; count_type = Float64); observe_pairs!(summary_a, x, y)
  base = Histogram2D(-6.0, 6.0, 120, -6.0, 6.0, 120; count_type = Float64); observe_pairs!(base, x, y)
  w1 = merge!(deepcopy(base), summary_a; weight = 1)       # one accumulation, copied: exact on any thread count
  plain = merge!(deepcopy(base), summary_a)
  @test w1.counts == plain.counts && w1.powersums == plain.powersums
end
