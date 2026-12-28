using Test
using JET
using GBGStreamingStatistics
using GBGStreamingStatistics: Histograms, MarginalDensity, Bandwidth, ConditionalExpectations, ConditionalDensity, Expectations

@testset "JET" begin
  # Static analysis of the public operations on concrete CPU summaries, with reports filtered to the
  # package's own code. Concrete summaries ⇒ `get_backend` is concretely `CPU()`, so the GPU branch of
  # the scatter kernel (only reachable with a GPU backend loaded — exercised in test/gpu/) is not part
  # of the analyzed call; the KernelAbstractions/Atomix internals are excluded by `target_modules`.
  mods = (GBGStreamingStatistics, Histograms, MarginalDensity, Bandwidth, ConditionalExpectations, ConditionalDensity, Expectations)
  h = Histogram1D(-5.0, 5.0, 100; order = 4)
  h2 = Histogram1D(-5.0, 5.0, 100; order = 4)
  samples = randn(1000)

  @test_call target_modules = mods observe!(h, samples)
  @test_call target_modules = mods observe!(h, 0.3)
  @test_call target_modules = mods merge!(h, h2)
  @test_call target_modules = mods bandwidth(h)
  @test_call target_modules = mods density(h, 0.0; h = 0.5)
  # the density options and asymmetric kernels (closures in the kernel/start fields are the type-stability
  # risk these guard) and the bandwidth-selector ladder
  @test_call target_modules = mods density(h, 0.0; h = 0.5, kernel = gamma_kernel)
  @test_call target_modules = mods density(h, 0.0; h = 0.5, start = normal_start)
  @test_call target_modules = mods density(h, 0.0; h = 0.5, normalize = true)
  @test_call target_modules = mods density_standard_error(h, 0.0; h = 0.5)
  @test_call target_modules = mods density_standard_error(h, 0.0; h = 0.5, adaptive = true, support = (0.0, Inf))
  @test_call target_modules = mods density_with_standard_error(h, 0.0; h = 0.5)
  @test_call target_modules = mods bandwidth(h; rule = :sj)
  @test_call target_modules = mods bandwidth(h; rule = :isj)
  @test_call target_modules = mods bandwidth(h; rule = :aic)
  @test_call target_modules = mods bandwidth(h; rule = :plugin, kernel = gamma_kernel)

  # the Float-count variant, whose squared weights take their own branches
  w = Histogram1D(-5.0, 5.0, 100; count_type = Float64); w2 = Histogram1D(-5.0, 5.0, 100; count_type = Float64)
  @test_call target_modules = mods observe!(w, samples; weight = 0.3)
  @test_call target_modules = mods merge!(w, w2; weight = 0.3)
  @test_call target_modules = mods scale!(w, 0.3)
  @test_call target_modules = mods effective_sample_size(w)
  @test_call target_modules = mods bandwidth(w; rule = :sj)
  @test_call target_modules = mods density_with_standard_error(w, 0.0; h = 0.5)
  @test_call target_modules = mods expectation_with_standard_error(w, cos)

  joint = Histogram2D(-5.0, 5.0, 50, -5.0, 5.0, 50)
  g2 = Histogram2D(-5.0, 5.0, 50, -5.0, 5.0, 50)
  xs = randn(1000); ys = randn(1000)
  @test_call target_modules = mods observe_pairs!(joint, xs, ys)
  @test_call target_modules = mods merge!(joint, g2)
  @test_call target_modules = mods conditional_mean(joint, 0.0; h = 0.5)
  @test_call target_modules = mods conditional_mean(joint, 0.0; h = 0.5, degree = 0, kernel = gamma_kernel)   # asym degree-0
  @test_call target_modules = mods conditional_variance(joint, 0.0; h = 0.5)
  @test_call target_modules = mods conditional_variance_standard_error(joint, 0.0; h = 0.5)
  @test_call target_modules = mods conditional_variance_with_standard_error(joint, 0.0; h = 0.5)
  @test_call target_modules = mods conditional_expectation(joint, cos, 0.0; h = 0.5)   # the general 𝔼[g(Y)|x]
  @test_call target_modules = mods conditional_expectation_standard_error(joint, cos, 0.0; h = 0.5)
  @test_call target_modules = mods conditional_expectation_with_standard_error(joint, cos, 0.0; h = 0.5)
  @test_call target_modules = mods conditional_pushforward_density(joint, exp, 0.0, 0.0; h_x = 0.5, h_z = 0.5)
  @test_call target_modules = mods conditional_pushforward_density_standard_error(joint, exp, 0.0, 0.0; h_x = 0.5, h_z = 0.5)
  @test_call target_modules = mods conditional_pushforward_density_with_standard_error(joint, exp, 0.0, 0.0; h_x = 0.5, h_z = 0.5)
  @test_call target_modules = mods bandwidth(joint, 0.0; rule = :local)   # the response-aware local h⋆(x)

  weighted_joint = Histogram2D(-5.0, 5.0, 50, -5.0, 5.0, 50; count_type = Float64)
  @test_call target_modules = mods observe_pairs!(weighted_joint, xs, ys; weight = 0.3)
  @test_call target_modules = mods merge!(weighted_joint, joint; weight = 0.3)
  @test_call target_modules = mods scale!(weighted_joint, 0.3)
  @test_call target_modules = mods effective_sample_size(weighted_joint)
  @test_call target_modules = mods conditional_expectation_with_standard_error(weighted_joint, cos, 0.0; h = 0.5)
  @test_call target_modules = mods conditional_variance_with_standard_error(weighted_joint, 0.0; h = 0.5)
  @test_call target_modules = mods conditional_density_with_standard_error(weighted_joint, 0.0, 0.0; h_x = 0.5, h_y = 0.5)
  @test_call target_modules = mods conditional_pushforward_density_with_standard_error(weighted_joint, exp, 0.0, 0.0; h_x = 0.5, h_z = 0.5)
  @test_call target_modules = mods bandwidth(weighted_joint, 0.0)

  glag = Histogram2D(-5.0, 5.0, 50, -5.0, 5.0, 50; lag = 1)
  observe_pairs!(glag, xs, ys)
  @test_call target_modules = mods conditional_density(glag, 0.0, 0.0; h_x = 0.5, h_y = 0.5)
  # the asymmetric-response path (gamma kernel_y + normalize) — its own specialization / branch
  @test_call target_modules = mods conditional_density(glag, 0.0, 0.0; h_x = 0.5, h_y = 0.5, kernel_y = gamma_kernel, normalize = true)
  @test_call target_modules = mods transition_density(glag, 0.0, 0.0; h_x = 0.5, h_y = 0.5)
  @test_call target_modules = mods conditional_density_standard_error(glag, 0.0, 0.0; h_x = 0.5, h_y = 0.5)
  @test_call target_modules = mods conditional_density_with_standard_error(glag, 0.0, 0.0; h_x = 0.5, h_y = 0.5)

  # the §4.B power-sum quadrature readouts — the `coeffs!` / test-function closures are the inference risk
  @test_call target_modules = mods expectation(h, cos)
  @test_call target_modules = mods expectation_standard_error(h, cos)
  @test_call target_modules = mods expectation_with_standard_error(h, cos)
  @test_call target_modules = mods pushforward_density(h, exp, 1.0; h = 0.5)
  @test_call target_modules = mods pushforward_density_standard_error(h, exp, 1.0; h = 0.5)
  @test_call target_modules = mods pushforward_density_with_standard_error(h, exp, 1.0; h = 0.5)
end
