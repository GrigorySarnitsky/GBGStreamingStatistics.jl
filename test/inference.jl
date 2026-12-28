using Test
using GBGStreamingStatistics
using Random

# Every exported readout returns a type the compiler infers from its arguments' types, so a caller's next
# step is compiled, not dispatched at run time. A readout that infers `Any` still returns the right value;
# what it costs is every caller's code after it (GBGCloudPhysics measured 11 µs against 0.09 µs per rate
# table, 2026-12-21, which is how `density`'s boxed captures were found). `@inferred` throws when the
# inferred return type is not the concrete type the call returns; the `@test` around it counts each call.
@testset "readouts are type-inferred" begin
  Random.seed!(1)
  x = randn(20_000) ./ 4
  summary = Histogram1D(-1.25, 1.25, 400); observe!(summary, x)
  positive = Histogram1D(0.0, 8.0, 400); observe!(positive, -log.(rand(20_000)))
  joint = Histogram2D(-1.25, 1.25, 60, -1.25, 1.25, 60); observe_pairs!(joint, x, 0.5 .* x .+ randn(20_000) ./ 8)
  xs = range(-0.5, 0.5; length = 16)       # a range, as a caller's grid usually is
  v = collect(xs)                          # and a plain vector
  h = 0.05

  @testset "density, every branch" begin
    for points in (xs, v, 0.1)
      @test (@inferred density(summary, points; h)) !== nothing
      @test (@inferred density(summary, points)) !== nothing                                    # the default h
      @test (@inferred density(summary, points; h, normalize = true)) !== nothing
      @test (@inferred density(summary, points; h, degree = 1)) !== nothing
      @test (@inferred density(summary, points; h, degree = 2)) !== nothing
      @test (@inferred density(summary, points; h, adaptive = true)) !== nothing
      @test (@inferred density(summary, points; h, degree = 1, adaptive = true)) !== nothing
      @test (@inferred density(summary, points; h, support = (-1.0, 1.0))) !== nothing
      @test (@inferred density(summary, points; h, kernel = epanechnikov_kernel)) !== nothing
      @test (@inferred density(summary, points; h, binning = :simple)) !== nothing
      @test (@inferred density(summary, points; h, start = normal_start)) !== nothing
      @test (@inferred density_standard_error(summary, points; h)) !== nothing
      @test (@inferred density_with_standard_error(summary, points; h)) !== nothing
    end
    @test (@inferred density(positive, 1.0; h = 0.2, kernel = gamma_kernel)) !== nothing
    @test (@inferred density(positive, [0.5, 1.0]; h = 0.2, kernel = gamma_kernel, normalize = true)) !== nothing
  end

  @testset "the power-sum quadrature readouts" begin
    @test (@inferred mean(summary)) !== nothing
    @test (@inferred var(summary)) !== nothing
    @test (@inferred std(summary)) !== nothing
    @test (@inferred central_moment(summary, 4)) !== nothing
    @test (@inferred expectation(summary, cos)) !== nothing
    @test (@inferred expectation_standard_error(summary, cos)) !== nothing
    @test (@inferred expectation_with_standard_error(summary, cos)) !== nothing
    for points in (xs, 0.1)
      @test (@inferred pushforward_density(summary, abs, abs.(points); h)) !== nothing
      @test (@inferred pushforward_density_standard_error(summary, abs, abs.(points); h)) !== nothing
      @test (@inferred pushforward_density_with_standard_error(summary, abs, abs.(points); h)) !== nothing
    end
  end

  @testset "the readouts of a weighted summary" begin
    weighted = Histogram1D(-1.25, 1.25, 400; count_type = Float64); observe!(weighted, x; weight = 0.3)
    @test (@inferred effective_sample_size(summary)) !== nothing
    @test (@inferred effective_sample_size(weighted)) !== nothing
    @test (@inferred var(weighted)) !== nothing
    @test (@inferred bandwidth(weighted)) !== nothing
    @test (@inferred expectation_with_standard_error(weighted, cos)) !== nothing
    for points in (xs, v, 0.1)
      @test (@inferred density(weighted, points)) !== nothing
      @test (@inferred density_with_standard_error(weighted, points)) !== nothing
    end
    weighted_joint = Histogram2D(-1.25, 1.25, 60, -1.25, 1.25, 60; count_type = Float64)
    observe_pairs!(weighted_joint, x, x; weight = 0.3)
    @test (@inferred effective_sample_size(weighted_joint)) !== nothing
    for points in (xs, 0.1)
      @test (@inferred conditional_expectation_with_standard_error(weighted_joint, cos, points; h = 0.2)) !== nothing
      @test (@inferred conditional_variance_with_standard_error(weighted_joint, points; h = 0.2)) !== nothing
      @test (@inferred conditional_density_with_standard_error(weighted_joint, 0.1, points; h_x = 0.2, h_y = 0.2)) !== nothing
      @test (@inferred conditional_pushforward_density_with_standard_error(weighted_joint, cos, 0.1, points; h_x = 0.2, h_z = 0.2)) !== nothing
      @test (@inferred bandwidth(weighted_joint, points)) !== nothing
    end
  end

  @testset "the conditional readouts" begin
    for points in (xs, v, 0.1)
      @test (@inferred conditional_mean(joint, points; h = 0.2)) !== nothing
      @test (@inferred conditional_mean(joint, points; h = 0.2, degree = 2)) !== nothing
      @test (@inferred conditional_variance(joint, points; h = 0.2)) !== nothing
      @test (@inferred conditional_variance(joint, points; h = 0.2, method = :plugin)) !== nothing
      @test (@inferred conditional_variance_standard_error(joint, points; h = 0.2)) !== nothing
      @test (@inferred conditional_variance_with_standard_error(joint, points; h = 0.2)) !== nothing
      @test (@inferred conditional_expectation(joint, cos, points; h = 0.2)) !== nothing
      @test (@inferred conditional_expectation_standard_error(joint, cos, points; h = 0.2)) !== nothing
      @test (@inferred conditional_expectation_with_standard_error(joint, cos, points; h = 0.2)) !== nothing
      @test (@inferred conditional_density(joint, 0.1, points; h_x = 0.2, h_y = 0.1)) !== nothing
      @test (@inferred conditional_density_standard_error(joint, 0.1, points; h_x = 0.2, h_y = 0.1)) !== nothing
      @test (@inferred conditional_density_with_standard_error(joint, 0.1, points; h_x = 0.2, h_y = 0.1)) !== nothing
      @test (@inferred transition_density(joint, 0.1, points; h_x = 0.2, h_y = 0.1)) !== nothing
      @test (@inferred transition_density_standard_error(joint, 0.1, points; h_x = 0.2, h_y = 0.1)) !== nothing
      @test (@inferred transition_density_with_standard_error(joint, 0.1, points; h_x = 0.2, h_y = 0.1)) !== nothing
      @test (@inferred conditional_pushforward_density(joint, abs, 0.1, abs.(points); h_x = 0.2, h_z = 0.1)) !== nothing
      @test (@inferred conditional_pushforward_density_standard_error(joint, abs, 0.1, abs.(points); h_x = 0.2, h_z = 0.1)) !== nothing
      @test (@inferred conditional_pushforward_density_with_standard_error(joint, abs, 0.1, abs.(points); h_x = 0.2, h_z = 0.1)) !== nothing
    end
  end

  @testset "the bandwidth selectors" begin
    for rule in (:normal, :sj, :isj)
      @test (@inferred bandwidth(summary; rule)) !== nothing
    end
    @test (@inferred bandwidth(summary; degree = 2)) !== nothing
    @test (@inferred bandwidth(positive; kernel = gamma_kernel, rule = :plugin)) !== nothing
    @test (@inferred bandwidth(joint, 0.1)) !== nothing
    @test (@inferred bandwidth(joint, xs)) !== nothing
  end
end

# The constructors too: a summary whose storage types are not inferred makes every readout of it infer
# `Any` in the caller, however well the readout itself infers (GBGCloudPhysics, 2026-12-21). `@inferred`
# infers from the arguments' types, so a type option is written as a literal inside a closure, as a caller
# writes it; the range is the closure's argument, so a literal range cannot carry the inference instead.
@testset "constructors are type-inferred" begin
  @test (@inferred Histogram1D(-1.0, 1.0, 64)) !== nothing
  @test (@inferred Histogram1D(Array, -1.0, 1.0, 64)) !== nothing
  @test (@inferred Histogram1D(-1.0f0, 1.0f0, 64; order = 2)) !== nothing
  @test (@inferred Histogram1D(Array, -1.0f0, 1.0f0, 64; order = 2)) !== nothing
  @test (@inferred ((a, b) -> Histogram1D(a, b, 64; accumulator_type = Float32))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram1D(Array, a, b, 64; accumulator_type = Float32))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram1D(a, b, 64; count_type = Float64))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram1D(Array, a, b, 64; count_type = Float64))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram1D(a, b, 64; order = 3, accumulator_type = Float32, count_type = Float64))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram1D(Array, a, b, 64; order = 3, accumulator_type = Float32, count_type = Float64))(-1.0, 1.0)) !== nothing
  @test (@inferred Histogram2D(-1.0, 1.0, 16, -1.0, 1.0, 16)) !== nothing
  @test (@inferred Histogram2D(Array, -1.0, 1.0, 16, -1.0, 1.0, 16)) !== nothing
  @test (@inferred Histogram2D(-1.0f0, 1.0f0, 16, -1.0f0, 1.0f0, 16; lag = 3)) !== nothing
  @test (@inferred Histogram2D(Array, -1.0f0, 1.0f0, 16, -1.0f0, 1.0f0, 16; lag = 3)) !== nothing
  @test (@inferred ((a, b) -> Histogram2D(a, b, 16, a, b, 16; accumulator_type = Float32))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram2D(Array, a, b, 16, a, b, 16; accumulator_type = Float32))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram2D(a, b, 16, a, b, 16; count_type = Float64))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram2D(Array, a, b, 16, a, b, 16; count_type = Float64))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram2D(a, b, 16, a, b, 16; lag = 1, accumulator_type = Float32, count_type = Float64))(-1.0, 1.0)) !== nothing
  @test (@inferred ((a, b) -> Histogram2D(Array, a, b, 16, a, b, 16; lag = 1, accumulator_type = Float32, count_type = Float64))(-1.0, 1.0)) !== nothing
end
