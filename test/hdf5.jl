# HDF5 persistence (the weak-dependency extension): summaries write to / read from HDF5 *groups* in a file
# the consumer owns, exactly (fields, element types, shapes), and the reload still merges. Loading HDF5
# here triggers the extension `GBGStreamingStatisticsHDF5Ext`.
using Test
using GBGStreamingStatistics
using HDF5
using Random

@testset "HDF5 persistence (extension)" begin
  mktempdir() do dir
    path = joinpath(dir, "summaries.h5")

    Random.seed!(1)
    h1 = Histogram1D(-8.0, 8.0, 200; order = 4); observe!(h1, randn(50_000))
    hc = Histogram1D(-8.0, 8.0, 200; order = 3, count_type = Float64)   # the Float-count cone variant
    observe!(hc, randn(30_000)); scale!(hc, 0.5)
    xs = randn(40_000)
    h2 = Histogram2D(-6.0, 6.0, 60, -6.0, 6.0, 60; lag = 4)
    observe_pairs!(h2, xs, 0.6 .* xs .+ 0.8 .* randn(40_000))

    h2w = Histogram2D(-6.0, 6.0, 60, -6.0, 6.0, 60; count_type = Float64)
    observe_pairs!(h2w, xs, 0.6 .* xs .+ 0.8 .* randn(40_000); weight = 0.5)

    # several summaries into ONE file, in groups, beside a plain dataset — the consumer owns the file
    h5open(path, "w") do f
      f["note"] = "hello"                  # the user's own data
      group = create_group(f, "stats")
      write_histogram(group, "marg", h1)       # verb form, into a group they made
      group["cone"] = hc                       # the setindex! sugar
      write_histogram(f, "joint", h2)      # directly under the file root
      f["weighted joint"] = h2w
    end

    @testset "exact round-trip: fields, element types, shapes" begin
      h5open(path, "r") do f
        r1 = read_histogram(f, "stats/marg")        # by path
        rc = read_histogram(f["stats"], "cone")     # by group handle
        r2 = read_histogram(f, "joint")

        @test r1 isa Histogram1D
        @test r1.lower == h1.lower && r1.upper == h1.upper
        @test eltype(r1.counts) == UInt64
        @test r1.counts == h1.counts
        @test r1.powersums == h1.powersums

        @test eltype(rc.counts) == Float64          # the cone variant's count eltype is preserved
        @test rc.counts == hc.counts
        @test rc.powersums == hc.powersums
        @test rc.squared_weights == hc.squared_weights && r1.squared_weights === nothing
        @test size(rc.powersums, 1) == 3            # order preserved

        @test r2 isa Histogram2D
        @test r2.n_x == h2.n_x && r2.n_y == h2.n_y && r2.lag == 4
        @test r2.lower_x == h2.lower_x && r2.upper_y == h2.upper_y
        @test r2.counts == h2.counts
        @test r2.powersums == h2.powersums
        rw = read_histogram(f, "weighted joint")
        @test rw.counts == h2w.counts && rw.powersums == h2w.powersums
        @test rw.squared_weights == h2w.squared_weights && r2.squared_weights === nothing
      end
    end

    @testset "functional round-trip: estimators agree after reload" begin
      r1 = h5open(path, "r") do f; read_histogram(f, "stats/marg"); end
      @test mean(r1) == mean(h1)
      @test density(r1, 0.3; h = 0.4) == density(h1, 0.3; h = 0.4)
    end

    @testset "reload is bit-exact and still mergeable" begin
      Random.seed!(2); d = randn(80_000)
      summary_a = Histogram1D(-8.0, 8.0, 200); observe!(summary_a, view(d, 1:40_000))
      summary_b = Histogram1D(-8.0, 8.0, 200); observe!(summary_b, view(d, 40_001:80_000))
      p = joinpath(dir, "half.h5")
      h5open(p, "w") do f; write_histogram(f, "a", summary_a); end
      ra = h5open(p, "r") do f; read_histogram(f, "a"); end
      @test ra.counts == summary_a.counts && ra.powersums == summary_a.powersums   # reload reproduces it bit-for-bit
      # merging into the reload matches merging into the original (reload preserves the mergeable structure;
      # `==` here, not `≈`, because ra is bit-identical to a, so the two merges share operands and order)
      ma = merge!(ra, summary_b); mo = merge!(deepcopy(summary_a), summary_b)
      @test ma.counts == mo.counts && ma.powersums == mo.powersums
    end

    @testset "self-describing: attributes readable as plain HDF5" begin
      h5open(path, "r") do f
        group = f["stats/marg"]
        @test attrs(group)["type"] == "GBGStreamingStatistics.Histogram1D"
        @test attrs(group)["version"] == 2
        @test attrs(group)["lower"] == -8.0
        @test Set(keys(group)) == Set(["counts", "powersums"])
        @test Set(keys(f["stats/cone"])) == Set(["counts", "powersums", "squared_weights"])
        @test attrs(f["joint"])["version"] == 2
        @test Set(keys(f["joint"])) == Set(["counts", "powersums"])
        @test Set(keys(f["weighted joint"])) == Set(["counts", "powersums", "squared_weights"])
      end
    end

    @testset "a Float-count file without squared weights reads them as unknown" begin
      p = joinpath(dir, "version1.h5")
      h5open(p, "w") do f
        write_histogram(f, "old", hc); delete_object(f["old"], "squared_weights"); attrs(f["old"])["version"] = 1
        write_histogram(f, "integer", h1); attrs(f["integer"])["version"] = 1
        write_histogram(f, "old joint", h2w); delete_object(f["old joint"], "squared_weights"); attrs(f["old joint"])["version"] = 1
      end
      old, integer, joint = h5open(p, "r") do f
        read_histogram(f, "old"), read_histogram(f, "integer"), read_histogram(f, "old joint")
      end
      @test old.counts == hc.counts && mean(old) == mean(hc)
      @test density(old, 0.3; h = 0.4) == density(hc, 0.3; h = 0.4)
      @test isnan(effective_sample_size(old)) && isnan(var(old))
      @test isnan(density_standard_error(old, 0.3; h = 0.4)) && isnan(expectation_standard_error(old, cos))
      @test_throws ArgumentError bandwidth(old)
      @test isnan(effective_sample_size(merge!(deepcopy(hc), old)))          # unknown stays unknown
      @test bandwidth(integer) == bandwidth(h1)                                # integer counts lose nothing
      @test conditional_mean(joint, 0.3; h = 0.4) == conditional_mean(h2w, 0.3; h = 0.4)
      @test conditional_density(joint, 0.3, 0.1; h_x = 0.4, h_y = 0.3) == conditional_density(h2w, 0.3, 0.1; h_x = 0.4, h_y = 0.3)
      @test isnan(effective_sample_size(joint))
      @test isnan(conditional_expectation_standard_error(joint, cos, 0.3; h = 0.4))
      @test isnan(conditional_variance_standard_error(joint, 0.3; h = 0.4))
      @test isnan(conditional_density_standard_error(joint, 0.3, 0.1; h_x = 0.4, h_y = 0.3))
      @test isnan(conditional_pushforward_density_standard_error(joint, exp, 0.3, 1.0; h_x = 0.4, h_z = 0.3))
      @test_throws ArgumentError bandwidth(joint, 0.3)
    end

    @testset "error paths" begin
      h5open(path, "r") do f
        @test_throws ArgumentError read_histogram(f, "note")     # a dataset, not a group
        @test_throws ArgumentError read_histogram(f, "absent")   # no such object
        @test_throws ArgumentError read_histogram(f, "stats")    # a group, but no histogram type tag
      end
    end
  end
end
