# Test suite entry point for GBGStreamingStatistics.
#
# Each module's tests live in their own file, included into its own wrapper module so that top-level
# test helpers and constants do not collide across files. Every file is also runnable on its own:
#   julia --project=. test/<module>.jl

module AccumulatorsTests;       include("accumulators.jl");       end
module HistogramsTests;         include("histograms.jl");         end
module Histogram2DTests;        include("histograms2d.jl");       end
module KernelsTests;            include("kernels.jl");            end
module LocalPolynomialTests;    include("localpolynomial.jl");    end
module MarginalDensityTests;  include("marginaldensity.jl");  end
module DensityConvergenceTests; include("density_convergence.jl"); end
module ConditionalExpectationsTests;         include("conditionalexpectations.jl");         end
module ConditionalDensityTests; include("conditionaldensity.jl"); end
module ConditionalConvergenceTests; include("conditional_convergence.jl"); end
module BandwidthTests;          include("bandwidth.jl");          end
module ExpectationsTests;       include("expectations.jl");       end
module LocalBandwidthTests;     include("localbandwidth.jl");     end
module OraclesTests;            include("oracles.jl");            end
module MergeabilityTests;       include("mergeability.jl");       end
module HyperstatisticsTests;    include("hyperstatistics.jl");    end
module WeightsTests;            include("weights.jl");            end
module ExactVarianceTests;     include("exact_variance.jl");     end
module AllocationsTests;        include("allocations.jl");        end
module InferenceTests;          include("inference.jl");          end
module MethodParityTests;       include("method_parity.jl");      end
module OracleRegistryTests;     include("oracle_registry.jl");    end
module AquaTests;               include("aqua.jl");               end
module JETTests;                include("jet.jl");                end
module HDF5Tests;               include("hdf5.jl");               end

using GBGCodingTools
GBGCodingTools.Engine.Harness.test(dirname(@__DIR__); checks = (GBGCodingTools.Render.wiring,))
