# Benchmarks

The performance suite. The single performance-critical path is the **per-sample accumulation hot
loop** (`observe!`); post-hoc smoothing is second-order (`docs/PERFORMANCE.md`).

!!! note
    Not yet populated. The first benchmark class to add is the accumulation hot loop: the atomic
    scatter-add of the counts and the power-sums about the bin center, on CPU and GPU.
