# Budapest tracer: targeted transport profile

Measured 2026-12-09 on the same one-hour EPS tracer case as the [component benchmark](quality_components_budapest.md): source `BUL_AJH_gh`, default tolerances (0.1 percentage points), automatic spatial adaptation, unchanged INP and hydraulics. No numerical acceleration was implemented in this profiling task.

## Measurement and equivalence

Profiling is opt-in via `STACI_PROFILE_TRANSPORT=1`. Monotonic wall timers record both disjoint phases and explicitly nested subcosts. A complete uninstrumented run precedes and follows the profiled run; cases run sequentially, with no simultaneous STACI tests.

| Run | Wall seconds | CPU seconds |
|---|---:|---:|
| baseline_before | 65.006 | 64.429 |
| profiled | 74.274 | 74.188 |
| baseline_after | 65.443 | 65.423 |

Mean uninstrumented wall: 65.225 s. Profiled wall: 74.274 s, 13.9% above that mean. This difference includes instrumentation and timing variability; no exact overhead correction is applied. Detailed phases below belong to the instrumented run (74.113 s before profile serialization).

All numerical frame lines (excluding run-specific metadata) are byte-identical across the three runs and the previous component benchmark. SHA256: `b5be05c587dc53a903a2b998044c9c28a3bcf7a1d17dca3fca13b4b5fb02996d`. All runs execute 19,597,262 accepted pipe steps. Binary SHA256: `1983800e7093a88558d28ef4ad581f438a9b80c64c8f74972871ebed8b3c03d5`.

## Disjoint runtime phases

| Phase | Seconds | Share of instrumented internal wall |
|---|---:|---:|
| Two-half-step candidate evolution, including rejected trials | 23.366 | 31.5% |
| Extra full-step evolution for temporal error estimate | 20.809 | 28.1% |
| Temporal snapshots, rollback, comparison and controller bookkeeping | 2.842 | 3.8% |
| Dependency construction, component setup, histories/state transfer and teardown | 7.001 | 9.4% |
| Standalone algebraic component solves | 6.096 | 8.2% |
| Spatial probes, comparison and remapping | 4.034 | 5.4% |
| Hydraulic/import/schedule work outside quality callbacks | 8.642 | 11.7% |
| Quality frames and run-record serialization/output | 0.323 | 0.4% |
| Other initialization/finalization and unclassified work | 1.001 | 1.4% |

Temporal-estimation overhead (coarse trajectory plus snapshots/comparison) is 23.651 s; including spatial estimates gives 27.685 s. This does not imply it can be removed without replacing error control.

## Nested costs: do not add these to the table above

- Pipe prepare/finish kernels: **4.195 s** (including reactions, accepted/pending pipe flux bookkeeping and outlet history recording; excluding spatial probes).
- Node integration inside dynamic coarse/fine trajectories: **32.153 s**.
- All measured node integration, including standalone algebraic nodes: **38.048 s**.
- Mixing routine itself, including final point evaluations: **38.369 s**. This overlaps node integration and other evolution work.
- Remaining dynamic advance work after subtracting pipe kernels and dynamic node integration: **7.826 s**. This is a residual covering event queues, final mixing, histories, transactions and timer overhead, not a pure queue timer.

The key finding is that short-pipe CFL events repeatedly trigger costly endpoint/mixing machinery. The arithmetic update of the pipe cells is a much smaller cost than the work surrounding it.

## Which pipes cost the most?

The following ranking uses the complete solve of a component containing exactly one pipe, including its endpoint handling and temporal error-estimation trajectories. It excludes graph/component construction and separate upstream algebraic components. Shared multi-pipe group time is reported separately, never charged fully to every member.

| Pipe | Length (m) | Minimum advective residence (s) | Accepted steps | Component solve (s) | Pipe kernels (s) |
|---|---:|---:|---:|---:|---:|
| `801022437` | 0.100 | 0.213 | 94,938 | 0.168 | 0.0200 |
| `801032162` | 0.200 | 0.456 | 49,328 | 0.088 | 0.0104 |
| `800514709` | 0.600 | 0.393 | 39,854 | 0.071 | 0.0085 |
| `802012266` | 0.400 | 0.531 | 37,842 | 0.067 | 0.0080 |
| `P-161` | 0.088 | 0.555 | 35,656 | 0.064 | 0.0076 |
| `800502478` | 0.300 | 0.595 | 35,560 | 0.064 | 0.0075 |
| `801029018` | 0.600 | 0.648 | 34,598 | 0.062 | 0.0073 |
| `801024544` | 0.900 | 0.208 | 33,994 | 0.060 | 0.0072 |
| `801024816` | 0.300 | 0.484 | 32,412 | 0.059 | 0.0069 |
| `801025229` | 0.200 | 0.630 | 32,358 | 0.058 | 0.0069 |
| `800509911` | 0.300 | 0.652 | 31,620 | 0.056 | 0.0067 |
| `801032187` | 0.300 | 0.727 | 30,830 | 0.055 | 0.0065 |

All singleton-pipe component solves total 47.061 s. Top 10 singleton components account for 1.61% of that cost. The slowdown is distributed over many pipes, not one pathological link.

| Cumulative class | Pipes | Share of attempted pipe steps | Share of pipe-kernel time | Singleton-component seconds |
|---|---:|---:|---:|---:|
| Length < 1 m | 1,031 | 31.0% | 29.8% | 10.816 |
| Length < 5 m | 5,265 | 71.1% | 69.0% | 26.222 |
| Length < 10 m | 8,694 | 81.3% | 79.2% | 31.077 |
| Minimum residence < 1 s | 68 | 8.7% | 8.3% | 2.929 |
| Minimum residence < 10 s | 2,100 | 62.4% | 60.3% | 22.082 |
| Minimum residence < 60 s | 6,998 | 83.3% | 81.1% | 31.319 |

Residence is pipe volume divided by absolute transport flow, tracked over the run. The profile also records cell counts, velocity, attempted/coarse/fine steps, and the shortest actual timestep. The latter can be a short interval remainder and is not necessarily a sustained CFL limit. These cumulative classes overlap.

Largest measured coupled-component costs:
- 0.0005 s across 12 component solves: `801024567`, `801024566`, `801024565`, `801024564`, `801024563`, `801024562`, `801024561`, `P-88`, `P-89`, `P-90`, `P-91`

At the three saved times (0, 1800, 3600 s), 32,321 pipes have zero tracer in every cell; these account for 94.6% of attempted pipe steps. This is only an observation at report times, not proof of no between-report transient. It motivates an exact stationary-state fast path, not blind skipping.

## Recommended acceleration order

1. **Direct endpoint evaluation and simple algebraic mixing.** In `Engine::mixing`, a sparse matrix is constructed and solved even when all interface nodes are prescribed reservoirs and the matrix reduces to the identity. Return the prescribed histories directly in this case; use direct scalar/flow-weighted evaluation for diagonal or acyclic mixing. Retain the coupled solver for actual algebraic cycles and tanks. This targets the largest measured nested cost without changing the transport scheme or CFL limit.
2. **Reuse component structure and buffers.** Reuse SCC topology, index maps, engine objects, sparse structure and workspace while signed connectivity is unchanged. Refresh flows, volumes, histories and conductances when hydraulics or spatial resolution changes. Cache validity must include valve state, flow reversal and dispersive connectivity. Avoid millions of repeated component constructions and allocations.
3. **Avoid redundant temporal-estimation trajectories.** For short pipes, both the coarse macro interval and the two half intervals are internally split into almost the same CFL-limited substeps. An embedded local estimator or safely reusable stages can reduce this duplicated work. This changes numerical error estimation and requires explicit convergence, conservation and native-reference tests; do not simply remove the coarse run or loosen tolerances.
4. **Exact stationary-state aggregation where provable.** For passive tracer with uniform concentration, constant matching inlet histories, zero source and compatible dispersion boundaries, aggregate equivalent CFL-safe substeps analytically, preserving transferred mass and stopping at every relevant boundary/hydraulic event. A snapshot of zero tracer is insufficient. General or explicitly time-dependent reactions need a certified exact invariant or must use the normal adaptive integrator. Water age must not be skipped as stationary.
5. **Less frequent spatial probes on certified quiet pipes.** Spatial estimates are a secondary cost here. Increase inspection intervals only with an invalidation rule for incoming fronts, changed reactions, flow, or boundary conditions. Retain conservative remapping and the existing error limits.

Do not delete short physical pipes, change INP geometry, increase CFL beyond its bound, or disable error control to produce an attractive timing. Output optimization has little scope in this measurement. No speedup for these proposals has been measured yet.

## Artifacts and reproducibility

Model directory: `eps_quality/performance/schema4/tracer_benchmark/targeted_profile/` contains `run_profile.py`, `analyze.py`, all three controls/logs/results, `timings.json`, `verification.json`, `analysis.json`, and `profiled/transport-profile.json`. The scripts use explicit local model and binary paths. Run the benchmark first, then the analysis. `pilot_*` files record the earlier instrumentation pass and are not the numbers in this report.

The final suite and release check are recorded in `quality_transport_profile_suite.xml` and `quality_transport_profile_release.txt` beside this report.
