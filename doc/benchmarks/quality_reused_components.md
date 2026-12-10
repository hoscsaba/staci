# Reusing components and transport workspaces: Budapest benchmark

Measured 2026-12-09. The general component scheduler now reuses dependency partitions, component configurations/engines, interface bindings and transport work buffers. The numerical method, tolerances, CFL bound, reaction integrator and accepted trajectory are unchanged. Direct prescribed-endpoint evaluation remains enabled in both comparison paths.

## Same-binary measurements

Budapest large EPS INP, source `BUL_AJH_gh`, one-hour duration (3,600 s), report interval 1,800 s, default automatic temporal/spatial accuracy and hydraulic max iterations 200. This is the established one-hour tracer benchmark, not a 48-hour run.

All cases use one Release binary and run sequentially without concurrent STACI tests. `STACI_REFERENCE_COMPONENTS=1` releases/rebuilds components and work buffers; the default reuses them. The profile run uses `STACI_PROFILE_TRANSPORT=1` and is excluded from uninstrumented timing means. Wall includes startup, input/hydraulics, transport and full JSON output. Peak RSS is collected per child with `wait4`, converted to MiB.

| Case | Wall (s) | CPU (s) | Peak RSS (MiB) |
|---|---:|---:|---:|
| fresh_before | 40.566 | 40.432 | 649.5 |
| reused_1 | 35.504 | 35.413 | 717.9 |
| reused_2 | 36.253 | 36.144 | 726.1 |
| reused_profile | 44.643 | 43.194 | 727.1 |
| fresh_after | 42.236 | 41.652 | 692.0 |

Two-run uninstrumented means: fresh components **41.401 s**, reused components **35.878 s**. Speedup **1.154×**, runtime reduction **13.3%**. The previously saved direct-endpoint benchmark was 42.369 s; the fresh comparison here is rerun on the same binary as reuse, so it controls for environment/timing variation better than historical timing alone.

Uninstrumented peak RSS ranges: fresh 649.5–692.0 MiB; reused 717.9–726.1 MiB. Mean observed peak increases by 51.2 MiB. These peaks include the entire process, not just cache allocations. Retaining buffers trades memory for time.

## Exact numerical equivalence

All five numerical frame streams are **byte-identical**, excluding run-specific metadata. This covers every saved node value, pipe cell, mean, flow and reported local step count at 0, 1800 and 3600 s. The frames also exactly match the previous direct-endpoint result.

All numerical `run.json` results match across the five runs and the previous implementation: material transfers, pipe steps, temporal acceptance/rejection, events, reactions, tank substeps, spatial refinement/coarsening and defect summaries. Only control/output paths and the three new cache-work counters are excluded. There are 19,597,262 accepted pipe steps in every run.

Frame SHA256: `b5be05c587dc53a903a2b998044c9c28a3bcf7a1d17dca3fca13b4b5fb02996d`.
INP SHA256: `fac164bb8b4b1e296be89c1b5f3bec625414502c5aed0e633070b69bbca621da`.
Binary SHA256: `da414dad3d18edd20025f07af3e8f5b04fc20ea3b0f1b7f0523e21fa9e7e7820`.

## Reuse and profile evidence

| Counter | Fresh | Reused |
|---|---:|---:|
| `component_cache_builds` | 60 | 8 |
| `component_cache_hits` | 0 | 52 |
| `component_engines_created` | 3,667,152 | 488,946 |

Thus 52 of 60 scheduling windows reuse the partition; 8 rebuild it because the signed dependency connectivity changes. Component-engine constructions fall by 86.7%, from 3,667,152 to 488,946. Components still execute every required physical/numerical operation; these counters measure object construction, not skipped simulation.

Historical direct-endpoint profile versus the new profile (separate instrumented runs, not the uninstrumented A/B means):

| Phase | Prior profile (s) | Reused profile (s) |
|---|---:|---:|
| Dependency/component setup and state transfer | 6.393 | 3.431 |
| Temporal snapshots, rollback and error comparison | 2.551 | 1.361 |
| Two-half-step candidate evolution | 9.326 | 9.533 |
| Extra full-step error-estimation trajectory | 8.402 | 8.758 |
| Spatial probes and remapping | 3.438 | 3.673 |

The improvement is concentrated in construction and transaction workspace costs. Other phase times include profiling overhead and run-to-run variation; do not infer an isolated-kernel speedup from every row.

## Cache validity and refreshed data

- The exact cache key contains pipe/link flow signs, including zero, and active dispersive endpoint connectivity. Direction changes and opening/closing dependencies rebuild the SCCs and bindings. Node types and endpoint identities are immutable during a run.
- Flow magnitudes, demands, tank concentrations/volumes, pipe cells, proxy-link weights, net flows, boundary values, accepted-history intervals and cell-dependent conductances are refreshed every window, even on a hit.
- Time-step proposals restart exactly as with fresh engines. Local ledger amounts/counters reset, while network material accounting remains cumulative. Mixing factorizations are invalidated to avoid stale coefficients.
- Event heaps, activity masks, due/touched lists, coarse/fine snapshots, rollback metadata and history capacity reuse allocations. Mesh adaptation resizes buffers as required; histories bind to scheduler-owned slots rather than stack data or previous-window concentration copies.
- The cache retains only the current dependency partition and workspace high-water sizes since its last rebuild. It does not accumulate engines for historical partitions.

## Verification and reproduction

Full suite: **120/120 passed**, zero failures/skips, including all **20 mandatory native EPANET checks**; the release-result gate passed. No additional native tracer run was needed to establish an unchanged comparison, because the complete STACI output is byte-identical to the already compared output.

The enhanced `quality_components` release test runs 19 scenarios in three modes (default, identity-matrix mixing, fresh components), requiring exact frame/transfer/numerical-counter equality. Cases include tanks, valves/pumps/cycles, dispersion, age, chlorine, multiple species and non-water storage. New cache-specific cases test unchanged-direction flow-magnitude updates, EPS reversal, adaptive cell changes, and closing/reopening a dispersive pipe with zero advective transport. The ledger unit test checks reset isolation and rejects resetting an active transaction.

Model-local artifacts: `eps_quality/performance/schema4/tracer_benchmark/reused_components/`: `benchmark.py`, five controls/logs/result directories, `timings.json`, `verification.json`, `reused_profile/transport-profile.json`, and this report. Run `python3 benchmark.py` to reproduce the five-case comparison. The script contains explicit local model and binary paths.

Implementation: `src/quality_general.cpp` and `include/staci/quality_flux_ledger.h`. Regression: `tests/test_quality_components.py` and `tests/test_quality_flux_ledger.cpp`. The full JUnit result and release-gate output are saved beside this report as `quality_reused_components_suite.xml` and `quality_reused_components_release.txt`.
