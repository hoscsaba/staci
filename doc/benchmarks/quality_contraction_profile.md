# Budapest contracted tracer: renewed profiling and exact-output probes

Implementation update: the measured lazy-diagnostic and mixing-cache changes are now integrated; see [integration verification](quality_integrated_mixing_cache.md). The measurements below describe the preceding prototype investigation.

2026-12-09; macOS/arm64 Release (`-O3 -DNDEBUG`). Same one-hour EPS tracer
benchmark as before: source BUL_AJH_gh, 3,600 s, reports every 1,800 s,
0.1 percentage-point absolute tolerance, adaptive mesh 8 initially / 1 minimum /
128 maximum. The original 33,015 pipes become 28,220 transport pipes in 2,801 chains.
All original output IDs are restored. No tolerance, numerical method, mesh policy,
hydraulic option or accepted step sequence was relaxed in these experiments.

## What was measured

Three measurement methods: uninstrumented end-to-end wall/CPU time, explicit nested
C++ timers/counters, and macOS `sample` at 1 ms. The latter sampled 22,127 main-thread
stacks. Sleeping OpenMP helper-thread samples are excluded from CPU conclusions.
Instrumented (26.85 s) and sampled (29.34 s wall / 24.94 s CPU) runs are not used in
speedup averages; their measurement overhead is material. The initial uninstrumented
run was 24.34 s; current-binary bracketed runs were 23.62 and 23.95 s.

| Variant | Wall mean (s) | Samples | Reduction vs current baseline |
|---|---:|---|---:|
| Current contracted STACI | 23.786 | 23.623, 23.950 | — |
| Prototype: lazy literal/dynamic error messages | 22.745 | 23.039, 22.452 | 4.38% |
| Above + mixing matrix/factorization reuse | 20.171 | 20.118, 20.224 | 15.20% |
| Native EPANET 2.2, 1 s quality step | 2.572 | fresh run | — |

Native hydraulics: 0.130 s; quality: 2.394 s.
Native 10 s and 60 s runs were 0.417 and
0.233 s. Therefore the quoted near-10× gap
uses the 1 s native reference, not EPANET's faster 60 s transport run. Native timing
includes opening/hydraulics/quality and excludes Python extraction; STACI includes
original-element output. The pre-existing native hydraulic pump warning 4 remains;
quality succeeds.

## Time breakdown

Times below belong to the instrumented baseline and are not directly additive with
the uninstrumented means. The high-level rows partition most of the 26.15 s measured
before profile export; nested detail must not be added again.

| Main phase | Seconds |
|---|---:|
| Hydraulic schedule, excluding transport callbacks | 9.181 |
| Transport/controller/component processing | 14.246 |
| Spatial error estimation | 1.397 |
| Control parsing/validation + contraction candidates | 0.872 |
| Quality/run output | 0.312 |

Hydraulic schedule detail: actual hydraulic simulation **plus exports** 7.959 s;
reading/parsing/disposing the two passes through a 70,279,457-byte, 9-state schedule
0.878 s; system/model build 0.194 s; contraction hydraulic screening 0.037 s;
contraction/engine construction 0.051 s. Other small setup/metadata/cleanup costs
complete this phase. The 7.959 s figure is not pure hydraulic solve time.

The CPU sample independently locates 5,939 main-thread samples inside
`Staci::solve_system`, out of 7,240 inside `SimulationModel::run` (~82% of that
subtree; 26.8% of all main-thread samples). Thus removing temporary result files
alone cannot eliminate most hydraulic cost. Main-thread allocation/free leaf frames
account for ~35.5% of samples across the whole run; this is a sampled observation,
not an independently timed additive phase.

The 14.246 s transport phase contains:

| Nested transport category | Baseline seconds | Cached prototype seconds |
|---|---:|---:|
| Pure algebraic components | 5.206 | 2.153 |
| Coarse error-estimator trajectories | 2.515 | 2.110 |
| Fine accepted-candidate trajectories | 3.228 | 2.694 |
| Trial snapshot/rollback/comparison overhead | 0.830 | 0.638 |
| Component/scheduler setup and handoff | 2.361 | 2.154 |

Mixing alone, nested inside those rows, is **7.210 s**, falling to **3.392 s** in
the prototype. There are 20,616,224 mixing calls: 17,201,260 already use the prescribed
endpoint shortcut, while 3,414,964 use a sparse solve. Baseline factorization count
is **1,397,929**; preserving matrices across unchanged component windows reduces it
to **186,409** without reducing the 3,414,964 solve calls. Sparse symbolic/numeric
work was being discarded at every 60 s transport window even when coefficients
were unchanged. Cached matrices also avoid rebuilding identical sparse storage
at every solve; the residual check remains active.

All pipe `prepare`/`finish` kernels together take only **1.311 s** in the baseline.
Reaction-cell calls are zero for this tracer. Tank/cycle/multipipe components are
not the dominant cost (one coupled group in this profile, about 0.00046 s).
Consequently further loosening CFL, coarsening cells or weakening error checks is
not a justified route to accuracy-preserving acceleration here.

## Short pipes after contraction

The busiest remaining pipe is `801032162`: length 0.2 m, minimum advective residence
0.456 s, 12,142 accepted steps, about 0.00265 s in its numerical kernel and 0.00982 s
including its singleton component work. Next are `800514709` (10,568 steps) and
`802012266` (9,486). These are internal transport IDs/anchor IDs, not necessarily
individual original subsegments when a chain exists.

58 pipes with minimum residence below 1 s account for 5.61% of accepted steps;
869 below 5 s account for 29.50%; 1,661 below 10 s for 38.88%; 5,350 below 60 s for
54.08%. Short residence still affects work, but the previously dominant short-pipe
problem is no longer the sole or largest whole-program bottleneck.

## Ranked next work, keeping accuracy

1. **Productionize the measured mixing-cache and lazy-message changes.**
   The prototype saves about 3.62 s / 15.2% end-to-end. All numerical outputs are
   byte-identical. Cache invalidation must include full flow magnitudes, demands,
   dispersion conductances/cell counts, and structural/boundary changes; topology
   alone is insufficient. The experiment retains all solves and residual checks.
   The source prototype still assembles temporary triplets before some cached
   solves; eliminating those allocations is a further opportunity, not a measured
   additional gain. Literal `require` calls currently construct temporary strings
   despite success; a `const char*` overload and guarded dynamic messages avoid
   that work without changing diagnostics.

2. **Use direct, precomputed mixing weights for simple acyclic junctions; retain
   the general sparse solver for genuinely coupled components.**
   After caching, 3.4 million small solves still remain. Weighted mixing is the same
   algebraic equation, but floating-point operation order and residual/error
   policies must be checked before claiming bit identity. Reuse scalar/vector RHS
   and result buffers: the already optimized prescribed-endpoint path still creates
   small dynamic vectors millions of times. Preserve immutable history and rollback
   ownership; blindly sharing one work buffer between RK stages is unsafe.
   These further gains are not measured and must not be added to the 15.2% above.

3. **Cache a validated hydraulic schedule across quality runs on the same model.**
   This is especially valuable for multiple source tracers, age and chlorine on
   the same 48-hour hydraulic case. The first run still pays hydraulic cost;
   subsequent runs can avoid the measured ~8 s simulation/export stage in this
   one-hour benchmark. Cache keys must cover INP contents, hydraulic numerical
   settings, horizon/report scheduling, all controls/options and solver version.
   Preserve every event state and IEEE float64 values. Structured/binary streaming
   can additionally remove most of the 0.878 s JSON parsing cost. This is a potential
   saving, not an implemented or measured warm-cache speedup.

4. **For cold single runs, investigate the hydraulic linear system itself.**
   STACI solves a mixed head-and-flow system with 61,186 unknowns here, through
   general sparse LU. The local EPANET 2.2 source uses Todini's global-gradient
   formulation and solves for 28,095 junction heads through Cholesky. Eliminating
   suitable pipe-flow corrections (Schur complement) could reduce STACI's linear
   system while retaining the same Newton equations and stopping criteria.
   Special valves, active constraints, pressure-dependent demands, isolated gauges
   and singular/near-zero gradients need a safe fallback. This is a larger change,
   requires native hydraulic regressions and full EPS comparison, and has no
   measured speedup yet. STACI already caches symbolic analysis within a solve;
   simply proposing symbolic caching as if absent would be incorrect. Reuse across
   hydraulic states is a separate, smaller possibility when the pattern is unchanged.

5. **Exact zero-state fast path, with a proof based on full accepted histories.**
   18,730 internal pipes are exactly zero at all three saved report times, covering
   3,748,522 steps (61.5%) and 3.89 s of singleton-component time. These snapshots
   alone do NOT prove they stayed zero between reports. A safe shortcut must prove
   zero initial cell states and all upstream histories over the whole window, no
   nonzero source and an identically zero reaction source at zero. This applies to
   inert tracer and some homogeneous decay cases; age and arbitrary unknown
   reactions must retain ordinary integration. Such a proof permits exact unchanged
   state/history propagation, not a relaxed CFL time step. Tank volumes and error
   diagnostics still require their own updates. No speedup is claimed without this
   extra check and a numerical regression; the 61.5% is candidate step coverage,
   not a predicted wall-time reduction.

## Verification and delivered state

All measured variants retain **6,096,288** accepted pipe steps. Full result-frame
SHA-256 is `7ae7fccd6ffc4f21fa61253007034783179d224fc8ef3141b936d3c76d558f8f`.
Every concentration cell/node/link, original flow and every run.json field other
than the control/output path matches exactly, including all material-transfer
entries, adaptation decisions and numerical counters. Thus existing EPANET
concentration discrepancies are unchanged, not corrected by these optimizations.

The profiling extension passed **121/121** full tests, all 20 mandatory native
EPANET comparisons, and the release-result gate. The cached-mixing prototype also
passed five targeted suites: components, chain contraction, pipe-local stepping,
general chemistry and native age/chlorine comparison. These cover EPS reversal,
changing flow magnitudes, dispersion, adaptive cells, tanks, nonlinear reaction,
rollback and fresh/reused component equivalence. A full production integration of
the optimization still merits the complete release gate.

Only diagnostics/counters were added to the main solver. Optimizations remain in
separate `/tmp/staci-profile-probes` binaries; their source and patches are archived
under `prototypes/`. No tolerance or permanent algorithm change was made. Peak RSS
varied substantially (cached trials ~704–906 MiB); timing averages use unprofiled
runs, and no reliable memory improvement is claimed from these few samples.

Artifacts beside this report: `analysis.json`, `timings.json`, baseline and prototype
controls/runs, `cpu-sample.txt`, profiles, native references, `prototype-tests.json`,
full CTest XML/logs, patches, and scripts. `run_profile.sh` rebuilds the isolated
probes and repeats the measurements on this macOS workspace. CPU sampling uses
`/usr/bin/sample`; local library and model paths are explicit in the scripts.

Code evidence: STACI `src/quality_general.cpp` (mixing and component refresh),
`src/epanet_extended_simulation.cpp` (hydraulic schedule), `src/Staci.cpp`
(`solve_system`, `solve_sparse_system`). Native evidence is the local EPANET 2.2
`SRC_engines/src/solver/hydsolver.c` (`linsolve(sm, net->Njuncs)`) and
`SRC_engines/src/solver/smatrix.c` (Cholesky solver).

Local artifacts: `/Users/hoscsaba/Munka/HydroReact/tests/Bp_alapmodell_teljes/eps_quality/performance/schema4/tracer_benchmark/contraction_profile`.
