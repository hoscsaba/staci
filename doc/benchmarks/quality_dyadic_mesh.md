# Conservative dyadic mesh: Budapest tracer benchmark

2026-12-09. Same 3,600 s EPS tracer case, source `BUL_AJH_gh`, reporting every
1,800 s; 28,108 nodes, 33,015 physical pipes, 33,065 total links. Default species
absolute tolerance is 0.1 percentage point. Input SHA-256:
`fac164bb8b4b1e296be89c1b5f3bec625414502c5aed0e633070b69bbca621da`.
This is the established one-hour performance case, not a 48-hour rerun.

## Implementation and tests

Adaptive targets are powers of two including one; explicit odd initial counts
remain supported and can coarsen (5 → 4 → 2 → 1). Default adaptive initial count
is 8, minimum 1, maximum 128. Fixed-grid legacy default remains 10. Conservative
volume-overlap remapping works for arbitrary old/new counts. One-cell dispersion
includes both boundary losses in its CFL bound. A single cell retains its full
volume and obeys the strict advective CFL; it is not an instantaneous shortcut.

All 120 CTest tests passed, with no skips, including all 20 mandatory native
EPANET reference tests; release-result gate passed. Added cases cover odd counts
with minimum 1 and 2, one-cell refinement, nonuniform conservative coarsening,
scalar and multispecies one-cell diffusion, and temporal convergence to the
analytical one-cell mixing solution. The final full-suite run includes the nonuniform mass and CSTR tests
and completed in 29.65 seconds; the release-result gate passed again.

## Timing and numerical differences

| Case | Wall time (s) | Accepted pipe steps | Active-node MAE vs EPANET (pp) | Maximum node difference (pp) |
|---|---:|---:|---:|---:|
| Previous STACI, stuck at 5 cells | 35.878 (historical two-run mean) | 19,597,262 | 0.3273 | 10.6161 |
| New STACI, minimum 2 | 28.908 | 10,298,744 | 0.4343 | 11.4374 |
| New STACI, minimum 1 (default) | 26.448 (26.401, 26.494) | 7,507,042 | 0.5994 | 14.2239 |
| Native EPANET 2.2, 1 s quality step | 2.632 | — | reference | reference |
| Native EPANET 2.2, 10 s quality step | 0.425 | — | — | — |
| Native EPANET 2.2, 60 s quality step | 0.233 | — | — | — |

Default STACI time is 26.29% lower than the historical baseline;
step count falls 61.69%. Minimum 1 saves another 8.51% wall time versus minimum 2.
The two default repetitions have byte-identical result frames. Minimum 2 is
byte-identical to the earlier experimental grid-8/minimum-2 run. New default
results are **not** numerically identical to the previous default: maximum
node change is 4.9091 pp (node 36166). Lower cost comes with more numerical mixing.

All MAEs above use the SAME union of 465 nodes where any of the four solutions
(old, new minimum 1, new minimum 2, native) exceeds 0.1 pp at 3,600 s. This differs
from earlier benchmark masks. All-node MAEs are 0.005415, 0.007198 and 0.010129 pp
respectively, but the many untouched nodes dilute that measure. Worst node vs
EPANET is 46489: 26.9544% native, 16.3383% old, 15.5170% minimum 2, 12.7305% minimum 1.
Across the common 530 active links, MAE is 1.1110, 1.1768 and 1.2920 pp respectively.
The pre-existing maximum link difference 36.2458 pp (801020409) persists; this work
does not resolve it. Full all-node/link metrics and worst IDs are in comparison.json.
EPANET is a comparison solution rather than mathematical truth; its time step
also changes transport diffusion. Native hydraulics gives the existing pump
warning 4; quality completes successfully. Native timing includes loading,
hydraulics and quality but excludes Python extraction; STACI includes JSONL output.

Maximum remapping volume-weighted concentration defect is 7.63e-12 for the default
run (roundoff scale, tracer percentage × m³). This proves conservation of the
remapping, not a global concentration accuracy bound. The local 0.1 pp tolerance
is not a guaranteed network-wide 0.1 pp error. For this front-sensitive benchmark,
minimum 2 is a better accuracy/time compromise than minimum 1. No input tolerance
was silently relaxed. Peak RSS was 836/782 MiB for default runs and 942 MiB for
minimum 2; historical reused-component runs were approximately 718–726 MiB.

## Internal pipe-chain contraction: feasibility, not implemented

Conservative screening finds **2,801 open chains**, comprising **7,596 pipes**.
Removing **4,795** intermediate nodes/segments would reduce transport pipe count
from 33,015 to **28,220** (14.52%). One closed cycle is excluded. Criteria include:
exactly two incident links, both ordinary positive-length open pipes; zero demand
in every demand category; equal diameter and roughness; zero minor losses; no
emitter, source, quality override, controlled element or control/rule node reference;
no pipe-specific reaction override. The current tracer control has no conflicting
piecewise reaction definitions. Screening is intentionally conservative.

These chains accounted for 24.36% of historical accepted pipe steps and
23.85% with the new one-cell mesh. Those percentages
are workload coverage, **not predicted time savings**. Of the ten largest old
step counts, only three qualify: 801022437, P-161 and 801024544. Thus contraction
would help but cannot remove all short-residence-time bottlenecks.

Recommended implementation: first contract **only the transport representation**
after hydraulics on the original network. This preserves established hydraulic
controls and results. Assert consistent signed flow along each chain at every EPS
window; if demands, leakage, boundary overrides or active topology invalidate
that condition, split the chain. For uniform positive-area geometry and identical
transport/reaction laws, a chain is a longer pipe. Its full volume and travel time
must be preserved; joining must not create instantaneous transfer.

Retain an immutable map from every original pipe to its chain offset, length and
orientation, and every removed junction to its interface position. Reconstruct
original pipe concentration means/cells by conservative cell/interval overlap;
sample junction/interface quality consistently with the transport flux. Preserve
original IDs, order, coordinates, hydraulic values, flow signs and output schema.
Maintain face-flux histories if original per-pipe material-transfer ledgers are
required. Do not assign the whole-chain mean to each original pipe. A conservative
reconstruction can preserve mass but cannot recover detail lost by a coarser mesh;
bit-identical concentrations are not a realistic promise.

Different initial concentrations must be retained as a piecewise initial field.
Different wall/bulk reactions, film storage, dispersion, species overrides, or
expressions using local `x`/`length` require piecewise geometry/parameter maps or
must prevent merging. Water-volume continuity alone is insufficient for biofilm.
Negative demands, pressure-dependent consumption, sources, tanks, pumps, valves,
control observations and closed/check-valve links prevent transparent contraction.
Endpoint reconstruction for dispersion must preserve concentration and diffusive
flux continuity. Pure cycles need separate handling, so exclude them initially.

Hydraulic contraction is mathematically possible for simple uniform series pipes
(additive friction loss and summed length, including D-W at the same Reynolds
number), but is a separate change: intermediate pressure/head reconstruction and
all control observation points must be preserved. Transport-only contraction is
the smaller, better-isolated next step. Validate with pulse mass/travel time,
reverse flow, EPS closure, dispersion, nonlinear/multispecies reaction and original
ID/material-ledger reconstruction tests before a Budapest timing comparison.

Artifacts beside this report: control JSONs, raw runs, native runs, timings.json,
comparison.json, merge-analysis.json (all chains), benchmark.py, compare.py,
analyze_merge.py, test-results.xml and spatial-tests.json.

Local artifacts: `/Users/hoscsaba/Munka/HydroReact/tests/Bp_alapmodell_teljes/eps_quality/performance/schema4/tracer_benchmark/dyadic_mesh`.
