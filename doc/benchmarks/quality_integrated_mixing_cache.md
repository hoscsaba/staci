# Integrated mixing-matrix cache and lazy diagnostics

2026-12-09. The previously measured prototypes are now integrated into the main
STACI general quality solver. No new control option is needed.

## Implementation

Literal diagnostic checks now use a `const char*` overload, constructing an
exception message only on failure. The dynamic negative-concentration message is
also formed only if that check fails. Error text and numerical checks are retained.

Each engine retains the sparse mixing matrix together with its LU factorization.
Component windows compare an exact coefficient signature containing node demands,
pipe flows, proxy-link flows and all pipe-end dispersion conductances. A changed
signature invalidates the factorization; the matrix is rebuilt at its next use.
Structural changes already recreate the component engines, covering node kinds,
endpoint maps, species and boundary identities. No approximate equality is used.
All RHS values are refreshed. Tank volumes and upstream concentrations change the
RHS rather than the fixed mixing coefficients. Every solve and residual check
remains in place. Accuracy settings, CFL and adaptive mesh policies are unchanged.

## Full regression and release verification

**121/121 tests passed**, no skips, including all **20 mandatory native EPANET
reference comparisons**. The release-result gate passed. Full suite time: 33.90 s.
`quality_components` now profiles its cached/fresh-engine comparisons and verifies
no increase in factorizations, with a strict decrease in its stable valve-network
case. Exact frame/transfer/counter comparisons cover changing flow magnitudes,
reversal, dispersive connectivity, adaptive cells, tanks and nonlinear reaction.

## Budapest timing

Established **one-hour EPS tracer** benchmark, source `BUL_AJH_gh`, reports at
0/1,800/3,600 s, 0.1 percentage-point absolute tolerance. Mesh begins at 8 cells,
can coarsen to 1, and refine to 128. Transport contraction remains enabled:
33,015 original pipes become 28,220 transport pipes in 2,801 chains. This is not a
48-hour quality rerun. Input SHA-256: `fac164bb8b4b1e296be89c1b5f3bec625414502c5aed0e633070b69bbca621da`.

The pre-change translation unit was saved before applying the patch, compiled
with the same Release flags and linked against the same remaining library objects.
It provides a fresh reference measurement instead of relying solely on last turn's
timings. Runs were sequential: reference, integrated, integrated, reference,
profiled integrated. Unprofiled runs determine the means.

| Variant | Wall time samples (s) | Mean (s) |
|---|---|---:|
| Before integration | 25.385, 25.620 | 25.502 |
| Integrated STACI | 20.629, 20.840 | 20.734 |
| Integrated, profiling enabled | 22.475 | excluded from mean |
| Native EPANET 2.2, 1 s quality step | 2.685 | 2.685 |

Measured time reduction: **18.70%** (speedup 1.230×).
These are paired current measurements; absolute times vary with machine load.
Native 10 s and 60 s runs were 0.493 and
0.265 s. Native timing includes loading,
hydraulics and quality, excluding Python extraction. STACI includes original-element
JSON output. The existing native pump warning 4 remains; native quality succeeds.

## Numerical identity

All five STACI runs have byte-identical result frames, including every saved
node value, original-link mean, individual concentration cell, flow, report time
and step count. The first metadata line is excluded from the hash because it
contains temporary paths/timestamps. Frame SHA-256:
`7ae7fccd6ffc4f21fa61253007034783179d224fc8ef3141b936d3c76d558f8f`.

Every `run.json` field except the control/output path also matches the saved
pre-change production result exactly, including all material-transfer entries,
spatial/temporal refinement decisions, accepted/rejected counters and numerical
conservation diagnostics. Accepted transport pipe steps remain **6,096,288**.
The saved prototype results have the same frame hash. Native 1 s final values
also match the previous native reference, so the existing STACI–EPANET accuracy
differences are unchanged; this optimization neither introduces nor fixes them.

Profiled mixing counts: 20,616,224 evaluations, including 17,201,260 prescribed
endpoint evaluations and 3,414,964 sparse solves. Factorizations fall from the
previous 1,397,929 to **186,409**. The optimization removes redundant preparation,
not numerical work needed to meet a weaker tolerance.

## Files and reproduction

Implementation: `src/quality_general.cpp`. Regression:
`tests/test_quality_components.py`. User documentation: `doc/quality_general.md`.
Artifacts beside this report: controls and raw outputs, `timings.json`,
`verification.json`, `transport-profile.json` under `integrated_profile/`, native
runs, full test XML/log, saved pre-change source/binary, `benchmark.py` and
`run_benchmark.sh`. The script rebuilds the reference from the saved source and
uses the current local STACI binary and native EPANET library paths.

Local artifacts: `/Users/hoscsaba/Munka/HydroReact/tests/Bp_alapmodell_teljes/eps_quality/performance/schema4/tracer_benchmark/integrated_mixing_cache`.
