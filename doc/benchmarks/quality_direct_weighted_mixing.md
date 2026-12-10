# Direct weighted junction mixing

Completed 2026-12-10. No new user setting is required.

## Implementation and coverage

`src/quality_general.cpp` directly evaluates independent water-volume junction
balances whose zero-volume inflows all have prescribed concentrations. Pipe-end
advection, dispersion, withdrawals, negative-demand injections, tank stage values,
accepted upstream histories, explicit boundaries and stagnant-node fallback retain
their existing semantics. Unknown-to-unknown dependencies retain sparse LU.
Finite-value, non-negativity and residual checks remain active. Mesh, tolerances,
CFL, reactions and hydraulic calculation are unchanged.

`STACI_REFERENCE_MIXING=1` retains the general sparse path. The component regression
compares frames and transfer/step/adaptation records exactly with that path and
fresh component engines. It covers valves, pumps, tanks, reversal, changed flows,
dispersion, age, chlorine and multiple species; a new unequal-inflow two-source
case additionally checks the analytical weighted average.

Final full suite: **121/121 passed**, no skips, **20/20 mandatory native EPANET
comparisons**, release-result gate passed. Elapsed test time: **52.69 s**.

## Budapest one-hour EPS tracer benchmark

Source `BUL_AJH_gh`, reports at 0/1800/3600 s, automatic 0.1 percentage-point
absolute tolerance, adaptive cells and chain contraction enabled. The pre-change
source was saved and compiled with identical flags, then linked with the same
remaining objects. Timings below are fresh sequential runs, after tests finished.
An earlier exploratory run overlapped testing and is excluded.

| Variant | Samples (s) | Mean (s) |
|---|---|---:|
| Previous STACI | 34.448, 34.851 | 34.650 |
| Direct weighted STACI | 32.855, 32.652 | 32.754 |
| Native EPANET 2.2, 1 s quality step | 4.287 | 4.287 |

**5.47% less elapsed time (1.058× speedup)**. Machine conditions differ from
previous reports; compare these paired measurements, not historical absolute
seconds. STACI includes JSON export; native timing excludes Python extraction.
Native retains its existing pump warning 4, while quality completes successfully.

## Numerical comparison

The new results are **not bit-identical** to sparse LU: direct accumulation changes
floating-point operation order. Across every saved node, link mean and cell value,
maximum absolute change is **2.9309887850104133e-13 percentage points**. Maximum
transfer-ledger change is **1.4551915228366852e-11** in the existing ledger units.
These are roundoff-scale changes, not a relaxation of accuracy settings.
All `run.json` fields except the control path and transfer floating-point values
are exactly equal, including adaptive decisions and accepted/rejected counters.
Accepted transport pipe steps remain **6,096,288**. Both new runs and the profiled
run have the same frame hash:
`ac71f0867d0ce784047bec630cb2099afdaa3a96e4a93c6177d3611326c4526d`.
The old frame hash is
`7ae7fccd6ffc4f21fa61253007034783179d224fc8ef3141b936d3c76d558f8f`.

Native final values are exactly equal to the previous native reference. Existing
maximum final STACI–EPANET differences remain 15.96252338221741 percentage points
at node `46489` and 36.24578504638765 at link `801020409`, up to roundoff. This
optimization neither introduces nor fixes these pre-existing discretization
and solver differences; EPANET is a comparison, not an exact solution.

Profile counters: **3,414,929 weighted solves**, **1 sparse solve/factorization**,
17,201,206 prescribed evaluations. Previous profiling had 3,414,964 sparse solves
and 186,409 factorizations. Low-level evaluation counts can differ slightly through
roundoff although accepted step/adaptation counters remain identical.
Profile timer totals disagree with the outer process timer (935.69 vs 36.89 s),
consistent with clock/suspend effects; nested profile timings are therefore excluded
from performance conclusions. The unprofiled paired timings above are supported
by similar CPU times (previous 34.42/34.36 s, new 32.78/32.64 s).

## Reproduction and artifacts

The artifact directory contains `run_benchmark.sh`, `benchmark.py`, saved reference
source/binary, controls, raw result frames, `timings.json`, `verification.json`,
profile counters, native outputs and the complete test XML/log. The script uses
the existing current build and saved reference executable; it rebuilds the latter
from the saved source if absent. Local paths are recorded in the script.

Directory: `/Users/hoscsaba/Munka/HydroReact/tests/Bp_alapmodell_teljes/eps_quality/performance/schema4/tracer_benchmark/direct_weighted_mixing`.
