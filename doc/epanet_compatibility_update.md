# EPANET compatibility and validation update — 2026-12-09

This update covers static input eligibility, isolated hydraulic components,
flushing input support, and steady/EPS compatibility. The results below describe
the tested local macOS Release build; they are not a cross-platform CI result.

## Input eligibility and flushing

`staci_validate` remains a read-only input inspector and statistics provider.
It does not run hydraulics. In addition to `report.json` and `summary.txt`, it
writes `eligibility.json`, identifying allowed/blocked solver profiles and the
`steady_state` and `eps` calculation modes, with reasons for blocking.
Eligibility assesses whether the INP can be used with an appropriate later
configuration; an absent solver configuration is not itself a model error.
Warnings about support, isolation and suspicious values remain visible.
Eligibility is not a guarantee of implementation support, convergence or
physically feasible supply. See the [complete schema and finding catalogue](staci_validate.md).

Steady calculations can use base demands with multiplier one when a referenced
pattern is missing; EPS eligibility separately checks the required time-series
data. An undefined pattern ID `0` denotes no pattern, while an actual pattern
named `0` retains its multipliers. Import and flushing share this convention.
Flushing accepts positive viscosity multipliers, nonnegative pipe minor-loss
coefficients and `CV` pipes through the shared hydraulic implementation.
See [flushing support and limitations](flushing.md).

## Isolated components and diagnostics

Hydraulic connectivity is refreshed when valve/check-valve/pump states change
during the nonlinear solve. Isolated nodes are exported with
`head_defined: false`; their numerical heads must not be interpreted as physical
pressures. Source-free zero-demand components can use a numerical reference
head. Source-free components with nonzero demand or a pressure-dependent outlet
remain rejected. Closed-link isolation may instead return a regularized
numerical solution accompanied by warnings.

`HYDRAULICS.ISOLATED_COMPONENT`, `HYDRAULICS.REGULARIZED_CLOSED_FLOW` and
`HYDRAULICS.NEGATIVE_PRESSURE` explain these limitations. Numerical convergence
and physical supply feasibility are distinct. A true convergence failure still
produces an error and a failed/partial result. Transport does not treat a closed
check valve, stopped pump or tiny regularization leakage as a valid supply path.
See [diagnostics](diagnostics.md) and [tracer interpretation](tracer.md).

## EPS compatibility

- `VALVE` is accepted as an alias for `LINK` in simple controls.
- Pump `[STATUS]` entries apply in input order. Numeric settings update speed
  and open/closed state; later `CLOSED` keeps the pump stopped, and `OPEN`
  restores speed one.
- Numeric RULE comparisons use EPANET 2.2 tolerance bands. TIME/CLOCKTIME retain
  exact time ordering and event-crossing semantics.
- Hydraulic timesteps restart at the current event. Pattern/report boundaries,
  simple controls, rules and tank limits can shorten the next step.
- Tank event times round to the nearest second, paired with EPANET's one-second
  flow allowance in volume updates and head/flow tolerances for tank-connected
  links. Rule scans use the same tank-volume handling. Temporarily closed tank
  links can reopen when the allowed flow direction returns.

Exact comparison semantics and timestep details are in the
[usage reference](staci_usage.md#eps-event-scheduling-and-tank-limits).
The regression tests include `valve_control_alias`, `pump_initial_status`,
`rule_numeric_tolerance` and `epanet_event_timing`.

## Full regression and release check

The final complete local run passed **111/111 CTest tests**, with **zero skips**,
and `tests/check_ci_test_results.py` returned **PASS**. All **20 mandatory native
EPANET reference tests** and the optional C++ EPS comparison ran successfully.
Optimizer and HDF5 support were enabled.

The 97-network public reference corpus produced 88 numerical matches, three
expected input rejections and six expected native-reference numerical failures,
with no unexpected regressions. The nine expected diagnostic outcomes are not
numerical-equivalence passes. The native reference is EPANET 2.2.

`epanet_infeasible_valve_diagnostics` now checks the isolated PRV case's warning
severity, closed valve, undefined heads and consistent exit/convergence records.
The default tolerance must succeed with warnings; a strict-tolerance numerical
failure must still be reported explicitly. The other FCV/pump conflict checks
continue to require failure. See [test details](testing.md).

An earlier attempt encountered two filesystem `ENOSPC` errors. After temporary
files were automatically released, the **entire suite**, not just the affected
tests, was rerun and passed. No model data was deleted to obtain the final result.

```sh
cmake --build build -j4
ctest --test-dir build -C Release --output-on-failure --no-tests=error --output-junit full-suite-tests.xml
python3 tests/check_ci_test_results.py build/full-suite-tests.xml
```

Configure the native executable/shared library as described in
[EPANET verification](epanet_reference.md). The optional C++ EPS comparison also
requires `STACI_EPANET_TOOLKIT_INCLUDE_DIR` and `STACI_EPANET_TOOLKIT_LIBRARY`.
Local detailed artifacts are under `build/full-suite-audit-updated/` (not tracked
in Git). This document records the portable summary; generated build artifacts
and user model data are not required to read it.

## Budapest 48-hour EPS case

The unchanged `teljes_alapzona_tmp_repaired_v4.3_1200.inp` was run with 200 maximum
STACI iterations. Its SHA256 is
`fac164bb8b4b1e296be89c1b5f3bec625414502c5aed0e633070b69bbca621da`.
All 308 hydraulic intervals converged, with 309 exported states including the
terminal state and 97 common half-hour report times. The independent native
EPANET run used 200 trials, accuracy 1e-6, headerror 1e-4 m and flowchange
0.001 L/s. Operational pump warnings remained; there was no convergence failure.

Absolute differences before/after the event-scheduling and tank-limit update:

| Check | Before | After |
| --- | ---: | ---: |
| P-99 flow at 46.5 h | 1.055141 L/s | 0.104333 L/s |
| Sancmedence level at 46.5 h | 4.915610 mm | 0.279259 mm |
| GiliceUjTolto flow at 32 h | 0.398830 L/s | 0.523042 L/s |
| Gil_R_med level at 32 h | 1.649030 mm | 2.127749 mm |

The P-99 discrepancy decreased by about 90%. The Krisztina switches now agree
at 44:49 and 44:58. The Gilice residual increased slightly, so improvement is
not claimed for every value. Over all reports, maximum flow difference is
0.538453 L/s (`801024560`, 28 h); maximum tank-level difference is 2.127749 mm.
Mean absolute supplied-junction head difference is 0.387742 mm; maximum is
18.683657 mm (`47553`, 19 h). Reported pump open/closed states agree.
The event-time lists differ at one tank-limit event: 91750 s versus 91748 s.
Thus this update improves compatibility without claiming identical trajectories.
Raw user INP/results remain outside the repository; this case is supplementary
evidence, not a redistributable standard test fixture.
