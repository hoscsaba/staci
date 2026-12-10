# Component-local transport: Budapest tracer benchmark

Measured on 2026-12-09. The generalized scheduler completed the one-hour Budapest
tracer case with default accuracy in **72.613 s**, versus **310.452 s** for the
previous default adaptive whole-network controller (4.28 times faster). These
are single complete process-wall observations, not repeated-run medians.

## Reproduction and scope

- Original EPS network: `eps_quality/model/network.inp`, 28,108 nodes,
  33,065 links (33,015 pipes), including 9 tanks and zero-volume links.
- INP SHA256: `fac164bb8b4b1e296be89c1b5f3bec625414502c5aed0e633070b69bbca621da`.
- Source: `BUL_AJH_gh`, 100%; initial tracer 0 elsewhere.
- Duration 3,600 s, reports every 1,800 s; this is **not** a 48-hour run.
- Control omits `solver`: default tracer absolute tolerance 0.1 percentage
  points, automatic temporal and spatial adaptation. Hydraulic max iterations 200.
- Measured binary SHA256:
  `a6b15e489ed3081d1683236d1c6743b69ade5035d45b4eb271e8135617e48cfe`.
- Model-local artifacts live under
  `eps_quality/performance/schema4/tracer_benchmark/pipe_components/`:
  `control.json`, `benchmark.py`, `native.py`, `compare.py`, `timing.json`,
  `native_timings.json`, `comparison.json`, `raw/run.json`, complete raw frames,
  logs and native reference outputs. Scripts contain explicit local model paths.
  Run `python3 benchmark.py`, `python3 native.py`, then `python3 compare.py`.

## Runtime

| Implementation/settings | Wall time (s) | Observation |
|---|---:|---|
| New local pipe/component, automatic accuracy | 72.613 | This run |
| Previous automatic adaptive STACI | 310.452 | Saved historical run |
| Previous fixed-grid STACI, same earlier binary | 23.303 | Historical; no equivalent adaptive error control |
| Earlier optimized fixed-grid STACI | 40.312 | Historical median |
| Original STACI | 69.871 | Historical median |
| Native EPANET, 60 s quality step | 0.224 | Fresh run |
| Native EPANET, 10 s quality step | 0.408 | Fresh run |
| Native EPANET, 1 s quality step | 2.624 | Fresh run |

STACI wall includes process startup, hydraulic calculation, transport and full
JSON cell output. Native wall includes setup, hydraulics, quality and native
output, but excludes subsequent Python extraction of final values. Output volume
and numerical algorithms differ; these are end-to-end workloads, not isolated
kernel timings. EPANET remains about 27.7 times faster at a 1 s quality step and
324 times faster at 60 s. The new method is still about 3.12 times slower than
the historical 23.3 s fixed-grid run.

Native 1 s solve times: hydraulics 0.1271 s, quality 2.4494 s. All three native
hydraulic solves returned warning 4 (pumps cannot deliver sufficient flow/head);
quality solves returned success. The INP and hydraulic settings were not altered
to suppress this warning.

## Accuracy at 3,600 seconds

Reference: fresh native EPANET with 1 s quality step. It is a comparison reference,
not a proven exact solution. Common active mask is the union of nodes/links with
more than 0.1 percentage points in new STACI, old adaptive STACI, old fixed STACI,
or native 1 s: 328 nodes and 406 links. Using this common mask avoids dilution by
thousands of zero-tracer locations. Full-network metrics and worst IDs are in
`comparison.json`.

| STACI result | Node MAE (percentage points) | Node RMSE | Node maximum | Link MAE | Link maximum |
|---|---:|---:|---:|---:|---:|
| New local/component | 0.463354 | 1.273876 | 10.616114 | 1.449724 | 36.245785 |
| Previous automatic adaptive | 0.741821 | 1.673333 | 11.057909 | 1.589437 | 36.245785 |
| Original fixed | 0.864435 | 2.018572 | 10.554039 | 1.649481 | 36.245785 |

The new node MAE improves by 37.5% relative to the old adaptive result. Results
are **not unchanged**: new versus old adaptive node MAE is 0.289517 and maximum
2.993427 percentage points. The existing worst link disagreement (~36.25 points)
persists; this work does not explain or eliminate it. Native quality timestep
sensitivity also matters: 60 s versus 1 s has node MAE 1.182930 and maximum
11.211453; 10 s versus 1 s has MAE 0.192563 and maximum 6.394756.

Local tolerance is a step-defect estimate, not an accumulated global-error bound.
Accuracy claims require mesh/tolerance convergence beyond this comparison.

## Scheduling and verification

- 60 component windows; zero whole-network fallback windows.
- Largest coupled component: 11 pipes, rather than all 33,015 pipes.
- 3,667,152 cumulative component solves; 1,982,980 accepted temporal steps;
  143 rejected trials; 19,597,262 accepted-path pipe steps.
- Previous adaptive run: 251,231,350 accepted-path pipe steps.
- Maximum accepted scaled local defect: 0.999061.
- 867 spatial refinements, 33,515 coarsenings, 451 spatial limit hits;
  maximum conservative remapping defect 1.91e-11.
- 120/120 complete suite tests passed, zero skips/failures; all 20 required native
  EPANET references and the release-result gate passed.
- `quality_components` checks pulsed valve transport, a tightened-tolerance
  transient, tank filling/mass conservation, pump-driven feedback, conservative
  dispersion, age coordinates, EPS reversal, and two-species tank/pipe reactions.
- On the valve transient, reducing local absolute tolerance from 0.002 to 0.0002
  reduces maximum node difference from the network-reference result from
  0.896749 to 0.038186 percentage points (same fixed mesh; reference tolerance
  stays 0.002). This tests refinement, not identical numerical trajectories.

The small-test stdout, full JUnit report and release-gate result are saved beside
this report. The generalized scheduler is sequential and does not add CPU
parallelism. Fully dispersively connected networks can still require a single
large coupled component; that reflects physical feedback, not fallback.
