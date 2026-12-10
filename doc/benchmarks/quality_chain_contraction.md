# Transport-chain contraction: Budapest tracer benchmark

2026-12-09. General schema-4 solver, 3,600 s EPS tracer, source `BUL_AJH_gh`,
report interval 1,800 s, adaptive initial mesh 8, minimum 1, maximum 128 cells.
This repeats the established **one-hour benchmark**, not the complete 48-hour
quality batch. Original network: 28,108 nodes, 33,015 finite-volume pipes,
33,065 total links. Input SHA-256 `fac164bb8b4b1e296be89c1b5f3bec625414502c5aed0e633070b69bbca621da`.
Final binary SHA-256 `18de3769e37550c10dddd787b7267e6dfc0ba83511a5ac797de67f0f30d85c6a`.

## Implementation

Eligible series pipes are contracted only inside transport. Hydraulics uses the
original INP. The computed hydraulic schedule is screened over the entire horizon,
then replayed; hydraulics is solved once. Degree-two junctions must have zero demand
and no source, emitter, override or control observation. Pipes must have matching
diameter/roughness and uniform initial concentration, no local losses, explicit
status/control or reaction overrides. All candidate junctions must retain compatible
signed flow and enabled pipes across every hydraulic state. Whole-chain reversal is
allowed. Pure cycles and loops returning to the same retained junction are excluded.
Tank limits that disable a chain member are tested and cause exclusion for the run.
Keyword screening follows EPANET's case-insensitive rules.

In this model, 2,801 chains remove 4,795 internal nodes/segments: **28,220 transport
pipes and 23,313 transport nodes** remain. The preflight flow mismatches are zero;
no additional hydraulic exclusions were needed. All original IDs and flow values
are restored and checked exactly at every report frame.

Original pipe cell averages and means are projected by volume overlap, with original
orientation and geometry. Virtual junctions use upwind traces or dispersive
interpolation. Original transfer ledgers are reconstructed conservatively from
subvolume inventories, with paired opposite internal transfers. A runtime chain-end
balance check guards the reconstruction. Original pipe-step counters attribute the
chain's work to each member; use `transport_contraction.accepted_transport_pipe_steps`
for the actual workload. Output projected cell counts can be non-powers of two;
the internal adaptive mesh still uses the dyadic ladder.

Supported contraction chemistry: inert water-volume species (including multiple
species) and the existing scalar affine integrating-factor path for age/chlorine.
General nonlinear reactions and non-water storage retain the original solver and
are not blocked. Arbitrary reactive-chain contraction needs additional per-original-
subvolume reaction production accounting before its transfer ledger can be recovered.

## Tests

**121/121 CTest tests passed**, no skips, including all 20 required native EPANET
reference comparisons; the release gate passed. Final full suite: 31.64 s.
`quality_chains` is now mandatory for release and runs 27 cases: original IDs,
orientations, equivalent long-pipe concentration projection, one-cell and odd/adaptive
meshes, transfer/inventory conservation, EPS reversal, pure dispersion, scalar age and
chlorine, inert multispecies, nonlinear fallback, tank endpoints, tank-limit exclusion,
loops and keyword casing. The original independent-clock test also exercises the
uncontracted reference instead of expecting independent clocks inside a merged pipe.
Hydraulic tolerance in the orientation regression was tightened so its flow roundoff
stays below the unchanged 1e-8 concentration comparison threshold.

## Timing

| Case | Tolerance (pp) | Wall time (s) | Accepted transport pipe steps |
|---|---:|---:|---:|
| STACI without contraction | 0.1 | 25.625 | 7,507,042 |
| STACI with contraction | 0.1 | 23.824 | 6,096,288 |
| STACI with contraction, tighter tolerance | 0.01 | 24.562 | 6,498,234 |
| Native EPANET 2.2, quality step 1 s | — | 2.407 | — |
| Native EPANET 2.2, quality step 10 s | — | 0.415 | — |
| Native EPANET 2.2, quality step 60 s | — | 0.230 | — |

Default STACI times are means of three unprofiled runs per variant, in paired
reference/merged measurements. Reference: 25.821, 25.734, 25.320 s; merged:
23.866, 23.718, 23.887 s. Contraction reduces time **7.03%** and steps
**18.79%**. The first two pairs precede the final keyword-case normalization;
the final pair uses the final binary and has byte-identical result frames. The
separate profiled run (25.500 s) is excluded from means. The tighter-tolerance case
is one timing sample, not a three-run mean. CPU/RSS and binary hashes are retained
in timings.json. The reference reproduces the previous dyadic benchmark's frames
exactly; its previous 26.448 s timing differs from today's 25.625 s mean.

Native timing includes loading, hydraulics and quality but excludes Python value
extraction. STACI includes original-element JSON output and chain screening/projection.
EPANET reports the pre-existing hydraulic warning 4 about pumps; quality succeeds.
EPANET's 1 s solution is a numerical reference rather than exact truth.

## Concentration accuracy and conservation

All quantities below are percentage points at 3,600 s. Comparisons use the same
union of **522 active original nodes** and **591 active links**: at least one of the
compared solutions exceeds 0.1 pp. This mask differs from older reports, so their
active-node MAEs should not be directly compared with this table.

| Case | Node MAE vs native 1 s | Node RMSE | Maximum node difference | Link MAE |
|---|---:|---:|---:|---:|
| Historical STACI, stuck at 5 cells | 0.2916 | 1.0098 | 10.6161 | 0.9963 |
| Dyadic, no contraction | 0.5392 | 1.4101 | 14.2239 | 1.1637 |
| Contracted, default 0.1 pp | 0.6596 | 1.6867 | 15.9625 | 1.2498 |
| Contracted, 0.01 pp | 0.4073 | 1.2869 | 12.2123 | 1.0607 |

The default contraction is faster but increases numerical mixing. Its largest
change relative to the uncontracted STACI result is **9.0447 pp** at node 39772;
maximum change in a pipe mean is 5.9190 pp (800014275). It is not a bit-identical
optimization. The largest node discrepancy vs EPANET remains at 46489: native
26.9544%, uncontracted 12.7305%, contracted default 10.9919%, tighter 14.7421%.
The pre-existing maximum link discrepancy, 36.2458 pp at 801020409, remains.
These are material discrepancies; passing regression tests does not certify
network-wide concentration error below the requested local tolerance.

For this benchmark, the tighter control is a better measured accuracy/time
compromise: 24.562 s and 12.2123 pp maximum node difference, versus 25.625 s and
14.2239 pp without contraction at the default tolerance. This comparison uses
DIFFERENT local tolerances; it does not prove a global error bound or accuracy
superiority for every model. The user-facing default remains unchanged at 0.1 pp.
The ready-to-run tighter control is `merged_tight.json`.

All default repetitions, profiling run and final binary have identical frames.
All original node/link IDs and hydraulic flow values are preserved. Independent
original-pipe inventory checking finds a maximum residual **4.37e-11 pp·m³**;
the internal chain-end check is 3.64e-11 pp·m³. This is floating-point roundoff
in conservation accounting, separate from the much larger concentration error.

## Artifacts and reproduction

`run_benchmark.sh` runs the paired benchmark, tighter trial, final confirmation
pair and comparison. Scripts use the existing local STACI binary, model and
native EPANET library paths. `benchmark.py`, `benchmark_tight.py`,
`benchmark_final.py`, `native.py`, `compare.py`, all control JSONs, raw runs,
`timings.json`, `tight_timing.json`, `native_timings.json`, `comparison.json`,
`test-results.xml` and `test-suite.log` are beside this report.

Implementation: `src/quality_chain_contraction.inc`, `src/quality_general.cpp`,
`src/epanet_extended_simulation.cpp`; API in `include/staci/quality_general.h`.
See `doc/quality_general.md` for exact applicability and output semantics.

Local artifacts: `/Users/hoscsaba/Munka/HydroReact/tests/Bp_alapmodell_teljes/eps_quality/performance/schema4/tracer_benchmark/contracted_chains`.
