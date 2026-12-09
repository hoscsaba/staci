# Passive tracer quality

The tracer is a passive scalar: it does not change hydraulics and has no bulk,
wall or tank reaction. Explicit tracer mode overrides imported reaction rates.

## Recommended JSON origin tracking

```sh
./build/staci --quality examples/quality/tracer-steady.json
./build/staci --quality examples/quality/tracer-eps.json
```

Schema 3 takes `source_node` directly and reports **percent marked water**.
The origin may be a junction, reservoir or tank. EPS also requires `tmax_s` and
`dt_s`; steady needs neither. See [quality controls](quality_control.md) and
[the S24_V3 intermediate-node example](s24_v3_workflow.md).
For JSON steady runs, tanks receiving water mix incoming tracer at frozen
storage conditions; a source tank is 100%, and a tank without inflow retains its
initial origin fraction. A snapshot warning describes this limitation.

## Legacy INP-driven CLI modes

```sh
staci --steady-quality network.inp --quality-mode tracer -o results/steady
staci --epanet-eps network.inp --quality-mode tracer -o results/eps
```

Use `[QUALITY]` for initial node concentrations and `[SOURCES]` for injection.
Declare concentration units in `[OPTIONS]`, e.g. `QUALITY CHEMICAL Tracer mg/L`.
The CLI tracer selection makes this species inert. `QUALITY TRACER mg/L` also
selects inert tracing without a CLI override. Outputs use kg/m3.
CONCEN, MASS and FLOWPACED work in both modes. Conditional SETPOINT is supported
in EPS; steady tracer rejects it explicitly rather than silently imposing a
linear fixed-concentration approximation. MASS units follow EPANET mass/minute.
EPS source patterns are evaluated at pattern changes; steady uses time zero.

For origin tracking, use `[OPTIONS] QUALITY TRACE node_id`. Both commands then
work without `--quality-mode`; `--quality-mode trace` explicitly selects the same
mode and requires the INP origin. The origin is held at 1, all other initial
values and chemical injections are ignored, and reaction is disabled. Results
are fractions in [0,1] (multiply by 100 for percentages), not concentrations.
Invalid origins, source nodes and source patterns produce structured input errors.

## Numerical meaning

Transport excludes dynamically closed check valves and stopped pumps as well as
explicitly closed links. Numerical continuation flows no larger than aggregate
closed-link leakage are treated as stagnant, with an absolute cutoff cap of
`1e-8 m3/s` (0.00001 L/s). This also handles leakage split across parallel paths;
`QUALITY.CLOSED_FLOW` records the suppression. No-exchange results must not be
interpreted as physically determined zero source fractions.

Steady solves the fixed-hydraulic mixing equations directly with a sparse linear
solver. It does not time-march to equilibrium. Demand patterns, source patterns
and controls are evaluated for the initial hydraulic state. It cannot provide
arrival times or pulse responses. Tracer sensitivity requests are explicitly
rejected until derivatives of corrected transport flows are implemented. In the legacy INP-driven tracer path, tank nodes are **prescribed initial quality
boundaries**, not solved equilibrium storage; a `QUALITY.TANK_BOUNDARY` warning
and per-node status make this explicit. Use EPS for actual tank mixing.

EPS uses stored pipe segments, instantaneous junction mixing and MIXED tank
storage. Other tank mixing models are rejected. The tracer step is bounded by
pipe residence times to prevent withdrawing more tracer-bearing water than a
pipe contains. Flow reversals preserve stored pipe contents. Reporting does not
advance tank storage. No longitudinal dispersion is included.

Closed links carry zero tracer even when hydraulic regularization returns a
small artificial flow. Adjacent zero-demand dead-end chains also carry exactly
zero physical flow, with `QUALITY.CLOSED_FLOW` warning when numerical flows were
suppressed. This does not change the hydraulic result. No-exchange nodes retain
their initial tracer value. Steady reports `initial_value_retained` and
`QUALITY.STAGNANT`: this value is not a uniquely determined steady solution.
A source-bearing stagnant region or an unanchored circulating steady component
may have no unique linear solution and is not reported as successfully solved.

## Shared result schema

Both modes write `PREFIX-quality.jsonl`. The first line describes schema version,
model (`tracer`/`trace`), mode, quantity, unit and boundary policy. Each following
line has `time_s`, ID-keyed nodes (`value`, `status`) and ID-keyed links (`value`,
`aggregation`, `transport_flow_m3s`, `status`). Link values are volume averages;
`no_exchange` distinguishes retained stagnant contents from flowing water.
Legacy CSV files remain available. Tracer CSV columns and EPS HDF5
`/nodes/quality_value`, `/links/quality_value` use the correct quantity units;
chemical runs retain the existing chlorine dataset names for compatibility.

## Extension points

`include/staci/quality_model.h` separates model identity/quantity metadata,
reaction preparation and execution. `quality::Definition` is shared by the
steady adapter and `quality::Transport` EPS adapter. Both reuse the established
scalar backends. Passive preparation zeros pipe/wall/tank reaction coefficients.
The descriptor supports bulk/wall quantity declarations, but the current backend
explicitly accepts only one bulk scalar. Coupled biofilm/multispecies models must
provide a new backend and their own steady capability; they must not silently
use the present linear scalar solver. The steady/EPS age paths also use this adapter; see [water_age.md](water_age.md).
Legacy SPR transport remains separate.

## Release checks

`tracer_transport` checks analytical mixing, pipe/tank mass conservation,
reaction suppression, reversal, isolated storage and a circulating EPS loop.
`tracer_modes` checks direct/EPS agreement, TRACE at reservoir and junction,
source patterns, dynamic closure and invalid inputs. `s24_v3_tracer` exercises
both modes with closed valve 470690 and its isolated node 470690B; the fixture
is copied, with tracer forcing and a ten-minute EPS test horizon. All three are
mandatory in the release test gate. These checks do not claim full EPANET
quality equivalence for all source/tank configurations.
