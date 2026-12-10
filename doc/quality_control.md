> For new cases use [the common schema-4 control](quality_general.md) for tracer,
> water age, chlorine and arbitrary multispecies reactions, in EPS or direct
> equilibrium mode. This page documents the retained legacy schema-3 interface.
> The separate `staci_quality_validate` validator accepts schema 4.

# JSON quality control (schema 3)

```sh
./build/staci --quality examples/quality/tracer-steady.json
./build/staci --quality examples/quality/tracer-eps.json
./build/staci --quality examples/quality/residence-steady.json
./build/staci --quality examples/quality/residence-eps.json
./build/staci --quality examples/quality/chlorine-steady.json
./build/staci --quality examples/quality/chlorine-eps.json
```

Paths in the JSON are relative to that JSON file. The original INP is never
rewritten; the hydraulic loader works on an automatically removed temporary
copy. Results use `output_folder/result` as their prefix. Schema 1/2 files
continue to work with PSToolboxReactRunner; `staci --quality` rejects them with
an explicit migration message, never reinterprets their units or meanings.
For nonlinear/multispecies cases, use the new [schema-4 framework and standalone
validator](quality_general.md). Schema 3 retains its existing numerical methods.

## Common fields

| Field | Meaning |
| --- | --- |
| `schema_version` | Required integer `3`. |
| `inp_name` | Required INP path. |
| `case_type` | `tracer`, `water_age`, `chlorine`. |
| `mode` | `steady` or `eps`, selecting the quality calculation. |
| `output_folder` | Required output directory. |
| `source_node` | Required only for tracer; junction, reservoir or tank ID. |
| `tmax_s` | Required only for EPS: non-negative end time in seconds. |
| `dt_s` | Required only for EPS: positive maximum quality timestep and output interval. |

`tmax_s` and `dt_s` currently require **integer seconds**, matching the STACI
hydraulic-event clock (up to 2147483647 s). Internal quality substeps may be
fractional and smaller. There is also a final sample at `tmax_s` when it is not
an output-grid point. Duplicate/unknown/inapplicable keys, invalid types, missing
nodes, non-finite coefficients, invalid source patterns and duplicate source IDs are
errors. Global diagnostic CLI options remain available.

## Tracer

The selected origin is held at 100%; all other initial water is unmarked.
If the origin is a tank, its initial stored water is also fully marked. This is
continuous origin attribution, not an instantaneous tracer pulse. Schema 3
tracer results are percentages; the older INP `QUALITY TRACE` CLI path retains
its existing 0..1 fraction output. Tracer reaction is always disabled.
Steady mixing passes tracer through tanks receiving water rather than imposing
zero concentration on every tank. A source tank is prescribed 100%; a tank
with no inflow uses its initial origin fraction as a frozen boundary. Tank
snapshot warnings distinguish this from a physical storage equilibrium.

## Water age

No origin is selected. Schema 3 starts all stored water at age zero and ignores
INP initial quality and chemical injections. Fresh external water has zero age.
Outputs are seconds. Steady regions with no finite age return `null`/NaN plus
`unbounded_age` and standard warnings; EPS ages isolated water continuously.
MIXED tank volume and age moment are tracked in EPS. Steady uses the initial
volume in the age-moment balance, with a frozen-storage warning.

## First-order chlorine decay

```json
{
  "schema_version": 3,
  "inp_name": "network.inp",
  "case_type": "chlorine",
  "mode": "eps",
  "tmax_s": 172800,
  "dt_s": 60,
  "bulk_decay_per_day": -0.5,
  "wall_decay_m_per_day": -0.001,
  "initial_concentration_mg_l": 0,
  "sources": [{"node_id": "R1", "type": "CONCEN", "strength": 1}],
  "output_folder": "results/chlorine-eps"
}
```

Both fields use **signed EPANET coefficients**: negative means decay, positive
means growth/production, and zero disables that contribution. Internally
`Kb = bulk_decay_per_day / 86400` [1/s] and
`Kw = wall_decay_m_per_day / 86400` [m/s], without sign inversion. These correspond
to EPANET first-order GLOBAL BULK and GLOBAL WALL coefficients.
Earlier draft controls using positive decay magnitudes must change those values
to negative; the field names are retained, but positive now intentionally means growth. JSON wall units are always
metres/day, even when the network uses US units. The JSON coefficients override
all INP bulk/wall/tank reaction coefficients and orders; tank bulk decay uses Kb.

The pipe equation is `dC/dt = (Kb + 4*Kw_eff/D)*C`, with EPANET-style film-transfer
limiting of Kw using viscosity, diffusivity, flow and pipe geometry. Both steady
and EPS use the same effective wall law. EPS uses exact first-order exponential
reaction substeps split around conservative transport; this is not a claim of
bitwise EPANET quality equivalence. Refining `dt_s` still matters for mixing,
transport fronts and coupled tank reaction. Steady is a sparse direct balance.

`initial_concentration_mg_l` optionally sets all initial node/tank qualities;
otherwise imported initial concentrations are retained. `sources`, if present,
replaces the INP source list; otherwise the INP sources are used. Source records:

| Field | Meaning |
| --- | --- |
| `node_id` | Existing node ID. |
| `type` | EPANET `CONCEN`, `MASS`, `FLOWPACED`, `SETPOINT`. |
| `strength` | mg/L, except MASS uses mg/min. |
| `pattern_id` | Optional existing non-negative INP pattern. |

CONCEN sets the quality of external inflow (e.g. a reservoir); it does not inject
water or fix an arbitrary consuming junction. Conditional SETPOINT is EPS-only.
Steady takes the time-zero forcing. JSON source patterns may continue after the
hydraulic horizon; holding hydraulics does not freeze chemical injection.
Output concentrations are **kg/m3**, with explicit unit metadata (1 mg/L =
0.001 kg/m3). No concentration-to-percentage conversion is applied to chlorine.

For steady MIXED tanks receiving water, the frozen-volume balance includes bulk
reaction: `C = incoming_mass_rate / (Q_in + (-Kb)*V)`. A snapshot warning states
that V and hydraulics are fixed. EPS tracks changing storage and reaction.
Stagnant decaying water has zero asymptotic chlorine; reaction-free stagnant
water retains its initial value with a warning. Steady growing stagnant regions
and tanks with `Q_in - Kb*V <= 0` are rejected because there is no stable finite
steady balance. EPS can follow growth in time; non-finite growth is an error,
not a silently exported valid result. Non-MIXED tank laws are rejected.

## EPS beyond the INP horizon

The INP supplies hydraulic/pattern/control/rule scheduling through its original
DURATION (`t_eps`). If `tmax_s` is shorter, calculation stops at `tmax_s`. If it
is longer, the hydraulic state at **exactly t_eps** is solved and then held:
flows, heads, demands and link states are not recomputed and later hydraulic
patterns/controls are not executed. The quality calculation continues to tmax.
A zero-duration INP therefore supplies one hydraulic state for the whole run.
Quality steps split at hydraulic events and output boundaries.

Stored tank volume still changes according to the held flows. If this would
reach a tank limit before the requested end, the run stops at the last safe
whole second (at most one second before the exact crossing), retains partial
results, sets `run.json`/EPS metadata status to `partial`, and returns exit code
3 with `QUALITY.TANK_LIMIT_HOLD`. It never silently clamps and continues the held
state beyond a tank limit. Choose a longer actual hydraulic EPS horizon when
continued tank/control interaction is required.

## Results and release checks

- `run.json`: original control, input path, completion/partial/failure status.
- `result-quality.jsonl`: shared scalar metadata and values/statuses, including
  physical transport flow; percentages for tracer, seconds for age, kg/m3 for chlorine.
- Existing steady/EPS CSV files and optional EPS HDF5/meta files remain available.
- Standard structured diagnostics report invalid inputs and physical limitations.

`quality_control` covers all six modes, analytic bulk/wall decay, film-transfer
consistency, tank steady mixing/reaction, horizon holding, terminal output,
partial tank-limit stops, input validation and unchanged INP content.
`s24_v3_quality_control` exercises all six modes on S24_V3, including closed valve
470690 and its isolated side. Both are mandatory release tests. The S24 EPS
regression horizon is ten minutes; it is not a full-duration operational audit.

## EPS transport performance

The shared tracer, water-age and chlorine transport engine caches connectivity,
transport order, CFL limits and pipe reaction rates for each hydraulic advance.
These are rebuilt when the engine advances with a new flow field. Reaction
multipliers are reused only while the internal step length is unchanged.

Pipe parcels store an affine concentration/age representation: uniform ageing
and first-order reaction update a per-pipe scale and offset instead of visiting
every parcel at every substep. Mixing and exported values use physical values;
rebasing prevents scale underflow/overflow and non-finite growth remains an error.
This changes floating-point evaluation order, so rounding-level differences are
possible. It does not relax the transport timestep, hydraulic events, reaction
coefficients or source conditions.

The `quality_transport_cache` regression checks stagnant-pipe ageing, strong
first-order decay with rebasing, and overflow diagnostics for strong growth.
Existing transport and native EPANET regression tests remain required.
