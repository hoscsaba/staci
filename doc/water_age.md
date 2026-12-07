# Water age: shared steady and EPS quality modes

Water age is the elapsed time since water entered from a fresh-water boundary.
It is a transported scalar with uniform production of one second per second.
It is not a particle trajectory or the travel time from an arbitrarily selected
node; use origin tracing for source attribution.

For new jobs, use the JSON interface (no source node is required):

```sh
./build/staci --quality examples/quality/residence-steady.json
./build/staci --quality examples/quality/residence-eps.json
```

Schema 3 initializes age to zero, ignores INP chemical/initial quality, and
requires `tmax_s` and `dt_s` only for EPS. See [quality_control.md](quality_control.md)
for hydraulic horizon holding and partial tank-limit stops.

The legacy INP-driven commands remain available:

```sh
staci --steady-quality network.inp --quality-mode age -o results/steady-age
staci --epanet-eps network.inp --quality-mode age -o results/eps-age
```

Alternatively set `[OPTIONS] QUALITY AGE` and omit `--quality-mode`.
In pure AGE mode, `[QUALITY]` entries are non-negative initial ages in **hours**;
internal values and all outputs are **seconds**. Reservoir age is always zero.
External water entering at a negative-demand junction also has age zero.
Chemical injections and reaction coefficients do not change water age.
`both` still computes age and chemical together; its `[QUALITY]` entries remain
chemical concentrations and age starts at zero. Its generic quality JSONL stream
reports age; both quantities remain in the legacy CSV/HDF5 fields.

## Steady

The shared `quality::Definition` adapter invokes the direct sparse balance:

```
Q_in * age(node) = sum(Q_pipe * (age(upstream) + pipe_volume / abs(Q_pipe)))
                  + tank_storage_volume
```

Fresh external inflow contributes zero age. Tank storage uses the initial
volume, including the imported minimum-volume/volume-curve definition. A MIXED
tank receiving constant flow has an extra mean residence time `V / Q_in`.
The volume and hydraulic state are frozen for this calculation, so a
`QUALITY.AGE_TANK_SNAPSHOT` warning distinguishes it from an actual time-varying
tank equilibrium. Use EPS for filling/draining and operational changes.
Non-MIXED tank laws are rejected in both modes.

A region without replacement water has **no finite steady age**. The finite
part of the network is solved; affected values are `null` in JSONL and `nan`
in CSV with `unbounded_age` status and standard `QUALITY.AGE_UNBOUNDED`
(and link-summary) warnings. This includes closed/stagnant pipes and unanchored
circulating components. No artificial zero-age boundary is inserted into the
reported solution. Undefined incoming age propagates into downstream mixtures.
Steady age sensitivities are also NaN where the age is undefined.

## EPS

`quality::Transport` uses the same conservative segment/mixing backend as the
tracer, adding uniform ageing independently of chemical reaction kinetics.
Pipe ageing is split around advection; the step is limited by pipe residence
times. This is a time-discrete mean-age model: refine the quality timestep when
short-transit details matter. Flow reversal retains the stored parcel ages.
MIXED tanks retain volume and age moment, age their stored water, mix incoming
water and discharge at the mixed age. Report-only calls do not age or empty a
tank. A completely isolated node, pipe or tank ages by exactly elapsed time.

Closed-link numerical leakage and zero-demand dead-end continuation flows are
excluded using the same physical-flow preparation as tracer. Hydraulics remain
unchanged. EPS values in a no-exchange region are finite given initial ages;
`no_exchange` describes their transport state, not zero ageing.

## Output and compatibility

`PREFIX-quality.jsonl` uses the tracer schema with `model: age`,
`quantity: water_age`, `unit: s`, node values/statuses and volume-averaged link
values/statuses plus physical transport flows. Existing CSV `water_age_s` and
HDF5 `/nodes/water_age`, `/links/water_age` remain available. Pure AGE HDF5 also
populates generic `/nodes/quality_value`, `/links/quality_value` with age values
and seconds metadata.

These changes apply to the `-q` / `-z` quality execution paths and the shared
quality adapters. The historical SPR `-t` transport command and the separate
legacy `EpanetWaterAgeModel`/`StaciSession` entry points have not been migrated.

## Mandatory release tests

- `age_transport`: analytic pipe age, reverse flow, isolated ageing, tank
  age-moment balance, steady `V/Q` mixing and EPS-to-steady convergence,
  unbounded isolated/circulating regions with preserved finite branches.
- `age_modes`: CLI/INP selection, initial-hour conversion, ignored chemical
  kinetics, isolated pipe/tank ageing, errors and generic output.
- `s24_v3_age`: both modes on a copy of the S24_V3 fixture, including closed
  valve 470690 and node 470690B. The EPS regression horizon is ten minutes;
  the original fixture is not modified.

These tests establish analytical and internal consistency, not full EPANET
quality equivalence across all configurations.
