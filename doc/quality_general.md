# General multispecies quality (schema 4)

```sh
./build/staci_quality_validate examples/quality/multispecies/thesis-2-6.json --json
./build/staci --quality examples/quality/multispecies/thesis-2-6.json
```

Only an INP network and one control JSON are inputs. Paths are relative to the
control, regardless of the working directory. The INP is never edited. Hydraulic
loading, SI geometry conversion, hydraulic controls, EPS events and input audits
reuse STACI's existing implementations. Temporary hydraulic files are removed.
The new executable is installed alongside the other suite programs.

## Backward compatibility and calculation modes

[Schema 3](quality_control.md) retains its existing scalar parcel transport and
steady linear-balance solver, input meanings and output units. Schema 4 runs
tracer, water age, chlorine and arbitrary multispecies equations through **the
same general engine**, with one species for the first three cases. Runnable
one-species controls are next to the thesis example. Existing schema-3 files
are not silently converted to a different spatial discretization.

In schema 4, `mode: "eps"` follows the complete hydraulic event sequence.
`mode: "steady"` freezes the initial hydraulic state but **still evolves quality
from its initial conditions until `tmax_s`**. It does not assert an asymptotic
steady quality solution. Use schema-4 `equilibrium` for direct stationary quality with the same model
and boundary definitions. Both transient schema-4 modes require `tmax_s` and `dt_s`.
`mode: "equilibrium"` solves stationary coupled balances directly; see below.
Hydraulics beyond the INP duration follow the existing hold-last-state policy,
including stopping at a tank limit. Hydraulic nonconvergence stops the run.

## Top-level control

| Field | Meaning |
| --- | --- |
| `schema_version` | Integer 4 |
| `inp_name`, `output_folder` | Input network and output directory |
| `case_type` | `multispecies`, `tracer`, `water_age`, `chlorine`; the latter three require one species |
| `mode` | `eps`, frozen-hydraulic transient `steady`, or direct `equilibrium` |
| `tmax_s`, `dt_s` | End time and report spacing; integer seconds, 0..2147483647, positive report spacing |
| `transport.advection`, `transport.dispersion` | Independent global switches; defaults true and false |
| `model` | Species, parameters, auxiliary rates, reactions and exchanges |
| `solver` | Discretization and numerical controls |
| `boundary_conditions` | Prescribed node/species concentrations with optional inline histories |
| `node_initial_conditions` | Node-ID to species/value overrides; bulk species only |
| `pipe_overrides` | Pipe-ID to `initial` and/or typed `parameters` overrides |

All field names are checked. Duplicate keys, unknown fields and wrong types are
errors. Species count comes from the species array; there is no second count
that can disagree with it.

### Species and equations

Each species has `name`, `unit`, `storage`, `initial`, optional `advection` and
optional `dispersion_m2_s`. Storage is `water_volume` or `biofilm_volume`.
Film values are per **biofilm volume**, not per wall area. Film species remain
in their spatial cells and cannot be advected or axially dispersed. Bulk
species can independently disable advection and specify nonnegative dispersion.
The global switches take precedence; disabling axial dispersion does not disable
water–film transfer.

`model.reactions` must contain exactly one concentration/time RHS string per
species, including explicit `"0"` for passive species. `model.rates` contains
named algebraic expressions. Rates can reference each other if acyclic; coupled
species equations are allowed and integrated together. `model.parameters`
contains `{ "value": ..., "unit": ... }` entries.

Expressions are parsed, never executed as C++/Python/shell code. Supported
operators are `+ - * /`, comparisons, Boolean operators and `condition ? a : b`.
Use `pow(x,n)` for exponentiation. Functions: `exp`, `log`, `log10`, `sqrt`,
`abs`, `fabs`, `sin`, `cos`, `tan`, `tanh`, `floor`, `ceil`, `pow`, `min`, `max`,
`atan2`, `clamp`. Context: `t` [s], `x` [m, cell centre], `diameter`, `length`,
`area`, `perimeter`, `velocity` [signed hydraulic m/s, retained when advection is disabled], `pi`, `e`, `true`, `false`.
Bare numeric literals are dimensionless; dimensional constants need typed
parameters. Expression size/depth limits prevent pathological nesting.

Species units: `mg/m3`, `mgDW/m3`, `mg/L`, `kg/m3`, `s`, `1`, `%`.
Parameter units additionally include `day`, `m`, `m2/s`, `m/s`, `m/day`, `1/s`,
`1/day`, `mgDW/mg`, `mg/m2`. Day-based parameters convert to seconds at input.
Species output values retain their declared units. Concentration scales must
be consistent across the model: do not mix mg/L with mg/m3 without converting
values in the input. mgDW/m3 and mg/m3 use the same scale but distinct biomass
and substrate mass dimensions. The validator checks operation/function
argument dimensions and each RHS against its species unit per second.

### Conservative water–film transfer

An exchange entry defines `bulk`, `film`, `flux`, `thickness_parameter`.
For flux J in concentration × length / time, the compiler adds exactly:

```
bulk RHS += -(4/diameter) * J
film RHS += J / film_thickness
```

The same flux is used on both sides, including reverse transfer. The two species
must use the same unit. Film thickness must be a positive parameter in metres,
including pipe overrides. Do not duplicate these terms in `model.reactions`.
The geometry uses the thesis's planar-film approximation. Film volume is wetted
wall area × thickness; the INP diameter remains the hydraulic water diameter.

### Tanks, boundaries and overrides

Tanks are dynamic, completely mixed (`MIXED`) bulk storage. They have no film
compartment. `model.tank_reactions` optionally overrides the bulk reaction RHS
for individual species; otherwise the bulk pipe RHS is used, with film values
zero and without the automatic interfacial exchange terms. Expressions using
pipe-specific geometry require an explicit tank RHS; tank reactions receive
unit reference geometry, not an inferred wall area.

A boundary entry is `{ "node_id": "R1", "species": "Sb", "value": 100 }`.
It **prescribes** that concentration at the node, including an optional marked
tank. It is not EPANET's MASS, FLOWPACED or conditional SETPOINT source syntax.
Prescribing a consuming junction or tank is an external concentration constraint
and can add/remove substance. This is appropriate for a continuous tracer mark;
for ordinary tank chlorine, use an initial condition and allow mixing/decay.
Other reservoirs retain their specified initial bulk concentration. Negative
junction demand supplies the species default initial concentration unless a
node concentration boundary overrides mixing there.

`history: [[0,100],[3600,80]]` gives strictly increasing times and nonnegative
values. Histories are piecewise constant, right-continuous, and force a transport
synchronization. An initial value applies before the first history entry.
`node_initial_conditions: { "T1": { "chlorine": 1 } }` modifies initial storage.
`pipe_overrides: { "P1": { "initial": { "Sb": 20 }, "parameters": {
"kL": { "value": 0.05, "unit": "m/day" } } } }` uses already declared species
and parameters. Override units must match the original parameter declaration.

## Numerical method and controls

| Solver field | Default | Meaning |
| --- | --- | --- |
| `node_coupling` | `local` | Local algebraic groups; `global_reference` retains the full-network reference path |
| `max_step_s` | 60 | Maximum local pipe transport/reaction-splitting interval |
| `cfl` | 0.8 | Strictly between 0 and 1 |
| `cells_per_pipe` | 8 with adaptive space; otherwise 10 | Integer 1..10000, uniform finite volumes within each pipe |
| `relative_tolerance` | 1e-6 | Local reaction and tank integration tolerance |
| `absolute_tolerance` | 1e-10 | Absolute tolerance in species concentration units |
| `max_reaction_substeps` | 100000 | Retry/accepted-step bound for each local reaction call |

Each pipe has its own clock. Upwind advection and centred axial diffusion use
conservative finite-volume fluxes. The pipe step obeys a combined advective and
diffusive loss bound for **each cell**; it is strictly shorter than a cell's
advective transit time, hence also the entire pipe's transit time. A short pipe
does not force every other pipe to update. A priority queue handles due pipes.

Outgoing predictors are held only over their pipe-local interval. Algebraic
junction mixing supplies time-integrated concentration histories. Each pipe
consumes the difference of those histories over its own interval. Diffusive
end fluxes use the same paired histories, so unequal clocks do not duplicate or
lose exchanged mass. Closed links have no endpoint exchange; diffusion/reaction
can continue inside a closed pipe. Open zero-volume valves/pumps pass advected
quality; axial diffusion acts on finite-volume pipes, not across the interior
of a zero-volume valve/pump. Hydraulic events, reports and boundary history jumps
synchronize all pipe clocks. Species remain in INP spatial orientation through
flow reversals; only the transport direction changes.

Local reactions use adaptive, implicit SDIRK2 with step doubling, numerical
Jacobian, damped Newton and positivity checks, split around pipe transport.
Reaction time scales thus refine local reaction steps even in stagnant pipes.
Tank mass and the node-history integrals use the same adaptive Heun stages,
including varying volume, to preserve transfer accounting. Tiny negative
roundoff values are clipped; materially negative/nonfinite states fail.

Reaction tolerances do **not** bound spatial discretization or splitting error.
Refine `cells_per_pipe` and `max_step_s` separately. Finite-volume fronts differ
from the old parcel method; this is not bitwise equivalence with schema 3 or
EPANET. The implementation reuses hydraulic-interval matrix factorizations and advances
only affected local algebraic groups.
Turning global advection off also removes advective node/tank exchange and holds
quality tank volumes; the hydraulic scheduler still runs normally.

## Thesis equations (2)–(6)

The complete executable example is
[`thesis-2-6.json`](../examples/quality/multispecies/thesis-2-6.json), with its
[`network.inp`](../examples/quality/multispecies/network.inp).
It implements four states `Sb`, `Sf`, `Xb`, `Xf` and three algebraic rates:

```
mu_b = mumax_b * Sb / (Kb + Sb)
mu_f = mumax_f * Sf / (Kf + Sf)
J_S  = kL * (Sb - Sf)

Sb: -mu_b*Xb/Yb - (4/D)*J_S
Sf: -mu_f*Xf/Yf + J_S/Lf
Xb: (mu_b-kd_b)*Xb
Xf: (mu_f-kd_f)*Xf
```

The final two terms of the first two equations are generated by `exchanges`.
Equation (6) is algebraic, not a fifth ODE. Only Sb/Xb are advected; axial
dispersion is off in this example. Biomass death has no substrate recycling,
and bulk/film growth and death parameters are independent.

Reference: Dániel Attila Medve, *MSc Diploma Documentation*, section 3.2,
equations (2)–(6), supplied by the user. D=0.028 m, Lf=0.001 m, Yb=Yf=0.4 and
Kb=Kf=25 mg/m3 follow the stated illustrative setup. The selected growth/death,
transfer and initial concentration values are **illustrative executable inputs,
not asserted fitted experimental parameters**. The thesis PDF is not redistributed.

The reaction parser/integrator is adapted from `ReactModel` in
[hoscsaba/PSToolbox](https://github.com/hoscsaba/PSToolbox), commit
`cfdadb9435580bfc165de97d5f435cae1394e103`. The local source headers record this
provenance. STACI adds units, film-volume exchange and its own network scheduler;
PSToolBox's global network timestep and its unrelated local uncommitted changes
were not copied.

## Validator and output

`staci_quality_validate control.json [--json]` always prints a JSON report.
Exit 0 means the static checks passed (warnings may exist); exit 2 means invalid
input. It never solves hydraulics, integrates quality, or creates output folders.
It shares the exact parser/compiler with the solver, evaluates RHS expressions
at initial states to check domains, and includes the ordinary INP audit findings.
Checks cover keys/types, IDs, species/equation counts, symbols, cyclic auxiliary
rates, dimensions/unit scales, parameters, overrides, storage/transport choices,
geometry, boundary histories, initial domains and numeric control ranges.
Static success cannot prove future positivity, hydraulic convergence or global
existence of nonlinear solutions. Runtime failures remain errors.

Solver outputs:

- `run.json`: normalized run status (`started`, `complete`, `failed`), original
  control, hydraulic mode, method, event and per-pipe step counts, reaction/tank
  work counts; failure message when applicable.
- `result-quality.jsonl`: metadata (`quality_schema_version: 2`), then frames at
  t=0, report times and the final time. Each node has bulk species values; tanks
  also have `volume_m3`. Pipes contain `mean` values for every species and a
  `cells` array in declared species order, from INP start node to end node.
  A pipe mean is the spatial/volume mean within its own compartment. Algebraic
  links contain the upstream bulk values and flow. `flow_m3s` is the hydraulic
  flow; `transport_flow_m3s` reflects the advection switch. No film state is assigned to
  junctions, reservoirs or tanks. Transient frames also contain
  `hydraulic_state_time_s` and `hydraulic_state_end_time_s`: the interval of the
  flows used to transport quality to that report. At an event endpoint these
  are the preceding interval's flows, not the new instantaneous hydraulic
  solution. Concentrations retain their physical `time_s` timestamp.

A failed run's existing frames are partial, not a successful complete result.
Standard STACI diagnostics wrap runtime errors as `QUALITY.GENERAL`.

## Verification

The release-required `quality_general` regression tests independent RK4 thesis
kinetics, forward/reverse substrate-transfer conservation, analytical scalar
reactions, species counts 1/3/7, unequal pipe steps, conservative inter-pipe
dispersion, advective-front refinement, zero-volume valves, mixed-tank decay,
marked-tank tracer, filling-tank mass, EPS flow reversal with stationary film, isolated water age, and invalid-control rejection, including
unit errors. Existing schema-3 and native EPANET comparisons remain in the full
suite. The additional `quality_general_epanet` test compares settled single-species
age and chlorine outlets directly with native EPANET at strict quality settings.
These checks do not claim a native EPANET reference for the four-species
biofilm model or optional axial dispersion, which standard EPANET does not solve.

Large-network execution reuses the same mixing/tank equations in independent
zero-storage-link components. Only components touched by a due pipe are advanced;
node histories retain conservative flux accounting. Singleton junctions use the
same scalar balance without sparse-matrix allocation. Hydraulic states are read
one at a time instead of retaining the entire EPS schedule in memory. Structurally
recognized scalar affine reactions use their exact solution; nonlinear/context-
dependent kinetics retain SDIRK2. The regression compares local/global coupling
and scalar/vector transport numerically. These changes do not coarsen the mesh,
relax the pipe CFL condition or increase numerical tolerances.

For homogeneous scalar affine kinetics `dC/dt=a*C+b`, the transport engine uses
a global integrating factor where its exponential range is well conditioned.
External boundary histories are transformed and integrated over each local
interval; tank equations use the same transformed mass and flux ledger. Physical
concentrations/age are reconstructed at evaluation/report times. This avoids
feeding a long-step pipe's half-reacted future state into a short-step pipe.
Water age must remain within elapsed time when initialized fresh; the regression
checks this explicitly with unequal pipe clocks. The original nonlinear SDIRK2
path remains available for models outside this homogeneous affine case.

### Coupled temporal error control (fixed spatial grid)

Set `solver.temporal_error_control` to `true` to enable transactional
step doubling. Automatic accuracy enables it by default; legacy explicit solver
settings retain their compatibility defaults as described below. The default
controller uses local pipes/dependency components; `network_reference` selects
the original whole-network reference algorithm.
`relative_tolerance` and `absolute_tolerance` then control the normalized maximum
difference between a complete coupled step and two half steps, for every species
in every pipe cell and node. Integrated node concentration histories used for
exchange are checked as well. Inactive histories are excluded; their physical
concentrations are still checked. These are local error indicators, not certified
bounds on accumulated global or spatial error.

The fine path is accepted only when the scaled error is at most one. Rejection
restores pipe states, tank/node states, volumes, and integrated flux histories;
algebraic/local-group caches are rebuilt. Numerical exceptions trigger retries
and ultimately a diagnostic if the step becomes too small. The accepted path is
the two-half-step solution, without Richardson extrapolation. The controller
uses a first-order transport error model (square-root step adjustment), despite
the second-order reaction integrator. Each trial retains local pipe CFL and
explicit dispersion constraints; it cannot cross a hydraulic, reporting or
boundary-history event. Only mutually dependent components synchronize their
error estimation; the accepted-interval scheduler below handles independent
pipe/component trials, and spatial adaptation occurs between windows.

Reactions reuse the adaptive implicit SDIRK2 implementation: step doubling,
finite-difference Jacobians, damped Newton solves and positivity checks. Scalar
affine reactions retain their exact solution. Inner reaction/tank tolerances
are one tenth of the requested outer tolerances when coupled control is enabled.
No user-specified reaction time scale is required. Invalid equations are not
made solvable by adaptivity. Existing Newton positivity handling is unchanged.

`run.json` reports `temporal_accepted_steps`, `temporal_rejected_steps` and
`temporal_max_accepted_scaled_error`. General event/reaction counters include
trial work; per-pipe state counters roll back with rejected/coarse paths.
There is a 100000 trial guard per reporting/hydraulic/boundary segment and a
1e-10 s retry floor. A failure is reported rather than silently relaxing accuracy.

Example solver settings:
```json
{"cells_per_pipe": 10, "max_step_s": 60, "cfl": 0.8,
 "relative_tolerance": 0.001, "absolute_tolerance": 1e-8,
 "temporal_error_control": true}
```

This mode is intended for accuracy-controlled experiments first. Full-network
state copies, cache rebuilding and at least three trial trajectories make it
more expensive than the existing uncontrolled mode. Tight tolerance on newly
appearing species may require many small steps. Measure cost on representative
cases before enabling it on a large network.

`quality_temporal` checks tolerance convergence against an analytic fixed-grid
advection/reaction cascade, stiff conservative exchange and nonlinear reaction
solutions, and records timing when invoked with `--results PATH`. The analytic
cascade separates temporal error from the fixed-grid spatial discretization.

### Adaptive spatial resolution

`solver.spatial_adaptation` defaults to **true** for every schema-4 case and
mode, even with a nonempty solver block. Set it explicitly to `false` for a
fixed-grid experiment. Each pipe has
its own cell count; within a pipe the cells remain uniform. Adaptation selects
the next higher or lower power of two: 1, 2, 4, 8, 16, ... . The whole pipe is
refined or coarsened, rather than maintaining an irregular mesh around fronts.

Options: `spatial_min_cells` (1), `spatial_max_cells` (128),
`spatial_interval_s` (60), `spatial_relative_tolerance` (0.01), and
`spatial_absolute_tolerance` (1e-6). Initial `cells_per_pipe` must lie within the
limits. Explicit initial counts need not be powers of two: 5 can coarsen to
4, then 2, then 1; 10 can coarsen to 8. Adaptive destinations are powers of two
within the limits, which must contain at least one such count. An omitted
initial count defaults to 8 with adaptive space. Set `spatial_min_cells: 2`
to retain at least two cells. `spatial_grid` in validation and run JSON reports
the resolved initial count, limits and destination policy.

One cell is a finite-volume mixing element with its full physical water volume,
not an instantaneous connection. The advective CFL remains strictly below one.
For dispersion both boundary faces contribute to the loss bound (4 AD/L),
including in multispecies runs. Reactions still use the existing adaptive
integrator. A coarse mixing element can smear a passing front; local tolerances
are not a guarantee of the final network-wide concentration error.

At synchronized inspection times, pipe-local trial evolutions use current
endpoint concentrations frozen over a common CFL-limited interval. Reactions
and internal dispersion are included. Fine-grid values are compared against
prolongated coarse-grid values for every species, using absolute/relative
scaling. This detects unresolved subcell evolution that coarse-cell averages
alone can hide. It is a local spatial defect indicator, NOT a certified global
error estimator; frozen endpoints and inspection frequency affect its quality.

Refinement requires a scaled indicator above one and room below the maximum.
Coarsening requires both a small coarse/fine trial difference and a small current
reconstruction difference (below 0.1), at two consecutive inspections. This
hysteresis avoids frequent reversing decisions. The policy trades accuracy
against a factor-two storage/work reduction; it is not a measured per-pipe
wall-clock profitability predictor. Fronts may require the maximum cell count,
with no speed benefit. `spatial_limit_hits` reports unresolved refinement demand.

Cell averages are remapped by exact interval-overlap weights. Thus every species
retains its length-weighted concentration integral; for constant pipe area and
film geometry this preserves both bulk and film amounts. Splitting uses a
piecewise-constant positive reconstruction; merging uses volume-weighted means.
Remapping itself performs no chemistry. `spatial_max_remap_defect` records the
largest mean-concentration change multiplied by pipe water volume, as a diagnostic
(not a common physical mass unit across differently defined species).

Geometry, local CFL bounds, diffusion endpoint conductances, reaction positions,
output means, and local mixing caches follow the current cell count. The
`cells` array has variable length and `cell_length_m` supplies the spacing.
Spatial changes occur outside temporal trial transactions; rejected temporal
steps cannot leave a partial remap. Trial histories and states are restored.
The spatial counters report refinements, coarsenings, probes and limit hits.
No spatial adaptation is performed after the requested horizon.

Validation: `quality_spatial` compares a tracer pulse with an analytic plug-flow
profile, checks coarsening on a constant solution, and tests spatially varying
conservative two-species reactions together with temporal error control.
The pulse L1 errors on one test were 27.77 percentage points (8 fixed cells),
3.00 (128 fixed cells), and 3.71 (adaptive 8 to 128). Adaptive overhead made this
small front case slightly slower than the fine fixed grid. In a separate
50-pipe uniform-tracer, 3600-second benchmark, three alternating runs gave median
process walls of 0.261 s fixed versus 0.071 s adaptive (~3.7x). Cell counts fell
from 6400 to 100 and pipe steps from 366700 to 14650, with concentration errors
below 2e-10 percentage points. These are small benchmark cases, not a Budapest
network speedup claim. See `doc/benchmarks/quality_spatial_*.json`.

Reproduce the benchmark:
`python3 tests/benchmark_quality_spatial.py --binary build/staci --results /tmp/spatial-runtime.json`
A runnable example is `examples/quality/multispecies/spatial-tracer.json`.

### Simple accuracy settings: optional per-species absolute tolerances

For new controls, omit the `solver` block (or use `{}`). STACI then enables
both temporal and spatial adaptation and chooses absolute-only error scaling
(relative tolerance zero). A species can optionally specify
`"absolute_tolerance": 0.001` in its declared concentration/age unit. Species
without this field use the following defaults:

| Species unit | Default absolute tolerance |
|---|---:|
| mg/L | 0.001 |
| mg/m3 | 1 |
| kg/m3 | 0.000001 |
| mgDW/m3 | 1 |
| s (water age) | 60 |
| % (tracer) | 0.1 percentage points |
| 1 (dimensionless) | 0.001 |

These are numerical local tolerances/indicator thresholds, not a guarantee of
final accumulated or global spatial error, and not scientific detection limits.
Choose a tighter tolerance for a trace species if its relevant scale is smaller.
Concentration defaults mg/L, mg/m3 and kg/m3 represent the same physical amount;
the existing consistent-concentration-scale requirement still applies within
one reaction model.

The per-species vector is used by reaction integration, tank integration,
coupled temporal comparison, and spatial indicators. Temporal control assigns
one tenth of the outer tolerance to inner reactions/tanks. Fields must be finite
positive numbers. The validator lists resolved tolerances and adaptation flags;
completed `run.json` records `resolved_accuracy` with species names and units.

Compatibility and precedence (2.0.0): omitting `spatial_adaptation` enables
adaptive resolution and automatic species accuracy, even if other solver options
are present. A species absolute tolerance also enables automatic accuracy.
Explicit adaptation flags and relative tolerances override defaults. A species
tolerance overrides the global solver absolute tolerance; the latter precedes
unit defaults. An explicit spatial absolute tolerance overrides spatial species
defaults. Controls intended to reproduce a fixed grid must now explicitly set
`solver.spatial_adaptation: false`. Schema-3 behaviour is unchanged.

Minimal species example (inside an otherwise complete model):
```json
{"name":"chlorine", "unit":"mg/L", "storage":"water_volume",
 "initial":1, "absolute_tolerance":0.001}
```
The tolerance field itself is optional. No reaction time scale, CFL, cell count,
or separate temporal/spatial tolerance is required in the simple interface.
See `examples/quality/multispecies/chlorine-automatic.json` for a complete control.

### Transactional material-transfer accounting

The engine now separates staged endpoint transfers from accepted transfers using
`QualityFluxLedger`. Every completed pipe substep stages the signed advective
and dispersive species amounts entering each endpoint. The node-side amount
is the exact opposite sign. An accepted temporal transaction publishes these
amounts; rejected coarse/trial trajectories are discarded. Spatial probes do
not create transfers. Reads of `Accepted()` never expose pending transfers.
The ledger rejects nested transactions, staging without a transaction, and
commits/history starts that move backwards.

`run.json.material_transfer` contains cumulative accepted transfers at the INP
from/to endpoints in species order; `material_transfer_committed_time_s` records
the published horizon. These amounts use concentration times m3. For the scalar
affine integrating-factor path they are in transformed concentration coordinates,
not physical age/chlorine mass; for passive tracer the coordinates coincide.
They are endpoint exchanges, not reaction production/loss totals.

The ledger provides cumulative accepted endpoint amounts. Consumable interval
histories are maintained separately by the scheduler described below; pending
trial transfers are never visible to downstream components.

`quality_flux_ledger` checks publication isolation, rejected-transfer removal,
monotonic commit time and invalid operations. `quality_spatial` additionally
checks endpoint exchange versus stored tracer change under fixed and adaptive
meshes; the whole suite remains the numerical regression guard.

### Accepted-interval pipe and component scheduler

With temporal error control enabled, `solver.temporal_controller` defaults to
`pipe_local`. `network_reference` selects whole-network step doubling for
comparisons. The local scheduler now supports mixed tanks, zero-volume valves
and pumps, directed flow cycles, and axial dispersion. It does not silently
switch these models to whole-network acceptance/rejection.

Ordinary acyclic pipe networks retain the direct upstream-first pipe scheduler.
For general networks, nodes and pipes form a directed dependency graph. Flow
creates upstream-to-downstream edges; active dispersion creates bidirectional
edges at pipe endpoints. Prescribed reservoirs terminate incoming dependencies.
Strongly connected components are processed in topological order. Most pipes
therefore choose their own steps; only genuine feedback groups share an error
transaction. A connected dispersive network can legitimately become one large
coupled group. Local scheduling cannot remove that physical coupling.

Each dynamic component compares a full step against two half steps, controlling
cell states, node states and integrated endpoint concentrations. Its inner
reaction/tank tolerance is one tenth of the outer tolerance. Every pipe still
obeys its own finite-volume CFL/diffusion limit (default CFL 0.8), even inside
a component. A trial never transports water through a whole pipe in one step.
Rejected trials restore component state, pending exchanges and exported history;
they do not roll back upstream or unrelated components.

Accepted pipe outlets and node concentration integrals supply immutable histories
to downstream components. Interface ghosts introduce no storage. Interval
integration uses the exact overlap with accepted histories. Algebraic junctions,
valves and pumps retain upstream history breakpoints without forcing unrelated
pipe clocks to synchronize. Tank stages stop at incoming discontinuities and
integrate mass, volume and concentration integrals consistently. Scalar affine
age/chlorine calculations retain common integrating-factor coordinates, including
analytic prescribed reservoir values. Histories are rebuilt at each hydraulic,
report, boundary or spatial-adaptation window, so flow reversal and valve state
changes rebuild the dependencies. Spatial adaptation stays outside time trials.

The cumulative `material_transfer` ledger publishes at window completion;
dependency histories publish accepted intervals within the window. Histories are
window-local, identical adjacent values are compressed and lookup is binary
searched. Many distinct transients can still require substantial memory. The
implementation runs sequentially; this is not CPU parallelism.

`run.json` reports `pipe_local_windows`, `component_windows`, `component_count`
(cumulative component solves), `largest_component_pipes`, and the retained
`network_fallback_windows`/`network_fallback_reason` fields. The latter remain
zero/empty for supported local runs. `network_reference` is an explicit user
choice, not a fallback. Per-pipe accepted-path steps, temporal rejection counts,
scaled local defects and material transfers remain available.

Species absolute tolerances bound local numerical defect estimates, **not** the
accumulated error at every downstream node or the difference from EPANET. Fixed
mesh numerical diffusion and differences in hydraulic states remain. Validate
accuracy with tolerance/mesh refinement and reference comparisons.

`quality_components` is a mandatory release test covering a valve with a pulsed
source, tolerance refinement, tank filling and mass conservation, a pump-driven
circulation loop, conservative dispersion, affine water age, EPS reversal, and
coupled two-species reactions in tanks and pipes. `quality_pipe_local` retains
branch/merge, reversed orientation, unequal clocks and rejected-trial balances.
The Budapest measurements and limitations are in
[the component benchmark report](benchmarks/quality_components_budapest.md).

### Direct weighted junction mixing

The engine reuses its mixing-result workspace. Returned references are valid only
until the next mixing evaluation on that engine; stored stage values are copied.
This removes allocation work without changing arithmetic, tolerances or balances.


Independent junction balances are evaluated directly when every zero-volume
inflow dependency has a prescribed concentration (including accepted upstream
histories and current tank-stage concentrations). The numerator includes incoming
pipe mass flux, dispersion and negative-demand injection; the denominator includes
outgoing flow, positive demand and dispersion conductance. Explicit species
boundaries override the balance. Stagnant nodes retain the existing fallback.
Unknown-to-unknown pump/valve dependencies retain the cached sparse solve.

This applies separately to water-volume species, preserving affine age/chlorine
coordinates and leaving non-water storage unchanged. Finite-value, non-negativity
and balance-residual checks remain active. No tolerances, mesh settings or CFL
limits change. `STACI_REFERENCE_MIXING=1` disables both direct paths for regression
comparisons; profiling reports `mixing_counts.weighted_solves`.
See [measurement and regression results](benchmarks/quality_direct_weighted_mixing.md).

### Reusing dependency components and work buffers

The general component scheduler retains its SCC partition, node/link mappings,
interface callbacks, sub-configurations and component engines between windows.
The cache key is the full vector of pipe/link flow signs (including zero) and
active pipe-end dispersion connectivity. A sign, open/closed transport connection
or dispersive-connectivity change rebuilds the partition and all component
bindings. Node kinds and network endpoint identities are immutable during a run.

Reuse never means reuse of old hydraulic or quality values. Every window refreshes
node concentrations/integrals, demands and tank volumes; pipe cells and flows;
proxy-link weights; net flows; prescribed endpoint values and accepted histories;
and conductances for the current cell resolution. The sparse mixing matrix and
its factorization are retained while their coefficient signature is unchanged:
node demands, complete pipe/proxy-link flow values and dispersion conductances.
Changed coefficients invalidate the factorization; changed topology/boundary
identities create new component engines. Updated history concentrations and tank
volumes still feed the RHS on every evaluation. The cached matrix is also used
for the unchanged residual check. Time-step proposals and component-local counters/ledgers start
as they did for a newly constructed engine. The network material ledger remains
cumulative. Cell refinement/coarsening resizes existing buffers as needed.

Event heaps, due/touched lists, node activity masks, coarse/fine trial snapshots,
rollback metadata and accepted-history capacity are reused. Callback bindings
refer to scheduler-owned history slots rather than stack-local data or a previous
window's captured concentrations. Rejected trials still publish no transfers.
The cache adds retained memory; the benchmark reports per-process peak RSS as
well as time. Storage is bounded by the current dependency partition and the
largest workspace sizes since its last rebuild.

`run.json` exposes `component_cache_builds`, `component_cache_hits`, and
`component_engines_created`. `STACI_REFERENCE_COMPONENTS=1` is a diagnostic
same-binary comparison switch that reconstructs components and releases their
workspaces instead of retaining them. It does not change accuracy settings.
The release regression compares exact frames, transfers and numerical counters
against that path, including flow-magnitude changes, reversal, adaptive cell
changes, and closing/reopening a dispersive pipe with zero advective transport.

The [Budapest reuse benchmark](benchmarks/quality_reused_components.md) reports
same-binary timing, peak memory and exact numerical-equivalence checks.

### Direct evaluation of prescribed endpoints

When every node of a mixing component is a reservoir/interface boundary or a
tank whose current stage concentration is supplied by the tank integrator, the
mixing matrix is exactly the identity. The solver now evaluates those prescribed
values directly, including interval-averaged upstream histories and affine
age/chlorine coordinates. Explicit per-species boundary values retain their
precedence; non-water storage is excluded from node mixing as before. Finite
value checks and the existing positivity/clamping policy remain in effect.

This optimization does not freeze tanks: mass, volume, reactions and all RK
stages still use the existing tank integrator. A component containing an unknown
junction concentration keeps the general sparse mixing solve. Step selection,
CFL limits, error estimates, rollback, spatial adaptation and transfer accounting
are unchanged. Eligibility is cached from the immutable node kinds once per
engine, rather than rediscovered at every pipe event.

`STACI_REFERENCE_MIXING=1` is a diagnostic A/B switch that disables this shortcut
and uses the old identity-matrix solve on the same binary. It is not a new
accuracy control or a required user setting. The `quality_components` release
test compares complete frames, material transfers and adaptive step counts with
and without this switch, covering tanks, pulses, cycles, dispersion, EPS reversal,
water age, chlorine and multiple species including non-water storage.

### Opt-in transport profiling

Set `STACI_PROFILE_TRANSPORT=1` in the process environment to additionally write
`transport-profile.json` beside `run.json`. No control JSON changes are needed.
Instrumentation does not change timesteps, error tolerances or state updates;
it does add timing overhead. Run an uninstrumented control on the same binary
and compare complete numerical frames when interpreting a profile.

The detailed phase attribution targets the general component scheduler. It
separates fine candidates, coarse error-estimation trajectories, temporal
snapshot/rollback/comparison work, algebraic components, component construction,
spatial estimates, output, and hydraulic scheduling outside quality callbacks.
Fine candidates include subsequently rejected trials; they are not all useful
accepted work. The coarse trajectory is additional error-estimation work.
Nested node/mixing/pipe timers must **not** be summed with their parent phases.
The direct acyclic fast path's work is included in total transport time but does
not yet receive the same fine/coarse phase attribution.

Each pipe reports its exclusive prepare/finish time, spatial-check time,
attempted and accepted steps, CFL-related geometry/flow statistics, and complete
solve time when it is the only pipe in its component. Multi-pipe coupled groups
are listed separately: their solve time is never charged in full to every member.
Component construction and separate algebraic-node work remain network costs.
`min_dt_s` may be a short remainder at a synchronization boundary and must not
be interpreted as a persistent CFL limit. Profile times use a monotonic wall
clock; they are not isolated CPU instruction counts.

The [Budapest targeted profile](benchmarks/quality_transport_profile.md) records
per-pipe/component costs, timing overhead, byte-identical result checks, and
measurement-based acceleration priorities.

### Internal series-pipe contraction

The general transport solver automatically contracts eligible series pipes into
one internal finite-volume pipe. Hydraulics still runs on the original INP;
input files, original node/link IDs and reported hydraulic flows are preserved.
No additional control JSON is required. This is a discretization change, not a
bit-identical optimization: concentrating cells over a longer pipe can increase
numerical mixing. Accuracy controls and strict cell CFL bounds still apply.

A removable junction must have exactly two incident ordinary pipes, zero demand
in every category, no emitter/source/initial-quality override and no boundary or
control/rule reference. Pipes must have equal diameter and roughness, zero minor
losses and matching uniform initial conditions. Explicit pipe overrides, status
entries, check valves, controlled pipes and pipe-specific INP reaction settings
prevent contraction. Pumps, valves, tanks, reservoirs, branches and closed loops
are not removed. A chain may end at a storage or branching node.

Before transport starts, the already-computed hydraulic schedule is streamed
once to screen candidates across the entire requested horizon. Both adjacent
pipes must remain enabled, have consistent signed flows (absolute mismatch
<= 1e-10 m³/s + 1e-8 times their flow magnitude), and their shared node must have
zero actual demand. Reversal of an entire chain is allowed; incompatible states
exclude that junction for the whole run. The same schedule is then replayed for
transport without solving hydraulics again or retaining all frames in memory.

Contraction currently supports inert water-volume species, including multiple
species, and scalar homogeneous affine chemistry when the existing integrating
factor applies (tracer, water age and first-order chlorine). General nonlinear
reactions, non-water storage and incompatible reaction overrides use the existing
uncontracted solver. They are **not blocked** and their equations are not altered.
Extending contraction to arbitrary reactive species requires separate conservative
bookkeeping of reaction production in each original pipe subvolume.

An immutable original-segment map retains length, offset and orientation.
`result-quality.jsonl` reconstructs each original pipe's cells and mean by exact
interval-overlap integration, with cells ordered from its original INP from-node
to-node. Output cells are projections of the internal mesh, not additional solver
cells; their counts can be non-powers of two even though internal adaptive
counts are dyadic. CFL limits apply to internal cells and the complete merged
pipe. Virtual original interfaces do not impose an extra small-pipe transit-time
limit; one step may cross a short original subsegment within a longer internal
cell. Removed junction concentrations use an upwind trace for advection and
cell-centre interpolation for dispersion. Original tank volumes and link flow
signs remain intact. Geometry in the hydraulic metadata remains original.

`material_transfer` still contains every original finite-volume pipe. Chain-end
transfers are unchanged; internal cumulative transfers are reconstructed from
original-subvolume inventory differences. Neighbouring internal faces are exactly
opposite, including numerical redistribution during conservative remapping.
For affine chemistry these amounts retain the solver's existing integrating-factor
coordinates; they are not physical reactive mass without the coordinate transform.
A runtime check verifies the total chain inventory against its two end transfers.
The original per-pipe budgets are preserved, but spatial detail discarded during
coarsening cannot be recovered by output projection.

`run.json.transport_contraction` records original/internal pipe and node counts,
chain count, hydraulic exclusions, fallback reason, maximum inventory residual
and `accepted_transport_pipe_steps`. Use the latter for workload comparisons:
original `pipe_steps` and `local_steps` attribute the parent's steps to each
original segment, so summing them double-counts contracted chains. Profiling lists
internal pipes under their anchor original ID. The diagnostic environment switch
`STACI_REFERENCE_CHAINS=1` disables contraction for A/B testing; it is not required
for normal user input.

The mandatory release test `quality_chains` checks original IDs/orientations,
projection against an equivalent longer pipe, conservative endpoint ledgers,
one-cell/odd/adaptive grids, EPS reversal, pure dispersion, scalar age/chlorine,
inert multispecies, tank endpoints, loops and exclusions. Existing local-clock
regressions additionally exercise the uncontracted reference path.

Budapest timing, accuracy and conservation measurements: [chain contraction benchmark](benchmarks/quality_chain_contraction.md).


The transport profile also includes `compile_and_validation_s`,
`contraction_candidate_screen_s`, `hydraulic_schedule_breakdown` and
`mixing_counts`. The schedule detail separates simulation/export, both JSON read
passes, contraction screening/construction and transport callbacks. Mixing counters
separate prescribed evaluations, sparse solves and factorizations. Nested timers
must not be added to their parent totals. See the [renewed contracted tracer
profile](benchmarks/quality_contraction_profile.md) for measurements and isolated,
exact-output acceleration probes.


The measured lazy-diagnostic and mixing-matrix optimizations are now integrated
in the main solver. Literal diagnostic checks construct exception strings only
on failure; dynamic negative-concentration messages are also formed only on
failure. No numerical solve, residual check, error estimator, CFL bound or accuracy
setting is removed. `quality_components` checks exact output against fresh engines
and verifies a reduction in sparse factorizations on unchanged windows. See the
[integrated mixing-cache benchmark](benchmarks/quality_integrated_mixing_cache.md)
for the complete suite and paired Budapest measurements.

## Direct equilibrium for runtime-defined species

`mode: "equilibrium"` reuses the schema-4 INP compiler, hydraulic snapshot,
reaction parser, species definitions, typed parameters, pipe overrides, boundary
conditions and result serializer. It assembles stationary finite-volume
advection, paired axial-dispersion fluxes, junction mixing, zero-volume
pump/valve connections and nonlinear local reactions for every species.
Bulk/film exchange uses exactly the compiled transient reaction expressions.
The sparse factorization is shared with the existing
`EpanetSteadyQualityModel` stationary age/chemical solver; schema-3 results and
its analytical pipe transfer factors are unchanged.

```json
"mode": "equilibrium",
"tmax_s": 0,
"solver": {"cells_per_pipe": 1, "spatial_adaptation": true,
           "spatial_max_cells": 256, "spatial_relative_tolerance": 0.01},
"equilibrium": {
  "max_iterations": 100,
  "residual_tolerance": 1e-8,
  "tank_mode": "fixed_initial_boundary",
  "initial_guess": {"C": 1.0}
}
```

The `initial_guess` object is optional and its keys must be actual species names.
Species/pipe initial values otherwise seed the nonlinear solve; prescribed
boundary values are not changed by the seed. `tmax_s` defaults to zero and must
be zero if supplied; `dt_s` defaults to one and has no physical-time meaning in
this mode. Reaction expressions must be autonomous (no `t`), and inline boundary
histories are rejected. A time-dependent problem has no single stationary
solution unless a separately justified frozen problem is supplied.

The projected, damped block-Newton iteration uses locally differenced reaction
Jacobians and an algebraic continuation anchor to guide nonlinear root finding.
Continuation intervals are bisected when a stage stalls. A bound-active
Levenberg–Marquardt fallback supplies a residual descent step when projected
Newton steps fail.
Continuation is not integration over physical time. The final acceptance test
always evaluates the **original unregularized balances**, using their maximum
scaled residual; positivity projection by itself never establishes convergence.
Residual row scaling uses transport coefficients, a one-day reaction-rate
reference and species concentration scales. `residual_tolerance` is a nonlinear
balance tolerance, not a bound on concentration error or spatial discretization
error. `max_iterations` includes continuation stages.

Stationary adaptive refinement uses `solver.spatial_adaptation`, the existing
species absolute tolerances and `spatial_relative_tolerance`, and the existing
`spatial_min_cells`/`spatial_max_cells` controls. When adaptation is active, the
default starting grid is **one cell per pipe**; an explicit `cells_per_pipe`
remains valid. Set `spatial_adaptation: false` for a fixed-grid comparison.
Time-step settings and `spatial_interval_s` have no role in equilibrium mode.

After a converged network solve, each pipe is probed on the next finer dyadic
grid with its endpoint concentrations held at the converged values. The probe
uses the same stationary reaction, advection and dispersion equations and
sparse factorization as the full solve. A local maximum species difference,
`abs(fine - prolonged_coarse)/(spatial_atol + spatial_rtol*max(abs(values)))`,
marks pipes whose indicator exceeds one. A failed probe is unresolved, never
silently treated as zero error. Only marked pipes are refined. The transient
framework's volume-overlap remapper conservatively transfers every species,
including film species, retaining complete profiles rather than replacing them
with pipe means. Node concentrations are also retained. For marked pipes, successful stationary
probe profiles then provide a local nonlinear predictor on the new grid; this
reaction/transport correction is distinct from conservative remapping. The whole
coupled network is solved again, correcting the frozen endpoint assumption. This monotone refinement does not coarsen cells.

The initial guess option is applied only on the first grid. Refined solves start
from the prolonged converged state and local stationary predictors. Both local
probes and global solves first try at most 20 unanchored
Newton iterations before retrying with algebraic continuation. The configured
`max_iterations` applies to each nonlinear attempt on each grid, and includes
continuation stages. `equilibrium.max_refinement_rounds` (default 12, range
0--30) bounds the number of grid changes; zero performs only the initial-grid
solve and spatial check. The transient's conservative transfer is reused, but
its finite-time error probe is deliberately replaced by a stationary probe.

`equilibrium.initial_state` can name a prior equilibrium result/checkpoint JSONL
(relative to the control file or absolute). It loads the full per-cell profiles
and free node values, checks species order/units/storage, element identities,
pipe geometry and cell limits, and retains the current control's prescribed
boundary values. It cannot be combined with `initial_guess`. Use a separate
output folder to preserve the seed checkpoint. This is a nonlinear initializer,
not a time-dependent restart or proof of unchanged model parameters; record
its provenance when comparing runs. Actual starting cell counts are recorded
per pipe in `starting_cells_per_pipe`.

Each converged grid is saved as `equilibrium_mesh_N.jsonl`. `run.json` records
`refinement_history`, per-pipe spatial indicators, failed probes, cell-limit
hits, final cell counts and the largest mean-concentration remapping defect.
Nonlinear convergence and spatial checks are separate: `status: complete` can
coexist with `spatial_converged: false` and an
`EQUILIBRIUM.SPATIAL_LIMIT` warning. Never infer spatial convergence from exit
code zero alone. With adaptation disabled, `spatial_checked` is false and
`spatial_converged` is null. A nonlinear failure still returns a nonzero exit;
earlier converged-grid checkpoints remain available for diagnosis.

The indicator freezes pipe endpoints and therefore is **not a global error
bound**. Compare independently tightened tolerances and node/outlet results to
check accumulated network error and root selection. First-order upwind cell
fluxes approximate the continuous stationary equations; finite-grid results need
not equal schema-3 analytical pipe-transfer results. Refinement does not prove
uniqueness or dynamic stability.

Tank treatments are explicit:

- `fixed_initial_boundary` (default): tank concentrations are prescribed at their
  initial values, consistently with the stationary hydraulic-snapshot boundary
  interpretation. A warning records this assumption; it is not tank-storage
  equilibrium.
- `mixed_storage`: solve the mixed-tank reaction and transport balances at the
  frozen initial volume. The tank's net flow must balance (absolute tolerance
  `1e-10 m3/s` plus `1e-6` times the largest incoming species flow coefficient).
  Unbalanced storage cannot be stationary and produces a diagnostic error.

A successful run writes the usual metadata and one result frame with
`state_kind: "equilibrium"` and `time_s: 0`. Zero here labels a stationary state,
not the transient initial condition. `run.json` records `physical_time_steps: 0`,
iteration history, continuation/regularization values, the scaled residual,
worst balance, minimum concentration, tank warnings and elapsed time. Failure
returns a nonzero exit code and `QUALITY.EQUILIBRIUM`; no new successful frame is
written. An old frame in the same output directory is removed before an attempt
so it cannot be mistaken for a newly converged solution.

**Existence, uniqueness and stability are not guaranteed.** The interface accepts
any species count and the existing model expression language, but arbitrary
nonlinear reactions can have no finite nonnegative equilibrium, multiple roots,
unstable roots or disconnected conserved components. Initial guesses can select
different branches. A zero residual does not certify dynamic stability; the run
explicitly reports uniqueness and stability as `not_certified`. Unconstrained
zero rows can retain a seed-selected value and are counted when anchored in the
last Newton step. Stagnant water age with a nonzero ageing source fails rather
than inventing a finite equilibrium. Compare a root with transient behaviour and
use independent grid checks before interpreting it as a long-time prediction.

Runnable example: `examples/quality/multispecies/chlorine-equilibrium.json`.
The release test `quality_equilibrium` covers arbitrary species counts, linear
and nonlinear roots, bulk/film exchange, dispersion, valves, a pump-driven cycle,
reacting mixed tanks, spatial convergence, comparison to a nonlinear transient,
and rejection of time forcing, invalid controls and infeasible nonnegative roots.
