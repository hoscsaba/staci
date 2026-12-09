# staci_validate: static INP validation and statistics

`staci_validate` is a standalone member of the STACI suite. It reads an INP file,
reports static network statistics, identifies input errors and initially isolated
components, and inspects compatibility with selected STACI operations. It never
initializes or solves hydraulics, executes controls, or runs water-quality transport.
The original INP is never rewritten. The executable is included in CMake installs
and all platform binary bundles, also when optimizers are disabled.

## Usage

```sh
staci_validate S24_V3.inp --output validation/
staci_validate S24_V3.inp --target partition --output validation/
staci_validate S24_V3.inp --target flushing --config ranges.json --output validation/
```

Without `--output`, the complete JSON report goes to stdout. With `--output`, the
program creates `report.json`, `eligibility.json` and `summary.txt`; existing reports at those paths
are replaced. Normal suite diagnostics are written to `staci-diagnostics.jsonl`
in the working directory (override with `--diagnostics-file PATH`). Hydraulic
solver options are rejected. No `.ros`, `.rrs`, or hydraulic result file is created.

Exit codes follow suite conventions: 0 means no blocking finding for the selected
profile (warnings and unchecked capabilities can remain); 2 means invalid input,
configuration or a blocked selected profile; 1 means an I/O/internal failure.
Always inspect `profiles`, `coverage`, and `statistics.partial`: exit 0 does not
certify hydraulic feasibility or agreement with the real network.

## Existing functionality reused

The shared C++ API is `staci_validation::inspect(filename, config, target)` in
`validation.h`. It returns the same report used by the CLI and is available to GUI
adapters without spawning a solver. Input records, source lines, comments, byte
preservation and legacy short-tank handling come from `EpanetDocument` and
`EpanetReader`. Unit conversion and compatibility findings use the same reader as
the solvers. Flushing support comes directly from `flushing::inspect_input`, the
same inspector used by `staci_flush`. Time tokens and EPS/quality configuration use the existing EPS parser. Its parsed-input constructor is called without invoking any simulation method.
The validator does not construct `Staci` or call `load_system`, `ini`, or a solve.

## Validation and support profiles

The input audit checks shared reader constraints plus reference integrity, finite
numbers, positive diameters, tank level/volume consistency, curve point order,
pump curve direction, simple control/rule object references, patterns, selected
numeric options, time values, self-loops and configured engineering ranges.
Node and link IDs have separate namespaces. Parallel links, unused hydraulic
curves/patterns, orphan nodes and suspicious values are advisory findings; real
parallel pipes and real dead ends are not automatically errors.

## Two mode decisions for every solver

Eligibility is based only on **hydraulic input validity** and **EPS data
completeness**, assuming suitable operation configuration will be supplied later.
Implementation limitations, suspicious engineering values, unused data and parser
support warnings do not block launch eligibility. They remain visible as warnings.
The validator cannot prove that a nonlinear hydraulic solution exists without
running a solver; success means no known blocking input defect, not mathematical
proof of solvability or a convergence guarantee.

| Target | Decision used |
| --- | --- |
| `all` | Both steady-state and EPS decisions must pass. |
| `hydraulics`, `partition`, `flushing` | Steady-state decision. |
| `eps` | Steady hydraulic prerequisites plus EPS data completeness. |
| `quality` | At least the steady-state mode is available; check the selected mode before execution. |

A malformed necessary hydraulic record (e.g. unknown pipe endpoint, nonpositive
diameter, missing required pump curve, invalid units) remains an error. A
source-free component with nonzero external demand/inflow or an emitter remains
a hydraulic blocker. Zero-demand islands are advisory. Valid source-free DMA
partitions are not judged individually: topology checks describe the original INP.

Missing explicit pattern references and invalid required EPS times block **EPS
only**. Steady demand import can use base demand if a pattern is missing. Missing
optional default patterns use 1 in both modes. Unknown control objects block EPS;
unsupported control grammar reported by the implementation inspector is a warning,
not proof that the hydraulic model itself is unsolvable. Review these warnings:
the current runtime may reject or ignore unsupported operations.

Quality-specific source/initialization settings, quality timesteps, geometry used
only for display, energy data and report formatting do not block hydraulic mode
eligibility. They generate warnings and must be fixed or overridden in the future
configuration before the relevant operation is run.

### Machine-readable contract

`report.json.eligibility` is also saved separately as `eligibility.json`.

- `policy: "hydraulic_input_and_eps_data_only"` identifies this policy.
- `calculation_modes.steady_state` and `.eps` are the common decisions.
- Each decision contains `allowed`, `status`, `blocking_reasons`, and `warnings`.
  Only relevant errors are blockers. Warnings are never promoted to blockers.
- Every reason preserves its code, message, source section/line, element ID and
  `finding_index`. Non-applicable EPS errors can appear among steady advisories;
  use the mode's `blocking_reasons` rather than the global error count for gating.
- `solvers` includes `hydraulics`, `partition`, `flushing`, `calibration`, `eps`,
  `quality`, `tracer`, `water_age` and `chlorine`. These are operation IDs, not
  necessarily separate executables.
- `quality`, `tracer`, `water_age` and `chlorine` additionally contain nested
  `calculation_modes`. Their top-level permission means steady transport may be
  configured. An EPS operation must check its nested `.eps.allowed` as well.
- `required_mode`, `configuration_required_before_execution`, and
  `pending_configuration_checks` describe deferred operation setup.
- `implementation_support_guaranteed: false` and
  `runtime_feasibility_checked: false` are explicit: static permission does not
  mean the installed solver implements every element or will converge.

For example, an explicitly missing demand pattern permits steady calculation but
blocks EPS. An abbreviated decision is:

```json
{
  "calculation_modes": {
    "steady_state": {"allowed": true, "blocking_reasons": []},
    "eps": {
      "allowed": false,
      "blocking_reasons": [{"code": "INPUT.PATTERN_REFERENCE", "message": "Undefined pattern: missing"}]
    }
  }
}
```

`profiles` statuses mirror the common decisions. `support_inspections` separately
preserves implementation inspection evidence, using `restriction_reported` for
an implementation limitation. This is advisory, never an additional permission
gate. Missing quality mode/configuration does not block the INP.

Exit 0 means the selected mode prerequisites passed; warnings may remain.
Exit 2 means a selected prerequisite failed (or CLI/configuration is invalid).
For `--target all`, incomplete EPS data yields exit 2 even if steady is allowed;
`--target hydraulics` can then still return 0. Exit 1 denotes I/O/internal failure.
Reports always include both decisions, regardless of the selected target.

If parsing/CLI/I/O fails before a report is produced, there is no decision. Match
input identity and process completion: stale output files do not authorize a run.

### Steady-state versus the first EPS interval

Direct `staci -s` import uses base demand times the **first pattern multiplier**,
the global demand multiplier, initial tank levels, initial source heads and initial
link statuses. It does not apply `PATTERN START` offsets or execute time controls.
Thus this is an initial static snapshot, not generally the same as solving the
first EPS timestep. A defined pattern is used; an absent/missing demand pattern
falls back to the base demand. The JSON records this in
`calculation_modes.steady_state.snapshot_semantics`.

## Diagnostic messages: errors, warnings and information

Messages are currently in English. Each entry in `findings` contains `code`,
`severity`, `section`, `element_id`, `line`, `message`, `value`, `scope` and
`suggestion`. An unavailable source line is `null`; evidence in `value` may also
be `null`. The current suggestion is a general request to review the input record,
not an automatically generated repair. The validator never edits the INP.

### Errors (`error`)

These codes identify invalid or inconsistent records. Their severity and scope
depend on use: non-hydraulic or future-configurable data can be warnings. Read the
actual finding and mode decision. Available statistics can still be reported;
check `statistics.partial` before using totals.

| Code | Meaning |
| --- | --- |
| `INPUT.NUMBER` | Missing, invalid or non-finite numeric field, including NaN/infinity. |
| `INPUT.RECORD` | Incomplete record. |
| `INPUT.COMPATIBILITY` | A shared reader compatibility error, such as a duplicate ID, invalid reference or invalid input parameter. The message gives the specific cause. |
| `INPUT.DIAMETER` | Pipe or valve diameter is not positive. |
| `INPUT.SELF_LOOP` | Both ends of a link refer to the same node. |
| `INPUT.STATUS` | Invalid link status. |
| `INPUT.PATTERN_REFERENCE` | Referenced pattern does not exist. |
| `INPUT.CURVE_REFERENCE` | Referenced curve does not exist. |
| `INPUT.DEMAND_REFERENCE` | Demand refers to an undefined junction. |
| `INPUT.NODE_REFERENCE` | A node referenced by coordinates, quality, emitters, sources or mixing does not exist. |
| `INPUT.LINK_REFERENCE` | A status or vertices record refers to an undefined link. |
| `INPUT.CONTROL_REFERENCE` | A control or rule refers to an undefined observed/controlled object. This is not a full runtime rule validation. |
| `INPUT.TRACE_REFERENCE` | The quality trace node does not exist. |
| `INPUT.CURVE_ORDER` | Curve X values do not strictly increase. |
| `INPUT.PUMP_CURVE` | Invalid head-curve direction. |
| `INPUT.PUMP_SETTING` | Invalid pump setting. |
| `INPUT.PUMP_SPEC` | Invalid pump specification. |
| `INPUT.TANK_LEVELS` | Levels do not satisfy `0 <= minimum <= initial <= maximum`, with `minimum < maximum`. |
| `INPUT.TANK_DIAMETER` | Tank diameter is not positive. |
| `INPUT.TANK_VOLUME` | Minimum tank volume is negative. |
| `INPUT.VOLUME_CURVE` | Tank volume is negative or does not strictly increase with level. |
| `INPUT.CURVE_COVERAGE` | The tank volume curve does not cover the minimum-to-maximum level range. |
| `INPUT.TIME` | Incomplete or unparseable time setting. |
| `INPUT.TIME_OPTION` | Unknown time option. |
| `INPUT.TIME_STATISTIC` | Invalid report statistic. |
| `INPUT.TIME_RANGE` | Negative duration/start or a nonpositive time step. |
| `INPUT.OPTION_RANGE` | A checked numeric option is outside its permitted range. |
| `INPUT.NEGATIVE_VALUE` | Negative initial quality or emitter value. Negative demands are instead treated as injections. |
| `DATA.NUMERIC_OVERFLOW` | A statistical aggregate is non-finite; affected values are replaced with null and statistics are marked partial. |

### Warnings (`warning`)

Warnings flag suspicious data, topology or support limitations. They do not
necessarily mean the input is incorrect.

| Code | Meaning |
| --- | --- |
| `DATA.RANGE` | Value outside a configured advisory range; evidence includes the normalized value, range and input record. |
| `DATA.ZERO_LENGTH` | Zero-length pipe. |
| `DATA.PATTERN_NEGATIVE` | Negative pattern multiplier. |
| `DATA.REPEATED_STATUS` | Repeated status declaration for a link. |
| `TOPOLOGY.ISOLATED_COMPONENT` | No initially open undirected path from a component to a reservoir/tank. Lists member nodes and closed boundary links. It does not determine pressure or service. |
| `TOPOLOGY.NO_HEAD_REFERENCE` | A physical component has no reservoir/tank head reference, even when closed links are included. |
| `TOPOLOGY.ORPHAN` | A node has no incident links. |
| `SUPPORT.FEATURE` | An unimplemented feature or unknown EPANET section reported by the shared compatibility checker. |
| `SUPPORT.EPS_CONFIGURATION` | The EPS parser reports ignored or altered input; this blocks the affected configured EPS/quality profile. |
| `INPUT.READER_WARNING` | A warning forwarded from the existing INP reader; read its message for the interpretation or limitation. |

### Information (`info`)

| Code | Meaning |
| --- | --- |
| `DATA.PARALLEL_LINKS` | Multiple links join the same pair of nodes. This can be intentional; review possible duplicate imports. |
| `DATA.INACTIVE_QUALITY_TIMESTEP` | Zero quality timestep with no quality mode selected; set a positive timestep when enabling quality. This does not block INP eligibility. |
| `DATA.UNUSED_PATTERN` | Pattern not referenced by the inputs tracked by this static audit. |
| `DATA.UNUSED_CURVE` | Curve not referenced by the inputs tracked by this static audit. |

Parallel links and unused definitions are not automatically errors.

### Finding severity versus module support

Read `findings` and the selected `eligibility.calculation_modes` decision.
Support warnings do not cause exit 2. Source-free physical components with
nonzero external demand/inflow or emitters remain hydraulic blockers; zero-demand
components are advisory.

| Profile status | Meaning |
| --- | --- |
| `static_checks_passed` | The implemented static checks passed; hydraulic solvability and runtime feasibility are not certified. |
| `restriction_reported` (support inspection only) | Implementation limitation; advisory, not a launch blocker. |
| `blocked_by_input_errors` | The profile's checks passed, but general input errors invalidate the data. |
| `not_configured` | No water-quality mode is selected in the INP; no mode is assumed. |

The flushing inspector also reports its advisory messages in
`profiles.flushing.warnings`; these are separate from the top-level findings
and their warning count. Some module restrictions appear only in profile reasons.
The text summary prints profile statuses and top-level findings; the JSON contains
the detailed profile reasons, parser warnings and flushing warnings.

`--target` determines which blocked profiles affect the exit code. General input
errors remain blocking regardless of target. With `--target all`, any blocked
profile is blocking. Exit 0 permits advisory warnings and unconfigured quality;
exit 2 indicates input/configuration or selected-profile failure; exit 1 indicates
an I/O/internal failure. CLI and file failures may terminate before a full report
is available. CLI diagnostics include `VALIDATE.CLI` (missing/repeated/unknown
arguments) and `VALIDATE.OUTPUT` (an output would overwrite the input); shared
configuration and I/O handling provide their own diagnostic messages.

### S24_V3 example

The regression fixture `tests/regressions/s24_v3/S24_V3.inp` produces 714 nodes,
731 links, zero errors and two top-level warnings:

- `TOPOLOGY.ISOLATED_COMPONENT`: node `470690B` has no initially open path to a
  reservoir/tank. The report lists closed valve `470690` as its boundary link.
- `INPUT.READER_WARNING`: steady quality import applies first-order reactions and
  CONCEN sources at the initial hydraulic snapshot; time-dependent quality requires EPS.

There is one physical component and two initially open components. All five
profiles pass their static checks, so the default invocation returns exit 0.
This does not certify a hydraulic or flushing solution. In particular, the
validator never reports calculated negative pressure, flow or velocity: no solver
is run, and the isolated node is not assigned an invented hydraulic state.

## Isolation and statistics

Two graph views retain all parsed nodes: physical connectivity including closed
links, and initially open **undirected** connectivity excluding closed links.
Each component lists node/link IDs, available reservoir/tank head references,
closed boundary links, positive base demand, negative base inflow, pipe length
and pipe volume. Neither view proves pressure, supply capacity or permitted flow
direction. A negative demand is an injection, not a fixed head reference.
The report never invents pressures for isolated nodes, and never assigns closure
or metering roles to DMA boundaries.

Statistics include node/link/type/status counts; distinct curves/patterns; pipe
length and internal volume; pipe inventory grouped by diameter; mean, min, 5th percentile,
median, 95th percentile, max and sum for relevant numeric attributes; pattern
multiplier distributions; total and per-component demands; time settings in seconds;
coordinate record count; degree-one nodes, cycle rank and the number of indivisible
non-valve components. These are input arithmetic and graph operations, not simulations.
Quantiles use linear interpolation. Pipe volume is based on the entered hydraulic
internal diameter and length. `DEMANDS` replaces a junction's primary demand;
categories are summed, the global multiplier is applied, and negative injections
are reported separately. First-pattern demand uses the first multiplier, matching
the steady importer; it is not an EPS-time-zero demand with PATTERN START applied.

SI statistics use metres, cubic metres and cubic metres per second. Original raw
records and line numbers remain in findings. With invalid records, available
samples are still summarized, with `partial=true`; totals are then incomplete,
not trustworthy full-network totals. Invalid units suppress normalized metrics.
Zero valid samples produce null numeric summaries. Element counts use unique IDs;
section record counts preserve the distinction from repeated declarations.

## Configurable advisory ranges

```json
{
  "diameter_m": [0.01, 3.0],
  "length_m": [0.1, 10000.0],
  "elevation_m": [-100.0, 1000.0],
  "hw_roughness": [20.0, 180.0]
}
```

Only diameter and length ranges are enabled by default. These broad review
heuristics are **not engineering standards or hard validity limits**. Override
them for the network under study. Optional keys are `elevation_m`, `demand_m3s`,
`hw_roughness` and `dw_roughness_m`. Each range must contain two finite numbers,
minimum <= maximum; unknown keys are rejected. Demand ranges apply to effective
individual demand categories, including the global multiplier. H-W roughness is
dimensionless; D-W roughness is normalized to metres. The effective configuration
is stored in the report. No detected value is automatically corrected.

## Report contract and limitations

Schema version 1 includes program/version, input bytes and an explicitly labelled
FNV-1a 64-bit fingerprint (change detection, **not** a cryptographic identity),
selected target, effective config, unit interpretation, statistics, topology,
profiles, findings and explicit performed/unperformed coverage. Findings include
stable code, severity, source section/line, element ID, value evidence where
available, scope, explanation and review suggestion.

V1 does not perform hydraulic/quality runs, directional supply proof, geometric
near-miss or CRS checks, inferred statistical outlier detection, runtime control/quality
binding, demand time-series envelopes, or calibration validation. It does
not promise that every invalid EPANET file will be rejected. Those unchecked areas
are identified explicitly in the JSON. No simulation stage is planned as part of
this validator.

The mandatory `static_validation` release regression includes the unmodified S24_V3
closed-valve model, malformed inputs, SI/US conversions, demand categories, time
parsing and proof that input bytes and hydraulic output files remain untouched.

## Missing demand patterns across applications

A missing optional pattern is not an input error. An undefined `0` pattern ID is
accepted as the STACI no-pattern placeholder (multiplier 1). If `[PATTERNS]`
actually defines an ID `0`, its multipliers take precedence. Existing default
pattern selection is retained; no specified default is silently replaced.
Steady hydraulics, calibration snapshots, flushing and EPS share this convention.
Without an applied pattern they use base demands times the global demand
multiplier; EPS then keeps these demands constant in time. Quality source patterns
use the same placeholder convention. Statistical first-pattern demand follows it
as well, including `[DEMANDS]` category overrides.

An explicitly named but undefined demand pattern blocks EPS, where its time
series is missing. It is advisory for steady-dependent operations, which use
base demand. `--target` exit status follows the selected mode, not the global
number of findings.

## Optional tank curves and calculation-specific time settings

In `[TANKS]`, `*` in the optional volume-curve field means no volume curve:
use cylindrical geometry. The validator and shared EPS parser both accept it;
a named but undefined curve remains an error. The placeholder is not counted as
a curve in the statistics.

Time-setting errors apply to EPS/quality, not steady hydraulics, calibration
snapshots, flushing snapshots or topology partitioning. With QUALITY NONE or an
absent quality mode, `QUALITY TIMESTEP 0:00` is inactive and yields only
`DATA.INACTIVE_QUALITY_TIMESTEP` information. It does not block hydraulic EPS or
future-configured quality eligibility. A future configuration enabling quality
must supply a positive quality timestep. With quality already enabled, a zero
quality timestep is a warning: the later quality configuration must supply a
positive timestep; hydraulic EPS eligibility remains independent of transport. Negative or malformed time values remain
errors within their applicable scope.

### Default patterns, unused curves and zero-demand islands

An absent default demand pattern from `[OPTIONS] PATTERN` uses a constant
multiplier of 1, including when a nonempty default ID is specified. This differs
from an explicit undefined pattern ID on a junction or DEMANDS record, which
remains `INPUT.PATTERN_REFERENCE` (an EPS-data error, not a steady blocker).

`INPUT.CURVE_ORDER` is an error for hydraulically referenced curves; for curves
with no hydraulic reference it is a warning. Energy-only curve defects must
still be reviewed before using energy calculations.

A physically source-free component without demands, injections or emitters
may be solved using one numerical head gauge per open component. The solver
emits `HYDRAULICS.UNREFERENCED_COMPONENT`; its hydraulic JSON node records carry
`head_defined: false`. Numeric heads/pressures on those nodes are arbitrary
reference values, not physical predictions. Nodes isolated by closed boundary
links also carry `head_defined: false` and emit `HYDRAULICS.ISOLATED_COMPONENT`.
The hydraulic solver refreshes isolation and closed-link regularization during
Newton iterations, including check valves that close dynamically. Reopened
connections restore `head_defined: true` when a reference head is reachable.
Repeated identical isolation warnings are suppressed within a solve. Warnings
can describe an intermediate state; `head_defined` describes the final state.
Regularized closed-link flows are artificial and do not establish water supply.
Static eligibility does not guarantee convergence. Linear factorization failure
or nonlinear nonconvergence remains a runtime error and must not be reported as
a successful hydraulic result.
