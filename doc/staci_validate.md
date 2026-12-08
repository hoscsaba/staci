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
program creates `report.json` and `summary.txt`; existing reports at those paths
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

`--target` selects blocking compatibility findings, not the statistical content:

| Target | V1 scope |
| --- | --- |
| `all` (default) | Reports all profiles; blocks if any checked profile is blocked. |
| `hydraulics` | Shared steady hydraulic input compatibility, including a physical head reference per component. |
| `partition` | Shared topology-only input compatibility; no independent source required in each DMA. Does not check a requested partition count or optimization settings. |
| `flushing` | Existing flushing input inspector; outlet selection and scenario feasibility are not checked. |
| `eps` | Shared EPS configuration parser plus hydraulic compatibility. Parser warnings about ignored/altered input block the profile; runtime binding and scenario feasibility are not checked. |
| `quality` | Shared parser for the quality mode selected in the INP; `not_configured` when QUALITY is absent/NONE. Runtime transport binding and feasibility are not checked. |

`static_checks_passed` is deliberately not called `valid` or `solvable`. Profiles
become `blocked_by_input_errors` when general errors invalidate their data. The
flushing inspector currently returns the first blocking restriction; shared reader
and additional input findings are accumulated. An unsupported feature is distinct
from an invalid numeric record. Source-free components can be acceptable for
pure topology inspection but block hydraulic compatibility.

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
