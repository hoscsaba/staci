# Quality examples

From the repository root, after building STACI:

```sh
./build/staci --quality examples/quality/tracer-steady.json
./build/staci --quality examples/quality/tracer-eps.json
./build/staci --quality examples/quality/residence-steady.json
./build/staci --quality examples/quality/residence-eps.json
./build/staci --quality examples/quality/chlorine-steady.json
./build/staci --quality examples/quality/chlorine-eps.json
```

On Visual Studio builds use `build\Release\staci.exe`. All six controls use
`network.inp` beside them. Results go to separate `results/<case>-<mode>` folders
beside the JSON, regardless of the launch directory. Copy this directory into
a writable project directory before adapting the controls to your own network.

Tracer marks reservoir R1 continuously at 100%; choose an existing junction or
tank ID for a different origin. It is not a pulse. Residence time needs no
source. EPS examples use `tmax_s: 7200` and `dt_s: 60`; internal steps may be
smaller. Steady computes a direct balance at initial hydraulics.

Chlorine examples supply 1 mg/L at R1, zero initial concentration, bulk coefficient
-0.5/day and wall coefficient -0.001 m/day. Negative means decay, positive means
growth. Both coefficients are required; set zero to disable a contribution.
JSON overrides INP reaction coefficients; optional JSON sources replace INP sources.

Inspect `run.json`, `result-quality.jsonl`, CSVs and diagnostics. Quality metadata
and element statuses travel with results: tracer uses %, age seconds and chlorine
kg/m3 (multiply by 1000 for mg/L). Steady no-exchange tracer values are retained
initial values; unbounded ages are null/NaN. EPS may stop with partial results
at a tank limit when extending beyond the original hydraulic horizon.

See [the full schema and limitations](../../doc/quality_control.md) and
[the S24_V3 workflow](../../doc/s24_v3_workflow.md).
