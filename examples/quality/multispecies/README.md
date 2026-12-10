# One INP + one control JSON

Run `bash run.sh` from any directory, or set `STACI_BIN` and
`STACI_QUALITY_VALIDATE_BIN` to installed executables. It validates each control
before running it. Results go to `output/<case_type>/`.

- `thesis-2-6.json`: four coupled water/biofilm species, illustrative parameters.
- `tracer.json`: one passive species, 100% reservoir marker.
- `water_age.json`: one species measured in seconds, source RHS 1.
- `chlorine.json`: one species in mg/L, bulk decay −1/day, no wall reaction.

The schema, numerical controls, exact equations, units and limitations are in
[the general quality guide](../../../doc/quality_general.md). The thesis example
is a runnable formulation, not a calibrated biological prediction.

All examples use the same schema-4 structure and automatic pipe-grid refinement.
Their empty `solver` objects intentionally select unit-specific accuracy defaults.
To compute direct equilibrium, set `mode` to `equilibrium` and `tmax_s` to zero;
retain the same species, equations and boundaries. Remove time-dependent boundary
histories for a stationary problem. `steady` means finite-time transport under
frozen hydraulics, not direct quality equilibrium. An intentional fixed-grid study
must set `solver.spatial_adaptation` to `false`.

Use `bash run.sh equilibrium` for the four matching `*-equilibrium.json` controls.
The model and boundary sections are identical to the EPS controls; only mode,
horizon and destination differ. `bash run.sh eps` retains the transient examples.
