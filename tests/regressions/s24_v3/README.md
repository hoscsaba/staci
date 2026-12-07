# S24_V3 release regression

Unmodified S24_V3 input from the 2026-12-07 diagnostic case (original filename
`97a40bbf6ac2-model.inp`). SHA256:
`c638392cfaef3ecd118b65f269a3b633d9d55fabd1b72f200b9394e874b2d646`.
Preserve its original bytes and closed statuses; do not repair the fixture to pass tests.

TCV 470690 is closed between 470690A and the zero-demand terminal 470690B.
The terminal has no hydraulic supply or uniquely determined pressure.
Pipe 506524 is also closed. The physical graph contains 714 nodes and 731 links.

The mandatory CTest cases s24_v3_flushing and s24_v3_partition exercise the
production executables. Flushing covers three supplied nodes, one emitter at a
time, residuals, closed-pipe flow, shared isolation warning, preserved full-network exports,
negative pressure and rejection of the isolated hydrant. Partitioning covers all
714 nodes, connected physical communities and repeatability with seed 12345,
using the original 3-community, 20-population, 50-generation settings.
Topology-only partitioning retains closed links and does not imply water supply.

The generic tests/run_tests.py network sweep excludes this dedicated fixture:
it assumes each input has a valid full-network hydraulic solution. Use CTest for
the release gate; CI rejects missing, skipped or failed S24_V3 tests before packaging.

Partitioning also runs with `cut_mode=valves_only`, verifies connected communities
and checks every pipe/pump remains within a single community.

The mandatory `s24_v3_hydraulics` case also runs the unchanged input through the
STACI steady solver. It requires convergence, finite heads, a closed zero-flow
470690 valve and the standard isolation warning identifying 470690B.

Flushing now retains the entire original network in the solver and uses the same
regularization as hydraulics/calibration. `s24_v3_calibration` is a synthetic-target
execution smoke test; it checks successful completion and the common isolation warning.
