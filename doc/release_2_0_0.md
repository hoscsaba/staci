# STACI 2.0.0 release notes

## Quality framework

- One schema-4 control format and `staci_quality_validate` for tracer, water age,
  chlorine and arbitrary user-defined species, with shared equations and boundaries.
- `eps`: evolving hydraulic events and quality; `steady`: finite-time transport
  on frozen hydraulics; `equilibrium`: direct nonlinear stationary quality.
- Conservative finite-volume transport, pipe/component-local adaptive stepping,
  adaptive reaction integration, conservative pipe-grid refinement/coarsening,
  eligible internal pipe-chain contraction and reconstruction of original outputs.
- Adaptive spatial resolution defaults to **on**, even when other solver settings
  are present. Fixed-grid studies must explicitly set `spatial_adaptation: false`.
  Existing schema-3 controls retain their legacy algorithms and semantics.
- Per-species absolute accuracy defaults, residual and refinement diagnostics;
  unresolved grid limits are reported, not silently certified as converged.
- Wall species use biofilm volume, remain immobile and can exchange substrate
  conservatively with water. Reaction expressions and species count are user-defined.

## Native EPANET comparisons

Native EPANET 2.2 remains the independent reference for supported scalar transport:
TRACE, AGE and first-order chlorine. The expanded general-engine regression checks
transient arrival curves, changing demands, source closure/reopening, source mixing and completely mixed
tanks. Independent species advanced together are checked against separate native
runs. A single user-defined species must give identical results to the equivalent
named schema-4 case. First-order wall decay is compared with matching zero-
diffusivity/no-film-resistance assumptions. Native quality timestep refinement
is checked independently of the STACI comparison tolerance.

EPANET does not provide a direct quality-equilibrium solver. Direct STACI results
are compared with constant-hydraulic native EPS runs only after every reference
node is stationary throughout the last hour. No steady-state equivalence is
claimed for periodically forced or accumulating systems. General coupled nonlinear
biofilm chemistry and adaptive finite-volume resolution are verified by analytical,
conservation and grid-refinement tests, not by an unsupported EPANET comparison.
These checks establish numerical behaviour, not field validation or pathogen risk.

## Packaging and compatibility

Six installed programs: `staci`, `staci_validate`, `staci_quality_validate`,
`staci_flush`, `staci_calibrate`, `staci_split`. The optimizer programs require
pagmo2; all package runtime dependencies are described in `dist/README.md`.
CMake version and CLI banner share one version definition. Windows Release keeps
flux-ledger test assertions enabled. Zero molecular diffusivity is accepted,
matching EPANET's supported no-film-resistance option.

Before tagging: build, run the complete CTest suite, enforce the release gate,
and smoke-test all six staged executables. All three CI platforms must pass
before draft release assets are created. No binaries or local build folders
belong in the source commit.

## Verification record

The final local verification record is recorded in `doc/testing.md`; platform CI
results must be checked for the exact release commit. Local macOS success is not
a substitute for Linux and Windows CI.

Local verification on 2026-12-10: **123/123 tests passed**, zero skips, release
 gate passed including all 20 mandatory native comparisons and 47 expanded
 quality metrics. Detailed limits, peak-front caveats and the event-reporting
 convention difference are documented in `doc/testing.md`. This is not a claim
 of pointwise EPANET equality at concentration discontinuities.

The draft-release workflow uses the official
[download-artifact v8 raw-artifact support](https://github.com/actions/download-artifact)
with `skip-decompress: true`, preserving the already packaged tar/zip files.
