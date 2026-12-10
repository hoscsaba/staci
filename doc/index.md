# STACI documentation

Start with [installation and commands](../README.md) or
[developer/service integration](../README_DEV.md).

| Task | Guide and examples |
| --- | --- |
| Static validation and solver eligibility | [Validator and statistics](staci_validate.md) |
| Hydraulics, EPS, import/export, legacy CLI | [Usage reference](staci_usage.md) |
| Tracer, water age, chlorine | [JSON controls](quality_control.md), [runnable examples](../examples/quality/README.md) |
| Multispecies, biofilm, user equations and control validation | [Schema 4 guide](quality_general.md), [complete examples](../examples/quality/multispecies/README.md) |
| Tracer interpretation | [Tracer](tracer.md) |
| Residence time interpretation | [Water age](water_age.md) |
| Closed-valve example | [S24_V3 workflow](s24_v3_workflow.md) |
| DMA partitioning and boundary lists | [Splitter manual](staci_split_manual.md) |
| Flushing | [Reference](flushing.md), [worked example](../examples/flushing/README.md) |
| Calibration | [Quick start](calibration_quickstart.md), [reference](calibration.md) |
| JSON formats and path rules | [JSON inputs](json_inputs.md) |
| Warnings, failure and partial results | [Diagnostics](diagnostics.md) |
| Tests and release requirements | [Testing](testing.md), [EPANET comparison scope](epanet_reference.md) |

Latest compatibility and test evidence: [2026-12-09 update](epanet_compatibility_update.md).

The Markdown guides are maintained sources. Generate `doc/html/index.html`
with `doxygen doxygen.config` from the repository root. Dated convergence and
package-validation reports record the evidence at that date; they are not a
claim that every current mode has full EPANET equivalence. The legacy splitter
PDF is a historical snapshot; use its Markdown manual for current options.

A GUI fejlesztőinek: [Tracer / Residence time / Chlorine integráció](quality_gui_integration.md), hat futtatható JSON-mintával.

Release notes: [STACI 2.0.0](release_2_0_0.md).
