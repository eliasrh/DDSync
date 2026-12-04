# DDSync documentation

For a first run, use the [Julia quick start](../DDSyncJulia/README.md#quick-start) or the [MATLAB quick start](../DDSync/README.md#quick-start). The [repository overview](../README.md) explains what DDSync reads and writes. This index points to the current instructions for each task and collects the history of changes to the method.

## User guides

| Task | Guide |
| --- | --- |
| Prepare measurements and an event catalog | [Julia input formats](../DDSyncJulia/README.md#input-files) · [MATLAB input formats and ID requirements](../DDSync/README.md#input-files) |
| Set pruning, weighting or export options | [Julia parameter reference](../DDSyncJulia/README.md#configuration-reference) · [MATLAB parameter reference](../DDSync/README.md#configuration-reference) |
| Read output columns or use theta in GraphSplit | [Julia outputs](../DDSyncJulia/README.md#output-files) · [MATLAB outputs](../DDSync/README.md#output-files) · [Match a catalog to GraphSplit event IDs in Julia](../DDSyncJulia/README.md#event-ids-and-graphsplit) or [MATLAB](../DDSync/README.md#event-ids) |
| Understand references, timing uncertainty and fallbacks | [Uncertainty guide](uncertainty.md) · [Interpret the percentages in the metrics report](uncertainty.md#read-the-percentages-first) · [Choose a probe budget](uncertainty.md#choosing-budgets-and-using-the-exports) |
| Run the regression tests or examine the test graphs | [Test commands](../README.md#tests) · [Shared synthetic datasets](../test/fixtures/README.md) |

## Update history

Each report describes the implementation and defaults at the time of that change. Use the [uncertainty guide](uncertainty.md) for the current decision rules.

| Date | Change |
| --- | --- |
| 4 December 2026 | The [repository overview](../README.md), [Julia manual](../DDSyncJulia/README.md) and [MATLAB manual](../DDSync/README.md) now lead with navigation and a quick start. |
| 19 November 2026 | [Cholesky timing uncertainties](updates/2026-11-19-cholesky-uncertainties.md) introduces an optional sampler and compares its accuracy and cost with Hutchinson. |
| 19 November 2026 | [Uncertainty reporting and probe defaults](updates/2026-11-19-uncertainty-reporting.md) explains the percentages in `sync_metrics.txt`, the 4,096-probe default maximum and the meaning of `min_sigma`. |
| 12 November 2026 | [Per-event uncertainty and selected exact repair](updates/2026-11-12-per-event-uncertainty.md) describes how DDSync retains converged estimates and tests fallbacks on large components. |
| 18 October 2026 | [Post-pruning references and uncertainty validation](updates/2026-10-18-pruning-uncertainty.md) documents the reference-event fix and synthetic checks. The November per-event policy supersedes the whole-component fallback described here. |
| 28 September 2026 | Julia gained automatic mapping of external integer event IDs. The [ID mapping guide](../DDSyncJulia/README.md#event-ids-and-graphsplit) explains the extra files and which catalog to use for relocation. |
