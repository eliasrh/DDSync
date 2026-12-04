# DDSync

DDSync cleans differential travel times measured between pairs of earthquakes. It reads an event catalog and a HypoDD/GrowClust-style `dt.cc` file. For each station and phase, it removes outlying measurements and fits a relative arrival time (`theta`) to each event the remaining measurements can constrain. The difference between two fitted times gives their synchronized differential travel time.

## Repository guide

| Where to go | What you’ll find |
| --- | --- |
| [Julia manual](DDSyncJulia/README.md) | `DDSyncJulia/` contains the primary implementation for new workflows. Try the [quick start below](#quick-start), then customize the run with the [TOML settings template](DDSyncJulia/ddsync_config_template.toml). |
| [MATLAB manual](DDSync/README.md) | Run the MATLAB implementation, which is maintained for bug fixes. `DDSync/` also holds the [example measurements](DDSync/dt.cc) and [catalog](DDSync/catalog.txt) used by both versions. |
| [Documentation index](docs/README.md) | `docs/` contains the shared [guide to timing uncertainty](docs/uncertainty.md), instructions for using the results in GraphSplit, and [dated update and validation reports](docs/README.md#update-history). |

## Quick start

Use **Julia 1.10 or later** for this example. Julia’s standard libraries are sufficient. If you work in MATLAB, go directly to the [MATLAB quick start](DDSync/README.md#quick-start).

If you already have DDSync, open its top-level folder. Otherwise, [download and extract the repository ZIP](https://github.com/eliasrh/DDSync/archive/refs/heads/main.zip), or run these commands in a terminal with Git installed.

```sh
git clone https://github.com/eliasrh/DDSync.git
cd DDSync
```

From the repository root (the folder containing both `DDSyncJulia/` and `DDSync/`), choose an unused directory name (here `example-run`) so the results stay together.

```sh
mkdir example-run
cd example-run
julia ../DDSyncJulia/run_ddsync.jl ../DDSync/dt.cc ../DDSync/catalog.txt
```

In the new directory, open **`sync_metrics.txt`** and find the **OVERALL** section. With the default settings, the example keeps 608,205 of 608,577 observations. **`dt_sync.cc`** contains their synchronized times. The bundled input has already been synchronized, so expect small differences on this first run. To process your own data, start in a new run directory and replace the last two arguments with the paths to your measurements and catalog. See the [Julia input guide](DDSyncJulia/README.md#input-files) for the expected formats.

## Working with the results

| I want to… | Where to look |
| --- | --- |
| Read the synchronized times or find an event’s relative arrival time | `dt_sync.cc` contains the event pairs. The files in `theta/` give each event’s fitted time and reference event, grouped by station and phase. [Output file formats](DDSyncJulia/README.md#output-files) |
| Decide how much confidence to place in a theta value | Start with the uncertainty summary in `sync_metrics.txt`. The files in `thetastd/` give per-event uncertainties and identify which estimation method supplied each value. [How to read uncertainty diagnostics](docs/uncertainty.md#reading-per-event-quality-and-component-diagnostics) |
| Use theta files in GraphSplit | Keep each event with its reported reference. If Julia remapped your event IDs, use the generated `catalog_seq.txt` with the matching theta directories. MATLAB users prepare IDs `1:N` before running. [Julia ID mapping and GraphSplit](DDSyncJulia/README.md#event-ids-and-graphsplit) · [MATLAB inputs](DDSync/README.md#input-files) |
| Change pruning, weights, output precision or memory use | Both manuals list the options, defaults and examples. Julia also offers a lower-memory second pass for large catalogs. [Julia settings](DDSyncJulia/README.md#configuration-reference) · [MATLAB settings](DDSync/README.md#configuration-reference) |

## Tests

From the repository root, run the shared synthetic cases using either implementation. They exercise pruning, choice of reference event, uncertainty estimation and output weights. Julia also tests automatic event-ID mapping. [Synthetic data descriptions](test/fixtures/README.md)

```sh
julia --startup-file=no DDSyncJulia/test/runtests.jl
```

In the MATLAB Command Window, with the same repository root as the Current Folder, run:

```matlab
addpath('DDSync/test')
run_tests
```

## References and example data

- **DDSync method.** Elías Rafn Heimisson and Yifan Yu (2026), “DDSync: Graph-Based Denoising of Differential Travel-Time Observations with Applications to Pick Reconstruction and Path-Difference Tomography,” *Seismological Research Letters*. [Paper](https://doi.org/10.1785/0220260086) · [Software citation](CITATION.cff)
- **GraphSplit.** Elías Rafn Heimisson (2026), “GraphSplit: Sparse Double-Difference Earthquake Relocation From Synchronized Differential-Time Graphs,” *ESS Open Archive*. [Preprint](https://doi.org/10.22541/essoar.15009811/v1)
- **Spanish Springs example.** The bundled files derive from Trugman and Shearer (2017), “GrowClust: A hierarchical clustering algorithm for relative earthquake relocation, with application to the Spanish Springs and Sheldon, Nevada, earthquake sequences,” *Seismological Research Letters*, 88(2A), 379–391. The demonstration uses sequential event IDs and lightly filtered data. Compare the synchronized `dt.cc` with the original `xcordata.txt`. [GrowClust example data](https://github.com/dttrugman/GrowClust3D.jl/tree/master/examples/data/in)

## License

DDSync is available for non-commercial research, education and personal use. Commercial use requires a separate written license from the author (eliasrafn@hi.is). [Full license](LICENSE)

## Update history

On 4 December 2026 the three README files were reorganized around a first run. See the [update history and validation reports](docs/README.md#update-history) for earlier changes.
