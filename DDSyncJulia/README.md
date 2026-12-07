# DDSync for Julia

[Use direct station picks together with waveform differential times](../docs/direct-picks.md)

This directory contains the primary DDSync implementation. Use the Julia command-line runner to turn an event catalog and pairwise differential travel times (`dt.cc`) into synchronized times, relative arrival times (`theta`) and their estimated uncertainties.

DDSync fits each station and phase separately. Within a connected group of events, `theta(i) - theta(j)` gives the synchronized time difference for a retained pair. Julia accepts external integer event IDs and maps them automatically when needed. [Repository overview](../README.md) · [MATLAB manual](../DDSync/README.md)

For direct arrival picks, the pick manifest can give every waveform component its own fitted timing offset. A pick on a waveform member stays in that component. A pick on an event with no waveform links at the station and phase can join the largest component. The guide specifies the membership table, anchor and rank checks. [Direct picks and component references](../docs/direct-picks.md#keeping-independent-waveform-components)

## Find what you need

| Task | Start here |
| --- | --- |
| Run the supplied data | [Quick start](#quick-start), [bundled differential times](../DDSync/dt.cc), [bundled catalog](../DDSync/catalog.txt) |
| Prepare your own inputs | [Input formats](#input-files), [event IDs and GraphSplit](#event-ids-and-graphsplit) |
| Understand a run | [Output files](#output-files), [uncertainty report](#sync_metricstxt), [shared uncertainty guide](../docs/uncertainty.md) |
| Choose settings | [TOML template](ddsync_config_template.toml), [configuration reference](#configuration-reference), [configuration examples](#common-configuration-examples) |
| Assess timing uncertainty | [Methods and quality](#uncertainty-methods-and-quality), [residual scale floors](#residual-scale-floors-min_scale-versus-min_sigma), [small-time precision](#precision-for-small-times) |
| Check or maintain the code | [Tests](#tests), [source and directory layout](#directory-layout), [MATLAB/Julia parity](#notes-on-matlabjulia-parity) |
| Read validation studies and update history | [Documentation index](../docs/README.md) |

## Quick start

Install **Julia 1.10 or later** and get a copy of the repository. DDSync uses only Julia standard libraries. [Download or clone DDSync](../README.md#quick-start)

Open a terminal in the **repository root**, the folder containing both `DDSyncJulia/` and `DDSync/`. Create a fresh output folder and run the bundled example:

```bash
mkdir julia-example-run
cd julia-example-run
cp ../DDSyncJulia/ddsync_config_template.toml ddsync_config.toml
julia ../DDSyncJulia/run_ddsync.jl ddsync_config.toml ../DDSync/dt.cc ../DDSync/catalog.txt
```

When the command finishes, `julia-example-run/` contains:

| Output | What to inspect |
| --- | --- |
| `dt_sync.cc` | Synchronized differential times and their output weights. |
| `theta/` | Relative arrival times and component reference IDs for each station and phase. |
| `thetastd/` | Standard deviations and per-event method labels in `std_quality_*.txt`. |
| `sync_metrics.txt` | Retained observation counts, uncertainty percentages and review advice. Start here when checking a run. |
| `ddsync_tmp/` | Temporary working files used during processing. |

For the bundled run, the **OVERALL** section of `sync_metrics.txt` should show 608,205 retained observations out of 608,577. The supplied [example data](../README.md#references-and-example-data) are already synchronized, so large changes are not expected. The command uses the copied configuration; edit that file for later runs. See [output formats](#output-files) before using the results in another program.

### Run your own data

Create a fresh sibling output folder for your own dataset. From the **repository root** (`cd ..` if you are still in `julia-example-run/`), reuse the configuration from the example:

```bash
mkdir my-data-run
cd my-data-run
cp ../julia-example-run/ddsync_config.toml ddsync_config.toml
julia ../DDSyncJulia/run_ddsync.jl ddsync_config.toml /absolute/path/to/dt.cc /absolute/path/to/catalog.txt
```

Replace the two `/absolute/path/to/...` arguments with your input paths before running the last command. Relative input paths also work; if both files are in `my-data-run/`, the arguments are simply `dt.cc catalog.txt`. You can copy the original [template](ddsync_config_template.toml) instead of reusing the example configuration.

The first `.toml` argument selects a configuration. If omitted, the runner automatically loads `ddsync_config.toml` from the current folder when present, otherwise it uses defaults. The following positional input paths override the `[io]` paths in the configuration. Omitted settings retain their defaults.

**All relative paths are resolved from the working directory, not the TOML file's directory.** Use a separate output folder for each run; matching output files are overwritten, and old group files are not automatically removed. The same runner can be called from any folder using its relative or absolute path.

Read [input requirements](#input-files) before substituting another dataset. If DDSync reports event-ID remapping, use the generated sequential catalog with theta/std files in GraphSplit; see [event IDs and GraphSplit](#event-ids-and-graphsplit).

## Requirements

- Julia 1.10 or later (tested in CI on 1.10 and the current stable release).
- Only Julia standard libraries are used.
- Unique decimal integer event IDs in the final catalog column. Large, non-sequential, zero and negative external IDs are supported through automatic mapping to positive internal IDs.
- At most 16,777,216 catalog events, the exact-integer limit of the single-precision temporary record format after mapping.

## Input files

### `dt.cc`

DDSync expects block-structured differential-time data:

```text
# i j 0.0
STA  dt  cc  PH
STA  dt  cc  PH
# i j 0.0
...
```

A header line starts with `#` and gives the event pair `i j`. The third header value is ignored. Each following station line supplies one measurement for that event pair.

| Field | Meaning |
| --- | --- |
| `STA` | Station code. It is treated as text. |
| `dt` | Observed differential travel time in seconds for the current event pair. |
| `cc` | Correlation coefficient or quality value. DDSync converts this to a base weight. |
| `PH` | Phase label, commonly `P` or `S`. |

DDSync groups measurements by `(STA, PH)`. For example, all `DYN P` rows are solved as one graph and all `DYN S` rows are solved as another graph.

Both event IDs in each pair header must occur in the catalog. DDSync checks
this while reading the file and stops with the line number if an ID is
missing. A pair cannot refer to the same event twice.

### `catalog.txt`

DDSync reads the ID in the last whitespace-separated column of each catalog
row. The remaining columns are not used for synchronization. Blank lines and
comment lines beginning with `#`, `%`, `*` or `!` are accepted. IDs must be
decimal integer tokens: `123456789012345678901234567890` is valid, while
`1.23e29` and `123.0` are not. Leading zeros and a leading `+` are accepted,
but do not distinguish IDs: `0012` and `12` identify the same event and cannot
both appear in the catalog.

### Event IDs and GraphSplit

If the catalog contains exactly the IDs `1:N`, DDSync preserves them, even
when the rows are in another order. Otherwise, it assigns `1:N` in catalog
row order before processing any differential times. Original IDs are held
as exact decimal text; only the small internal indices enter the numerical
calculation. This avoids arrays sized by the largest external ID and avoids
rounding large IDs in the temporary files. The input catalog and `dt.cc`
are not modified.

When mapping is needed, the terminal notice and `sync_metrics.txt` identify
the new files. With default output paths, they are:

| File | Event IDs and purpose |
| --- | --- |
| `dt_sync.cc` | Original IDs, for use with the original catalog in other programs. |
| `dt_sync_seq.cc` | The same synchronized measurements and weights with sequential IDs. |
| `catalog_seq.txt` | Original catalog rows with only the final ID column replaced by `1:N`. |
| `event_id_map.csv` | `original_id,sequential_id`, preserving the correspondence exactly. |
| `theta/` and `thetastd/` | Sequential IDs for both events and their reference events. |

These companion files are placed beside `io.out_dt_sync`. Its filename gains
`_seq` before the extension: for example, `results/cleaned.cc` produces
`results/cleaned_seq.cc`, `results/catalog_seq.txt`, and
`results/event_id_map.csv`. The configured theta and metrics paths are
unchanged. With `output.write_dt_sync = false`, neither synchronized
differential-time file is written, but the sequential catalog and ID map
are still provided. Use separate output directories for separate datasets;
files from an older run are not a substitute for the current run's mapping.

For GraphSplit, point `io.catalog_file` to **`catalog_seq.txt` whenever DDSync
reports remapping**, and supply the matching `theta/` and `thetastd/`
directories. GraphSplit reads the potentials directly and does not need
either differential-time output. If no mapping was needed, continue using
the original catalog. Keep `event_id_map.csv` with the relocation results
to recover the original external IDs. Read its original-ID column as text
or exact integers, rather than spreadsheet floating-point numbers.

Reordering catalog rows is safe when each ID stays attached to its event.
Renumbering IDs after synchronization is not safe: the catalog, theta IDs,
reference IDs and any uncertainty files must use the same correspondence.
Similarly, settings that identify a pinned or fixed event in GraphSplit
must use the sequential ID when a mapping was made.

The mapping is streamed into DDSync's existing passes through `dt.cc`; it
does not load the complete differential-time file or create another copy of
the unsynchronized input. Additional indexing memory grows with catalog
size, not the number of observations or the magnitude of the external IDs.
Starting with `1:N` remains convenient because it avoids the extra output
files. No TOML changes are needed to enable automatic mapping.

---

## Output files

### `dt_sync.cc`

This is a HypoDD-style differential-time file with synchronized `dt` values. For each kept measurement between events `i` and `j`, DDSync writes:

```text
STA  theta(i)-theta(j)  weight  PH
```

The third column is controlled by `output.weight_mode`. Pair headers retain
the original input IDs, including when DDSync uses sequential IDs internally.

Pruned edges are omitted by default. If `output.write_pruned_edges = true`, DDSync keeps the original station line but writes its weight as `0`.

### `theta/theta_<STA>_<PH>.txt`

Each file has three columns:

```text
EventID  theta  refEventID
```

`theta` is a relative arrival-time value in seconds. After pruning, DDSync rebuilds the connected components and selects the event with the highest surviving degree in each component as its reference (ties use the smallest event ID). It refits each component independently and writes that reference in `refEventID`. The reference has `theta = 0`.

Both the minimum-edge gate and the requirement for at least one cycle are checked again after pruning. Isolated events and rejected fragments have `NaN` theta, reference and uncertainty, with degree zero. Their observations are omitted, or written with zero weight when diagnostic pruned output is enabled.

**Compare or subtract theta values only when they belong to the same station, phase and finite `refEventID`.** Different references identify independently floating components. A theta star must connect only an event and its own reference. For a common anchor across stations/channels, check that the target and anchor share a reference in each file before subtracting. Theta is not an absolute pick time.

Each file has one row per catalog event, with internal IDs `1:N`. If mapping
was needed, both `EventID` and `refEventID` refer to `catalog_seq.txt`.

### `thetastd/std_theta_<STA>_<PH>.txt`

The base file has four columns:

```text
EventID  std_theta  refEventID  degree
```

Optional columns may be added:

```text
EventID  std_theta  refEventID  degree  thetaWeight  nodeWeight
```

`std_theta` is a converged or explicitly labeled unconverged Hutchinson or Cholesky estimate, an exact inverse-diagonal calculation, an explicitly requested graph bound, a fast pseudo standard deviation, or explicitly disabled (`NaN`) uncertainty, depending on `std.mode` and fallback behavior. `degree` is the number of kept incident edges in the final graph. `thetaWeight` is a practical inverse-uncertainty weight derived from `std_theta`. `nodeWeight` is an optional diagnostic node-weight summary used by `pseudo_weight` mode.

### `sync_metrics.txt`

A readable report with aligned, whitespace-separated station-phase columns. The report gives uncertainty counts and percentages, observation statistics, and group-level uncertainty summaries. Component details are collected separately at the end; they no longer interrupt the observation rows. The terminal also prints the final uncertainty summary, including successful Hutchinson estimates.

```text
group    n_edges  n_kept  pruned_pct  robust_p50  robust_p05  robust_p95  frac_robust_lt_0p99  sigma_hat
```

`group` is the station-phase key, `n_edges` is the number of input measurements, and `n_kept` is the number retained after component gating and pruning. The report counts **exact**, **converged** and **kept unconverged** entries for each sampler, and **fallback/proxy**. Exact is counted once. Exact includes selected exact repairs; fallback includes explicitly selected degree/weight proxies or graph bounds. Counts and percentages describe supported non-reference std entries across station-phase files, not unique catalog events. Gauge references, rejected/isolated rows and deliberately disabled uncertainty are excluded; disabled entries are counted separately. Percentages are `N/A` if there are no assessed entries.

The **requires-review share** includes both samplers’ kept unconverged estimates plus fallback. DDSync flags a run or an individual station-phase group when this share reaches 10%. If many Hutch estimates miss the sampling target, try Cholesky before increasing the number of probes. In automatic mode, set `auto_probe = "cholesky"`. For explicit Hutch mode, change `mode` to `"cholesky"`. For fallback entries, inspect the component reason.

All scale values are in seconds. After the final fit, DDSync compares each retained measured differential travel time with `theta_i - theta_j`. Component `sigma_hat` measures the scatter of these mismatches within one connected group at one station and phase; DDSync uses it to estimate noise in the pairwise measurements.

`sigma_std` is the scale actually used in uncertainty formulas after the optional `min_sigma` floor: normally `max(sigma_hat, min_sigma)` when the floor is enabled, otherwise `sigma_hat`. The `sigma` in the degree-proxy formula means **`sigma_std`**, not a separate noise estimate. Neither scale is a particular event's std or the Monte Carlo sampling error.

The group-table `sigma_hat` is the median of raw final component scales; each component uses its own scale. `pseudo_weight` does not use either scale.

Component records begin with `# std_component` and continue on subsequent comment lines. They include successful methods as well as failures, both scale values, probes, the pre-repair diagnostic and method counts. `method=hybrid` means events used different methods. Use `std_quality_*.txt` to identify individual entries. Parsers should split the observation table on whitespace, and should not assume all component fields are on one line. See the [diagnostic field guide](../docs/uncertainty.md#reading-per-event-quality-and-component-diagnostics).


---

## Precision for small times

Choose the text precision for the timing scale in your dataset. Theta and std values have separate formatting controls:

```toml
[output]
theta_decimals = 9       # theta files, seconds
thetastd_decimals = 9    # std_theta files, seconds
```

These are digits after the decimal point. With seconds as the unit, 6 decimals is 1 microsecond, 9 decimals is 1 nanosecond, and 12 decimals is 1 picosecond. Increase these values for field-lab, acoustic, or other small-time experiments where very small differential times matter.

These settings affect only the `theta` and `std_theta` value columns. The synchronized `dt` column in `dt_sync.cc` is controlled by `output.dt_decimals`, and the weight column in `dt_sync.cc` is controlled by `output.dt_weight_decimals`.

Set both values to `6` if you need the older text-file formatting. More printed digits do not increase numerical accuracy: temporary observations and pass-2 theta/std storage currently use Float32/single precision. A value printed to nanoseconds is not evidence of nanosecond accuracy.

---

## Uncertainty methods and quality

The default `auto` mode uses exact calculation directly for at most 2048 unpinned events. Larger components use up to 4096 probes, retain converged entries, and repair up to 128 failing entries exactly. Remaining estimates are individually retained with a quality label or given degree fallback. Read the review percentages in `sync_metrics.txt`; finite output alone does not establish reliable or calibrated uncertainty.

Hutchinson is the default sampler. For timing uncertainty, `auto_probe = "cholesky"` enables squared random draws with a shared timing shift calculated exactly. If many Hutch estimates miss the sampling target, try this option before increasing the probe budget. See the [Cholesky settings, example, report labels and large-system limits](../docs/updates/2026-11-19-cholesky-uncertainties.md), the [shared uncertainty guide](../docs/uncertainty.md), and the [`[std]` field reference](#std-fields).

For fast exploratory weighting, `mode = "pseudo_degree"` is available. It uses a degree proxy, not a calibrated or conservative statistical uncertainty; see the [practical-weight example](#use-fast-practical-standard-deviations).

## Residual scale floors: `min_scale` versus `min_sigma`

For each retained pair, the fitted theta values predict a differential travel time `theta_i - theta_j`. The difference between this prediction and the measured differential travel time is the **residual**. DDSync measures the scatter of these residuals separately for each connected group at one station and phase. It uses that scatter as an estimate of noise in the pairwise measurements.

The two settings below impose a minimum on the scatter used for different purposes.

### `robust.min_scale`

This protects pruning and IRLS. During outlier detection and Huber reweighting, DDSync divides residuals by a robust scale estimate. If the residuals are exactly zero or nearly zero, the scale can become zero and the division becomes unstable. `robust.min_scale` prevents that. It can affect which edges are pruned and how robust weights are computed.

### `std.min_sigma` and `std.apply_min_sigma`

`min_sigma = 5e-4` means: **when calculating theta uncertainties, assume at least 0.5 ms scatter in the mismatches between measured and fitted differential travel times.** DDSync combines that assumed scatter with the number, weights and arrangement of observations (or just the degree for `pseudo_degree`) to calculate `std_theta`. It applies the same minimum for exact, Hutchinson, Cholesky, graph-bound and degree-proxy calculations.

**This is not a minimum theta uncertainty.** Combining observations can give exported `std_theta` values smaller than `min_sigma`.

```toml
[std]
min_sigma = 5e-4
apply_min_sigma = true
```

When `std.apply_min_sigma = true`, DDSync uses at least `std.min_sigma` for this mismatch scatter before computing exported `std_theta`. When `std.apply_min_sigma = false` or `std.min_sigma = 0`, this minimum assumed mismatch scatter is disabled.

Example: suppose the measured scatter of the final travel-time mismatches is `1e-5` seconds and `std.min_sigma = 5e-4`.

- With `std.apply_min_sigma = true`, the mismatch scatter used in the formula is `5e-4` seconds. With `pseudo_degree` and degree 100, the resulting `std_theta` is `5e-5` seconds, below `min_sigma`.
- With `std.apply_min_sigma = false`, the mismatch scatter used in the formula is `1e-5` seconds. With degree 100, the resulting degree-proxy `std_theta` is `1e-6` seconds.

`min_sigma` does not floor every row in `std_theta_*.txt`. It sets a minimum assumed scatter in the travel-time mismatches before converting that scatter into theta uncertainties. The final row values can be smaller or larger, and the pinned reference event remains `0`.

`pseudo_weight` mode does not use `sigma_hat`, so `min_sigma` does not affect `pseudo_weight` standard deviations.

---

## Configuration reference

All defaults come from `DDSync.config_default()`. You usually override them in `ddsync_config.toml`.

### `[io]` fields

| Field | Default | Plain-language meaning |
| --- | ---: | --- |
| `infile_dt` | `"dt.cc"` | Input differential-time file. |
| `catalog_file` | `"catalog.txt"` | Catalog defining the complete event-ID set; the ID must be in the last column. |
| `out_dt_sync` | `"dt_sync.cc"` | Output synchronized differential-time file. |
| `metrics_file` | `"sync_metrics.txt"` | Output metrics summary. |
| `tmpdir` | `"ddsync_tmp"` | Scratch directory for per-group spool files and edge-decision files. Put this on fast local storage for large jobs. |
| `thetadir` | `"theta"` | Directory for `theta_<STA>_<PH>.txt`. |
| `thetastd_dir` | `"thetastd"` | Directory for `std_theta_<STA>_<PH>.txt`. |

### `[weights]` fields

| Field | Default | Plain-language meaning |
| --- | ---: | --- |
| `base_mode` | `"cc"` | How to turn the input `cc` value into the starting edge weight. Use `"cc"`, `"cc2"`, or `"ones"`. |

Examples:

```toml
[weights]
base_mode = "cc2"
```

DDSync never keeps edges whose base weight is non-positive.

### `[robust]` fields

| Field | Default | Plain-language meaning |
| --- | ---: | --- |
| `K_SIGMA` | `20.0` | Prune an edge when its residual is larger than this many robust scale units. Smaller values prune more aggressively. |
| `MIN_EDGES` | `30` | Minimum number of positive-weight edges required both before and after pruning for each component. DDSync also requires at least one loop, meaning more measurements than a bare tree. |
| `min_scale` | `5e-4` | Scale floor used only inside pruning and IRLS to avoid divide-by-zero behavior. |

A practical interpretation: `MIN_EDGES` prevents tiny isolated families from producing overconfident `theta` values. `K_SIGMA` controls how far a measurement can disagree with the internally consistent solution before it is removed.

### `[irls]` fields

| Field | Default | Plain-language meaning |
| --- | ---: | --- |
| `iters` | `10` | Maximum Huber IRLS iterations after initial pruning. Set to `0` to disable robust reweighting. |
| `C_HUBER` | `1.345` | Huber tuning constant. Smaller values downweight moderate residuals more strongly. |
| `rel_tol` | `1e-3` | Stop IRLS early when the objective changes by less than this relative amount. |

### `[numeric]` fields

| Field | Default | Plain-language meaning |
| --- | ---: | --- |
| `RIDGE_EPS` | `1e-10` | Small diagonal ridge added to the reduced Laplacian solve for numerical stability. Increase only if solves are unstable; too large a value can slightly bias `theta`. |

### `[output]` fields

| Field | Default | Plain-language meaning |
| --- | ---: | --- |
| `write_dt_sync` | `true` | Write `dt_sync.cc`. Set false if you only need `theta`, `std_theta`, and metrics. |
| `weight_mode` | `"thetaStd"` | Weight written in the third column of `dt_sync.cc`: `"base"`, `"robust"`, `"combined"`, or `"thetaStd"`. |
| `dt_decimals` | `5` | Digits after the decimal for synchronized `dt` values in `dt_sync.cc`. |
| `dt_weight_decimals` | `4` | Digits after the decimal for the `dt_sync.cc` weight column. |
| `theta_decimals` | `9` | Digits after the decimal for `theta` values in `theta_*.txt`. |
| `thetastd_decimals` | `9` | Digits after the decimal for `std_theta` values in `std_theta_*.txt`. |
| `station_field_width` | `8` | Width used to align the station field in `dt_sync.cc`. |
| `dt_field_width` | `10` | Width used to align the `dt` field in `dt_sync.cc`. |
| `weight_field_width` | `8` | Width used to align the weight field in `dt_sync.cc`. |
| `write_pruned_edges` | `false` | If false, pruned station lines are omitted. If true, they are written with weight `0`. |
| `thetastd_scale_mode` | `"fixed"` | For `weight_mode="thetaStd"`: use `"fixed"` scale or compute a global `"median"` scale from kept observations. |
| `thetastd_scale_fixed` | `500.0` | Fixed divisor for thetaStd weights. Example: if `std_dt=0.002 s`, then `(1/std_dt)/500 = 1`. |
| `thetastd_weight_cap` | `1.0` | Maximum written thetaStd-derived weight. Use `Inf` in Julia config code, or a very large TOML value, to effectively disable the cap. |

`weight_mode` options:

| Mode | Written weight |
| --- | --- |
| `"base"` | Base weight from `cc`. |
| `"robust"` | Huber robust weight only. |
| `"combined"` | Base weight times robust weight. |
| `"thetaStd"` | Inverse uncertainty proxy for `theta(i)-theta(j)`, scaled and capped; unavailable uncertainty gets weight zero. |

For `thetaStd`, DDSync uses `sqrt(std_theta_i^2 + std_theta_j^2)` and ignores covariance. With valid inverse-Laplacian uncertainties this overestimates pair uncertainty when covariance is positive. The pseudo modes do not provide that guarantee. Unavailable uncertainty produces weight zero and is excluded from median scaling. If you disable std export, choose `base`, `robust`, or `combined` output weights instead of `thetaStd`.

### `[std]` fields

| Field | Default | Plain-language meaning |
| --- | ---: | --- |
| `export` | `true` | Write `std_theta_*.txt` and per-event `std_quality_*.txt` in the std directory. |
| `mode` | `"auto"` | Exact up to the size cap, otherwise use the sampler selected by `auto_probe` with per-event exact repair. Explicit `hutch`, `cholesky`, `exact`, `graph_bound`, `pseudo_degree`, `pseudo_weight`, and `none` remain available. |
| `fallback` | `"pseudo_degree"` | Only entries still unusable after repair/retention use fallback. Options: `pseudo_degree`, `pseudo_weight`, `exact`, `graph_bound`. Legacy `nan`/`none` aliases now use degree fallback. |
| `auto_probe` | `"hutch"` | Sampler for larger groups in automatic mode. Choose `cholesky` for squared draws with the shared timing shift handled directly. |
| `exact_max_nred` | `2048` | Full exact size cap in unpinned events. `auto` uses `auto_probe` above it; explicit exact mode above it uses fallback. |
| `repair_max_nodes` | `128` | Maximum selected full-system exact corrections after sampling, reusing the factorization. Applies independently of component size. |
| `unconverged` | `"keep"` | Retain unrepaired positive estimates with enough samples and relative MC SE below 1, labeled `hutch_unconverged` or `cholesky_unconverged`. Use `fallback` to replace all failing entries instead. |
| `min_sigma` | `5e-4` | Minimum assumed scatter of measured differential travel times around fitted `theta_i - theta_j`, in seconds, when calculating uncertainty. **Not a minimum `std_theta`; exported values can be smaller.** |
| `apply_min_sigma` | `true` | Switch for `min_sigma`. Set false, or set `min_sigma` to `0`, to disable this minimum assumed mismatch scatter. These options do not floor final theta uncertainties. |
| `pseudo_weight_source` | `"combined"` | Edge weight source for `pseudo_weight` and `nodeWeight`: `"combined"`, `"robust"`, or `"base"`. |
| `pseudo_weight_eps` | `1e-6` | Minimum node weight before inverting in `pseudo_weight` mode. Prevents division by zero. |
| `thetastd_write_weightcol` | `true` | Add the practical `thetaWeight` column to `std_theta_*.txt`. |
| `thetastd_write_alt_node_weightcol` | `false` | Add `nodeWeight` to `std_theta_*.txt`. If `thetastd_write_weightcol` is also true, this is the sixth column; otherwise it is the fifth. |
| `probes` | `4096` | Maximum sampling budget. Stops early if every node passes the diagnostic. Set `0` to use fallback directly. |
| `min_probes` | `128` | Minimum samples before accepting convergence (at least 2). A smaller budget permits exact repair or fallback, but no accepted/retained stochastic values. |
| `rel_tol` | `0.10` | Maximum empirical standard error divided by estimated diagonal, tested independently for each unpinned node. This is not a guaranteed relative error bound. |
| `probe_dist` | `"rademacher"` | Random probe distribution: `"rademacher"` (`+1/-1`) or `"gaussian"`. |
| `batch` | `128` | Number of probes solved at once. Larger can be faster but uses more memory. |
| `report_every_batch` | `10` | Print progress every this many batches. Set `0` to silence batch progress. |
| `max_nred` | `40000` | Skip sampling if the reduced system is larger than this many unknowns; use fallback instead. |
| `min_diag_rel` | `1e-12` | Deprecated and ignored. Invalid variance estimates trigger fallback; they are never clipped to a positive floor. |

Mode meanings:

| Mode | Meaning |
| --- | --- |
| `"auto"` | Exact directly for small components, otherwise the configured sampler and per-event repair. |
| `"cholesky"` | Sample all eligible groups with squared draws. Normally check at 256 draws and double only if needed. |
| `"hutch"` | Sample even small components. Preserve converged entries, repair selected failures, and retain or replace only remaining failing entries. |
| `"exact"` | Unit-vector solves up to the full exact cap; no sampling noise. Beyond that limit use configured fallback (degree by default). |
| `"graph_bound"` | Explicit, potentially very loose upper bound from tree path resistances. Never selected automatically by the defaults. |
| `"pseudo_degree"` | Fast proxy: `std_theta ~= sigma_std/sqrt(degree)`. A weighting proxy, not a calibrated or conservative uncertainty. |
| `"pseudo_weight"` | Fast proxy based on incident edge weights, scaled by `thetastd_scale_fixed`. Ignores `min_sigma`. |
| `"none"` | Do not compute finite standard deviations. If `std.export` is true, files are still written with `NaN` for non-reference events and `0` for each reference. |

Each std file has a `std_quality_STA_PH.txt` companion listing supported event ID, reference ID, method and pre-repair relative MC standard error. Join by event ID; rows need not be globally sorted. Global and group metrics give counts and percentages for converged, exact, retained unconverged and fallback entries; detailed component records follow at the end. Existing numeric theta/std columns are unchanged. See the [shared uncertainty guide](../docs/uncertainty.md) for interpretation and the [documentation index](../docs/README.md) for validation studies and update history.

Hutchinson sampling error usually decreases like `1/sqrt(probes)`, with strong graph dependence. See the [shared uncertainty guide](../docs/uncertainty.md) for choosing a budget, checking convergence, and interpreting fallback.

### `[runtime]` fields

| Field | Default | Plain-language meaning |
| --- | ---: | --- |
| `prog_every_lines` | `2000000` | Print progress every this many input lines while streaming. |
| `print_new_groups` | `false` | Print a message whenever a new station-phase group is first seen. Useful for debugging input parsing. |
| `store_dense_group_arrays` | `false` | If true, store per-group theta/std arrays as dense vectors with one entry per catalog event. This is faster but can use more memory. If false, use dictionaries keyed by event ID. |
| `decision_chunk_records` | `200000` | Number of edge-decision records read per chunk during pass 2. Larger chunks can reduce I/O overhead but use more memory. |
| `median_scale_cap` | `2000000` | Maximum number of kept observations sampled when computing the global median thetaStd scale. |

---

## Common configuration examples

### Use Cholesky sampling for larger components

```toml
[std]
mode = "auto"
auto_probe = "cholesky"
```

Small components still use exact calculation. To sample eligible small components as well, set `mode = "cholesky"`. Changing `auto_probe` has no effect when `mode` explicitly selects `hutch`, `cholesky` or another method. See the [method discussion](#uncertainty-methods-and-quality) for when this option is useful.

### Preserve microsecond or sub-microsecond values

```toml
[output]
theta_decimals = 12
thetastd_decimals = 12
dt_decimals = 9  # also increase dt_sync precision if needed
```

### Use the measured mismatch scatter without a minimum

```toml
[std]
apply_min_sigma = false
# or
min_sigma = 0
```

This does not change `robust.min_scale`, so pruning and IRLS remain protected from zero residual scales.

### Use fast practical standard deviations

```toml
[std]
mode = "pseudo_degree"
fallback = "pseudo_degree"
```

### Keep pruned lines for diagnostics

```toml
[output]
write_pruned_edges = true
```

Pruned station lines are then written with weight `0` instead of being omitted.

---

## Notes on MATLAB/Julia parity

The numerical formats remain compatible, but automatic ID mapping is specific to Julia. Compare runs using the same compact event IDs in both implementations. Small floating-point differences can occur because MATLAB and Julia use different sparse linear algebra libraries and random-number streams, especially for Hutchinson standard deviations. For deterministic comparisons, use the same precision settings and `std.mode = "exact"` on components within the exact size limit.

## Directory layout

- [src/DDSync.jl](src/DDSync.jl) — maintained Julia implementation and configuration defaults.
- [run_ddsync.jl](run_ddsync.jl) — command-line runner with optional TOML configuration.
- [ddsync_config_template.toml](ddsync_config_template.toml) — editable configuration template.
- [test/](test/) — regression tests and separate synthetic studies.
- `theta/` and `thetastd/` — output directories created at runtime in the working directory unless configured otherwise.
- `ddsync_tmp/` — default scratch directory for per-group spool files and edge-decision files.

## Tests

Run the regression tests from this directory with `julia test/runtests.jl`.
They exercise large and gapped IDs, unchanged sequential inputs, original
and sequential outputs, dense and dictionary storage, uncertainty weights,
and invalid-input protection. They also test post-pruning references, isolated and tree fragments, adaptive estimates against an independent dense-inverse oracle, per-event retention and exact repair, explicit graph bounds, degree fallback and median scaling. Run `julia test/large_uncertainty_study.jl` for the new large-component comparison, or `julia test/probe_study.jl` for the earlier sampling-only study.

For the optional downstream check, run `julia test/graphsplit_integration.jl /path/to/GraphSplit.jl`. It reads forced-failure exports through GraphSplit and checks finite reference constraints and graph rank.
