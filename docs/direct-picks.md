# Direct station picks in DDSyncJulia

Use direct arrivals with measured XC differential times when some earthquakes have few or no reliable waveform pairs. The station and seismic phase must refer to the same arrival definition throughout the group. The Julia runner accepts both inputs in one fit. With the pick manifest omitted it follows the original XC workflow.

## Input and timing convention

Set `[picks]` in the DDSync TOML.

```toml
[picks]
manifest = "picks/groups.toml"
```

Each manifest entry names one station-phase table. The table path is relative to the manifest. The optional SHA-256 checks its bytes. Times and uncertainties are in seconds. Both example uncertainties below illustrate the format and require calibration for the actual data.

```toml
time_basis = "arrival_epoch_s"
[[groups]]
station = "STA"
phase = "P"
file = "STA_P.txt"
xc_scale_s = 0.002
```

```text
# original_event_id   picked_arrival_unix_utc_s   one_pick_sigma_s
701                   1609459204.500              0.035
805                   1609459235.250              0.060
```

Supply each event ID once per station and phase. DDSync matches the original ID and subtracts the origin in that event's input catalog row. For an archive reporting time after its own origin, first reconstruct the UTC arrival using the archive origin. To supply travel times already expressed relative to exactly the input origins, set `time_basis = "travel_time_s"`. For two events the implied differential is `(arrival_i - origin_i) - (arrival_j - origin_j)`, with the same sign as `theta_i - theta_j`. The existing waveform `dt.cc` remains a separate input. Including another set of differences computed from the same picks would count the timing evidence twice.

## How many observations do the picks add?

For each station and phase, DDSync fits one residual per real pick, `theta_i - b - (arrival_i - origin_i)`, with one freely fitted common datum `b`. Eliminating that datum from the unregularized least-squares equations gives the precision matrix `diag(w) - w*w'/sum(w)`. With N distinct retained picks it has rank N−1. Centering the travel times changes only the arbitrary datum. A single pick on its own supplies no differential constraint. No synthetic event appears in the catalogs, no all-pairs file is generated, and the waveform export contains only original XC edges. Each retained pick contributes one to its real event's station-phase degree. The real reference event has zero relative time and zero formal standard deviation by the gauge choice.

A group made entirely of picks can be fitted when it meets the configured observation-count minimum and has externally calibrated pick errors. Its internal residuals cannot estimate the pick noise. In a mixed group, the known pick errors also allow a tree of timing measurements. XC-only components use the original cycle and minimum-edge rules. A pick-only event at a station-phase has degree one. Downstream cuts on station-phase degree can therefore remove it in a second relocation pass.

## Precision and checking the result

`xc_scale_s` is the timing-error scale at unit XC weight. A pick with standard deviation `sigma_s` receives relative precision `(xc_scale_s/sigma_s)^2`. A correlation acceptance threshold or an analyst quality code does not specify a timing variance. The pick residuals are scaled to the XC timing units before the existing pruning and Huber tests. The covariance uses at least the declared XC scale in a mixed group. A larger measured waveform scatter can increase the reported uncertainty. Degree-based fallback estimates remain proxies; a weak pick cannot receive an uncertainty below the conditional bound from its incident precision merely because a fallback counted it once.

One calibration uses real events with both picks and reliable XC times. Compare pick-derived and measured differences at the same station and phase. For disjoint event pairs of comparable pick quality, two independent equal-variance picks contribute twice the one-pick variance. Estimate the scatter robustly, examine bias, tails, station, epoch and magnitude effects, and check the predicted differences on separate events. XC uncertainty adds to the observed discrepancy. Clipping, phase misidentification, event-origin errors and correlated analyst or waveform errors can violate the independence model. Agreement on repeated events measures timing consistency; validating depths needs independent information.

In `sync_metrics.txt`, `direct_picks` lines report submitted and retained picks, the maximum rank of their differential information and the reference XC scale by station and phase. XC counts refer to waveform observations. Node-method counts and exported standard deviations refer to real events. The factorization and its numerical diagnostics also include the fitted datum. The worker queue fingerprints the normalized pick data, its reference scale, the catalog and solver source before reusing a checkpoint.
