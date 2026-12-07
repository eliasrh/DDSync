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

## Keeping independent waveform components

Set `datum_scope = "waveform_component"` at the top of the **pick manifest** to keep each waveform component’s time reference independent. List its members before introducing picks, including events with a single waveform link. This is the mode used for the component-scoped SCSN run.

```toml
time_basis = "travel_time_s"
datum_scope = "waveform_component"

[[groups]]
station = "STA"
phase = "P"
file = "STA_P.picks.txt"
xc_scale_s = 0.002
component_file = "STA_P.components.txt"
component_sha256 = "<SHA-256 of STA_P.components.txt>"
largest_xc_reference = "701"
```

The membership table has two integer columns, both in original catalog IDs. For example, two waveform components can be recorded as follows.

```text
# event    component_reference
701        701
702        701
703        701
805        805
806        805
```

With this table, a pick on 806 stays with 805 even if 806 has only one waveform link. A pick on 919, which has no waveform observations at STA P, goes to 701’s component. Its use requires a retained pick from a waveform member of that component. Event 919 can belong to a different component at another station or phase. The largest component is determined by the number of distinct waveform events before picks. Equal sizes use the numerically smallest original reference ID. DDSync checks the table hash, reference membership, waveform connectivity and largest component. An ambiguous waveform event can be omitted from the membership table and its pick withheld. Supplying its pick raises an error. Raw waveform edges crossing the declared component boundary receive zero fit weight.

## How many observations do the picks add?

For component c, DDSync fits one residual per real pick, `theta_i − b_c − (arrival_i − origin_i)`. The real waveform reference fixes the zero for theta. The fitted offset b_c expresses all picks in that component relative to that zero. Eliminating b_c gives the precision matrix `diag(w) − w*w′/sum(w)` within c. With N_c retained picks it has rank N_c−1. The total rank is the sum across components. Adding a constant to the pick times in one component only changes its fitted offset. Each retained pick adds one to the event’s local degree. The exported catalog contains real events and the waveform export contains original waveform observations.

In component mode each active pick datum requires at least two retained picks including one on a real event with a surviving waveform observation. The mixed component must also pass the configured minimum-edge gate. A pick-only member has degree one, so a downstream minimum degree above one can remove it. The earlier `station_phase` mode remains the default for manifests that omit `datum_scope`. That mode gives all picks at a station and phase one shared offset and can join separate waveform components or fit a sufficiently large pick-only group.

## Precision and checking the result

`xc_scale_s` is the timing-error scale at unit XC weight. A pick with standard deviation `sigma_s` receives relative precision `(xc_scale_s/sigma_s)^2`. A correlation acceptance threshold or an analyst quality code does not specify a timing variance. The pick residuals are scaled to the XC timing units before the existing pruning and Huber tests. The covariance uses at least the declared XC scale in a mixed group. A larger measured waveform scatter can increase the reported uncertainty. Degree-based fallback estimates remain proxies; a weak pick cannot receive an uncertainty below the conditional bound from its incident precision merely because a fallback counted it once.

One calibration uses real events with both picks and reliable XC times. Compare pick-derived and measured differences at the same station and phase. For disjoint event pairs of comparable pick quality, two independent equal-variance picks contribute twice the one-pick variance. Estimate the scatter robustly, examine bias, tails, station, epoch and magnitude effects, and check the predicted differences on separate events. XC uncertainty adds to the observed discrepancy. Clipping, phase misidentification, event-origin errors and correlated analyst or waveform errors can violate the independence model. Agreement on repeated events measures timing consistency; validating depths needs independent information.

In `sync_metrics.txt`, `direct_picks` lines report submitted and retained picks, retained datums, maximum differential rank and the reference waveform scale by station and phase. The `direct_pick_component` lines give the fitted real reference, retained pick count and rank for each active datum. Reference IDs in these logs follow the theta files’ sequential IDs. The worker queue fingerprints the normalized picks, membership table, largest reference, scale, catalog and solver source before reusing a checkpoint.
