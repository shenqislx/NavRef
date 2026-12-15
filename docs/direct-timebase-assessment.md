# Phase 1.8b2b2 — RAW clock research closeout

Refs #22. This is an offline experiment, not a navigation component.

## Decision

Use ESF-RAW as the primary IMU observation source for independent GNSS/INS.
ESF-MEAS is a reference for checking noise, filter/decimation effects, timing
and the resulting trajectory; it is not the default input or a required bridge
to GPST. RAW may still have hardware processing; do not assume truly unfiltered
ADC values.

Do not add more clock models or generic diagnostic infrastructure. Reuse the
PR25 schema-3 CSV, existing thermal/receiver analysis and recorded report.
Previous direct SPEED grids, generic event state machine and availability
assembler proposals are removed from this PR. IMU epoch assembly and gap
policy belong in the future production IMU input layer, once, not here.

## One optional offline experiment

    python tools/analyze_raw_clock.py --input clock_export/timebase_observations.csv --output raw_clock_forecasts.csv

Use NumPy already required by the earlier offline analysis. For each fresh
accepted full-mask RAW preceding a valid RAWX, retain one candidate anchor.
Discard pending anchors on evidence changes. Split on native segment,
nonmonotonic labels and >2 s anchor gaps. Compare initial 600 s rate and
recent 600 s rate using centered LSQ, frozen at each forecast origin, over
common 10/60/300/600/1800/3600 s horizons. No reanchor within a forecast.
Rates are relative to RAWX receiver-local time, not independent physical
GPST; file order is not simultaneous sampling. No temperature fit or runtime
model selection. This script intentionally targets the existing 24h file
and retains one continuous segment in memory. It reports completed common
horizons only, not outage probability or production-level completeness.

The test agent may summarize the CSV, compare endpoint/RMS errors, inspect
rate versus temperature using existing scripts, and report rejected/missing
coverage separately. No new full UBX export is required. Do not keep adding
software to explain every unusual data point; unresolved physical relations
require new controlled thermal/dynamic experiments or external timing.

## Receiver clock evidence already established

NAV-CLOCK clkB (ns) and clkD (ns/s) are reported receiver clock solution
fields, not sensor oscillator observations. In the PR25 log the quiet
interval closure RMS was 0.46 ns. At byte offset 3195522742 iTOW advanced
101 ms while startup advanced 100 ms; clkB changed -58 ns. At offset
3227943274, about 852 s later, iTOW and startup each advanced 100 ms while
clkB went from -1000053 to -111 ns. These are distinct observed events,
not proof of one correction law. RAWX clkReset occurred at offset 940555604;
the report does not establish a one-to-one correspondence. Do not infer
Sensor-to-GPST alignment from these observations.

## Engineering handoff

Freeze existing experiment infrastructure; do not extend clock assessment,
sensor audit or receiver event machinery for this recording. Keep Chronos
mapping unchanged until a validated model is available. Offline research
delivers a model, reference/scale, noise and validity conditions; Chronos
will track only the selected model and uncertainty. Proceed with RAW-based
native-time INS input/mechanization in a separate PR using synthetic truth.
Absolute synchronization remains Unresolved.
