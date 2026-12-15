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
will track only the selected model and uncertainty. INS implementation is
deferred until the Sensor-to-GNSS synchronization process is calibrated and
validated. Absolute synchronization remains Unresolved.

## Calibration-first sequence

1. Run the small RAW experiment on the existing CSV. Compare initial/recent
   rate prediction at common origins and horizons. Inspect offset/rate
   discontinuities, missing anchor coverage and residual distributions using
   temporary offline analysis; do not add another general-purpose tool.
   File-order anchors establish conditional rate evidence only.
2. Define the GNSS measurement time convention used by NavRef (RAWX local
   epoch versus estimated GPST); verify clock-reset behavior and the sign and
   reference of any receiver bias correction. Do not double-apply a receiver
   clock correction or treat NAV-CLOCK iTOW as independent sample truth.
3. Collect an open-sky dynamic recording with repeated accelerations/braking
   and turns, stationary intervals, RAWX/RAW/MEAS/STATUS/CLOCK and, where
   possible, an independently timestamped motion reference linked to PPS.
   PPS alone does not timestamp the internal IMU sample. Use independent
   GNSS Doppler velocity changes versus RAW inertial motion, accounting for
   attitude, gravity, bias and lever arm, to test the offset/epoch hypotheses.
   Use MEAS only as a cross-check; do not use fused F9K PVT as independent
   ground truth. If the evidence cannot separate marking latency and clock
   offset, retain an effective offset and explicitly mark the ambiguity.
4. Start with t_G = t_0 + alpha*(s-s_0), where s is unwrapped RAW ticks and
   alpha is seconds per tick. Estimate scale from time-span evidence and
   effective offset from identifiable motion/timing events. Use separate
   continuous intervals; validate on a different recording. Add controlled
   thermal cycles only if the simple model fails the prediction requirement;
   do not assume a temperature coefficient.
5. Deliver the chosen observation/state model, units and sign, anchor
   provenance, nominal rate, initial state/covariance, noise parameters and
   validity/holdover/reset conditions. If noise or absolute offset is not
   identifiable, report it as unresolved rather than supply a guessed value.
6. Implement the minimal Chronos tracking process in a separate PR (time
   update, measurement update, mapping and uncertainty). Validate against
   synthetic known clocks and independent recordings including resets/gaps.
   Target 1 ms physical alignment where independently verifiable, not
   file-order regression RMS. Report signed bias, absolute error P95,
   maximum, coverage, holdover and unresolved cases; no fabricated precision.
   Only after this gate begin production RAW INS mechanization.

PR26 adds no tracking or navigation code. The remaining work is calibration
and independent validation, not reverse-engineering every F9K clock event.
