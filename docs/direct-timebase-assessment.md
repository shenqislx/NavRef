# Phase 1.8b2b2 — Direct timebase, clock events and phase prediction

Refs #22. Based on the PR25 full-log report at main 6c0dfb7. No production
time mapper, clock KF, physical offset or temperature compensation is enabled.

## Direct timebase diagnostics

Run on the existing timebase CSV schema 3, not a new full UBX export:

    python tools/analyze_direct_timebase.py --input clock_export/timebase_observations.csv --output direct-v1

Persistent candidate slots are defined by the explicit 100 ms grid policy
and rounded positive increments with a 10 ms residual gate. STATUS uses iTOW
and checks startup increments; SPEED uses its calibrated label, and RAWX
uses integer approximate-GPST ns independently. No fixed absolute RAWX-to-
STATUS time tolerance. Wire order seeds each grid offset once within a
receiver/STATUS/native scope. Keep all integer shifts -3..+3. A grid
discontinuity invalidates the candidate until a scope/segment change.
STATUS may be sparse, so report both original source and STATUS denominators,
including unmatched records. Aim for >=90% STATUS coverage in eligible blocks,
not >=90% of a higher-rate source if STATUS is sparse. Block-edge pairs may be
truncated; no re-seeding at ordinary block edges. Conditional C/B/D medians,
per-block affine slope and change from the first adequate reference are
reported. The reference is not a physical zero point; C=B-D is an identity
on candidate pairs, not independent evidence. RAWX-local minus STATUS
median/change is reported for every shift, including past the former 20 ms
gate. Do not choose the shift closest to zero or infer synchronization.

## Receiver clock events

Clock pairs are exact unique iTOW associations within adjacent blocks of the
same evidence scope. Ownership by right CLOCK offset prevents duplicated
intervals and permits cross-block integration, while invalid STATUS/CLOCK
rows, missing pairs, gaps and segment boundaries reject integration.
A one-block lookahead/back context is retained; very delayed messages beyond
this context remain unresolved. Report every eligible interval and candidate
six-sign residual; integrate using iTOW and startup separately. Classify
ContinuousDrift, UptimeTowStep, ClockBiasStep, CompoundEvent and
UnknownDiscontinuity using explicit diagnostic thresholds (bias closure
10 microseconds; label step 1 ms). Separately emit every STATUS label step
within scope even without a CLOCK message, and RAWX reset flags. A compound
event is co-occurrence in a paired interval, not causality. Event records
are grouped by analysis block rather than guaranteed global wire order.
The previous cumulative -57 ns is not evidence for coupling the two jumps.
Inspect individual residuals and event windows, not just totals.

Outputs direct_blocks.jsonl, clock_events.jsonl, summary.json. Compare
ContinuousDrift D+1_B+0 RMS with the prior 0.46 ns and verify the two known
millisecond events at offsets near 3195522742 and 3227943274; recover the
four previously omitted ordinary block-edge intervals where eligible.
Check against independent continuous scan (14666 intervals, 2245 s),
and report any differences instead of forcing a match.

## Free-running phase prediction

    python tools/analyze_phase_prediction.py --input clock_export/timebase_observations.csv --output phase-v1

Use the same native schema. Fresh wire-order STATUS anchors, no reuse,
reject inconsistent STATUS and mixed native segments. All forecast rates
are fitted using historical data only; the temperature-assisted model
uses only temperature observed in the preceding wire interval and holds
the last observed temperature throughout a forecast (no future T leakage).
Compare frozen global constant rate (first adequate 600 s history per
continuous scope), local affine clock fit (latest 600 s), rolling robust
rate (median of 60 s subwindow slopes) and temperature hold-last model
(integrated linear temperature fit, rank/condition and 1 C span gates).
A model unavailable at origin is omitted, not fabricated. Origin every
600 s by default. Evaluate at 10,60,300,600,1800,3600 s with actual elapsed
duration; no reanchor and no coefficient update during a forecast.
Report endpoint, max absolute and RMS error in equivalent ms, origin and
end STATUS offsets, eligible forecast counts and cancellations. Blocks require
at least 30 anchors and 90% of original STATUS rows by default; rejected or
missing blocks cancel unfinished forecasts. EOF cancellations count remaining
model/horizon combinations, not completed predictions. Compare
models only on shared stream/scope/origin/horizon. No claim of absolute
GPST accuracy or true GNSS outage accuracy. Prediction continuity is
conditional on native and STATUS evidence; IMU measurement gaps are a
separate availability assessment.

## Native measurement availability

The same scan emits imu_availability.jsonl: RAW full mask 63 as one candidate
six-axis epoch, partial masks separately; MEAS provider/mask groups remain
asynchronous. Segment on native identity change and nonpositive or long
native intervals, learn first eight positive steps by median. Candidate
missing slots only if integer multiple within tolerance; otherwise unknown.
No imputation; early gaps before cadence learning may remain uncounted.
Use gap start/end offsets to reconcile with clock_assess. Do not claim
that clock continuity implies measurement continuity. RAWX evidence cuts
do not by themselves cut native availability. This is a diagnostic,
not a production navigation gap handler.

## Next test-agent gate

1. Run existing C++ and Python CI, then the two tools on the *existing* CSV.
2. Verify direct STATUS coverage, seven aliases, no silent reseed, and
   RAWX drift past 15.6 h. Record source vs STATUS coverage separately.
3. Verify clock event counts and continuous closure, inspect individual jumps
   and their neighboring RAWX/STATUS/MEAS records.
4. Compare frozen prediction errors at common horizons and origins; report
   missing model coverage, actual duration and cancellations.
5. Verify 7 RAW shared gaps / 997 candidate slots and MEAS group gaps,
   preserving native identity. Record RAM/time separately.
6. New controlled thermal cycles and external physical/dynamic timing
   reference are still required for physical calibration. Keep sync Unresolved.

See native-ins-design.md for the parallel design scope. No production
navigation algorithm changes or new real-data result in this PR.
