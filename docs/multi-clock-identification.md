# Phase 1.8b2b — Multi-clock system identification

## Physical definitions and sign convention

Use seconds and an ideal GPST reference t. Unadjusted sensor and receiver oscillator times:
s(t)=t+b_s(t), r(t)=t+b_r(t). Drift d_s=db_s/dt and d_r=db_r/dt, dimensionless s/s.
Their exact relative rate is ds/dr=(1+d_s)/(1+d_r); first-order relative drift is d_s-d_r.
C(t)=s(t)-r(t)=C(t0)+integral(d_s-d_r)dt. Receiver-to-reference offset B_r=t-r.
Then t=s-C(t)+B_r(t). This is an identity evaluated at the same physical instant, not
a calibrated mapping from wire tags. In a short constant-drift interval the affine mapping
r=r0+(s-s0)/alpha_sr, alpha_sr=(1+d_s)/(1+d_r). For a tag representing a later event,
t_sample=t_tag-latency; neither latency nor the clock zero is established by static pairing.

Do not identify ESF-RAW sTag, MEAS timeTag, calibTtag, NAV-STATUS msss and the physical
oscillator clocks by name alone. RAW has a native counter scale to estimate. MEAS native
tick scale must be explicitly supplied for nominal-normalized ppm; calibTtag is a receiver-local
millisecond label, possibly retimed. msss is a startup counter, not proven unadjusted
oscillator time. RAWX rcvTow is receiver-local approximate GPST, not independent truth.
Equality of timeTag and calibTtag does not imply oscillator identity or equal drift.

If receiver local time L=r+A_r, then b_L=L-t=b_r+A_r; delta b_L=integral d_r dt+delta A_r.
Neither reported clkB nor clkD is automatically identified with b_L or d_r under this sign
convention. clkB in ns, clkD in ns/s, tAcc in ns, fAcc in ps/s; reported ppm=clkD/1000.
NAV-STATUS B_obs=iTOW-msss (ms) is a same-message time-label difference, not proven A_r.
Compare residuals e0=delta clkB-I_D, e+=delta clkB-I_D-1e6 delta B_obs,
e-=delta clkB-I_D+1e6 delta B_obs. I_D is trapezoidal clkD integral in ns using native iTOW
intervals. Report all hypotheses and separately integer-step intervals; no auto selection.
One previously observed closure does not prove a firmware correction law.

For candidate tag pairs, z=C(t)+relative marking latency+nP+quantization/error. A varying
delay and relative drift are confounded. The periodic speed grid has integer epoch aliases.
A stable fit, even with small holdout errors, is not physical sample alignment.

## Implemented diagnostics (clock summary schema 5, timebase CSV schema 3)

C++ --export-timebase streams RAW tags with axis mask, native segment and per-frame
record_index (consecutive same-tag records grouped), MEAS/SPEED native/calibrated tag,
provider/mask and axis segment signature, native temperature word and scaled Celsius
when present, RAWX reset, and CLOCK tAcc/fAcc. Wire offsets may repeat for RAW subrecords;
(offset,record_index) is strictly increasing. These fields are uncalibrated evidence.
Temperature from the IMU is not an independently measured receiver oscillator temperature.
Export is optional, disallowed with MEAS reordering; the compact C++ default remains unchanged.
CSV size scales with message count; ensure disk space before the full-log export.

tools/analyze_receiver_timebase.py keeps all integer epoch hypotheses. Each adequate
first block trains both a constant C and an affine C(t)=C0+relative_drift*t (startup
seconds). Later adequate blocks evaluate both frozen models; no physical choice.
Offset affine slope in ms/s is multiplied by 1000 for candidate relative ppm.
Residuals are conditional on association; modular prediction is not used after an unresolved
half-counter cycle. Closure reports all three residual forms, separately step-only results.

tools/analyze_thermal_clocks.py uses explicit fresh file-order anchors at NAV-STATUS,
separate RAW axes, MEAS native/calibrated provider/mask groups and SPEED groups, and
same-message STATUS iTOW versus startup. Invalid or inconsistent STATUS, native segment
changes, nonpositive counter increments and excessive gaps reject a block/stream.
No sample reuse. Rate units are ticks per startup second. Relative ppm is optional
for RAW/native MEAS, requiring an explicitly supplied nominal tick rate; calibrated
labels and iTOW use nominal 1000 ticks/s. These estimates include wire-order phase,
not independent physical oscillator drift.

For temperature identification compare M0, M1, M2 with integrated features:
y=delta ticks, x=elapsed startup seconds, columns x, integral(T-Tref)dx,
integral(T-Tref)^2 dx. Coefficients have units ticks/s, ticks/(s degC),
ticks/(s degC^2) respectively. Integrals use trapezoidal quadrature. Block-centered
scaled SVD fits remove independent nuisance intercepts, report rank, normalized design
condition, feature norms and training residuals. Minimum temperature span and
rank/condition gates are diagnostic policy. Models fit the same first N adequate,
complete-temperature blocks (default 3). A separate constant-rate baseline uses first
N adequate blocks regardless of temperature. Freeze coefficients and evaluate later
blocks anchored only at their first observed tag; report phase-change residuals in
ticks and equivalent ms. This tests within-block prediction, not free-running absolute
phase prediction across blocks. Mark extrapolation outside training temperature range.
No automatic selection. If temperature is absent or excitation inadequate, report
that explicitly rather than impute it. No thermal lag model or KF implemented yet.

Temperature is taken only from the same preceding STATUS wire interval; no stale carry
forward. RAW may use an explicitly selected MEAS provider proxy (--raw-temperature-provider).
Optional --receiver-temperature-provider fits STATUS iTOW relative to startup against
that proxy and compares directly reported clkD (ppm) against the proxy, with separate
frozen M0/M1/M2 and holdout residuals. It is not an independent T_r measurement and
cannot separate the two oscillators' thermal coefficients. Reported clkD is never
added to sensor drift as a correction without confirming reference and sign.

## Test-agent commands

Run Release C++ tests and Python CI. Then export on the full log, using a new output dir:
    
    navref clock-assess --input recording.ubx --output-dir clock-full-v5 --export-timebase --meas-reorder-ticks 0
    python tools/analyze_receiver_timebase.py --input clock-full-v5/timebase_observations.csv --output timebase-v5
    python -m pip install -r tools/requirements-clock-analysis.txt
    python tools/analyze_thermal_clocks.py --input clock-full-v5/timebase_observations.csv --output thermal-v5

Inspect temperature availability/provider IDs before setting optional proxy or nominal rate flags.
The previously observed RAW rate around 42726 and MEAS native rate around 1000 are
not firmware constants or independent calibration; if used as explicit nominal rates,
label relative ppm accordingly. Compare M0/M1/M2 on common holdout blocks, report
temperature range/extrapolation, rank/condition, rate/phase residual, number of eligible
blocks, and no-step versus step-only closure. If a model is unidentifiable or lacks
coverage, do not replace it with a numerical answer. Repeat on separate warm-up/cool-down
or dynamic datasets and seek independent timing references (e.g. external timestamped
motion/clock signal) before inferring hardware latency or a true GPST mapping.

## Review follow-up (F01–F14)

- Native-grid slot numbering preserves missing epochs; seed only an integer alias, never
  renumber later samples by array position. An inconsistent increment rejects the entire
  candidate block; do not fit the partial prefix. Cross-block offset continuity is
  checked using a conservative diagnostic bound of 10 ms (configured increment tolerance)
  plus 0.2 ms/s elapsed, capped at one quarter epoch. An ambiguous jump invalidates that
  hypothesis for the segment. This is a rejection policy, not a physical drift bound.
- Report calibrated_tag_relative_rate_ppm = 1e6(ds/dr-1), exactly (d_s-d_r)/(1+d_r)
  under a verified physical clock relation; the observed label rate remains conditional.
- Export native acceptance and unwrapped ticks for accepted groups, independent native
  and calibrated group counters including SPEED, canonical axis segment signature,
  STATUS pair segment and explicit CLOCK_BOUNDARY on malformed clock message. Raw
  rejected tags are retained but excluded from fitting. Thermal state is scoped to
  evidence generation, week, status segment and stream native segment. Unresolved
  coverage/gaps reset candidate state; no silent cross-segment training.
- Temperature is interpolated in a candidate native label domain within a bounded age
  (default 2 seconds, configurable); no cross-segment interpolation. MEAS provider label
  relation and RAW temperature counter association remain hypotheses. Explicit cross-domain
  proxies are interpolated on STATUS wire-order time, not identified physical time.
- Compare constant, time trend, linear/quadratic temperature and joint time/temperature
  on common complete-temperature blocks. Time trend integral is elapsed*x+x^2/2 with
  elapsed relative to the first training anchor. All-available constant and time baselines
  separately retained. Export normalized singular values, IID standard errors/correlation
  (not calibrated uncertainty under correlated noise), reference temperature sensitivity,
  leave-one-training-block-out parameter ranges, centered RMS, first-anchor RMS, endpoint
  error. No automatic model selection or independent thermal causality claim.
- Closure enumerates D sign +/-1 and B coefficient -1/0/+1, separately on step and
  nonstep intervals, compares startup and iTOW integration time, rejects intervening
  invalid STATUS/CLOCK markers; descriptive accuracy strata (100 ns, 1000 ps/s) are
  diagnostic only, not weights. Legacy closure_sum_ns refers to D+1_B+1.
- Coverage denominators include original raw/STATUS/SPEED records; thermal anchors
  require configured coverage (default 90%). RAW cadence initialization uses median
  of eight positive steps, early missing slots remain uncounted. MEAS quantization
  tolerance is still a candidate rule, not verified missing-sample truth.
- Independent analytic synthetic oscillator fixture includes temperature, quantization,
  independent receiver rate, native wrap, segment reset and time/temperature collinearity;
  separate fixtures exercise missing slots, alias slip and malformed clock boundary.
- Run C++ compact and export separately; record RSS, elapsed and disk output for each
  Python command independently. No full-log performance result is claimed. The Python
  block row cap and training-block count bound work; do not extrapolate the prior 5 MB
  C++ RSS to Python or to export size.


Follow-up after the PR25 full-log report: [direct timebase and clock events](direct-timebase-assessment.md). The prior cumulative closure residual is not an accepted correction model. Independent thermal excitation and physical timing remain required.
