# GNSS Observation and Signal Conventions

Status: accepted design v0.1. See the [Mathematical Reference](mathematical-reference.md), Section 7, for equations, derivations and assumptions.

## Scope and initial baseline

Build a hardware-independent, undifferenced and uncombined physical observation model first. Support code and Doppler for SPP/velocity, then tight coupling, then carrier-phase RTK. Begin with GPS L1 and extend constellation/signal support incrementally based on recorded observations and available ephemerides. The architecture is not restricted to this first signal.

## Identifiers and observations

- SatelliteId combines constellation and satellite identifier, never a naked PRN.
- SignalId identifies constellation, frequency band and tracking code (not just L1/L2); preserve source identifiers and RINEX mapping.
- Signal-specific wavelength/frequency comes from a signal definition, with satellite channel where applicable.
- GnssEpoch carries a common measurement time, receiver identity, clock validity/reset metadata and observations. Preserve original receiver timestamp and source provenance.
- Observation retains pseudorange in meters, phase in cycles, Doppler in Hz, C/N0, validity flags per observable, lock time, half-cycle status, available standard-deviation indicators, and explicit ambiguity arc identity. Missing is not zero.
- Receiver roles, base coordinates, frame, antenna reference points and correction source are explicit.

## Geometry and corrections

Separate satellite orbit/clock computation, signal transmission time and Earth rotation geometry, atmospheric corrections, signal-dependent biases and antenna effects. Specify the selected correction source and assumptions; never double count relativity, Sagnac or group-delay corrections. Satellite states use an explicit time and frame. Normalize GNSS time scales to GPST through documented conversions, including native ephemeris time conventions.

## Clock and ambiguity state management

Use one reference clock plus ISBs where observable, initially GPS reference. When GPS is unavailable, use an explicit active reference or observable per-system clock representation; preserve state/covariance mapping across changes. Bias/drift are in meters and meters per second. Clock discontinuities trigger explicit handling rather than silently absorbing them into ambiguities.

Ambiguity states have receiver, satellite, signal and continuous-arc identities; double-difference states also need an explicit basis/reference. Break arcs on confirmed slips, lost lock, phase invalidity or relevant half-cycle changes. A reference-satellite change must transform ambiguity states and cross-covariances consistently or reset them explicitly. Do not assume uncalibrated undifferenced phase ambiguities are fixable integers.

## Shared model interface

Keep physical prediction separate from noise models and quality decisions. Conceptual inputs: state view, observation, satellite/geometry/correction context; outputs: predicted measurement and block Jacobians with respect to named tangent variables. The adapter assembles innovation and H, obtains covariance from a separate noise model, and constructs the estimator-specific state layout. Factor graph adapters convert local-coordinate and residual-sign conventions as needed.

Use the same physical predictions for standalone GNSS, loose/tight integration where applicable, and batch factors. The GNSS model evaluates position/velocity at the antenna, using the shared lever-arm model for INS states.

## Differential composition

Construct rover-minus-base single differences and target-minus-reference double differences through a separate observation composition layer. Transform measurements, predictions, Jacobians and the full covariance consistently. Shared reference observations introduce nonzero correlations. Use compatible same-system/same-signal groups initially, with dedicated handling required for GLONASS FDMA. Align base and rover observations by measurement time; do not silently interpolate carrier phase across gaps/slips.

## Quality and validation

Keep per-observable validity and rejection reasons separate from the physical prediction. Define noise models and robust weighting independently. Validate sign, units, signal mapping, satellite state and clock against independent references. Test finite-difference Jacobians, stationary Doppler and known motion, clock/ISB observability, reference-satellite changes, covariance transformation and loss-of-lock/half-cycle handling. Compare SPP and Doppler results with receiver outputs as sanity checks, not independent ground truth.

## Deferred

Exact supported signal list, F9K firmware-specific mapping, broadcast ephemeris implementation, correction models, RTK stochastic model and ambiguity fixing thresholds will be specified with implementation and test data.

## Phase 0.3 implementation notes

The initial `SignalId` catalog uses constellation-specific RINEX suffixes, with a limited subset of GPS, Galileo, BeiDou, GLONASS and QZSS signals. GLONASS FDMA requires an explicit channel; unsupported signals return absence, not a guessed frequency. This is not yet a UBX/RINEX decoder or a declaration of end-to-end constellation support. Satellite number validity is structural until the decoder establishes constellation-specific numbering. See `src/core/signal_id.cpp` and `tests/core/observations_test.cpp`.

`GnssEpoch` and `GnssObservation` retain receiver identity, timing provenance, native signal ID when available, independent validity and uncertainty fields, and phase continuity metadata. Tracking arc assignment, receiver-specific flag interpretation, and clock reset handling are deferred to preprocessing.

### Extended signal catalog

The catalog additionally supports the following separate signal identities. BeiDou B2a uses Data/Pilot in C++ identifiers, matching the RINEX 4.02 D/P tracking suffixes. Legacy BeiDou B2I (7I) is deliberately excluded from the supported catalog; its former enum value is reserved and must not be reinterpreted as another signal. Ordinary QZSS L5 is distinct from L5S.

| SignalId | Nominal frequency (MHz) | RINEX suffix |
| --- | ---: | --- |
| `GalileoE5aI` | 1176.45 | 5I |
| `GalileoE5aQ` | 1176.45 | 5Q |
| `BeidouB3I` | 1268.52 | 6I |
| `BeidouB2aData` | 1176.45 | 5D |
| `BeidouB2aPilot` | 1176.45 | 5P |
| `QzssL5I` | 1176.45 | 5I |
| `QzssL5Q` | 1176.45 | 5Q |

The signal catalog now has 22 known signal identities, excluding Unknown. These additions do not imply receiver hardware support, decoder support or navigation algorithm support. Tests cover each new signal's identity, forward/reverse RINEX mapping, frequency, wavelength, channel handling and observation compatibility.

## Phase 1.2 RAWX decoder

The initial RAWX v1 decoder follows [F9 LAP 1.50 Interface Description (UBXDOC-963802114-13052 R01)](https://content.u-blox.com/sites/default/files/documents/u-blox-F9-LAP-1.50_InterfaceDescription_UBXDOC-963802114-13052.pdf), Tables 2 and 4 and Section 3.17.6. The supported UBX (gnssId, sigId) mapping is:

| gnssId | Native sigId -> NavRef signal |
| --- | --- |
| 0 | 0 L1Ca; 3 L2Cl; 4 L2Cm; 6 L5I; 7 L5Q |
| 2 | 0 E1C; 1 E1B; 3 E5aI; 4 E5aQ; 5 E5bI; 6 E5bQ |
| 3 | 0/1 B1I; 4/10 B3I; 5 B1CPilot; 6 B1CData; 7 B2aPilot; 8 B2aData |
| 5 | 0 L1Ca; 8 L5I; 9 L5Q |
| 6 | 0 G1Ca; 2 G2Ca |

BDS B2I (2/3) is unsupported. D1/D2 share their corresponding B1I or B3I catalog identity; preserve native sigId. QZSS numbering is constellation-local 1–10, not broadcast PRN 193–202. SBAS/NavIC identities are recognized but their signals are outside the catalog. Invalid satellite numbers map to zero, including unknown GLONASS svId 255; raw values remain in decoder metadata. GLONASS freqId is converted to channel freqId-7, including invalid raw values so the catalog rejects them. CDMA ignores freqId. Unknown signals are retained as Unknown, not guessed or silently dropped. Duplicate observations remain in source order for quality control.

### Deliberately unsupported Table 4 signals

The decoder supports the existing 22 catalog identities only. The following other Table 4 identifiers are recognized as out of scope; their observations and original gnssId/sigId are retained, but SignalId is Unknown and has_supported_signal() is false.

| Signal | UBX gnssId | UBX sigId |
| --- | ---: | --- |
| SBAS L1 C/A | 1 | 0 |
| Galileo E6 B / C / A | 2 | 8 / 9 / 10 |
| BeiDou B2I D1 / D2 | 3 | 2 / 3 |
| QZSS L1S | 5 | 1 |
| QZSS L2 CM / CL | 5 | 4 / 5 |
| NavIC L5 A | 7 | 0 |

In particular, QZSS L2C can occur in LAP 1.50 L1/L2 recordings with the corresponding signal enabled (see CFG-SIGNAL in Section 6.9.20). Do not confuse a supported satellite identity with a supported signal, or the generic identifier table with a product-specific RF capability list.

Satellite ranges use the UBX gnssId:svId columns of Table 2, not the single-svid or NMEA numbering columns. GLONASS accepts 1–31 (32 and 255 are not valid satellite identities); SBAS accepts 120–158; QZSS accepts 1–10 (not 193–202). Out-of-range svId maps to satellite number zero with native ID preserved.

Pseudorange and phase validity use trkStat bits 0 and 1 plus finiteness. Half-cycle flags are retained independently (bits 2 and 3); do not apply another half-cycle correction or infer cycle slips. Doppler and C/N0 have no dedicated validity flag in RAWX v1; finite values are marked available, not guaranteed physically good. Preserve Doppler sign (positive for approaching satellites). Standard-deviation low-nibble codes use the scales in the mathematical reference; carrier phase code 15 yields absent uncertainty, and code 0 yields zero reported sigma, not a usable positive variance. Receiver uncertainty is not the estimator stochastic model. Lock time is converted to seconds; saturation and continuity decisions belong to preprocessing.

## Phase 1.3 GPS LNAV broadcast ephemerides

The GPS LNAV record is represented by a protocol-independent GpsLnavEphemeris value type. Use [RINEX 3.05 Table A6](https://files.igs.org/pub/data/format/rinex305.pdf) and [RINEX 4.02 Table A9](https://files.igs.org/pub/data/format/rinex_4.02.pdf). Only GPS LNAV is decoded. GPS CNAV/CNV2, non-GPS ephemerides and RINEX 4 ION/STO/EOP remain unsupported. RINEX 3 header lines (including ionospheric/time-system corrections) are retained as text, not decoded. No ionospheric parameters are invented.

Angles and angular rates in RINEX already use radians and radians/second; do not multiply by pi again. Preserve sqrt(A), the harmonic terms, af0/af1/af2, TGD, IODE/IODC, health bits, accuracy in meters (not the URA index), and L2 flags. Health/accuracy and IODE/IODC are stored even if unfavorable or inconsistent; the next ephemeris-selection stage decides eligibility. Fit interval is hours, not a half-width or a fixed validity window; blank or legacy zero means unavailable. No health filtering, fit-window selection, deduplication or propagation is performed here.

## Phase 1.3.2 GPS CNAV / CNAV-2 and inter-signal corrections

Extend the RINEX 4 reader to GPS EPH CNAV and EPH CNV2 using Tables A10/A11 of [4.00](https://files.igs.org/pub/data/format/rinex_4.00.pdf), [4.01](https://files.igs.org/pub/data/format/rinex_4.01.pdf) and [4.02](https://files.igs.org/pub/data/format/rinex_4.02.pdf). This supersedes the earlier Phase 1.3 GPS-only LNAV limitation. GpsCnavEphemeris is a separate value type with explicit message family. It retains sqrt(A0), A-dot and delta-n0-dot (not LNAV IODE or IODC), all common orbit/clock terms, native URAI indices, message-specific health bits, prediction epoch and optional message availability time. The CNAV health word is three bits (L1/L2/L5); CNAV-2 health is the L1C bit only and must not be interpreted as L5 health. RINEX 4.02 optional flags retain their native message-dependent meanings: CNAV integrity/L2C phasing/alert bits, CNAV-2 integrity bit. Older versions leave flags absent.

TGD and ISC_L1CA/L2C/L5I5/L5Q5 are optional values in seconds; CNAV-2 adds ISC_L1Cd/L1Cp. A missing value is not zero. Support blank fields (including whole empty ISC rows, as in the 4.01 Table A12 example), the 4.00 example's 9.999e9 sentinel, the conventional 999999999.999 sentinel, and the historical reserved signed 13-bit minimum (-2^-23 s, allowing decimal rounding). Reject other delays outside the broadcast representable range. Do not scale RINEX seconds by the wire-format LSB again. Do not silently substitute an ISC from a different satellite, signal, record or message family. The raw file remains authoritative for the original missing-value encoding. No new SignalId is introduced: GPS L1C data/pilot values are preserved for later use.

Use the broadcast clock reference and signal code-bias convention in the mathematical reference. RAWX is provisionally treated as not having satellite TGD/ISC removed; F9 LAP 1.50 does not establish that these satellite corrections were applied. Actual receiver/firmware verification is required. Code-bias application, selection and any explicit degraded TGD-only mode belong to the observation model, not this parser.

## Phase 1.4 Oracle broadcast orbit and clock

Oracle is an owning GPS ephemeris index, independent of RINEX and of estimator code. propagate_gps evaluates a caller-selected LNAV, CNAV or CNV2 record at a full GPST instant (normally physical signal transmit time). Output position and analytic velocity are GPS broadcast ECEF coordinates and their time derivative at the requested instant, not reception-time-rotated coordinates. The reference is the broadcast antenna phase center. Clock bias is SV time minus GPST in seconds, with analytic drift in seconds/second; both include the relativistic term but exclude TGD/ISC. The relativistic term and its derivative are exposed for diagnostics, not additional corrections. See Mathematical Reference, Section 7, Oracle.

### Satellite-level orbit selection

Oracle selects one common orbit/clock record per GPS satellite and evaluation epoch, independent of SignalId. Use that same record for all signals, including within their respective transmit-time iterations. An eligible LNAV record has absolute priority over CNAV, even when the CNAV TOE/TOC is nearer. LNAV requires health word zero and consistent IODE/IODC. CNAV orbit fallback is disabled by default; enable allow_cnav_fallback explicitly to permit a CNAV record only when no eligible LNAV remains. The conservative common-orbit fallback requires all three CNAV health bits clear and no known alert. CNV2 is available for explicit propagation, but is not selected automatically for current catalog signals. This filter does not certify current signal health. Retain full modern parsing and propagation for future comparisons and optional use.

Default maximum absolute TOE ages are 7200 s for LNAV and 5400 s for modern GPS; for LNAV also cap by half the stated fit interval when present. Clock reference age cap defaults to 7200 s. These symmetric age limits approximate nominal fit windows, not exact ICD applicability intervals. ReportedTransmission mode requires known transmission time no later than the information cutoff; Offline permits unknown/future TTM. No guarantee of actual page reception or integrity follows from merged daily files.

### Independent L5 signal bias and health

SignalBiasStore extracts only modern TGD, ISC_L5I5, ISC_L5Q5, health, flags and provenance/time labels from the already parsed CNAV/CNV2 records. No modern orbit propagation is required to obtain these data. select_l5 returns the latest eligible available value for the exact satellite and tracking code (I or Q). It never substitutes I for Q or invents zero. A more recent absent ISC does not invalidate an older available value within the configured age cap; a CNAV record with known unhealthy L5 or alert is not a bias candidate. CNV2 may supply ISC, but only CNAV supplies L5 health. Bias selection is separate from health; l5_health uses the latest eligible CNAV report including unhealthy reports, and treats equally recent conflicts conservatively (Unhealthy before Unknown before Healthy). Missing/stale health is Unknown. The initial strict observation acceptance contract requires Healthy for L5 PR, CP and Doppler; unknown/unhealthy health is not a substitute for missing bias. Missing ISC alone blocks L5 PR, not CP or Doppler.

SignalBiasPolicy defaults to a 86400 s bias freshness cap and a 7200 s health freshness cap, independent of orbit fit windows. These are provisional configurable engineering defaults, not broadcast guarantees. Freshness is absolute distance to reported TTM; reported mode also enforces the explicit availability cutoff. Offline mode may use future TTM or TOC as an approximate label when TTM is missing. Equal-time bias ties prefer CNAV, then source_id/source_line; exact ties retain insertion order. No independent health service, gap/integrity assurance or actual reception guarantee.

gps_code_bias computes a satellite code-only predicted-range term relative to the selected orbit record. L1 C/A uses its TGD alone (explicit L1TgdOnly approximation, ISC_L1CA is not applied); L5 I/Q requires selected matching ISC and uses c(TGD_orbit - ISC_modern). If the orbit is LNAV, its TGD is authoritative; if CNAV fallback is selected, use that record's TGD. A missing TGD or ISC yields absence, not a TGD-only L5 fallback. Modern-minus-orbit TGD is retained as an optional diagnostic; no threshold is imposed yet. Mixing LNAV clock/TGD with modern ISC assumes nominal common GPS clock reference and compatible hardware-delay definitions; this is an engineering approximation requiring independent real-data validation. It does not imply LNAV/CNAV fitted clocks are identical. Bias is not applied to raw observations, carrier phase or Doppler. No L2 code-bias policy yet. All code-bias application and observation selection remain in the future physical-model adapter.

## Phase 1.5.1 Vacuum link geometry and observation model

solve_gps_geometry takes one already-selected broadcast record, physical reception GPST, antenna ECEF position and velocity. Do not pass the uncorrected RAWX receiver-local tag as physical GPST without an explicit approximation/calibration policy. Receiver clock bias/drift in meters and meters/second are separate observation states; they do not automatically shift the supplied reception epoch. The SPP adapter must later account for receiver clock/time tag semantics and state dependencies. The solver iterates vacuum geometric travel time, not pseudorange/c, so carrier phase/Doppler do not require a valid pseudorange. Hold the same selected record across iterations and signals. Apply the exact z-axis frame rotation between transmit and reception ECEF once. Atmosphere, Shapiro delay, antenna variation, and receiver/satellite clock offsets are not used to modify vacuum propagation time. The output satellite state retains its actual integer-nanosecond epoch; linearly interpolate position and clock within the sub-nanosecond remainder. See Mathematical Reference Section 7.

predict_gps_observation accepts the solved link, observation, receiver clock, explicit PathCorrections, independent L5 health, optional L5 ISC and optional caller-managed ambiguity (cycles). Supported signals: GPS L1 C/A and L5 I/Q. Other signals are unsupported, even if the catalog identifies them. Convert phase to meters and Doppler to range rate (-lambda times Hz). Return observed, predicted, observed-minus-predicted residual and derivatives of the prediction (not residual). Per-observable rejection is independent: L5 needs Healthy for all three rows, but missing L5 ISC rejects code only. Code bias uses the same selected orbit record as geometry. Phase requires explicit finite ambiguity, resolved half-cycle and no confirmed cycle slip; no automatic arc continuity certification or second half-cycle subtraction. No requirement for usable code when predicting phase/rate. The caller is responsible for health/bias selection at a consistent epoch and for tracking-arc ownership.

PathCorrections uses slant L1 ionosphere and troposphere in meters, plus their independent time derivatives in m/s; scale ionosphere and its derivative by (f_L1/f)^2. An absent required delay/rate yields MissingPathCorrection; a deliberate zero is a valid explicit approximation. Other code/phase terms (meters) and phase rate (m/s) default to zero for effects outside this baseline, e.g. receiver hardware bias, windup and antenna variation. Do not interpret this as physical completeness. Static TGD/ISC is code-only. Rate is the phase-range derivative approximation with independent rate corrections and continuous vacuum retarded geometry. Position Jacobians for code/phase include the implicit light-time and satellite clock derivative, but hold reception GPST, path corrections and ambiguity fixed. Doppler velocity and drift derivatives are provided; position derivative is absent (not zero). Full dynamic-state time/atmosphere/lever-arm derivatives, stochastic weighting, measurement selection, elevation/azimuth, actual atmospheric models and header coefficient ingestion belong to subsequent work.

## Phase 1.5.2 design requirement: offline ionosphere products and estimation

Accepted direction: exploit post-processing rather than restrict reference navigation to real-time broadcast corrections. IONEX final GIM ingestion and dual-frequency code/phase slant ionosphere estimation are first-class capabilities. Klobuchar is an explicit baseline or fallback, not the only or mandatory ionosphere model. Implementation is planned, not delivered by Phase 1.5.1.

- GIM: support IONEX TEC maps and optional RMS maps, declared exponent, grid coordinates/order, epoch/time-scale conversion, shell radius/height and mapping convention. Interpolate spatially and temporally using the product's supported convention (including longitude seam and optional sun-fixed interpolation). Handle adjoining days, gaps, missing sentinels and coverage explicitly; no silent extrapolation, zero fill or undocumented fallback. Initially target single-layer global maps; reject unsupported dimensionality. Select final versus rapid and analysis center explicitly; preserve source product and uncertainty metadata.
- Dual-frequency: estimate per-receiver, per-satellite slant ionosphere in L1 meters from simultaneous compatible L1/L5 code and phase; account for satellite and receiver differential code biases, arc-dependent phase offsets, cycle slips, half-cycle and gaps. GF phase changes precisely constrain relative delay, not the absolute level. Use GF code with compatible bias calibration or an external prior for absolute anchoring. Do not label a mixed ionosphere-plus-hardware estimate as unbiased physical ionosphere. Support causal forward estimation followed by offline smoothing, including use of future epochs in a declared offline mode.
- Hybrid: GIM as absolute prior/constraint with dual-frequency observations constraining local residual variation. Use uncertainty-aware weighting and preserve correlations; do not treat a GF estimate made from the same raw observations as an independent extra measurement in the navigation filter. Prefer jointly estimated ionosphere states with external prior factors, or propagate preprocessing cross-covariance explicitly. Never add two independent estimates of the full ionosphere as two corrections.
- Output contract: slant L1 delay, optional rate, uncertainty, source/model, validity, epoch, satellite/receiver and arc provenance, mode (causal or offline), and degradation reason. Convert to other frequencies only in the observation model. Existing PathCorrections remains the scalar numerical boundary; source selection, uncertainty and state Jacobians belong to separate atmosphere/estimator modules. Rate must include temporal and line-of-sight variation or be explicitly unavailable; zero-rate approximation must be configured. No implicit downgrade.
- Roadmap: 1.5.2a azimuth/elevation, IONEX parser and GIM provider, Saastamoinen baseline and explicit Klobuchar comparison; 1.5.2b dual-frequency geometry-free arc preprocessing and bias-aware estimation prototype; joint ionosphere states and forward/backward smoothing integrate with the later KF/RTK/smoothing phases. Validate with real final GIM, cross-midnight/seam/missing-data fixtures, independent implementation and synthetic bias/slip scenarios. Actual accuracy is not guaranteed by the use of a final product.

Beyond ionosphere, support offline precise SP3 orbit, CLK clock, Bias-SINEX OSB/DCB and appropriate antenna calibration in a subsequent precise-products workstream. Reconcile time/frame, clock/bias datum, satellite reference point, product consistency, sampling and covariance before mixing them. Retain broadcast LNAV-first as an explicit baseline, not the final accuracy ceiling. See [IGS products](https://igs.org/products) and Mathematical Reference.

## Phase 1.5.2a IONEX GIM implementation

Read decompressed IONEX 1.0 ASCII with read_ionex(stream, source_id, gps_minus_utc_s). The epoch convention is UTC (UT in the specification); the caller must verify a constant GPST-minus-UTC offset for the full file, including its final epoch. Leap-second-spanning files require future time-scale support, not a guessed offset. The parser rejects seconds=60. Accept regular global single-layer dimension-2 maps, declared base radius, fixed height, signed latitude/longitude step, exponent (default -1), COSZ or NONE metadata, TEC and optional RMS. Longitude coverage may include a duplicated 360-degree endpoint or omit it. Parse fixed-width I5 cell values and treat 9999 as missing before applying the exponent. Negative TEC is preserved at ingestion but unusable in the provider; negative RMS is rejected. RMS may omit its epoch; associate by map number, check epoch if present. Reject inconsistent geometry, incomplete rows, unsupported data records, dimensions and mapping conventions. Header auxiliary DCB is not decoded. IONEX 1.1, height maps, QFAC, regional longitude grids and compressed input are outside this initial subset.

GimProvider owns products in explicitly ordered precedence, first product wins for duplicate epochs (including overlapping daily maps). Use the same declared base radius, shell height and producer mapping label across products; grid resolution may differ. A different analysis center or final/rapid class is not automatically compatible just because these fields match: callers must select homogeneous products deliberately. The default is sun-fixed temporal interpolation with max bracket gap 7200 s, configurable; earth-fixed is an explicit alternative. At exact map epoch use that map alone. Use periodic longitude interpolation, ignoring a duplicate terminal longitude column in favor of the first column. All positively weighted TEC cells must be available and nonnegative. No extrapolation, nearest-cell substitution, or silent fallback. Optional RMS uses the same interpolation weights if every positively weighted RMS exists; interpret as a mapped RMS indicator, not a calibrated independent observation variance. Return both source IDs and bracket epochs, IPP coordinates, VTEC, mapping and L1 delay. Use the spherical thin-shell approximation with geodetic latitude and neglect receiver height for GIM; COSZ and NONE both use the explicit standard spherical consumer mapping (NONE does not prove the producer used it). No automatic modified mapping selection. Exact poles and high latitude coverage edges are subject to the spherical and grid assumptions.

look_angles converts receiver-to-satellite ECEF LOS in reception axes to local azimuth clockwise from north and elevation. Zenith/nadir azimuth is conventionally zero. The baseline saastamoinen_delay_m uses explicit surface pressure, temperature and RH, zenith hydrostatic/wet terms and simple cosecant mapping; ellipsoidal height approximates orthometric height, supported elevation >=5 degrees. No weather retrieval or geoid model, precise wet/hydrostatic mapping, gradients or automatic standard atmosphere. Pass GIM delay and neutral delay into PathCorrections; rates remain absent until computed along the time-varying LOS or explicitly approximated by the caller. No automatic Klobuchar fallback. Klobuchar coefficient ingestion/comparison and dual-frequency estimation remain subsequent work. No precision claims without real final-product validation.

## Planned Phase 1.5.3: two product modes and one-way fallback

Accepted requirement: support Broadcast (LNAV-first common orbit/clock plus selected broadcast TGD and CNAV ISC) and Precise Orbit & Clock (SP3 orbit, CLK clock, compatible Bias-SINEX OSB or DCB). Retain the current broadcast baseline including its documented L1 TGD-only approximation and optional CNAV orbit fallback. In precise mode obtain code bias in the actual precise clock datum, mapping exact signal identities to observation codes and honoring units, signs, validity intervals and reference observables. DCB requires sufficient independent constraints and a compatible clock reference to recover observable-specific biases; an underdetermined conversion is unavailable. Do not add broadcast TGD/ISC to an already compatible precise code correction. Phase OSB support for ambiguity fixing is a separate requirement; code OSB does not correct carrier phase. Reconcile coordinate frame, time scale, satellite center-of-mass versus antenna phase center, ANTEX, relativity convention, interpolation and clock discontinuities before accepting a precise bundle. SP3 clock values alone are not an implicit replacement for the configured CLK in this mode.

When precise coverage, interpolation, required bias availability or product compatibility fails, permit explicit one-way degradation to Broadcast if enabled. The fallback selects an entire compatible orbit/clock/code-bias bundle, not SP3 with broadcast TGD/ISC or a broadcast clock with precise OSB. Hold the selection fixed across the signals of one satellite and through transmit-time iterations and a local linearization. Proposed conservative initial policy: use a common product mode for the entire solution epoch, switching to Broadcast when the required precise bundle is unavailable and fallback is enabled. Satellite-level mixing is a future optimization only after a common reference/datum alignment is demonstrated or modeled explicitly. A missing required code bias can trigger this policy; a legitimately absent measurement or unused signal is not a product failure. Health, tracking and other observation eligibility checks still apply; fallback must not resurrect rejected observations. If both modes are unavailable, return an explicit failure or exclude affected observations under a documented policy, not a zero correction. Recovery to Precise is permitted at subsequent epoch boundaries only within a run configured for Precise. No automatic upgrade in a Broadcast run.

Product-mode transitions may create range and phase-model discontinuities, even with compatible within-mode bias products. Reconcile common clock datum and signal-dependent bias differences; for later stateful estimators, perform a justified state/covariance transformation or reset/reinitialize affected clock, ambiguity and ionosphere/bias states rather than treating a product switch as a physical motion or cycle slip. Do not carry integer ambiguity fixes across unverified datum changes. Preserve selected mode, reason, product identities, coverage and transition metadata. Ionosphere/troposphere provider selection remains independent of orbit/clock product mode; GIM need not be disabled by a broadcast fallback. This is a roadmap/design requirement only; no SP3/CLK/Bias-SINEX reader or fallback implementation yet.
