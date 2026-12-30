# Dec 18 Road-Test Benchmark Suite

Status: operational local suite for the `261218` ZED-F9K road test. NAV-PVT is an engineering comparison baseline, not independent ground truth.

## Purpose

Keep one frozen real-data reference for later algorithm work. The suite answers two questions:

1. How much each feature contributes on the same log: GNSS-only, loosely coupled ESKF, TDCP, ZUPT/ZARU, NHC, then RTS.
2. How the full stack dead-reckons through a GNSS outage, and how much RTS repairs that drift.

The raw log, broadcast navigation and IONEX stay outside Git. The committed artifacts are the suite definition, runner, metric helpers and frozen reference metrics.

## Dataset

| Role | Identity |
| --- | --- |
| Rover | `data/261218_dynamic/P4NAV-20261218073144-A.log`, SHA-256 `ce26163726291425331b7078d8e5d139198a3ed345d99bc0c05d6f95c287d831` |
| Session | 2026-12-18 07:31:44–07:55:26 UTC, GPS week 2449 |
| Relative time | Seconds since the first kept RAWX epoch, TOW 459129.001 s |
| Natural outage | Underground garage, about `t_rel = 1331–1415 s`, F9K `fixType = 1` |

Broadcast navigation and CODE GIM for day 352 must match the hashes in `benchmarks/dec18/suite.json`.

## Ablation ladder

Each later case keeps the previous loosely coupled settings and adds one feature.

| Case | Fusion | TDCP | ZUPT/ZARU | NHC | RTS |
| --- | --- | --- | --- | --- | --- |
| `gnss_only` | SPP + Doppler | | | | |
| `eskf` | ESKF with SPP + Doppler | | | | |
| `eskf_tdcp` | ESKF | yes | | | |
| `eskf_tdcp_zupt` | ESKF | yes | yes | | |
| `eskf_full` | ESKF | yes | yes | yes | |
| `rts_full` | ESKF + RTS | yes | yes | yes | yes |

Two-stage yaw alignment and lever-arm estimation stay enabled for every INS case. NHC still requires a calibrated body-to-vehicle rotation.

Schema v2 flags:

- `fusion.enable_tdcp`
- `fusion.enable_zupt`
- `fusion.enable_zaru`
- `ins.enable_nhc`
- `fusion.mode`: `gnss_only`, `loosely_coupled_eskf`, `loosely_coupled_rts`

Omitted flags default to true, so existing full-stack configs keep the previous behaviour.

## Outage cases

Simulated outages mask GNSS updates on half-open windows `[start_rel_s, start_rel_s + duration_s)` during RTK-Fixed urban driving:

| Window | Start `t_rel` (s) | Duration (s) |
| --- | ---: | ---: |
| `outage_30` | 740 | 30 |
| `outage_60` | 715 | 60 |
| `outage_120` | 705 | 120 |

The 30 s and 60 s windows avoid the known TDCP outlier near `t_rel = 803.8 s`. The 120 s window includes that outlier.

Each window is solved twice: `eskf_full` for causal dead reckoning, and `rts_full` for RTS repairment. The natural garage segment is scored on the unmasked `eskf_full` and `rts_full` runs.

## Metrics

RTK Fixed metrics use `carrSoln = 2`, `t_rel >= 10 s`, and exclude the NAV-PVT glitch `t_rel ∈ [316, 318] s`.

Reported slices:

- static `10–300 s`
- departure `300–400 s`
- drive `500–1310 s`
- garage `1331–1415 s` against F9K DR

Outage metrics are peak horizontal error, end-of-window error, 10 s post-window recovery median, and heading median while speed exceeds 1.5 m/s.

Quantiles use the same linear interpolation as `navref solve`.

## Run

```bash
cmake --build --preset release
python3 tools/run_dec18_benchmark.py \
  --navref build/release/navref \
  --navigation /path/to/BRD4.rnx \
  --ionex /path/to/COD0OPSFIN_20263520000_01D_01H_GIM.INX \
  --output-dir output/261218_benchmark
```

`--navigation` and `--ionex` are required. The runner hashes the inputs, loads or computes the clock calibration, writes one Schema v2 config per case, and produces `suite_metrics.json` plus `suite_report.md`. A reused clock-calibration JSON must match the current rover and navigation hashes. Compare a later algorithm against the frozen numbers with the same command; a change in sample count, a horizontal change larger than 0.05 m, or an outage heading change larger than 0.2 deg exits with status 2.

`--write-reference` replaces `benchmarks/dec18/reference_metrics.json` after an intentional baseline change.

## Reference

The frozen metrics live in `benchmarks/dec18/reference_metrics.json`. They are a regression baseline for this software stack, not a claim of independent ground truth.

Current frozen RTK Fixed horizontal median / RMS / P95, in metres:

| Case | n | Median / RMS / P95 | Drive RMS | Garage RMS |
| --- | ---: | --- | ---: | ---: |
| `gnss_only` | 944 | 1.130 / 2.079 / 4.392 | 2.622 | n/a |
| `eskf` | 1277 | 0.913 / 25.635 / 20.015 | 32.184 | 731.412 |
| `eskf_tdcp` | 1277 | 0.790 / 34.700 / 32.952 | 43.567 | 96.553 |
| `eskf_tdcp_zupt` | 1277 | 0.885 / 2.564 / 5.667 | 3.192 | 52.524 |
| `eskf_full` | 1277 | 0.876 / 2.619 / 6.035 | 3.260 | 14.958 |
| `rts_full` | 1005 | 0.836 / 2.417 / 4.705 | 2.665 | 14.917 |

On this log, ZUPT/ZARU is the main RTK-RMS contributor because the no-ZUPT filters coast through the stopped interval near `t_rel = 1160 s`. NHC mainly reduces garage DR error. RTS mainly repairs the simulated outages: 60 s peak horizontal error falls from 27.286 m to 5.041 m. The natural garage endpoint remains 18.243 m for both `eskf_full` and `rts_full`, because the log ends inside the garage.
