# Vibration Trend Classification

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/keyi898/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/keyi898/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun)

An entry in make.fun's [Vibration Trend Classification bounty](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

Given an irregularly sampled vibration series, it classifies the underlying
trend as `sustained_rise`, `step_stable`, `spike_recovery`, `no_change` or
`insufficient_data`, and estimates the onset time of any change. Pure
Python 3 standard library, fully deterministic.

## Run locally

```sh
mkdir -p out
MAKEFUN_INPUT_DIR=<input-dir> MAKEFUN_OUTPUT_DIR=out python3 main.py
```

`MAKEFUN_INPUT_DIR` defaults to `/input` and `MAKEFUN_OUTPUT_DIR` to
`/output`. Every `.in` file in the input directory is answered with a
matching `.out` file.

## How it works

1. **Floor separation.** Low inactive readings form a cluster far below the
   operating levels; the widest multiplicative gap in the sorted values
   marks the boundary (guarded so a genuine abrupt step is not mistaken
   for a floor). Rules A (fewer than 15 active readings) and B (active
   span under 14 days) are applied on the active readings.
2. **Cleaning.** Isolated glitches (readings that disagree with their
   neighbours and never recur nearby) are dropped, and brief restart
   transients — short hot runs that decay back to the surrounding level —
   are masked so they cannot inflate level estimates.
3. **Envelope.** At each grid time the 75th percentile of log-values
   within ±2.5 days tracks the operating level through daily/weekly
   cycles and recurring operating levels while resisting heavy-tailed
   noise.
4. **Classification.** Early, late and peak envelope levels decide
   between a lasting rise, a step to a plateau, a spike that recovers,
   and no change; the tail-departure rule C is checked before settling
   on `no_change`.
5. **Onset.** The estimate anchors where the envelope reaches halfway to
   its new level (sustained in the raw readings, so restart blips cannot
   anchor it), walks back to the local departure band, then refines on
   the raw readings: the first reading whose forward median clears the
   band, stays clear for a week, and is confirmed by the following
   five days' median.
