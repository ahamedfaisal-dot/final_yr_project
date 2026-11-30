# Paper plan: sun-calibrated HF fade classification

Status 30 Nov 2026: **method and simulation only. No real-signal results.**
Not ready to submit as an experimental result. Publication cannot be guaranteed.

## Working title

*Using the Sun as a Calibration Source: Per-Path Sensitivity Learning for Classifying HF
Signal Fades on a Low-Cost Receiver*

## Problem

A generic frequency law (absorption in dB about f^-1.5) assumes the monitored paths are
alike. Broadcast paths differ in length, angle and sun position. In our simulation, flare-like
detection by the generic law falls from 98 % to 7 % as path variation rises from 0 to 50 %.

## Hypothesis

H1. Each signal's repeatable daytime absorption, `w`, can be learned from ordinary days.
H2. `w` predicts that signal's **relative** response to a flare better than f^-1.5 alone.

H1 and H2 are untested on real data. **H2 is the paper's central risk.**

## Method

1. Log every tracked signal over several days with a fixed antenna and setup.
2. Per signal and day, fit `level = offset - w * cos(zenith)^0.75` (robust, 15 min medians).
3. Accept `w` only if positive, from 3+ days, with day-to-day spread at most 0.35.
4. During a wide fade, fit `drop = k * w` and `drop = constant`.
5. Report `SUN_LIKE`, `FLAT_FADE` or `UNSURE_FADE`.

## Proposed contributions (candidates)

1. Per-path flare-pattern weights learned without needing any flare.
2. A three-way decision against a flat-loss alternative that can answer "unsure".
3. A study of when per-path calibration helps and when it hurts.

## Simulation results

`python3 tests/eval_sun_calibration.py` (400 trials per row, 8 signals, % of trials).
"Mismatch" is how far flare response departs from what daily behaviour predicts.

| Path variation | Mismatch | Days | Flare found: generic | Flare found: sun |
|---|---|---|---|---|
| 0 % | 0 % | 5 | **98.2** | 73.2 |
| 15 % | 0 % | 5 | **84.8** | 74.2 |
| 30 % | 0 % | 5 | 29.2 | **80.5** |
| 50 % | 0 % | 5 | 7.0 | **88.2** |
| 30 % | 15 % | 5 | 29.2 | **60.0** |
| 30 % | 30 % | 5 | 29.2 | 30.0 |
| 30 % | 50 % | 5 | **29.2** | 11.0 |
| 30 % | 15 % | 3 | 27.8 | **50.0** |
| 30 % | 15 % | 10 | 33.0 | **67.5** |

Flat losses and random fades were called flare-like in at most 1.0 % of trials in every row,
by either method. The 3 and 10 day rows have different random draws from the 5 day row.

**Reading:** sun calibration helps when paths differ and daily behaviour predicts flare
behaviour well. It is worse for near-identical paths and for large mismatch. These numbers
depend on assumed noise, absorption size and path variation, which are not measured.
The simulated daily data follow the model being fitted. This favours the method.

## Biggest threats

- Real daily strength changes also come from higher ionosphere layers, changing propagation
  modes, station schedules, power and antenna beams. These may swamp D-layer absorption.
- The sun angle is computed at the receiver, not where each path crosses the D layer.
- Signals lost in noise are left out of calibration, which can bias `w`.
- Changing antenna, position or setup invalidates the calibration.
- Normal sunrise and sunset changes can resemble the learned pattern.
- Flares are unpredictable, and there may be none suitable during your study.

## Experiments needed, in order

| # | Experiment | What decides it | Needs a flare? |
|---|---|---|---|
| 1 | Receive and **identify** 4+ stations (station, site, schedule) | At least 4 usable, frequency ratio 1.5+ | No |
| 2 | Log daytime for 2+ weeks, same setup | Data completeness | No |
| 3 | Calibrate on week 1, again on week 2 | Does `w` repeat? Compare with f^-1.5. **Tests H1** | No |
| 4 | Insert a known attenuator (record when and how much) | Is flat loss labelled `FLAT_FADE`? | No |
| 5 | Controlled local noise; leave quiet days running | False alarms per day | No |
| 6 | Compare event times with NOAA GOES X-ray data | **Tests H2**; report hits and misses | Yes |

Compare four methods on identical recordings: simple threshold, generic f^-1.5,
sun-calibrated, and optionally a small ML model if there is enough labelled data.
Fix thresholds before looking at test data. Report every flare in the period meeting a
criterion you set in advance, not only the successful ones.

If H1 fails, the method does not work as designed. A carefully measured negative result
could still be worth reporting, but acceptance is up to reviewers.
Without experiment 6 you can claim at most calibration repeatability and fault rejection,
not flare detection. A public archive of HF amplitude recordings could help test H2,
if it has several frequencies with enough history. HamSCI's
[time-station dataset paper](https://essd.copernicus.org/articles/15/1403/2023/essd-15-1403-2023.pdf)
is a place to start; suitability is not checked.

## Before claiming novelty

My web searches found no matching method. They were few and are not a literature review.
Search IEEE Xplore, Google Scholar, AGU journals (Space Weather, Radio Science), HamSCI
publications and patents. Try: *shortwave fadeout path calibration*, *broadcast riometer*,
*quiet day curve HF amplitude*, *solar zenith angle regression HF absorption*.

Starting references. I saw these only through search results and summaries, so open and read
each one, and check what it actually says, before citing:

- [NOAA D-RAP](https://www.ncei.noaa.gov/products/space-weather/ionospheric-program/d-region-absorption-prediction): frequency and zenith-angle scaling
- [Annales Geophysicae 2019](https://angeo.copernicus.org/articles/37/747/2019/angeo-37-747-2019.pdf): absorption response to flares; path-based measurements behave differently
- [Optimization of a shortwave fadeout absorption model](https://www.sciencedirect.com/science/article/pii/S1364682622000190): fitting an absorption model to riometer data
- [HF flare-effect experiment](https://www.sciencedirect.com/science/article/abs/pii/S027311770500013X): earlier automated multi-frequency monitoring

## Paper outline

Introduction; related work; system; calibration and decision method; simulation including
failure cases; field experiments; results; limitations; conclusion.

Share code and data. Check your venue's rules on disclosing AI assistance, and make sure you
understand and have re-run every result. Ask your guide to help choose a venue and avoid
predatory journals. Keep the CubeSat framing honest: this is a ground-based receiver.
