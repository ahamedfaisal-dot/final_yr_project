# Experiment log: activity detection with the telescopic dipole (30 Nov 2026)

Setup: Raspberry Pi 5, RTL-SDR (labelled V3), telescopic dipole as set up by the user
(rods near parallel in the last photo seen), 100.57 + 0.13 MHz tuning, gain 36.4 dB.
Each step: 0.8 s wait, 0.5 s capture. Loads are Pi **software activity** (`mem`, `cpu`),
not separate hardware. 48 steps per recording: all 4 combinations, 12 times, random order.

## 1. Pilot (`tools/pilot_onoff.py`, one load: memory, 32 steps, runs A, B, NULL)

Repeated bins near 100.68–100.73 MHz (A mean +7.0 dB, B +8.3 dB); NULL passed none.
Nothing repeated at 148.5, 445.5 or 480 MHz.

## 2. Fixed-frequency-bin fingerprints (`rf/emission.py`) — FAILED

Trained on `train1`, `train2`.

| Test recording | mem correct / wrong / unsure | cpu |
|---|---|---|
| `test1` (switched) | 29 / 19 / 0 | 48 unsure (no fingerprint) |
| `null1` (nothing switched) | 23 / 25 / 0 | 48 unsure |

It gave confident answers on the null run, so its unsure rule did not protect it.
The synthetic self-test had passed; it did not include a drifting signal.

## 3. Cause found

A narrow signal is present even when idle. It moved down by roughly 25–45 kHz during
memory activity (more in some comparisons) and drifted between and within recordings.
Fixed bins cannot follow it. `test1` and `null1` were used in this diagnosis, so they
**do not count** as tests of the next method.

## 4. Frequency-shift detector (`rf/shift_detect.py`)

Trained on `train1`, `train2` only (threshold 20.0 kHz, training balanced accuracy 0.833).
Model and code were saved and hashed before the new recordings were made; hashes were
unchanged afterwards:

- model `9f3730d12295cd62c42b0a7431114e65923d49fc1c8bd06d3b1c1d38c1908974`
- code `8af27df7908d024667bf6ddac02341631e4192f23ec1227f17491867c8d19748`

Forced active/idle decision, "any activity" versus idle:

| New recording | Correct | Balanced accuracy | Idle called active |
|---|---|---|---|
| `test2` | 47 / 48 | 0.986 | 0 / 12 |
| `test3` | 48 / 48 | 1.000 | 0 / 12 |
| `null2` (nothing switched) | nothing called active (0 / 48) | 0.500 (chance) | — |

By combination (both tests): mem 24/24, cpu 23/24, both 24/24.

**The unsure rule also failed here.** Training thresholds overlapped badly (idle 90th
percentile 78 kHz, active 10th percentile 36.5 kHz). It decided 25/48 and 27/48 steps
but only 12 of those were right in each test: it called active steps idle. It needs
redesign, and then **new** test data. The numbers above are the forced decision.

## 5. Power check

In `test2` and `test3`: active steps without recorded undervoltage 47/47 correct
(median shift 38.0 kHz); with undervoltage 24/25 (41.5 kHz). So recorded undervoltage
is not needed for the shift. The flag is read once after each capture, so short dips can
be missed, and load changes supply current even without a flag.

## What is NOT established

- **Radiated or through wires/hardware:** the antenna-disconnected run is not done.
- **Source of the signal** and why it moves.
- That the SDR itself is not shifting. A shift of about 40 kHz at 100 MHz (about 400 ppm)
  would be far outside what a 1 ppm TCXO allows, if this unit has one. Not checked
  against a second signal.
- **Different loads cannot be told apart** from this shift.
- Repeatability on other days, positions, reboots or boards. All recordings were made
  the same evening, within about an hour.
- The idle reference needs steps **known** to be idle close in time. Training idle data
  had large outliers that were not explained.
- Only 24 idle test steps, and steps in one recording are not fully independent.
- Frequency-modulated emanations are already studied, for example in the
  [follow-up to FASE](https://faculty.cc.gatech.edu/~milos/Papers/2017_TEMC_FindModSideChan.pdf).
  **This is not a new phenomenon.**

## Next

1. Antenna disconnected: record `ant_off1`, test it. Then reconnect and record again.
2. Other days and positions, with a proper power supply, with the frozen detector.
3. Redesign the unsure rule using training data only; test on new recordings.
4. Real external loads via the C6, to see whether any have distinct signatures.
