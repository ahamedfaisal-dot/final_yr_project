# CubeSat RF

## Current direction: self-aware environmental RF scanner

```bash
python3 rf/envscan.py
```

Report page: `data/survey/report.html`. Method, results and limits: [ENVSCAN](docs/ENVSCAN.md).

---

## Earlier step: detecting activity with the telescopic dipole

```bash
python3 rf/emission.py record NAME --seed 31      # use a new name and seed each time
python3 rf/shift_detect.py test NAME              # frozen detector
```

Early result and failures are in [the experiment log](docs/EXPERIMENT_LOG.md). It detects
"some Pi activity" from a frequency shift near 100.7 MHz. It cannot tell loads apart, and
the signal path is not yet verified. Do **not** run `shift_detect.py learn` before the
planned tests: it replaces the frozen model. Results are not sent to the C6 yet.

The HF material below is the earlier direction, kept for reference.

---

# Earlier direction: HF event detector

```
HF wire antenna -> RTL-SDR -> Raspberry Pi (detect + label) --USB--> Glyph C6
```

## Run

```bash
python3 rf/hf_detect.py --simulate iono_fade    # test without signals
python3 rf/hf_detect.py                         # real SDR
python3 rf/hf_detect.py --port /dev/ttyACM0     # real SDR, send to the C6
```

C6: upload `firmware/hf_receiver/hf_receiver.ino` with **USB CDC On Boot: Enabled**.
Put your LoRa code in `onEvent()`. Event logs are saved in `data/hf_events/`.

Event names and their meanings are listed at the top of `rf/hf_detect.py`.

## The idea: frequency-law fingerprint

When most signals fade together, the detector asks which pattern the drop sizes fit:

| Pattern | Label |
|---|---|
| Drop in dB falls as frequency^-1.5 (the scaling in NOAA's D-RAP model) | `IONO_LIKE` |
| About the same drop at every frequency | `FLAT_FADE` (suspect equipment) |
| Neither, or too little data | `UNSURE_FADE` |

Signals lost in the noise count as "dropped at least this much". Both fit errors are sent
to the C6, so the receiver can see how strong the decision was.

**Novelty claim (candidate, not proven):** a low-cost HF receiver that tests each wide fade
against a physics frequency law and a flat-loss alternative, and can answer "unsure".
The law itself is established. Limited web searches found no matching implementation;
search IEEE Xplore, Google Scholar, HamSCI work and patents before claiming novelty.

### Simulation (`python3 tests/eval_frequency_law.py`, 3000 trials per row, %)

| True case | Old rule: wide fade | New: IONO_LIKE |
|---|---|---|
| Flare, identical paths | 93.1 | 99.4 |
| Flare, 15 % path scatter | 91.1 | 77.9 |
| Flare, 30 % path scatter | 90.4 | 22.0 |
| Flare, 50 % path scatter | 86.9 | 3.0 |
| Equipment flat loss | 100.0 | 0.0 |
| Unrelated random fades | 75.4 | 0.3 |

Not a like-for-like score: the old rule only says "wide fade", the new one names a pattern.
Flare cases were generated from the same law being tested, and equipment loss was assumed
flat. So this is **not** evidence of real flare detection. With more path scatter the test
mostly answers `UNSURE_FADE`, so it misses many flares.

**To reduce path scatter:** where possible, track one transmitter site on several
frequencies. Paths can still differ between frequencies.

## Sun calibration (research feature, simulation only)

Learns each signal's own daytime sensitivity and uses it instead of the generic law.
Needs 3+ usable days with an unchanged antenna and setup. Every run saves each tracked
signal to `data/levels/`.

```bash
python3 rf/sun_calib.py data/levels/live_*.csv --lat YOUR_LAT --lon YOUR_LON
python3 rf/hf_detect.py --weights data/sun_weights.json
```

A match is labelled `SUN_LIKE`; the sloped-fit error is then in the `iono_err` field.
It can do **worse** than the generic law. See [the paper plan](docs/PAPER_PLAN.md).

## Message

`$HF,seq,event,freq_kHz,drop_dB,faded,tracked,noise_dB,bursts,iono_err,flat_err,quality*CRC`

`freq_kHz` and `drop_dB` describe the most-faded signal (0 if none). `faded` and `tracked`
count signals. `noise_dB` is the largest change in background noise. `bursts` counts short
pulses. `iono_err` and `flat_err` are fit errors in dB (-1 = not computed). `quality` is `OK`, `LOWPOWER` (undervoltage at that moment) or `SIM` (fake data).
CRC is CRC-16/CCITT-FALSE over the text between `$` and `*`.

## Tested on 30 Nov 2026

- Eight simulated IQ cases (normal, iono-like, flat, uneven, one station off, local noise,
  bursts, receive drop) each gave the intended label. They are simple synthetic signals.
- C6 parser compiled on the Pi, over a virtual serial port: 12 event types accepted,
  corrupted and truncated lines rejected. **Not compiled for or run on a real C6.**
- Live SDR: first run `LEARNING` then `NO_SIGNALS`; a later 12-cycle run tracked 2 peaks
  and read `NORMAL`. Those peaks are unidentified. About 9 s per cycle; learning ~90 s.
- **Not yet tested on real HF signals.** Thresholds will probably need tuning.

## Limits

- Needs signals at least 15 dB above the noise that stay put long enough to be learned.
- `IONO_LIKE` is not proof of a flare. Other effects, including normal day/night changes,
  can also be frequency-dependent. Check NOAA X-ray data at the same time. Some equipment
  faults are not flat and will not be labelled `FLAT_FADE`.
- The law test needs 4+ tracked signals, 3+ still above the noise, and a highest/lowest
  frequency ratio of at least 1.5.
- The SDR listens to one band at a time, so short bursts can be missed.
- A fade must develop faster than the ~18 min baseline can follow.
- Novelty is unproven; do a literature search before claiming it.

`docs/RF_ARCHITECTURE.md` is an earlier draft (switching-load idea, VHF/UHF) and does not
describe this HF detector. Antenna test tools are in `tools/`.
