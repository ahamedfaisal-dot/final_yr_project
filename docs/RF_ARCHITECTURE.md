# RF Subsystem Architecture (Channel A) — Draft 1

Status: **design draft, waiting on the open questions in section 10.** Only the SDR health
check (`tools/sdr_check.py`) exists. The pipeline, link and C6 firmware are not written yet.

## 1. Scope

RF only: RTL-SDR → Raspberry Pi 5 → compact RF results → Glyph C6.
Raw IQ never leaves the Pi. The FPGA, ozone dosimeter and physical sensors are out of scope
here; the C6 forwards RF results to them or to LoRa as needed.

## 2. Measured state of the hardware (30 Nov 2026, on this Pi)

| Check | Result | Meaning |
|---|---|---|
| USB detection | `0bda:2838`, R820T-family tuner | OK |
| Dropped samples (`rtl_test`, your run) | 96 bytes at start, then 0 per million | OK for the short run |
| Tuning, two offsets per signal | 96.0, ~445.5, 954.4 MHz stayed at the same absolute frequency | Tuner is tuning correctly; `PLL not locked` did not prevent it |
| FM broadcast band, 40.2 dB gain | best peak ~12 dB above floor, most windows <7 dB | **Weak for FM.** Cause not yet known |
| Your `test.iq` (auto gain) | 21.5 % of samples clipped | **Do not use it for measurements** |
| Clipping at 100 MHz | 0 % at 36.4 dB; 2–3 % at 49.6 dB | Use fixed manual gain |
| Pi power | `throttled=0x50005` during captures, repeated "Undervoltage detected" | **Must fix before any experiment** |
| DVB TV driver | `dvb_usb_rtl28xxu` loads and re-attaches after each run | Works, but should be blacklisted |

Not verified: absolute frequency accuracy against a reference, absolute power (dBm),
long-run sample loss, and HF reception. The signals above were not identified.

### Fix first

1. **Power.** Use a 5 V / 5 A USB-C PD supply (official Pi 5 27 W). The Pi currently reports
   no 5 A supply and limits USB current. A phone tethered over USB may also be charging
   from the Pi. If you move it to Wi-Fi hotspot, **set up and test Wi-Fi before unplugging**,
   because your SSH/Tailscale access may depend on the tether.
2. **DVB driver** (needs your sudo password), then reboot:
   `echo 'blacklist dvb_usb_rtl28xxu' | sudo tee /etc/modprobe.d/blacklist-rtl-sdr.conf`
3. **Antenna.** Check both SMA ends and the dipole base. For an FM test, extend each element
   to about 75 cm and move near a window. Re-run `python3 tools/sdr_check.py --targets <local FM MHz>`.

## 3. What this receiver can and cannot see

- Tuner range is roughly 24–1766 MHz. A V3 also has direct sampling for about 0.5–24 MHz,
  where many switching-regulator fundamentals sit (to be tested).
- About 2.4 MHz of bandwidth at once (2.048 MS/s here). Wider coverage means hopping, so
  short bursts can be missed.
- 8-bit ADC, uncalibrated: report **dBFS and relative dB**, never dBm.
- **It cannot see the C6's 2.4 GHz Wi-Fi, BLE or 802.15.4.**
- The reference PDF lists ionosphere, solar-flare, solar-burst and meteor applications.
  Do not claim these with an indoor whip; they need dedicated antennas and validation.

## 4. The novel part: Code-Division Emission Attribution (CDEA)

### Problem with the PDF method

`C_RF = P_ON − P_OFF` is one subtraction. Any outside signal or gain drift between the two
captures appears as "coupling". It tests one subsystem at a time and gives no error bar.

### Method

The Pi and the C6 run a closed-loop experiment:

1. The Pi picks a **randomised on/off schedule** covering all combinations of k test loads
   (2^k "chips"; k = 4 gives 16).
2. For each chip the Pi sends a load mask. The C6 applies it and acknowledges. The Pi discards
   a guard interval, then measures the spectrum. No clock synchronisation is needed.
3. For every frequency bin f, with `P(f,n)` the linear power in chip n and `x_i(n) = ±1` the
   state of load i:

   `E_i(f) = (2/N) · Σ x_i(n) · P(f,n)`

   This is the mean power ON minus OFF for load i, balanced over all states of the others.
   Products `x_i·x_j` give **interaction terms**: emissions that change only when two loads
   interact (for example through a shared supply rail).
4. **Self-calibrating threshold.** Correlate the same data with many shuffled codes that drove
   nothing. Their spread is the measured chance level. A detection must exceed it, with
   correction for the number of bins tested. Then require it to repeat in a second cycle.
5. The significant bins form the **emission fingerprint** of each load, with its uncertainty.

### Why it matters for FDIR: RF as an independent witness

After enrolling a healthy baseline, each commanded action is checked against RF evidence:

| Result | Meaning |
|---|---|
| `MATCH` | Fingerprint agrees with baseline |
| `MISSING` | Load commanded on, expected emission absent (possible silent failure) |
| `DRIFT` | Emission changed in frequency or strength (possible degradation) |
| `UNEXPLAINED` | Persistent emission not explained by any load (external or unknown) |
| `INCONCLUSIVE` | Too noisy, clipped, undervolted or samples lost: no verdict |

These are hypotheses to test with fault injection, not proven diagnoses. The results could be
a second opinion beside current sensing and the FPGA FDIR.

### Honest novelty position

- **Already known:** ON/OFF comparison; lock-in/correlation detection; factorial experiment
  design; EM-emanation anomaly detection in embedded systems. [FASE (ISCA 2015)](https://faculty.cc.gatech.edu/~milos/Papers/2015_ISCA_FASE.pdf)
  already alternates processor activity to find the emissions it modulates.
- **Candidate contribution:** simultaneous, randomised, closed-loop attribution of several
  subsystems on a low-cost SDR, with a measured false-alarm threshold, interaction terms,
  and the fingerprint used as an FDIR witness in a CubeSat-style system.
- A few web searches found no exact match. **That does not prove novelty.** Search IEEE Xplore
  and Google Scholar, and check patents, before writing "novel" in a paper.

### Limits and the go/no-go test

- It only works if switching a load changes RF power that the antenna can pick up. This is
  **unproven on your hardware**. Experiment 0: switch one load, 100+ chips, and see whether
  any bin beats the shuffled-code threshold. If not, move to a near-field probe or try HF
  direct sampling. If still nothing, report that and fall back to passive features.
- Longer runs average out noise, but drift and bursty outside signals limit the gain.
- Mean-power correlation misses emissions that shift frequency without changing a bin's
  average meaningfully. Fingerprints depend on antenna position: fix it mechanically.
- Only switch **non-critical** loads. Never toggle the Pi, the SDR, the C6, the FPGA, or the
  ozone-measurement LED during a reading.

## 5. Architecture

```
 test loads ◄──── MOSFET switches ◄──── Glyph C6 ──── sensors (I2C), FPGA (UART), LoRa
     │                                    ▲   │
     │ RF emissions            load mask  │   │ ack, health, veto
     ▼                          + results │   ▼
  antenna / near-field probe          UART, 3.3 V, binary frames + CRC
     │                                    │   │
     ▼                                    │   │
  RTL-SDR ──USB──► Raspberry Pi 5 ────────┴───┘
                    1. acquire      fixed gain, drop retune transients
                    2. condition    DC removal, clip and sample-loss gate
                    3. spectrum     windowed, averaged FFT
                    4. passive      power, noise floor, CFAR peaks, occupancy,
                                    persistence, spectral kurtosis
                    5. CDEA         schedule, correlate, shuffled-code threshold
                    6. witness      compare with baseline fingerprint
                    7. outputs      SQLite/CSV log, dashboard, compact frames
```

Two modes share one SDR, so they take turns:

- **Survey (passive):** hop across chosen bands and produce the PDF's RF features.
- **Attribution (active):** dwell on a few candidate windows and run CDEA, one schedule per
  window. At about 250 ms per chip, 16 chips take about 4 s per cycle (estimate).

The Pi can retune on the fly through `rtl_tcp` (installed) bound to localhost only.

## 6. Pi ↔ Glyph C6 link

### Recommendation: UART, not I2C

- The ESP32-C6 has **one** main I2C controller, usable as master *or* slave. Its second,
  low-power I2C is master-only. Your C6 must be I2C **master** for the BME280, INA219, TCS34725
  and others. Making it a slave to the Pi forces all sensors onto the LP I2C bus.
- It has two main UARTs: one for the Pi, one for the FPGA. USB serial/JTAG is separate and
  stays free for programming and debug.
- UART lets either side send at any time. I2C would need the Pi to poll.

SPI is a poor choice too: the C6 has one general-purpose SPI, which LoRa will likely need.

### Wiring (check the labels on your board first)

| Raspberry Pi 5 | Glyph C6 |
|---|---|
| Pin 8, GPIO14 TXD | GPIO17 (UART0 RX) |
| Pin 10, GPIO15 RXD | GPIO16 (UART0 TX) |
| Pin 6, GND | GND |

Both are 3.3 V logic. Do **not** join 3V3 or 5V between the boards; power the C6 from its own
USB supply, not from the Pi while the Pi is undervolted. Pin numbers for the C6 come from the
[CircuitPython board page](https://circuitpython.org/board/pcbcupid_glyph_c6/); I have not
checked them against a schematic.

On the Pi use **`/dev/ttyAMA0`**. `/dev/serial0` points to the debug connector (`ttyAMA10`).

If I2C is mandatory: C6 is slave (e.g. `0x42`) on GPIO4 (SDA) and GPIO5 (SCL), the Pi uses
pins 3 and 5, and sensors move to LP I2C on GPIO6/7, subject to library support.

### Protocol (proposed)

115200 baud, 8N1. Frame: `COBS( ver | type | seq | payload | CRC16-CCITT ) 0x00`.
Little-endian, fixed-size payloads. Bad CRC frames are dropped, including C6 boot messages.

| Type | Direction | Payload |
|---|---|---|
| `HELLO` | both | protocol version, number of loads, capabilities |
| `SET_MASK` | Pi → C6 | cycle id, chip index, load mask |
| `MASK_ACK` | C6 → Pi | cycle id, chip index, applied mask, status or veto reason |
| `RF_SUMMARY` (1 Hz) | Pi → C6 | uptime, band id, power and floor (0.1 dB), peak kHz, peak count, occupancy %, persistence, quality flags |
| `RF_ATTRIB` | Pi → C6 | cycle id, load id, verdict, top frequency kHz, effect (0.1 dB), score against threshold, quality flags |
| `RF_EVENT` | Pi → C6 | event type, frequency, strength, duration |

Safety: the C6 owns the loads. It only switches an allow-listed set, may veto any request,
and restores the normal state if no valid frame arrives for 2 s. `SET_MASK` needs an
acknowledgement; a missed or vetoed chip invalidates that cycle.

For LoRa, the C6 sends only the latest summary and verdicts (target under 32 bytes).

## 7. Software layout (planned)

```
cubesat/
  tools/sdr_check.py      exists
  rf/acquire.py           rtl_tcp client, retune, quality gate
  rf/features.py          passive RF features
  rf/cdea.py              schedule, correlation, threshold, fingerprint
  rf/link.py              frames over UART
  rf/main.py              mode scheduler and logging
  firmware/glyph_c6/      load switching, link, watchdog
  tests/                  synthetic IQ and protocol tests
```

NumPy (installed) is enough for the core. SciPy, Flask and Plotly are not required yet.

## 8. On "AI model"

No trained model is needed for the first version: CDEA is statistical, explainable and needs
no training data. After labelled recordings exist, compare it against a simple One-Class SVM
or isolation forest on the passive features. That comparison would show whether CDEA adds
value. The SNN stays on the FPGA for physical sensors, as in the PDF.

## 9. Validation plan

| # | Test | Pass condition (set numbers before running) |
|---|---|---|
| 0 | One switched load, go/no-go | Repeatable detection above shuffled-code threshold |
| 1 | All loads idle, run the schedule anyway | False-alarm rate matches the chosen target |
| 2 | Known test emitter (e.g. low-power clock from a GPIO on a short wire) | Correct load and frequency |
| 3 | CDEA vs single ON − OFF, same total time, with outside interference | CDEA has fewer false attributions |
| 4 | 2–4 loads at once | Correct attribution; interactions reported |
| 5 | Injected faults: disconnected load, changed PWM frequency or current | `MISSING` / `DRIFT`; record precision, recall, latency |
| 6 | Link: pull wire, reset C6, corrupt bytes | No false verdict; loads return to safe state |

Test 3 is the main evidence for the contribution. Any test emitter must be very low power,
with a short wire or into a load, to avoid interfering with licensed services.

## 10. Open questions

1. **Link:** is UART acceptable, or is I2C required (for example by your guide or rubric)?
2. **Loads:** which subsystems can the C6 safely switch (PMS5003, LEDs, LoRa standby, buzzer,
   motor, buck converter, dummy load)? Do you have logic-level MOSFET modules?
3. **Antenna:** is a near-field probe possible (a small shielded loop on a coax pigtail)?
4. **SDR:** is it an RTL-SDR Blog V3 (the label suggests so)? Do you have a USB extension cable?
5. **Hardware on hand:** which of the Glyph C6, LoRa module (which frequency), Tang Nano 9K and
   sensors do you have now?
6. **Firmware:** Arduino or ESP-IDF for the C6?
7. **Goal:** college project, paper or competition? What is the deadline?
8. **Power:** can you get the 27 W supply?
