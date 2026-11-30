# Self-aware environmental RF scanner

Receive only. Nothing is demodulated or decoded.

```
dipole -> RTL-SDR -> Raspberry Pi: discover, self-check, clock check, compare -> USB -> Glyph C6
```

## Run

```bash
python3 rf/envscan.py --selftest          # synthetic check, no SDR needed
python3 rf/envscan.py                     # scan (about 6 to 7 minutes in our runs)
python3 rf/envscan.py --null              # control: self-load never starts
python3 rf/envscan.py --port /dev/ttyACM0 --changes-only
```

Open `data/survey/report.html` for the latest report. Bands are set in `BANDS` at the top
of `rf/envscan.py` (default 96-102, 444-447, 952-956 MHz). Avoid other work on the Pi
during a scan, because it is also load.

C6: `firmware/rf_receiver/rf_receiver.ino`, with **USB CDC On Boot: Enabled**.

## Two self-checks

1. **Active (SELF):** switch the Pi's memory load in random order (24 steps). Track each
   signal's frequency and strength. Threshold: 99th percentile of the largest shuffled
   statistic in the window. A response must repeat, same direction, in a second probe.
2. **Passive (CLOCK):** read the display mode from `kmsprint`. Near each pixel-clock
   harmonic, test whether signals are spaced by the line rate (Rayleigh test, p <= 1e-4,
   5+ signals, common offset within 30 ppm). Spacing and centre come from the Pi's
   settings, not from fitting the signals. A family is sent to the C6 as **one line**.

Labels: `SELF`, `CLOCK`, `NOLINK` (no link found, **not** proof of external), `UNSURE`.

## Results, 30 Nov 2026 (one Pi, one place, one evening)

| Run | Code state | Outcome |
|---|---|---|
| Scan 1 (seed 101) | 8 dB detection limit, no clock check | 40 entries; 1 SELF at 100.7365 MHz (-38.1 kHz, 2 probes) |
| Scan 1 re-analysed | clock check added | 39 after removing a window-edge duplicate; 33 of 33 near 445.5 MHz CLOCK. **Development data**: the idea came from this scan |
| Scan 2 (seed 202) | frozen with clock check | **34 of 34** near 445.5 MHz on the grid, p = 5.2e-15, offset -1.6 kHz; 5 NOLINK; **missed the SELF signal** |
| Scan 3 (seed 303) | limit lowered to 7 dB because of that miss | flagged 100.7465 MHz SELF (-33.0 kHz, 2 probes), then **the SDR stalled**; incomplete |
| Retry of seed 303 | | failed at the first capture: SDR sending no data; a software USB reset did not help |

After the SDR was replugged, two complete runs with the same unchanged code
(SHA-256 `d74ee4cc...91732`, which adds only stall handling to the 7 dB version):

| Run | SELF | CLOCK (members / tested) | NOLINK | UNSURE |
|---|---|---|---|---|
| Control, seed 404 (load never started) | **0** | 36 (36 / 37), p = 6.2e-16 | 6 | 0 |
| Normal, seed 505 | **1**: 100.7380 MHz, -38.6 kHz, 2 probes | 31 (31 / 32), p = 4.7e-14 | 5 | 1 (955.0025 MHz, intermittent) |

In the control, a signal at 100.7725 MHz was listed as NOLINK. It is near where the
load-linked signal sat when idle in earlier recordings.

Signal counts ranged from 38 to 42 across complete scans. Weak signals near the limit come
and go, so `NEW` and `GONE` are **not reliable** for them.

Over the three new-data scans since the clock check was added (seeds 202, 404, 505), the
family was found every time: 34/34, 36/37, 31/32, offset -1.2 to -1.7 kHz.

Correction: after the stall, a short manual `rtl_sdr` test (524288 samples to a file) did
not exit although data was arriving. It does not show the SDR had stopped sending data.
The 30 s timeout during the scan was real; its cause is unknown.

Scan 2: 369 s, 153 captures, 2 undervolted. Report lines: 412 bytes (9 lines).
Discovery-pass raw samples: 36.9 MB. The byte comparison is not a fair compression
ratio, since the report keeps only summaries. Family grouping replaced 34 signal lines
with 1.

In scan 2, `GONE` 100.7365 MHz is the miss. `GONE` 445.5 MHz comes from the duplicate in
the earlier baseline. Neither shows that a transmitter stopped.

Display at the time: 1920x1080 at 60 Hz, pixel clock 148.500 MHz, 2200 pixels per line,
line rate 67.500 kHz; 3 x 148.5 = 445.5 MHz.

Also checked: synthetic self-tests passed (moving, steady and bursty signals; a control
with no load; a line-rate comb; 500 random signal sets and a wrong spacing rejected).
The C6 parser, compiled on the Pi, accepted 9 real report lines and rejected 2 damaged
ones. It has not been compiled for or run on a C6.

In the screenshot of the scan 2 report, one stretch near 953.3-953.5 MHz is drawn flat at
the bottom of the chart. Not investigated. Some visible comb teeth have no marker; they
were not listed as signals.

## Not established

- The false-alarm **rate** of `SELF`: only one control run, which had none.
- How reliably `SELF` is found: with the final code, one complete normal run.
- Whether the 445.5 MHz family changes when the display mode changes. This is the key test.
- Where the family radiates from (Pi, cable or monitor), or whether it enters through the
  antenna.
- The clock check covers only the HDMI display timing; other internal sources are not
  tested and will show as `NOLINK`.
- Weak signals near the detection limit can be missed from one scan to the next.
- `SELF` only reflects response to a memory load.

## Decisive next experiment: predict, then measure

The monitor lists a 1920x1080 at 50 Hz mode with the same 148.500 MHz pixel clock and
2640 pixels per line, so the line rate becomes **56.250 kHz**. Prediction, written before
the test: the family stays centred near 445.5 MHz and its spacing changes from 67.5 to
56.25 kHz. Scan at 50 Hz, then return to 60 Hz and scan again. If the spacing stays at
67.5 kHz, the display explanation is wrong.

## Novelty position

Not new: RTL-SDR/Pi spectrum sensors that report features (for example
[ElectroSense](https://arxiv.org/pdf/1703.09989)), switching off own equipment to find
self-noise ([a guide](https://rfessentials.com/rf-knowledge-base/how-do-i-use-a-spectrum-analyzer-to-locate-the-source-of-an-interfering-signal-i/)),
emanations from video display links (long studied, often under the name TEMPEST), and
finding activity-modulated emissions ([FASE](https://faculty.cc.gatech.edu/~milos/Papers/2015_ISCA_FASE.pdf)).

**Candidate contribution:** a low-cost scanner that, without manual work, checks each
detected signal against its own activity and its own clock settings, confirms or
statistically tests the result, labels it, and sends a family as one record. My limited
searches did not find this combination. That is not proof of novelty. I did not search
specifically for the display-timing check.
