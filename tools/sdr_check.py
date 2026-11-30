#!/usr/bin/env python3
"""RTL-SDR health check (receive only). Needs numpy and the rtl-sdr package.

1. Pi power status (undervoltage invalidates RF measurements).
2. Gain ladder: RMS level and ADC clipping.
3. Tuning check: find the strongest signal near each target from two different
   tuner offsets. A real RF signal stays at the same absolute frequency; a
   receiver-internal artefact moves with the tuner.

Levels are dBFS (relative to ADC full scale), not calibrated dBm.
"""
import argparse
import subprocess
import sys

import numpy as np

FS = 2_048_000
NFFT = 4096
SETTLE = 262_144  # samples discarded after tuning


def capture(fc, gain, secs=1.0):
    n = int(FS * secs) + SETTLE
    cmd = ["rtl_sdr", "-f", str(int(fc)), "-s", str(FS), "-g", str(gain), "-n", str(n), "-"]
    p = subprocess.run(cmd, capture_output=True, timeout=30)
    raw = np.frombuffer(p.stdout, np.uint8)
    if len(raw) < 2 * n * 0.9:
        sys.exit("capture failed:\n" + p.stderr.decode(errors="replace"))
    return raw[2 * SETTLE:]


def spectrum_db(raw):
    v = (raw.astype(np.float32) - 127.5) / 127.5
    x = v[0::2] + 1j * v[1::2]
    x = x[: len(x) // NFFT * NFFT].reshape(-1, NFFT)
    w = np.hanning(NFFT)
    p = np.abs(np.fft.fftshift(np.fft.fft(x * w, axis=1), axes=1)) ** 2 / w.sum() ** 2
    return 10 * np.log10(p.mean(axis=0) + 1e-20)


def strongest(db, fc):
    """Return (frequency Hz, dB above floor) of the strongest ~100 kHz channel."""
    d = db.copy()
    d[NFFT // 2 - 6 : NFFT // 2 + 7] = np.median(db)  # remove DC spike
    s = 10 * np.log10(np.convolve(10 ** (d / 10), np.ones(200) / 200, "same"))
    floor = np.percentile(s, 20)
    s[:250] = s[-250:] = -999  # ignore filter roll-off at the band edges
    i = int(np.argmax(s))
    return fc + (i - NFFT // 2) * FS / NFFT, float(s[i] - floor)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targets", type=float, nargs="+", default=[96.0, 445.5, 954.4],
                    help="MHz; use frequencies where you expect a steady signal")
    ap.add_argument("--gain", type=float, default=36.4)
    args = ap.parse_args()

    try:
        t = subprocess.run(["vcgencmd", "get_throttled"], capture_output=True, text=True).stdout
        flags = int(t.split("=")[1], 16)
        state = ("UNDERVOLTAGE NOW" if flags & 0x1 else
                 "undervoltage since boot" if flags & 0x10000 else "OK")
        print(f"power: {state} ({t.strip()})")
    except (OSError, IndexError, ValueError):
        print("power: could not read (not a Raspberry Pi?)")

    print("\ngain ladder at 100 MHz")
    for g in (19.7, 36.4, 49.6):
        raw = capture(100e6, g, 0.5)
        clip = 100 * np.mean((raw == 0) | (raw == 255))
        print(f"  {g:5.1f} dB  rms={raw.astype(float).std():5.1f} counts  clipped={clip:.2f}%")

    print("\ntuning check (two tuner offsets per target)")
    for mhz in args.targets:
        res = []
        for off in (-0.35e6, 0.45e6):
            fc = mhz * 1e6 + off
            res.append(strongest(spectrum_db(capture(fc, args.gain)), fc))
        (f1, s1), (f2, s2) = res
        if min(s1, s2) < 6:
            verdict = "no clear signal"
        elif abs(f1 - f2) <= 100e3:
            verdict = "SAME FREQUENCY (real signal, tuner agrees)"
        else:
            verdict = "differs (bursty signal or artefact; try again)"
        print(f"  {mhz:7.1f} MHz: {f1/1e6:.3f} (+{s1:.1f} dB) / {f2/1e6:.3f} (+{s2:.1f} dB)  {verdict}")


if __name__ == "__main__":
    main()
