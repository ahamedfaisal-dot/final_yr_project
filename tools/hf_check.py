#!/usr/bin/env python3
"""HF reception check for RTL-SDR Blog V3 direct sampling (receive only).

Run once per antenna, with a label, then compare:
    python3 tools/hf_check.py whip
    python3 tools/hf_check.py wire
    python3 tools/hf_check.py --compare whip wire

Each window is captured at two tuner frequencies. Only narrow peaks seen at the
same absolute frequency in both are counted. A counted peak is not proof of a
radio station: receiver or local electronic spurs can pass this test too. Peaks
near fractions of the 28.8 MHz clock are flagged and left out of the count.
Reception changes with time of day, so run both antennas close together.
"""
import argparse
import datetime
import json
import pathlib
import subprocess
import sys

import numpy as np

FS = 2_048_000
NFFT = 16384  # 125 Hz bins
SETTLE = 262_144
THRESHOLD_DB = 15
WINDOWS = {  # name: centre MHz
    "MW broadcast": 1.2, "60 m / 5 MHz": 4.9, "49 m": 6.0, "41 m": 7.3,
    "31 m": 9.6, "10 MHz": 10.1, "25 m": 11.8, "22 m": 13.7,
}
LOG_DIR = pathlib.Path(__file__).resolve().parent.parent / "data" / "hf_check"


def capture(fc, secs=2.0):
    n = int(FS * secs) + SETTLE
    cmd = ["rtl_sdr", "-D", "-f", str(int(fc)), "-s", str(FS), "-n", str(n), "-"]
    p = subprocess.run(cmd, capture_output=True, timeout=30)
    raw = np.frombuffer(p.stdout, np.uint8)
    if len(raw) < 2 * n * 0.9:
        sys.exit("capture failed:\n" + p.stderr.decode(errors="replace"))
    return raw[2 * SETTLE:]


def peaks(raw, fc):
    """Return {frequency Hz: dB above the median bin} for narrow peaks."""
    v = (raw.astype(np.float32) - 127.5) / 127.5
    x = v[0::2] + 1j * v[1::2]
    x = x[: len(x) // NFFT * NFFT].reshape(-1, NFFT)
    w = np.hanning(NFFT)
    p = np.abs(np.fft.fftshift(np.fft.fft(x * w, axis=1), axes=1)) ** 2 / w.sum() ** 2
    db = 10 * np.log10(p.mean(axis=0) + 1e-20)
    floor = np.median(db)
    freq = fc + (np.arange(NFFT) - NFFT // 2) * FS / NFFT
    t = db.copy()
    t[:700] = t[-700:] = -999                      # filter roll-off
    t[NFFT // 2 - 20 : NFFT // 2 + 21] = -999      # DC spike
    found = {}
    while len(found) < 60:
        i = int(np.argmax(t))
        if t[i] < floor + THRESHOLD_DB:
            break
        found[float(freq[i])] = float(db[i] - floor)
        t[max(0, i - 24) : i + 25] = -999
    return found


def near_clock_fraction(f, tol=2e3):
    return any(abs(f - 28.8e6 / n) < tol for n in range(2, 33))


def scan(label):
    result = {"label": label, "time": datetime.datetime.now().astimezone().isoformat("T", "seconds"),
              "windows": {}}
    print(f"{'window':14} {'ADC std':>7} {'clip %':>6} {'peaks':>5}  strongest (MHz, dB)")
    for name, mhz in WINDOWS.items():
        fc_a, fc_b = mhz * 1e6 - 0.15e6, mhz * 1e6 + 0.17e6
        raw_a, raw_b = capture(fc_a), capture(fc_b)
        a, b = peaks(raw_a, fc_a), peaks(raw_b, fc_b)
        stable = {}
        for fa, sa in a.items():
            match = [sb for fb, sb in b.items() if abs(fa - fb) < 400]
            if match:
                stable[round(fa / 1e6, 4)] = round(min(sa, max(match)), 1)
        spurs = [f for f in stable if near_clock_fraction(f * 1e6)]
        kept = sorted(((f, s) for f, s in stable.items() if f not in spurs), key=lambda z: -z[1])
        std = float(raw_a.astype(float).std())
        clip = float(100 * np.mean((raw_a == 0) | (raw_a == 255)))
        result["windows"][name] = {"adc_std": round(std, 2), "clip_pct": round(clip, 3),
                                   "peaks": kept, "suspected_spurs": spurs}
        note = f"  [suspected spur: {spurs}]" if spurs else ""
        print(f"{name:14} {std:7.2f} {clip:6.2f} {len(kept):5d}  {kept[:4]}{note}")
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    path = LOG_DIR / f"{label}.json"
    path.write_text(json.dumps(result, indent=1))
    print(f"\nsaved {path}")


def compare(first, second):
    runs = [json.loads((LOG_DIR / f"{n}.json").read_text()) for n in (first, second)]
    for r in runs:
        print(f"{r['label']}: {r['time']}")
    print(f"\n{'window':14} {'peaks':>11} {'ADC std':>15}")
    for name in WINDOWS:
        a, b = (r["windows"][name] for r in runs)
        print(f"{name:14} {len(a['peaks']):4d} -> {len(b['peaks']):3d} "
              f"{a['adc_std']:7.2f} -> {b['adc_std']:5.2f}")
    print("\nA higher ADC std alone can be local noise. Look for new peaks in broadcast bands.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("label", nargs="?", help="name for this run, e.g. whip or wire")
    ap.add_argument("--compare", nargs=2, metavar=("FIRST", "SECOND"))
    args = ap.parse_args()
    if args.compare:
        compare(*args.compare)
    elif args.label:
        scan(args.label)
    else:
        ap.error("give a label, or use --compare")


if __name__ == "__main__":
    main()
