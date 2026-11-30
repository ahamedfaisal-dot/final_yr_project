#!/usr/bin/env python3
"""Sun calibration: learn how strongly each signal reacts to daytime absorption.

    python3 rf/sun_calib.py data/levels/*.csv --lat <deg> --lon <deg>

For every signal and day it fits
    level(t) = day_offset - w * cos(solar zenith angle) ** 0.75
The 0.75 power is the zenith-angle taper used in NOAA's D-RAP description.
A signal is kept only if w is positive and repeats from day to day.

The receiver's location is used for the sun angle. For long paths the absorbing
region is elsewhere (near the path), which this simple version ignores.
Lost-in-noise readings are left out, which can bias w low.
"""
import argparse
import csv
import datetime
import json
import pathlib

import numpy as np

ZENITH_POWER = 0.75
MIN_COS = 0.2           # use only clear daytime
BIN_SECONDS = 900       # 15 min medians, so quick fading does not dominate
MIN_BINS = 12           # per day
MIN_SHAPE_SPAN = 0.2    # the sun term must change this much within a day
MIN_DAYS = 3
MAX_SPREAD = 0.35       # median day-to-day deviation / w
SAME_SIGNAL_HZ = 500


def cos_zenith(unix_time, lat, lon):
    """Cosine of the solar zenith angle (low-precision solar position)."""
    t = np.asarray(unix_time, float)
    days = t / 86400.0 - 10957.5                      # days since J2000.0
    g = np.radians((357.529 + 0.98560028 * days) % 360)
    q = (280.459 + 0.98564736 * days) % 360
    ecl = np.radians(q + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g))
    obl = np.radians(23.439 - 3.6e-7 * days)
    dec = np.arcsin(np.sin(obl) * np.sin(ecl))
    ra = np.arctan2(np.cos(obl) * np.sin(ecl), np.cos(ecl))
    gmst = (18.697374558 + 24.06570982441908 * days) % 24
    hour_angle = np.radians(gmst * 15 + lon) - ra
    phi = np.radians(lat)
    return np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.cos(hour_angle)


def fit_day(times, levels, lat, lon):
    """Return w for one day, or None if that day cannot constrain it."""
    key = (times // BIN_SECONDS).astype(np.int64)
    t = np.array([times[key == k].mean() for k in np.unique(key)])
    y = np.array([np.median(levels[key == k]) for k in np.unique(key)])
    c = cos_zenith(t, lat, lon)
    keep = c > MIN_COS
    x, y = np.clip(c[keep], 0, 1) ** ZENITH_POWER, y[keep]
    if len(x) < MIN_BINS or np.ptp(x) < MIN_SHAPE_SPAN:
        return None
    a = np.column_stack([np.ones_like(x), -x])
    weight = np.ones_like(x)
    for _ in range(8):                                # reduce outlier influence
        coef = np.linalg.lstsq(a * weight[:, None], y * weight, rcond=None)[0]
        res = np.abs(y - a @ coef)
        weight = np.sqrt(np.minimum(1.0, 3.0 / np.maximum(res, 1e-9)))
    return float(coef[1])


def calibrate_signal(times, levels, lat, lon):
    """Return {w, days, spread, accepted} for one signal."""
    # Group by local solar day so one daylight period is never split.
    day = ((times + lon * 240) // 86400).astype(np.int64)
    ws = [fit_day(times[day == d], levels[day == d], lat, lon) for d in np.unique(day)]
    ws = np.array([w for w in ws if w is not None])
    if len(ws) < MIN_DAYS:
        return {"w": None, "days": len(ws), "spread": None, "accepted": False}
    w = float(np.median(ws))
    spread = float(np.median(np.abs(ws - w)) / abs(w)) if w else 99.0
    return {"w": round(w, 2), "days": len(ws), "spread": round(spread, 2),
            "accepted": bool(w > 0 and spread <= MAX_SPREAD)}


def read_levels(paths):
    """Group usable rows from levels logs into signals by frequency."""
    rows = []
    for path in paths:
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                if r["quality"] == "OK" and r["censored"] == "0":
                    t = datetime.datetime.fromisoformat(r["time"]).timestamp()
                    rows.append((float(r["freq_khz"]) * 1e3, t, float(r["level_db"])))
    rows.sort()
    groups = []
    for f, t, level in rows:
        if not groups or f - groups[-1][0][0] > SAME_SIGNAL_HZ:
            groups.append([])
        groups[-1].append((f, t, level))
    return [(float(np.median([g[0] for g in grp])),
             np.array([g[1] for g in grp]), np.array([g[2] for g in grp])) for grp in groups]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logs", nargs="+", help="data/levels/*.csv files with the SAME antenna and setup")
    ap.add_argument("--lat", type=float, required=True, help="receiver latitude, degrees north")
    ap.add_argument("--lon", type=float, required=True, help="receiver longitude, degrees east")
    ap.add_argument("--out", default="data/sun_weights.json")
    args = ap.parse_args()

    signals = []
    print(f"{'freq kHz':>10} {'w dB':>7} {'days':>5} {'spread':>7}  used")
    for freq, times, levels in read_levels(args.logs):
        r = calibrate_signal(times, levels, args.lat, args.lon)
        print(f"{freq/1e3:10.1f} {str(r['w']):>7} {r['days']:5d} {str(r['spread']):>7}  "
              f"{'yes' if r['accepted'] else 'no'}")
        if r["accepted"]:
            signals.append({"freq_khz": round(freq / 1e3, 1), **r})
    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"signals": signals}, indent=1))
    print(f"\n{len(signals)} calibrated signal(s) saved to {out} (the detector needs at least 4)")


if __name__ == "__main__":
    main()
