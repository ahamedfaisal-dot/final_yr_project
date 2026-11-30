#!/usr/bin/env python3
"""Pilot (receive only): can this antenna see the Pi's own activity changing?

The "load" is CPU + memory activity on this Pi, switched in a random balanced
on/off order. For each frequency window there are three runs:
  A, B   load really switched, two independent random orders
  NULL   same procedure, but the load is never started

A bin passes a run if |Welch t| beats the 99th percentile of the LARGEST |t|
over all bins when the on/off labels are shuffled. "Repeated" = passes in A and
in B with the same sign. Each chip's median level is removed first, so a gain or
power-supply shift common to all bins does not count.

Limit: the load also changes the Pi's power draw, which could affect the SDR
itself. A pass is a lead to investigate, not proof of radiated emission.
"""
import argparse
import json
import pathlib
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from sdr_check import FS, NFFT, capture, spectrum_db  # noqa: E402

LOAD = "import numpy as np\na=np.ones(8_000_000)\nwhile True: a=a.copy()"
USE = np.ones(NFFT, bool)
USE[:250] = USE[-250:] = False                  # filter edges
USE[NFFT // 2 - 8 : NFFT // 2 + 9] = False      # DC spike
OUT = pathlib.Path(__file__).resolve().parent.parent / "data" / "pilot"


def undervolted():
    out = subprocess.run(["vcgencmd", "get_throttled"], capture_output=True, text=True).stdout
    return int(out.split("=")[1], 16) & 1


def run(fc, gain, order, really_load):
    spectra, uv = [], []
    for on in order:
        procs = []
        if on and really_load:
            procs = [subprocess.Popen([sys.executable, "-c", LOAD]) for _ in range(3)]
        try:
            time.sleep(0.8)                      # same wait in both states
            raw = capture(fc, gain, 0.5)
            uv.append(undervolted())
        finally:
            for p in procs:
                p.kill()
                p.wait()
        spectra.append(spectrum_db(raw)[USE])
    return np.array(spectra), np.array(uv)


def welch(x, on):
    a, b = x[on], x[~on]
    se = np.sqrt(a.var(0, ddof=1) / len(a) + b.var(0, ddof=1) / len(b))
    diff = a.mean(0) - b.mean(0)
    return diff / (se + 1e-12), diff


def analyse(spectra, on, rng, shuffles=1000):
    x = spectra - np.median(spectra, axis=1, keepdims=True)
    t, diff = welch(x, on)
    null_max = [np.abs(welch(x, rng.permutation(on))[0]).max() for _ in range(shuffles)]
    limit = float(np.percentile(null_max, 99))
    med = np.median(spectra, axis=1)
    return t, diff, limit, float(med[on].mean() - med[~on].mean())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--freqs", type=float, nargs="+", default=[445.5, 480.0], help="centre MHz")
    ap.add_argument("--chips", type=int, default=32)
    ap.add_argument("--gain", type=float, default=36.4)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    freqs_axis = ((np.arange(NFFT) - NFFT // 2) * FS / NFFT)[USE]

    for mhz in args.freqs:
        fc = mhz * 1e6 + 0.13e6
        res = {}
        for name, real in (("A", True), ("B", True), ("NULL", False)):
            on = rng.permutation(np.arange(args.chips) % 2 == 0)
            spectra, uv = run(fc, args.gain, on, real)
            t, diff, limit, common = analyse(spectra, on, rng)
            res[name] = (t, diff, limit)
            hits = np.abs(t) > limit
            print(f"{mhz:7.1f} MHz run {name:4}: bins passing={hits.sum():4d}  limit|t|={limit:.1f}  "
                  f"max|t|={np.abs(t).max():.1f}  common-level change={common:+.2f} dB  "
                  f"undervolt chips on/off={uv[on].sum()}/{uv[~on].sum()}", flush=True)
            np.savez_compressed(OUT / f"{mhz:g}_{name}_seed{args.seed}.npz",
                                spectra=spectra, on=on, undervolt=uv, centre_hz=fc, gain=args.gain)
        ta, da, la = res["A"]
        tb, db, lb = res["B"]
        both = (np.abs(ta) > la) & (np.abs(tb) > lb) & (np.sign(ta) == np.sign(tb))
        idx = np.flatnonzero(both)
        idx = idx[np.argsort(-np.minimum(np.abs(ta[idx]), np.abs(tb[idx])))]
        top = [(round(float(fc + freqs_axis[i]) / 1e6, 4), round(float(da[i]), 1), round(float(db[i]), 1))
               for i in idx[:6]]
        print(f"{mhz:7.1f} MHz REPEATED bins={len(idx)}  top (MHz, dB change A, dB change B)={top}\n", flush=True)
        (OUT / f"{mhz:g}_summary_seed{args.seed}.json").write_text(
            json.dumps({"centre_mhz": mhz, "repeated_bins": int(len(idx)), "top": top}))


if __name__ == "__main__":
    main()
