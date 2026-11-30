#!/usr/bin/env python3
"""Generic frequency law vs sun-calibrated path weights. SIMULATION ONLY.

The calibration is not given the true sensitivities: it runs the real
sun_calib.calibrate_signal() on noisy synthetic daytime recordings.

True flare sensitivity of path i:  s_i = f^-1.5 * path_factor_i
Sensitivity seen in daily change:  d_i = s_i * mismatch_i
"mismatch" breaks the method's key assumption (daily behaviour predicts flare
behaviour). How large it is on real paths is unknown and must be measured.
"""
import argparse
import datetime
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "rf"))
from hf_detect import frequency_law, sun_law  # noqa: E402
from sun_calib import ZENITH_POWER, calibrate_signal, cos_zenith  # noqa: E402

FREQ = np.array([5.95, 6.15, 7.22, 7.40, 9.50, 9.80, 11.70, 12.00])
LAT, LON = 20.0, 0.0          # arbitrary test location
DROP_NOISE_DB = 2.0
DAILY_AT_6MHZ_DB = 20.0       # daytime absorption swing, assumed
FADING_STD_DB = 5.0           # correlated quick fading, 1-minute samples
FADING_MEMORY = 0.8           # about 5 minutes
DAY_DRIFT_STD_DB = 2.0        # unrelated slope across each day


def recordings(rng, sens, days):
    start = datetime.datetime(2026, 3, 1, 7, tzinfo=datetime.timezone.utc).timestamp()
    minutes = np.arange(600) * 60.0
    t = np.concatenate([start + d * 86400 + minutes for d in range(days)])
    shape = np.clip(cos_zenith(t, LAT, LON), 0, 1) ** ZENITH_POWER
    out = []
    for s in sens:
        parts = []
        for _ in range(days):
            noise = rng.normal(0, FADING_STD_DB * np.sqrt(1 - FADING_MEMORY ** 2), 600)
            noise[0] = rng.normal(0, FADING_STD_DB)
            for i in range(1, 600):
                noise[i] += FADING_MEMORY * noise[i - 1]
            slope = rng.normal(0, DAY_DRIFT_STD_DB) * np.linspace(-1, 1, 600)
            parts.append(rng.normal(0, 3) + noise + slope)
        out.append((t, np.concatenate(parts) - DAILY_AT_6MHZ_DB * s * shape))
    return out


def trial(rng, path_sd, mismatch_sd, days):
    s = (FREQ / FREQ[0]) ** -1.5 * rng.lognormal(0, path_sd, len(FREQ))
    d = s * rng.lognormal(0, mismatch_sd, len(FREQ))
    cal = [calibrate_signal(t, y, LAT, LON) for t, y in recordings(rng, d, days)]
    ok = np.array([c["accepted"] for c in cal])
    w = np.array([c["w"] for c in cal if c["accepted"]])
    k = rng.uniform(18, 35) / (s.max())
    cases = {"flare": k * s, "flat": np.full(len(FREQ), rng.uniform(12, 30)),
             "random": rng.uniform(0, 30, len(FREQ))}
    result = {}
    for name, drops in cases.items():
        drops = np.maximum(drops + rng.normal(0, DROP_NOISE_DB, len(FREQ)), 0)
        none = np.zeros(len(FREQ), bool)
        result[name, "generic"] = frequency_law(FREQ, drops, none)[0]
        result[name, "sun"] = sun_law(list(w), drops[ok], none[ok])[0]
    return result, ok.sum()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trials", type=int, default=400)
    args = ap.parse_args()
    print(f"{args.trials} trials per row. Percent of trials.\n")
    print(f"{'path':>5}{'mism.':>6}{'days':>5}{'signals':>8} |{'flare found':>16} |"
          f"{'flat called flare':>19} |{'random called flare':>20}")
    print(f"{'var.':>5}{'':>6}{'':>5}{'calib.':>8} |{'generic':>8}{'sun':>8} |"
          f"{'generic':>10}{'sun':>9} |{'generic':>11}{'sun':>9}")
    rows = [(p, 0.0, 5) for p in (0.0, 0.15, 0.3, 0.5)]
    rows += [(0.3, m, 5) for m in (0.15, 0.3, 0.5)]
    rows += [(0.3, 0.15, n) for n in (3, 10)]
    for path_sd, mism, days in rows:
        rng = np.random.default_rng(11)
        count, used = {}, 0
        for _ in range(args.trials):
            res, n = trial(rng, path_sd, mism, days)
            used += n
            for key, label in res.items():
                count[key] = count.get(key, 0) + (label in ("IONO_LIKE", "SUN_LIKE"))
        pc = {k: 100 * v / args.trials for k, v in count.items()}
        print(f"{path_sd:5.0%}{mism:6.0%}{days:5d}{used/args.trials:8.1f} |"
              f"{pc['flare','generic']:8.1f}{pc['flare','sun']:8.1f} |"
              f"{pc['flat','generic']:10.1f}{pc['flat','sun']:9.1f} |"
              f"{pc['random','generic']:11.1f}{pc['random','sun']:9.1f}", flush=True)


if __name__ == "__main__":
    main()
