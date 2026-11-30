#!/usr/bin/env python3
"""Compare the old "wide fade" threshold rule with the frequency-law test.

SIMULATION ONLY. It works on per-signal drop values, not radio captures, and the
flare cases are generated from the same f^-1.5 law that the test looks for, plus
random path-to-path scatter. It shows how the test behaves IF that law holds.
It does not show that real fades follow it.
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "rf"))
from hf_detect import AFFECTED_DB, FADE_DB, IONO_EXPONENT, frequency_law  # noqa: E402

# two signals on each of four bands (MHz)
FREQ = np.array([5.95, 6.15, 7.22, 7.40, 9.50, 9.80, 11.70, 12.00])
BAND = np.array([0, 0, 1, 1, 2, 2, 3, 3])
NOISE_DB = 2.0     # random error on each measured drop
TRIALS = 3000


def old_rule(d):
    f = d >= FADE_DB
    return f.sum() >= 3 and len(set(BAND[f])) >= 2 and f.sum() >= 0.6 * len(d)


def new_rule(d):
    f = d >= FADE_DB
    if not (f.sum() >= 2 and len(set(BAND[f])) >= 2 and (d >= AFFECTED_DB).sum() >= 0.6 * len(d)):
        return "not wide"
    return frequency_law(FREQ, d, np.zeros(len(d), bool))[0]


def flare(rng, scatter):
    k = rng.uniform(18, 35)  # drop at the lowest frequency
    return k * (FREQ / FREQ[0]) ** -IONO_EXPONENT * rng.lognormal(0, scatter, len(FREQ))


def equipment(rng, _):
    return np.full(len(FREQ), rng.uniform(12, 30))


def random_fades(rng, _):
    return rng.uniform(0, 30, len(FREQ))


CASES = [("flare, paths identical", flare, 0.0), ("flare, 15% path scatter", flare, 0.15),
         ("flare, 30% path scatter", flare, 0.30), ("flare, 50% path scatter", flare, 0.50),
         ("equipment: flat loss", equipment, 0), ("unrelated random fades", random_fades, 0)]
LABELS = ("IONO_LIKE", "FLAT_FADE", "UNSURE_FADE", "not wide")


def main():
    rng = np.random.default_rng(7)
    print(f"{TRIALS} trials per case, {NOISE_DB} dB measurement noise. Values are % of trials.\n")
    print(f"{'true case':26}{'OLD: wide':>10} | " + "".join(f"{n:>13}" for n in LABELS))
    for name, make, scatter in CASES:
        old, new = 0, dict.fromkeys(LABELS, 0)
        for _ in range(TRIALS):
            d = np.maximum(make(rng, scatter) + rng.normal(0, NOISE_DB, len(FREQ)), 0)
            old += old_rule(d)
            new[new_rule(d)] += 1
        print(f"{name:26}{100*old/TRIALS:10.1f} | " + "".join(f"{100*new[n]/TRIALS:13.1f}" for n in LABELS))


if __name__ == "__main__":
    main()
