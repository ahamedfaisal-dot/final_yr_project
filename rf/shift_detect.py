#!/usr/bin/env python3
"""Detect "something is active" from the frequency SHIFT of a drifting signal.

    python3 rf/shift_detect.py learn train1 train2
    python3 rf/shift_detect.py test test2 null2

Uses recordings made by rf/emission.py. A narrow signal near 100.7 MHz is always
present; on this Pi it moves down in frequency during activity, and also drifts
slowly. So each step is compared with the nearest KNOWN-IDLE steps (in a real
system: moments when the controller has switched everything off).

    shift = median frequency of the 3 nearest idle steps - frequency of this step

It answers ACTIVE / IDLE / UNSURE. It cannot tell the two loads apart.
"""
import argparse
import json
import sys

import numpy as np

from emission import DATA, FS, NFFT, USE, load_session

SEARCH_KHZ = (100_400, 101_100)
SMOOTH_BINS = 40            # about 20 kHz
REFERENCES = 3
MODEL = DATA / "shift_model.json"


def peak_khz(session):
    freq = (session["meta"]["centre_hz"] + ((np.arange(NFFT) - NFFT // 2) * FS / NFFT)[USE]) / 1e3
    window = (freq > SEARCH_KHZ[0]) & (freq < SEARCH_KHZ[1])
    kernel = np.ones(SMOOTH_BINS) / SMOOTH_BINS
    smooth = np.array([np.convolve(row, kernel, "same")[window] for row in session["x"]])
    best = smooth.argmax(axis=1)
    return freq[window][best], smooth[np.arange(len(best)), best]


def shifts(session):
    """Return (shift in kHz, truly active) for every step."""
    freq, _ = peak_khz(session)
    active = session["states"].any(axis=1)
    idle = np.flatnonzero(~active)
    out = np.empty(len(freq))
    for i in range(len(freq)):
        others = idle[idle != i]                     # never compare with itself
        nearest = others[np.argsort(np.abs(others - i), kind="stable")][:REFERENCES]
        out[i] = np.median(freq[nearest]) - freq[i]
    return out, active


def balanced(pred, truth):
    """Mean of the accuracy on active steps and on idle steps (guessing = 0.5)."""
    return float((np.mean(pred[truth]) + np.mean(~pred[~truth])) / 2)


def learn(names):
    data = [shifts(load_session(n)) for n in names]
    s = np.concatenate([d[0] for d in data])
    truth = np.concatenate([d[1] for d in data])
    cuts = np.unique(s)
    cuts = (cuts[:-1] + cuts[1:]) / 2
    cut = float(max(cuts, key=lambda c: balanced(s > c, truth)))
    model = {"trained_on": names, "cut_khz": round(cut, 2),
             "idle_90th_khz": round(float(np.percentile(s[~truth], 90)), 2),
             "active_10th_khz": round(float(np.percentile(s[truth], 10)), 2),
             "training_balanced_accuracy": round(balanced(s > cut, truth), 3)}
    MODEL.write_text(json.dumps(model, indent=1))
    print(json.dumps(model, indent=1))


def verdicts(model, s):
    """1 = ACTIVE, 0 = IDLE, -1 = UNSURE."""
    lo, hi = model["active_10th_khz"], model["idle_90th_khz"]
    v = np.full(len(s), -1)
    v[(s > hi) & (s > lo)] = 1
    v[(s < lo) & (s < hi)] = 0
    return v


def test(names):
    model = json.loads(MODEL.read_text())
    for name in names:
        if name in model["trained_on"]:
            sys.exit(f"{name} was used for training")
        session = load_session(name)
        s, truth = shifts(session)
        if session["meta"]["null"]:
            truth_label = " [NULL: nothing switched; scores should be near 0.5]"
        else:
            truth_label = ""
        v = verdicts(model, s)
        decided = v >= 0
        report = {
            "steps": len(s),
            "forced_balanced_accuracy": round(balanced(s > model["cut_khz"], truth), 3),
            "decided": int(decided.sum()),
            "decided_correct": int((v[decided] == truth[decided]).sum()),
            "false_active_on_idle": f"{int((v[~truth] == 1).sum())}/{int((~truth).sum())}",
            "active_found": f"{int((v[truth] == 1).sum())}/{int(truth.sum())}",
            "median_shift_active_khz": round(float(np.median(s[truth])), 1),
            "median_shift_idle_khz": round(float(np.median(s[~truth])), 1),
            "undervolted_steps": int(session["undervolt"].sum()),
        }
        print(f"\n{name}{truth_label}")
        for key, value in report.items():
            print(f"  {key:26} {value}")
        (DATA / f"shift_result_{name}.json").write_text(json.dumps(report, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["learn", "test"])
    ap.add_argument("names", nargs="+")
    args = ap.parse_args()
    (learn if args.command == "learn" else test)(args.names)


if __name__ == "__main__":
    main()
