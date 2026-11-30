#!/usr/bin/env python3
"""Which loads are active? Learn RF fingerprints, then test on separate data.

    python3 rf/emission.py record train1 --seed 11
    python3 rf/emission.py record train2 --seed 12
    python3 rf/emission.py learn train1 train2
    python3 rf/emission.py record test1 --seed 13
    python3 rf/emission.py test test1
    python3 rf/emission.py record null1 --seed 14 --null     # nothing switches

record  every on/off combination of the loads, repeated, in random order
learn   per load, keep frequency bins that change with it in EVERY training
        recording (shuffled-label threshold, same sign)
test    for each step say ON, OFF or UNSURE per load, and compare with truth
"""
import argparse
import datetime
import itertools
import json
import pathlib
import subprocess
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from sdr_check import FS, NFFT, capture, spectrum_db  # noqa: E402

# A load is Python code run while it is ON. It stops by itself after 20 s, so a
# crash cannot leave it running. These are Pi ACTIVITIES, not separate hardware.
_TIMED = "import time\nend=time.time()+20\n"
LOADS = {
    "mem": ("import numpy as np\n" + _TIMED + "a=np.ones(8_000_000)\nwhile time.time()<end: a=a.copy()", 3),
    "cpu": (_TIMED + "x=1\nwhile time.time()<end:\n for _ in range(100000): x=(x*1103515245+12345)&0xffffffff", 3),
}

USE = np.ones(NFFT, bool)
USE[:250] = USE[-250:] = False
USE[NFFT // 2 - 8 : NFFT // 2 + 9] = False

SHUFFLES = 1000
PERCENTILE = 99       # of the largest |t| over all bins, labels shuffled
MIN_BINS = 3
SIMILAR = 0.9         # fingerprints more alike than this cannot be separated
DATA = ROOT / "data" / "emission"


# ------------------------------------------------------------------ recording
def schedule(rng, k, repeats):
    """Random order; each block of 2**k steps holds every combination once."""
    combos = np.array(list(itertools.product([0, 1], repeat=k)), bool)
    return np.vstack([combos[rng.permutation(len(combos))] for _ in range(repeats)])


def power_flags():
    out = subprocess.run(["vcgencmd", "get_throttled"], capture_output=True, text=True).stdout
    return int(out.split("=")[1], 16) & 1


def record(args):
    rng = np.random.default_rng(args.seed)
    names = args.loads
    states = schedule(rng, len(names), args.repeats)
    path = DATA / f"{args.name}.npz"
    if path.exists():
        sys.exit(f"{path} already exists; choose a new name")
    fc = args.freq * 1e6 + 0.13e6
    spectra, clip, uv = [], [], []
    for n, state in enumerate(states):
        procs = []
        try:
            if not args.null:
                for name, on in zip(names, state):
                    if on:
                        code, count = LOADS[name]
                        procs += [subprocess.Popen([sys.executable, "-c", code]) for _ in range(count)]
            time.sleep(0.8)                      # same wait in every state
            raw = capture(fc, args.gain, 0.5)
            uv.append(power_flags())
        finally:
            for p in procs:
                p.kill()
                p.wait()
        clip.append(100 * np.mean((raw == 0) | (raw == 255)))
        spectra.append(spectrum_db(raw)[USE])
        print(f"\r  step {n + 1}/{len(states)}", end="", flush=True)
    DATA.mkdir(parents=True, exist_ok=True)
    meta = {"loads": names, "centre_hz": fc, "gain": args.gain, "null": args.null, "seed": args.seed,
            "note": args.note, "time": datetime.datetime.now().astimezone().isoformat("T", "seconds")}
    np.savez_compressed(path, spectra=np.array(spectra), states=states, clip=np.array(clip),
                        undervolt=np.array(uv), meta=json.dumps(meta))
    print(f"\nsaved {path}  undervolted steps: {sum(uv)}/{len(uv)}  max clipping: {max(clip):.2f}%")


def load_session(name):
    z = np.load(DATA / f"{name}.npz")
    s = {k: z[k] for k in ("spectra", "states", "clip", "undervolt")}
    s["meta"] = json.loads(str(z["meta"]))
    # Remove each step's median level: a shift common to all bins does not count.
    s["x"] = s["spectra"] - np.median(s["spectra"], axis=1, keepdims=True)
    return s


# ------------------------------------------------------------------- learning
def welch(x, on):
    a, b = x[on], x[~on]
    se = np.sqrt(a.var(0, ddof=1) / len(a) + b.var(0, ddof=1) / len(b))
    diff = a.mean(0) - b.mean(0)
    return diff / (se + 1e-12), diff


def significant(x, on, rng):
    t, diff = welch(x, on)
    largest = [np.abs(welch(x, rng.permutation(on))[0]).max() for _ in range(SHUFFLES)]
    return np.abs(t) > np.percentile(largest, PERCENTILE), np.sign(t), diff


def fit_model(sessions, rng):
    names = sessions[0]["meta"]["loads"]
    k, nbins = len(names), sessions[0]["x"].shape[1]
    effects = np.zeros((nbins, k))
    for i in range(k):
        results = [significant(s["x"], s["states"][:, i], rng) for s in sessions]
        keep = np.logical_and.reduce([r[0] for r in results])
        keep &= np.logical_and.reduce([r[1] == results[0][1] for r in results])
        if keep.sum() >= MIN_BINS:
            effects[keep, i] = np.mean([r[2][keep] for r in results], axis=0)
    usable = np.flatnonzero(np.abs(effects).sum(0) > 0)
    union = np.flatnonzero(np.abs(effects).sum(1) > 0)
    model = {"loads": names, "usable": usable, "union": union, "effects": effects[union][:, usable],
             "similar": [], "low": np.array([]), "high": np.array([])}
    if len(usable) == 0:
        return model
    a = model["effects"]
    unit = a / np.linalg.norm(a, axis=0)
    for i, j in itertools.combinations(range(len(usable)), 2):
        if abs(float(unit[:, i] @ unit[:, j])) > SIMILAR:
            model["similar"].append((int(usable[i]), int(usable[j])))
    x = np.vstack([s["x"] for s in sessions])[:, union]
    states = np.vstack([s["states"] for s in sessions])
    model["base"] = x[~states.any(axis=1)].mean(0)      # all loads off
    sc = scores(model, x, full=True)
    on = states[:, usable]
    model["high"] = np.array([np.percentile(sc[~on[:, i], i], 95) for i in range(len(usable))])
    model["low"] = np.array([np.percentile(sc[on[:, i], i], 5) for i in range(len(usable))])
    return model


def scores(model, x, full=False):
    """Least-squares amount of each fingerprint in each step (about 0=off, 1=on)."""
    y = (x if full else x[:, model["union"]]) - model["base"]
    return np.linalg.lstsq(model["effects"], y.T, rcond=None)[0].T


def decide(model, x):
    """Per step and load: 1 = ON, 0 = OFF, -1 = UNSURE."""
    out = np.full((len(x), len(model["loads"])), -1)
    if len(model["usable"]) == 0:
        return out
    sc = scores(model, x)
    blocked = {i for pair in model["similar"] for i in pair}
    for col, load in enumerate(model["usable"]):
        if load in blocked:
            continue
        low, high, v = model["low"][col], model["high"][col], sc[:, col]
        out[(v > high) & (v > low), load] = 1
        out[(v < low) & (v < high), load] = 0
    return out


def one_pair_method(session, test_x, i):
    """Simple comparison: one ON minus one OFF step, split at the midpoint."""
    states, x = session["states"], session["x"]
    others = np.delete(states, i, axis=1)
    alone = ~others.any(axis=1)
    on = x[np.flatnonzero(alone & states[:, i])[0]]
    off = x[np.flatnonzero(alone & ~states[:, i])[0]]
    diff = on - off
    bins = np.argsort(-np.abs(diff))[:20]
    amount = (test_x[:, bins] - off[bins]) @ diff[bins] / (diff[bins] @ diff[bins])
    return (amount > 0.5).astype(int)


def compatible(sessions):
    first = sessions[0]["meta"]
    for s in sessions[1:]:
        for key in ("loads", "centre_hz", "gain"):
            if s["meta"][key] != first[key]:
                sys.exit(f"recordings differ in '{key}'; they cannot be combined")


def learn(args):
    if len(args.names) < 2:
        sys.exit("give at least two training recordings")
    sessions = [load_session(n) for n in args.names]
    compatible(sessions)
    model = fit_model(sessions, np.random.default_rng(0))
    meta = sessions[0]["meta"]
    freqs = (meta["centre_hz"] + ((np.arange(NFFT) - NFFT // 2) * FS / NFFT)[USE]) / 1e6
    for i, name in enumerate(model["loads"]):
        if i not in model["usable"]:
            print(f"{name}: NO repeatable fingerprint (test will answer UNSURE)")
            continue
        col = list(model["usable"]).index(i)
        bins = model["union"][np.abs(model["effects"][:, col]) > 0]
        peak = model["union"][np.argmax(np.abs(model["effects"][:, col]))]
        print(f"{name}: {len(bins)} bins, {freqs[bins].min():.4f}-{freqs[bins].max():.4f} MHz, "
              f"strongest {freqs[peak]:.4f} MHz ({model['effects'][:, col].max():+.1f} dB)")
    for i, j in model["similar"]:
        print(f"WARNING: {model['loads'][i]} and {model['loads'][j]} look too alike to separate")
    saved = {k: np.asarray(v) for k, v in model.items() if k not in ("loads", "similar")}
    np.savez(DATA / "model.npz", **saved, similar=np.array(model["similar"], int).reshape(-1, 2),
             info=json.dumps({"loads": model["loads"], "trained_on": args.names, "meta": meta}))
    print(f"saved {DATA / 'model.npz'}")


def test(args):
    z = np.load(DATA / "model.npz")
    info = json.loads(str(z["info"]))
    model = {k: z[k] for k in z.files if k not in ("info", "similar")}
    model["similar"] = [tuple(p) for p in z["similar"]]
    model["loads"] = info["loads"]
    if args.name in info["trained_on"]:
        sys.exit("that recording was used for training; test on a separate one")
    s = load_session(args.name)
    compatible([{"meta": info["meta"]}, s])
    verdict = decide(model, s["x"])
    verdict[s["clip"] > 1.0] = -1
    first_train = load_session(info["trained_on"][0])
    print(f"test recording {args.name}: {len(verdict)} steps, trained on {info['trained_on']}"
          + ("  [NULL: nothing was switched]" if s["meta"]["null"] else ""))
    print(f"{'load':6}{'correct':>9}{'wrong':>7}{'unsure':>8} | one ON-OFF pair method: correct")
    report = {}
    for i, name in enumerate(model["loads"]):
        truth, v = s["states"][:, i].astype(int), verdict[:, i]
        counts = [int((v == truth).sum()), int(((v != truth) & (v >= 0)).sum()), int((v < 0).sum())]
        simple = int((one_pair_method(first_train, s["x"], i) == truth).sum())
        report[name] = {"correct": counts[0], "wrong": counts[1], "unsure": counts[2],
                        "one_pair_correct": simple, "steps": len(v)}
        print(f"{name:6}{counts[0]:9d}{counts[1]:7d}{counts[2]:8d} | {simple}/{len(v)}")
    print(f"guessing would be right about half the time. undervolted steps: "
          f"{int(s['undervolt'].sum())}/{len(v)}")
    (DATA / f"result_{args.name}.json").write_text(json.dumps(report, indent=1))


# -------------------------------------------------------------------- selftest
def selftest(_):
    """Synthetic spectra with known fingerprints; checks the maths only."""
    rng = np.random.default_rng(5)

    def fake(seed, switched=True):
        r = np.random.default_rng(seed)
        states = schedule(r, 3, 6)
        spectra = r.normal(0, 1.0, (len(states), 600))
        if switched:
            spectra[:, 100:110] += 6.0 * states[:, [0]]
            spectra[:, 300:310] += 6.0 * states[:, [1]]       # load 2 emits nothing
        return {"states": states, "x": spectra - np.median(spectra, axis=1, keepdims=True),
                "meta": {"loads": ["a", "b", "silent"]}}

    model = fit_model([fake(1), fake(2)], rng)
    new = fake(3)
    v = decide(model, new["x"])
    assert list(model["usable"]) == [0, 1], model["usable"]
    assert (v[:, 2] == -1).all(), "a load without fingerprint must be UNSURE"
    for i in (0, 1):
        correct = (v[:, i] == new["states"][:, i]).mean()
        wrong = ((v[:, i] >= 0) & (v[:, i] != new["states"][:, i])).mean()
        assert correct > 0.85 and wrong < 0.05, (i, correct, wrong)
    empty = fit_model([fake(7, False), fake(8, False)], rng)
    assert len(empty["usable"]) == 0, "noise alone must not create a fingerprint"
    print("selftest passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    r = sub.add_parser("record")
    r.add_argument("name")
    r.add_argument("--seed", type=int, required=True)
    r.add_argument("--loads", nargs="+", choices=LOADS, default=list(LOADS))
    r.add_argument("--repeats", type=int, default=12, help="times each combination appears")
    r.add_argument("--freq", type=float, default=100.57, help="window centre MHz")
    r.add_argument("--gain", type=float, default=36.4)
    r.add_argument("--null", action="store_true", help="follow the schedule but switch nothing")
    r.add_argument("--note", default="", help="e.g. 'antenna disconnected'")
    r.set_defaults(func=record)
    le = sub.add_parser("learn")
    le.add_argument("names", nargs="+")
    le.set_defaults(func=learn)
    te = sub.add_parser("test")
    te.add_argument("name")
    te.set_defaults(func=test)
    sub.add_parser("selftest").set_defaults(func=selftest)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
