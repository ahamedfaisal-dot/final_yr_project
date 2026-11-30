#!/usr/bin/env python3
"""HF event detector: listen, detect what changed, label it, tell the C6.

    python3 rf/hf_detect.py                          # real SDR, print only
    python3 rf/hf_detect.py --port /dev/ttyACM0      # also send to the C6
    python3 rf/hf_detect.py --simulate wide_fade     # fake signals, no SDR

Events:
  LEARNING     collecting the normal level
  NORMAL       tracked signals look as usual
  NO_SIGNALS   nothing strong enough to track (check the antenna)
  SINGLE_FADE  one signal dropped (station off, or one path changed)
  PART_FADE    several dropped, but not enough to call it wide
  IONO_LIKE    wide fade that follows the flare absorption law (lower
               frequencies hit harder). Not proof of a flare
  FLAT_FADE    wide fade of about equal dB on all frequencies: suspect
               antenna, cable or receiver
  UNSURE_FADE  wide fade that fits neither pattern, or too little to judge
  SUN_LIKE     (with --weights) wide fade matching each signal's own daytime
               sensitivity, learned by sun_calib.py. Replaces IONO_LIKE
  RX_DROP      signals AND background noise dropped: suspect the receive path
  NOISE_UP     background noise rose; fades cannot be judged
  BURST        short wideband pulses (cause unknown)
  BAD_DATA     capture clipped or failed

The labels are rules, not proof of a cause.
"""
import argparse
import csv
import datetime
import json
import pathlib
import subprocess
import sys
import time
from collections import deque

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from hf_check import FS, NFFT, SETTLE, near_clock_fraction, peaks  # noqa: E402

BANDS_MHZ = (6.0, 7.3, 9.6, 11.8)

LEARN_CYCLES = 10
SEEN_NEEDED, SEEN_WINDOW = 8, 10   # a signal must be this steady to be tracked
BASE_LEN = 120                     # long baseline, so a fade over minutes still shows
SMOOTH = 3                         # median of 3 cycles hides quick normal fading
FADE_DB = 10.0
NOISE_UP_DB = 6.0
NOISE_DOWN_DB = 4.0
FORGET_CYCLES = 150                # stop tracking a signal gone this long
MATCH_HZ = 500

# Frequency-law test. Flare absorption in dB scales about as f^-1.5 (the NOAA
# D-RAP scaling). Equipment loss is assumed to be about the same at all HF
# frequencies. These limits were chosen before the simulation trials.
IONO_EXPONENT = 1.5
FIT_MAX_RMS_DB = 4.0      # the winning law must fit at least this well
FIT_MARGIN = 0.6          # and its error must be under 0.6 x the other law's
FIT_MIN_SIGNALS = 4
FIT_MIN_MEASURED = 3      # signals still above the noise
FIT_MIN_SPAN = 1.5        # highest / lowest frequency
AFFECTED_DB = 3.0
CENSOR_SNR_DB = 7.0       # below this the signal is lost in the noise


# ---------------------------------------------------------------- measurements
def spectrum_db(raw):
    v = (raw.astype(np.float32) - 127.5) / 127.5
    x = v[0::2] + 1j * v[1::2]
    x = x[: len(x) // NFFT * NFFT].reshape(-1, NFFT)
    w = np.hanning(NFFT)
    p = np.abs(np.fft.fftshift(np.fft.fft(x * w, axis=1), axes=1)) ** 2 / w.sum() ** 2
    return 10 * np.log10(p.mean(axis=0) + 1e-20)


def count_bursts(raw, block=512):
    """Count separate short blocks at least 10 dB above the typical block."""
    v = raw.astype(np.float32)
    i, q = v[0::2] - v[0::2].mean(), v[1::2] - v[1::2].mean()
    n = len(i) // block * block
    p = (i[:n] ** 2 + q[:n] ** 2).reshape(-1, block).mean(axis=1)
    hot = p > 10 * max(float(np.median(p)), 0.05)
    return int(np.sum(hot[1:] & ~hot[:-1]) + hot[0])


def measure(raw, centre_hz):
    db = spectrum_db(raw)
    freq = centre_hz + (np.arange(NFFT) - NFFT // 2) * FS / NFFT
    found = [f for f in peaks(raw, centre_hz) if not near_clock_fraction(f)]
    return {
        "db": db, "freq": freq, "peaks": found,
        "floor": float(np.median(db)),
        "bursts": count_bursts(raw),
        "clip": float(100 * np.mean((raw == 0) | (raw == 255))),
    }


def level_at(m, f):
    sel = np.abs(m["freq"] - f) <= MATCH_HZ
    return float(m["db"][sel].max())


# ---------------------------------------------------------- frequency-law test
def fit_error(shape, drops, censored):
    """RMS error (dB) of the best fit  drop = k * shape  (largest shape = 1).

    A censored signal sank into the noise, so its real drop is AT LEAST the
    measured one. It only counts against a law that predicts less than that.
    """
    shape, drops = np.asarray(shape, float), np.asarray(drops, float)
    k = np.arange(0.0, 80.01, 0.25)[:, None]
    res = k * shape - drops
    res = np.where(np.asarray(censored, bool) & (res > 0), 0.0, res)
    return float(np.sqrt((res ** 2).mean(axis=1)).min())


def frequency_law(freqs, drops, censored):
    """Return (label, ionosphere-law error, flat-law error). -1 = not computed."""
    if (len(freqs) < FIT_MIN_SIGNALS or sum(not c for c in censored) < FIT_MIN_MEASURED
            or max(freqs) / min(freqs) < FIT_MIN_SPAN):
        return "UNSURE_FADE", -1.0, -1.0
    shape = (np.asarray(freqs, float) / min(freqs)) ** -IONO_EXPONENT
    return choose(shape, drops, censored, "IONO_LIKE")


def sun_law(weights, drops, censored):
    """Like frequency_law, but the shape is each signal's sun-learned weight."""
    if (len(weights) < FIT_MIN_SIGNALS or sum(not c for c in censored) < FIT_MIN_MEASURED
            or max(weights) / min(weights) < FIT_MIN_SPAN):
        return "UNSURE_FADE", -1.0, -1.0
    return choose(np.asarray(weights, float) / max(weights), drops, censored, "SUN_LIKE")


def choose(shape, drops, censored, match_label):
    """Pick the sloped law, the flat law, or neither."""
    drops = np.maximum(drops, 0.0)
    sloped = fit_error(shape, drops, censored)
    flat = fit_error(np.ones(len(drops)), drops, censored)
    label = "UNSURE_FADE"
    if sloped <= FIT_MAX_RMS_DB and sloped < FIT_MARGIN * flat:
        label = match_label
    elif flat <= FIT_MAX_RMS_DB and flat < FIT_MARGIN * sloped:
        label = "FLAT_FADE"
    return label, round(sloped, 1), round(flat, 1)


# -------------------------------------------------------------------- detector
class Channel:
    def __init__(self, freq, level):
        self.freq = freq
        self.base = deque([level], maxlen=BASE_LEN)
        self.recent = deque([level], maxlen=SMOOTH)
        self.faded_for = 0
        self.snr = deque(maxlen=SMOOTH)

    def censored(self):
        return bool(self.snr) and float(np.median(self.snr)) < CENSOR_SNR_DB

    def drop(self):
        return float(np.median(self.base) - np.median(self.recent))


class Band:
    def __init__(self, mhz):
        self.mhz = mhz
        self.floor = deque(maxlen=BASE_LEN)
        self.channels = []
        self.candidates = []   # [freq, deque of seen / not seen]

    def update(self, m):
        """Return (floor change dB, tracked channels, faded channels)."""
        change = m["floor"] - float(np.median(self.floor)) if self.floor else 0.0
        quiet = change < NOISE_UP_DB
        for ch in list(self.channels):
            level = level_at(m, ch.freq)
            ch.recent.append(level)
            ch.snr.append(level - m["floor"])
            ch.faded_for = ch.faded_for + 1 if ch.drop() >= FADE_DB else 0
            # Learn only from normal readings so a fade is not absorbed.
            if quiet and change > -NOISE_DOWN_DB and np.median(ch.base) - level < FADE_DB / 2:
                ch.base.append(level)
            if ch.faded_for > FORGET_CYCLES:
                self.channels.remove(ch)

        if quiet:
            self._learn_new(m)
        if quiet and change > -NOISE_DOWN_DB:
            self.floor.append(m["floor"])
        faded = [c for c in self.channels if c.drop() >= FADE_DB]
        return change, list(self.channels), faded

    def _learn_new(self, m):
        unmatched = list(m["peaks"])
        for cand in list(self.candidates):
            hit = next((f for f in unmatched if abs(f - cand[0]) <= MATCH_HZ), None)
            cand[1].append(hit is not None)
            if hit is not None:
                unmatched.remove(hit)
            if sum(cand[1]) >= SEEN_NEEDED:
                self.channels.append(Channel(cand[0], level_at(m, cand[0])))
                self.candidates.remove(cand)
            elif len(cand[1]) == SEEN_WINDOW:
                self.candidates.remove(cand)
        for f in unmatched:
            if all(abs(f - c.freq) > MATCH_HZ for c in self.channels):
                self.candidates.append([f, deque([True], maxlen=SEEN_WINDOW)])


class Detector:
    def __init__(self, bands=BANDS_MHZ, weights=()):
        self.weights = list(weights)   # [(freq Hz, w)] from sun_calib.py
        self.bands = [Band(b) for b in bands]
        self.cycle = 0

    def step(self, measurements):
        """measurements: one dict per band, in order. Returns the event dict."""
        self.cycle += 1
        tracked, faded, changes, bursts, used = [], [], [], 0, 0
        for band, m in zip(self.bands, measurements):
            if m is None or m["clip"] > 1.0:
                continue
            used += 1
            change, t, f = band.update(m)
            changes.append(change)
            tracked += [(band.mhz, c) for c in t]
            faded += [(band.mhz, c) for c in f]
            bursts += m["bursts"]

        worst = max(faded, key=lambda x: x[1].drop(), default=None)
        out = {
            "tracked": len(tracked), "faded": len(faded),
            "bands_faded": len({b for b, _ in faded}),
            "freq_khz": round(worst[1].freq / 1e3, 1) if worst else 0.0,
            "drop_db": round(worst[1].drop(), 1) if worst else 0.0,
            "noise_db": round(max(changes, key=abs), 1) if changes else 0.0,
            "bursts": bursts, "bands_used": used, "iono_err": -1.0, "flat_err": -1.0,
        }
        out["event"] = self._label(out, changes, tracked)
        return out

    def levels(self):
        """Current reading of every tracked signal, for the research log."""
        return [{"band_mhz": b.mhz, "freq_khz": round(c.freq / 1e3, 2),
                 "level_db": round(c.recent[-1], 2), "snr_db": round(c.snr[-1], 2),
                 "censored": int(c.snr[-1] < CENSOR_SNR_DB)}
                for b in self.bands for c in b.channels if c.snr]

    def _label(self, o, changes, tracked):
        if o["bands_used"] == 0:
            return "BAD_DATA"
        if self.cycle <= LEARN_CYCLES:
            return "LEARNING"
        if max(changes) >= NOISE_UP_DB:
            return "NOISE_UP"
        if o["faded"]:
            if sum(c <= -NOISE_DOWN_DB for c in changes) * 2 >= len(changes):
                return "RX_DROP"
            # Wide fade: 2+ strong drops on 2+ bands and most signals affected.
            # (Under the ionosphere law, high frequencies drop much less.)
            affected = sum(c.drop() >= AFFECTED_DB for _, c in tracked)
            if o["faded"] >= 2 and o["bands_faded"] >= 2 and affected >= 0.6 * len(tracked):
                if not self.weights:
                    label, o["iono_err"], o["flat_err"] = frequency_law(
                        [c.freq for _, c in tracked], [c.drop() for _, c in tracked],
                        [c.censored() for _, c in tracked])
                    return label
                known = [(w, c) for _, c in tracked for f, w in self.weights
                         if abs(f - c.freq) <= MATCH_HZ]
                label, o["iono_err"], o["flat_err"] = sun_law(
                    [w for w, _ in known], [c.drop() for _, c in known],
                    [c.censored() for _, c in known])
                return label
        if o["bursts"] >= 3:
            return "BURST"
        if o["faded"]:
            return "SINGLE_FADE" if o["faded"] == 1 else "PART_FADE"
        return "NORMAL" if o["tracked"] else "NO_SIGNALS"


# ------------------------------------------------------------------- C6 link
def crc16(data):
    """CRC-16/CCITT-FALSE. The C6 sketch uses the same one."""
    crc = 0xFFFF
    for byte in data:
        crc ^= byte << 8
        for _ in range(8):
            crc = ((crc << 1) ^ 0x1021 if crc & 0x8000 else crc << 1) & 0xFFFF
    return crc


def make_line(seq, ev, quality):
    """$HF,seq,event,freq_kHz,drop_dB,faded,tracked,noise_dB,bursts,iono_err,flat_err,quality*CRC"""
    body = (f"HF,{seq},{ev['event']},{ev['freq_khz']},{ev['drop_db']},{ev['faded']},"
            f"{ev['tracked']},{ev['noise_db']},{ev['bursts']},{ev['iono_err']},"
            f"{ev['flat_err']},{quality}")
    return f"${body}*{crc16(body.encode()):04X}\n"


class Link:
    def __init__(self, port):
        self.port, self.serial = port, None

    def send(self, line):
        """Send one line and return any reply. Reconnects after a C6 reset."""
        import serial
        try:
            if self.serial is None:
                self.serial = serial.Serial(self.port, 115200, timeout=0.3, write_timeout=1)
                time.sleep(0.3)
            self.serial.reset_input_buffer()
            self.serial.write(line.encode())
            return self.serial.readline().decode(errors="replace").strip() or "no reply"
        except (serial.SerialException, OSError) as e:
            if self.serial:
                self.serial.close()
            self.serial = None
            return f"link error: {e}"


# -------------------------------------------------------------------- sources
def capture_real(mhz, secs):
    n = int(FS * secs) + SETTLE
    cmd = ["rtl_sdr", "-D", "-f", str(int(mhz * 1e6)), "-s", str(FS), "-n", str(n), "-"]
    try:
        p = subprocess.run(cmd, capture_output=True, timeout=20)
    except subprocess.TimeoutExpired:
        return None
    raw = np.frombuffer(p.stdout, np.uint8)
    return raw[2 * SETTLE:] if len(raw) >= 2 * n * 0.9 else None


SCENARIOS = ("normal", "iono_fade", "flat_fade", "uneven_fade", "station_off",
             "local_noise", "burst", "rx_drop")
UNEVEN_DB = {6.0: (4, 22), 7.3: (25, 2), 9.6: (3, 24), 11.8: (21, 5)}
SIM_EVENT_CYCLE = 15


def capture_sim(mhz, scenario, cycle, rng, secs=0.25):
    """Synthetic 8-bit IQ: two steady carriers per band plus noise."""
    n = int(FS * secs)
    active = cycle >= SIM_EVENT_CYCLE
    noise, gains = 3.0, [1.0, 1.0]
    offsets = (-310e3, 220e3)
    if active and scenario in ("iono_fade", "flat_fade", "uneven_fade"):
        if scenario == "iono_fade":   # 24 dB at 6 MHz, falling as f^-1.5
            db = [24 * ((mhz + o / 1e6) / 5.69) ** -IONO_EXPONENT for o in offsets]
        elif scenario == "flat_fade":
            db = [16, 16]
        else:
            db = UNEVEN_DB[mhz]
        gains = [10 ** (-d / 20) for d in db]
    if active and scenario == "station_off" and mhz == BANDS_MHZ[1]:
        gains = [0.0, 1.0]
    if active and scenario == "local_noise":
        noise = 12.0
    if active and scenario == "rx_drop":
        noise, gains = 1.0, [0.05, 0.05]
    t = np.arange(n) / FS
    x = noise * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    for offset, gain in zip(offsets, gains):
        x += 12.0 * gain * np.exp(2j * np.pi * offset * t)
    if active and scenario == "burst":
        for start in rng.integers(0, n - 1000, 6):
            x[start:start + 600] += 45 * (rng.standard_normal(600) + 1j * rng.standard_normal(600))
    iq = np.empty(2 * n, np.float32)
    iq[0::2], iq[1::2] = x.real, x.imag
    return np.clip(np.round(iq + 127.5), 0, 255).astype(np.uint8)


def power_flag():
    try:
        out = subprocess.run(["vcgencmd", "get_throttled"], capture_output=True, text=True).stdout
        return "LOWPOWER" if int(out.split("=")[1], 16) & 0x1 else "OK"
    except (OSError, IndexError, ValueError):
        return "OK"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", help="C6 serial port, e.g. /dev/ttyACM0")
    ap.add_argument("--bands", type=float, nargs="+", default=list(BANDS_MHZ), help="centre MHz")
    ap.add_argument("--seconds", type=float, default=1.0, help="capture time per band")
    ap.add_argument("--cycles", type=int, default=0, help="stop after this many (0 = run forever)")
    ap.add_argument("--simulate", choices=SCENARIOS)
    ap.add_argument("--weights", help="sun calibration file from rf/sun_calib.py")
    args = ap.parse_args()
    if args.simulate:
        args.bands = list(BANDS_MHZ)
        args.cycles = args.cycles or SIM_EVENT_CYCLE + 6

    weights = []
    if args.weights:
        items = json.loads(pathlib.Path(args.weights).read_text())["signals"]
        weights = [(s["freq_khz"] * 1e3, s["w"]) for s in items]
        if len(weights) < FIT_MIN_SIGNALS:
            sys.exit(f"only {len(weights)} calibrated signal(s); at least {FIT_MIN_SIGNALS} needed")
    det, link = Detector(args.bands, weights), Link(args.port) if args.port else None
    rng = np.random.default_rng(1)
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    log = ROOT / "data" / "hf_events" / f"{'sim_' + args.simulate if args.simulate else 'live'}_{stamp}.csv"
    log.parent.mkdir(parents=True, exist_ok=True)
    levels_log = ROOT / "data" / "levels" / log.name
    levels_log.parent.mkdir(parents=True, exist_ok=True)
    print(f"event log: {log}\nsignal log: {levels_log}")

    with log.open("w", newline="") as fh, levels_log.open("w", newline="") as lf:
        writer = None
        level_writer = csv.DictWriter(lf, fieldnames=[
            "time", "cycle", "band_mhz", "freq_khz", "level_db", "snr_db", "censored",
            "event", "quality"])
        level_writer.writeheader()
        try:
            while args.cycles == 0 or det.cycle < args.cycles:
                ms = []
                for mhz in args.bands:
                    if args.simulate:
                        raw = capture_sim(mhz, args.simulate, det.cycle + 1, rng)
                    else:
                        raw = capture_real(mhz, args.seconds)
                    ms.append(None if raw is None else measure(raw, mhz * 1e6))
                ev = det.step(ms)
                quality = "SIM" if args.simulate else power_flag()
                line = make_line(det.cycle, ev, quality)
                reply = f"  <- {link.send(line)}" if link else ""
                print(f"{datetime.datetime.now():%H:%M:%S} {line.strip()}{reply}", flush=True)
                row = {"time": datetime.datetime.now().astimezone().isoformat("T", "seconds"),
                       "cycle": det.cycle, **ev, "quality": quality}
                if writer is None:
                    writer = csv.DictWriter(fh, fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                fh.flush()
                for reading in det.levels():
                    level_writer.writerow({"time": row["time"], "cycle": det.cycle, **reading,
                                           "event": ev["event"], "quality": quality})
                lf.flush()
                if ev["bands_used"] == 0:
                    time.sleep(2)  # SDR missing: do not spin
        except KeyboardInterrupt:
            print("\nstopped")


if __name__ == "__main__":
    main()
