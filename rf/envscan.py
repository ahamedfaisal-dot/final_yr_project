#!/usr/bin/env python3
"""Self-aware environmental RF scanner (receive only; nothing is decoded).

    python3 rf/envscan.py                          # scan, self-check, report
    python3 rf/envscan.py --port /dev/ttyACM0      # also send results to the C6
    python3 rf/envscan.py --null                   # control: self-load never runs
    python3 rf/envscan.py --selftest               # synthetic check, no SDR

1. DISCOVER  find signals standing above the noise in each band
2. PROBE     switch this Pi's own memory load on/off in random order and track
             each signal's frequency and strength
3. CONFIRM   repeat with a new random order where something responded
4. LABEL     SELF    responded in both probes, same direction
             NOLINK  no response found. This does NOT prove it is external
             UNSURE  intermittent, or the two probes disagreed
5. CLOCK     passive check: read this Pi's display timing, and test whether
             signals near a pixel-clock harmonic are spaced by the line rate.
             Such a family is labelled CLOCK and reported as one line
6. COMPARE   NEW / SEEN / GONE against the previous scan
7. REPORT    short lines to the C6, a JSON record and an HTML page
"""
import argparse
import datetime
import html
import json
import pathlib
import re
import subprocess
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "rf"))
from emission import LOADS  # noqa: E402
from hf_detect import Link, crc16  # noqa: E402
from sdr_check import FS, NFFT, capture, spectrum_db  # noqa: E402

BANDS = [(96.0, 102.0), (444.0, 447.0), (952.0, 956.0)]   # MHz
STEP_HZ = 1.5e6
BIN_HZ = FS / NFFT
HALF = int(STEP_HZ / 2 / BIN_HZ)         # usable bins each side of the tuner
DC = 10                                  # blind bins each side of the tuner
SMOOTH = 40                              # about 20 kHz
DETECT_DB = 7.0                          # was 8.0: missed an 8.1 dB signal in scan 2
PRESENT_DB = 6.0
MERGE_HZ = 15e3
MIN_WIDTH_HZ = 5e3
TRACK_HZ = 60e3
CHIPS = 24
MIN_PRESENT = 0.8
SHUFFLES = 1000
PERCENTILE = 99
MIN_EFFECT = (5.0, 2.0)                  # kHz, dB: smaller changes are ignored
SAME_HZ = 100e3
DUPLICATE_HZ = 10e3                      # same signal seen by two windows
COMB_SPAN_HZ = 2e6                       # distance from a clock harmonic
COMB_MIN = 5
COMB_P = 1e-4                            # Rayleigh test limit
COMB_TOL_HZ = 6e3
COMB_PPM = 30                            # largest believable frequency offset
SURVEYS = ROOT / "data" / "survey"


# ------------------------------------------------------------------ discovery
def smooth_db(db):
    power = 10 ** (db / 10)
    return 10 * np.log10(np.convolve(power, np.ones(SMOOTH) / SMOOTH, "same"))


def flatten(db):
    """Return (smoothed spectrum relative to the noise floor, floor)."""
    s = smooth_db(db)
    floor = float(np.percentile(s[NFFT // 2 - HALF : NFFT // 2 + HALF], 25))
    return s - floor, floor


def find_signals(db, centre):
    rel, floor = flatten(db)
    mid = NFFT // 2
    usable = np.zeros(NFFT, bool)
    usable[mid - HALF : mid + HALF] = True
    usable[mid - DC - SMOOTH // 2 : mid + DC + SMOOTH // 2] = False
    idx = np.flatnonzero((rel > DETECT_DB) & usable)
    groups = []
    for i in idx:
        if groups and (i - groups[-1][-1]) * BIN_HZ <= MERGE_HZ:
            groups[-1].append(i)
        else:
            groups.append([i])
    out = []
    for g in groups:
        width = (g[-1] - g[0] + 1) * BIN_HZ
        if width >= MIN_WIDTH_HZ:
            peak = g[int(np.argmax(rel[g]))]
            out.append({"freq": float(centre + (peak - mid) * BIN_HZ), "width": float(width),
                        "snr": float(rel[peak])})
    return out


def track_limits(signals):
    """Search range per signal: up to 60 kHz, but never past halfway to a neighbour."""
    limits = []
    for i, s in enumerate(signals):
        lo, hi = s["freq"] - TRACK_HZ, s["freq"] + TRACK_HZ
        if i > 0:
            lo = max(lo, (signals[i - 1]["freq"] + s["freq"]) / 2)
        if i + 1 < len(signals):
            hi = min(hi, (signals[i + 1]["freq"] + s["freq"]) / 2)
        limits.append((lo, hi))
    return limits


def track(db, centre, limits):
    """Per signal: (frequency in kHz or NaN if absent, strength above floor in dB)."""
    rel, _ = flatten(db)
    freq = centre + (np.arange(NFFT) - NFFT // 2) * BIN_HZ
    row = []
    for lo, hi in limits:
        sel = np.flatnonzero((freq >= lo) & (freq <= hi))
        best = sel[int(np.argmax(rel[sel]))]
        strength = float(rel[best])
        row.append((freq[best] / 1e3 if strength > PRESENT_DB else np.nan, strength))
    return row


# -------------------------------------------------------------------- probing
def random_order(rng, chips=CHIPS):
    return rng.permutation(np.arange(chips) % 2 == 0)


def welch(values, on):
    """Column-wise Welch t and mean difference, ignoring NaN. Needs 5 per group."""
    t, diff = np.zeros(values.shape[1]), np.zeros(values.shape[1])
    a, b = values[on], values[~on]
    na, nb = np.sum(~np.isnan(a), axis=0), np.sum(~np.isnan(b), axis=0)
    ok = (na >= 5) & (nb >= 5)
    if ok.any():
        a, b = a[:, ok], b[:, ok]
        diff[ok] = np.nanmean(a, axis=0) - np.nanmean(b, axis=0)
        se = np.sqrt(np.nanvar(a, axis=0, ddof=1) / na[ok] + np.nanvar(b, axis=0, ddof=1) / nb[ok])
        floor = 0.25                      # kHz or dB: stops tiny spreads giving huge t
        t[ok] = diff[ok] / np.sqrt(se ** 2 + floor ** 2)
    return t, diff


def analyse_probe(measure, on, rng):
    """measure: [chips, signals, 2]. Threshold covers all signals in the window."""
    n = measure.shape[1]
    values = measure.reshape(len(on), n * 2)          # f0, s0, f1, s1, ...
    t, diff = welch(values, on)
    largest = [np.abs(welch(values, rng.permutation(on))[0]).max() for _ in range(SHUFFLES)]
    limit = float(np.percentile(largest, PERCENTILE))
    big = np.abs(diff) >= np.tile(MIN_EFFECT, n)
    passed = (np.abs(t) > limit) & big
    present = np.mean(~np.isnan(measure[:, :, 0]), axis=0)
    return {"passed": passed.reshape(n, 2), "diff": diff.reshape(n, 2), "present": present}


def label(first, second, i):
    """Return (SELF / NOLINK / UNSURE, explanation) for signal i."""
    if first["present"][i] < MIN_PRESENT and not first["passed"][i, 1]:
        return "UNSURE", "intermittent"
    if not first["passed"][i].any():
        return "NOLINK", "no response to own load"
    for metric, name, unit in ((0, "frequency", "kHz"), (1, "strength", "dB")):
        if (second is not None and first["passed"][i, metric] and second["passed"][i, metric]
                and np.sign(first["diff"][i, metric]) == np.sign(second["diff"][i, metric])):
            mean = (first["diff"][i, metric] + second["diff"][i, metric]) / 2
            return "SELF", f"{name} {mean:+.1f} {unit} under own load (2 probes)"
    return "UNSURE", "responded once, not confirmed"


class RealRadio:
    def __init__(self, gain, null):
        self.gain, self.null = gain, null
        self.undervolted = self.captures = 0

    def spectrum(self, centre, secs):
        for attempt in (1, 2):
            try:
                raw = capture(centre, self.gain, secs)
                break
            except subprocess.TimeoutExpired:
                if attempt == 2:
                    sys.exit("\nThe SDR stopped sending data. Unplug it, plug it in again, "
                             "then rerun. (Also check the power supply.)")
                time.sleep(3)
        self.captures += 1
        flags = subprocess.run(["vcgencmd", "get_throttled"], capture_output=True, text=True).stdout
        self.undervolted += int(flags.split("=")[1], 16) & 1
        return spectrum_db(raw), len(raw)

    def probe(self, centre, limits, order):
        code, count = LOADS["mem"]
        rows = []
        for on in order:
            procs = []
            try:
                if on and not self.null:
                    procs = [subprocess.Popen([sys.executable, "-c", code]) for _ in range(count)]
                time.sleep(0.8)                  # same wait in both states
                db, _ = self.spectrum(centre, 0.4)
            finally:
                for p in procs:
                    p.kill()
                    p.wait()
            rows.append(track(db, centre, limits))
        return np.array(rows)


def centres():
    out = []
    for lo, hi in BANDS:
        c = lo * 1e6 + STEP_HZ / 2
        while c - STEP_HZ / 2 < hi * 1e6 - 1:
            out.append(((lo, hi), c))
            c += STEP_HZ
    return out


def scan(radio, rng, chips=CHIPS, plan=None, log=print):
    signals, traces, raw_bytes = [], [], 0
    plan = plan or centres()
    for n, (band, centre) in enumerate(plan, 1):
        db, size = radio.spectrum(centre, 1.0)
        raw_bytes += size
        found = find_signals(db, centre)
        rel, _ = flatten(db)
        mid = NFFT // 2
        part = rel[mid - HALF : mid + HALF]
        part = part[: len(part) // 8 * 8].reshape(-1, 8).max(axis=1)
        traces.append({"band": band, "start": centre - STEP_HZ / 2, "stop": centre + STEP_HZ / 2,
                       "db": [round(float(v), 1) for v in part]})
        log(f"[{n}/{len(plan)}] {centre/1e6:8.2f} MHz: {len(found)} signal(s)")
        if not found:
            continue
        limits = track_limits(found)
        order = random_order(rng, chips)
        first = analyse_probe(radio.probe(centre, limits, order), order, rng)
        second = None
        if first["passed"].any():
            log("          something responded; confirming with a new random order")
            order = random_order(rng, chips)
            second = analyse_probe(radio.probe(centre, limits, order), order, rng)
        for i, s in enumerate(found):
            origin, why = label(first, second, i)
            s.update(origin=origin, why=why, seen=float(first["present"][i]), band=list(band))
            signals.append(s)
            log(f"          {s['freq']/1e6:9.4f} MHz  {s['snr']:5.1f} dB  {origin:6}  {why}")
    return signals, traces, raw_bytes


# -------------------------------------------------------- merge, clock families
def merge_duplicates(signals):
    """Windows touch, so a signal on an edge can be listed twice."""
    out = []
    for s in sorted(signals, key=lambda s: s["freq"]):
        if out and s["freq"] - out[-1]["freq"] <= DUPLICATE_HZ and s["band"] == out[-1]["band"]:
            a, b = out[-1], s
            keep = max((a, b), key=lambda v: (v["origin"] == "SELF", v["snr"]))
            out[-1] = keep
        else:
            out.append(s)
    return out


def read_display():
    """Return (pixel clock Hz, line rate Hz, text) for the active HDMI mode, or None."""
    try:
        text = subprocess.run(["kmsprint"], capture_output=True, text=True, timeout=10).stdout
    except (OSError, subprocess.TimeoutExpired):
        return None
    m = re.search(r"Crtc .*?(\d+x\d+@[\d.]+)\s+([\d.]+)\s+(\d+)/(\d+)/(\d+)/(\d+)", text)
    if not m:
        return None
    clock = float(m.group(2)) * 1e6
    total = sum(int(m.group(i)) for i in range(3, 7))    # active + porches + sync
    return clock, clock / total, f"{m.group(1)}, pixel clock {clock/1e6:.3f} MHz, line rate {clock/total/1e3:.3f} kHz"


def clock_families(signals, display):
    """Test signals near each pixel-clock harmonic for line-rate spacing.

    The spacing and centre come from the display setting, not from the signals.
    A Rayleigh test asks whether their positions modulo the line rate cluster.
    SELF signals keep their label.
    """
    if display is None:
        return []
    clock, line, _ = display
    families = []
    for n in range(1, 13):
        centre = n * clock
        near = [s for s in signals if abs(s["freq"] - centre) <= COMB_SPAN_HZ]
        if len(near) < COMB_MIN:
            continue
        phase = np.array([2 * np.pi * ((s["freq"] - centre) / line) for s in near])
        mean = np.mean(np.exp(1j * phase))
        p_value = float(np.exp(-len(near) * abs(mean) ** 2))
        offset = float(np.angle(mean) / (2 * np.pi) * line)
        if p_value > COMB_P or abs(offset) > COMB_PPM * 1e-6 * centre:
            continue
        error = np.angle(np.exp(1j * (phase - np.angle(mean)))) / (2 * np.pi) * line
        members = [s for s, e in zip(near, error) if abs(e) <= COMB_TOL_HZ and s["origin"] != "SELF"]
        if len(members) < COMB_MIN:
            continue
        for s in members:
            s["origin"] = "CLOCK"
            s["why"] = f"on display-timing grid: {n} x pixel clock, line-rate spacing"
        best = max(members, key=lambda s: s["snr"])
        families.append({"harmonic": n, "centre": centre, "spacing": line, "members": len(members),
                         "tested": len(near), "p": p_value, "offset": offset,
                         "strongest": best["freq"], "snr": best["snr"],
                         "span": [min(s["freq"] for s in members), max(s["freq"] for s in members)]})
    return families


# ------------------------------------------------------------ compare, report
def compare(signals, previous):
    """Mark NEW / SEEN (or FIRST) and return signals that are gone."""
    if previous is None:
        for s in signals:
            s["change"] = "FIRST"
        return []
    unused = list(previous)
    for s in signals:
        near = [p for p in unused if abs(p["freq"] - s["freq"]) <= SAME_HZ]
        if near:
            unused.remove(min(near, key=lambda p: abs(p["freq"] - s["freq"])))
            s["change"] = "SEEN"
        else:
            s["change"] = "NEW"
    return [dict(p, change="GONE") for p in unused]


def frame(body):
    return f"${body}*{crc16(body.encode()):04X}\n"


def packets(signals, gone, families, quality, changes_only):
    """$RF per signal, $RFFAM per clock family (its members are not sent), $RFSUM."""
    chosen = [s for s in signals + gone if s["origin"] != "CLOCK"]
    if changes_only:
        chosen = [s for s in chosen if s["change"] in ("NEW", "GONE") or s["origin"] == "SELF"]
    lines = [frame(f"RF,{n},{s['freq']/1e3:.1f},{s['width']/1e3:.1f},{s['snr']:.1f},"
                   f"{100*s['seen']:.0f},{s['origin']},{s['change']}")
             for n, s in enumerate(chosen, 1)]
    for f in families:
        lines.append(frame(f"RFFAM,{len(lines)+1},{f['centre']/1e3:.1f},{f['spacing']:.0f},"
                           f"{f['members']},{f['strongest']/1e3:.1f},{f['snr']:.1f},DISPLAY"))
    count = {k: sum(s["origin"] == k for s in signals) for k in ("SELF", "CLOCK", "NOLINK", "UNSURE")}
    new = sum(s["change"] == "NEW" for s in signals)
    lines.append(frame(f"RFSUM,{len(lines)+1},{len(signals)},{count['SELF']},{count['CLOCK']},"
                       f"{count['NOLINK']},{count['UNSURE']},{new},{len(gone)},{quality}"))
    return lines


def chart(traces, signals, band):
    lo, hi = band[0] * 1e6, band[1] * 1e6
    parts = [t for t in traces if tuple(t["band"]) == tuple(band)]
    top = max([40.0] + [v for t in parts for v in t["db"]]) + 4

    def x(f):
        return 40 + 900 * (f - lo) / (hi - lo)

    def y(v):
        return 190 - 170 * min(max(v, -5), top) / top

    svg = [f'<svg viewBox="0 0 960 220" role="img" aria-label="Spectrum {band[0]} to {band[1]} MHz">']
    for v in range(0, int(top), 10):
        svg.append(f'<path class="grid" d="M40 {y(v):.1f}H940"/><text x="34" y="{y(v)+4:.1f}" '
                   f'text-anchor="end">{v}</text>')
    for t in parts:
        n = len(t["db"])
        pts = " ".join(f"{x(t['start'] + (t['stop']-t['start'])*i/n):.1f},{y(v):.1f}"
                       for i, v in enumerate(t["db"])
                       if lo <= t["start"] + (t["stop"] - t["start"]) * i / n <= hi)
        svg.append(f'<polyline class="trace" points="{pts}"/>')
    for s in signals:
        if tuple(s["band"]) == tuple(band) and lo <= s["freq"] <= hi:
            svg.append(f'<circle class="{s["origin"]}" cx="{x(s["freq"]):.1f}" cy="{y(s["snr"]):.1f}" r="5">'
                       f'<title>{s["freq"]/1e6:.4f} MHz, {s["origin"]}: {html.escape(s["why"])}</title></circle>')
    for k in range(5):
        f = lo + (hi - lo) * k / 4
        svg.append(f'<text x="{x(f):.1f}" y="210" text-anchor="middle">{f/1e6:.2f}</text>')
    return "".join(svg) + "</svg>"


def html_report(result):
    signals = result["signals"]
    count = {k: sum(s["origin"] == k for s in signals) for k in ("SELF", "CLOCK", "NOLINK", "UNSURE")}
    names = {"SELF": "Linked to own activity", "CLOCK": "Matches own display timing",
             "NOLINK": "No link found", "UNSURE": "Unsure"}
    family = "".join(
        f"<li><b>{f['members']} signals</b> around {f['centre']/1e6:.3f} MHz ({f['harmonic']} &times; pixel clock), "
        f"spaced {f['spacing']/1e3:.3f} kHz. {f['tested']} tested; common offset {f['offset']/1e3:+.1f} kHz; "
        f"Rayleigh p = {f['p']:.1e}</li>" for f in result["families"]) or "<li>none found</li>"
    display = html.escape(result["display"] or "could not be read")
    cards = "".join(f'<div class="card"><b>{count[k]}</b><span><i class="dot {k}"></i>{v}</span></div>'
                    for k, v in names.items())
    charts = "".join(f"<h2>{b[0]:g} to {b[1]:g} MHz</h2><div class=scroll>"
                     f"{chart(result['traces'], signals, b)}</div>" for b in result["bands"])
    rows = "".join(
        f"<tr><td>{s['freq']/1e6:.4f}</td><td>{s['width']/1e3:.1f}</td><td>{s['snr']:.1f}</td>"
        f"<td>{100*s['seen']:.0f}%</td><td><i class='dot {s['origin']}'></i>{names[s['origin']]}</td>"
        f"<td>{html.escape(s['why'])}</td><td>{s['change']}</td></tr>"
        for s in sorted(signals, key=lambda s: (s["origin"] != "SELF", s["freq"])))
    gone = ", ".join(f"{s['freq']/1e6:.4f}" for s in result["gone"]) or "none"
    banner = ("<p class=warn>CONTROL RUN: the self-load was never started. "
              "Any 'linked' result here is a false alarm.</p>" if result["null"] else "")
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>RF Environment Scan</title>
<style>
:root{{--bg:#fff;--fg:#17202a;--quiet:#5d6d7e;--line:#d5d8dc;--trace:#2471a3;--SELF:#c0392b;--CLOCK:#7d3c98;--NOLINK:#1e8449;--UNSURE:#b9770e}}
@media (prefers-color-scheme:dark){{:root{{--bg:#111518;--fg:#e8eaed;--quiet:#9aa5ae;--line:#313940;--trace:#5dade2;--SELF:#ff7b6b;--CLOCK:#c39bd3;--NOLINK:#58d68d;--UNSURE:#f5b041}}}}
body{{margin:0 auto;max-width:1000px;padding:16px;background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,sans-serif}}
.cards{{display:flex;gap:12px;flex-wrap:wrap}}.card{{border:1px solid var(--line);border-radius:8px;padding:10px 18px}}
.card b{{display:block;font-size:28px}}.dot{{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:6px}}
.dot.SELF{{background:var(--SELF)}}.dot.CLOCK{{background:var(--CLOCK)}}.dot.NOLINK{{background:var(--NOLINK)}}.dot.UNSURE{{background:var(--UNSURE)}}
.scroll{{overflow-x:auto}}svg{{width:100%;min-width:640px}}svg text{{fill:var(--quiet);font-size:11px}}
.grid{{stroke:var(--line)}}.trace{{fill:none;stroke:var(--trace);stroke-width:1}}
circle{{stroke:var(--bg);stroke-width:1.5}}circle.SELF{{fill:var(--SELF)}}circle.CLOCK{{fill:var(--CLOCK)}}circle.NOLINK{{fill:var(--NOLINK)}}circle.UNSURE{{fill:var(--UNSURE)}}
table{{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}}td,th{{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left}}
.warn{{border:2px solid var(--UNSURE);padding:8px 12px;border-radius:8px}}small{{color:var(--quiet)}}
</style></head><body>
<h1>RF Environment Scan</h1><small>{result['time']} &middot; receive only, nothing decoded &middot; levels are dB above the local noise floor, not dBm</small>
{banner}<div class="cards">{cards}</div>
<h2>Signal families from own clocks</h2><p><small>Display: {display}</small></p><ul>{family}</ul>{charts}
<h2>Signals</h2><div class=scroll><table><tr><th>MHz</th><th>Width kHz</th><th>dB</th><th>Seen</th><th>Self-check</th><th>Evidence</th><th>Change</th></tr>{rows}</table></div>
<p>No longer detected since the previous scan (MHz): {gone}</p>
<h2>Report size</h2><p>Raw samples in the discovery pass: {result['raw_bytes']/1e6:.1f} MB. Report lines sent or ready to send: {result['report_bytes']} bytes.</p>
<small>"No link found" does not prove a signal is external. A display-timing match is strong evidence of a family, not proof of where it radiates from. "Linked" does not show which component is responsible or whether it arrives over the air. "New" and "gone" only describe detection between two scans.</small>
</body></html>"""


# ------------------------------------------------------------------- selftest
class FakeRadio:
    """Synthetic spectra: a steady signal, one that moves with load, one bursty."""
    def __init__(self, null=False):
        self.rng, self.null = np.random.default_rng(3), null
        self.undervolted = self.captures = 0

    def spectrum(self, centre, secs, on=False, burst=True):
        freq = (np.arange(NFFT) - NFFT // 2) * BIN_HZ
        power = self.rng.gamma(60, 1 / 60, NFFT)
        move = -40e3 if (on and not self.null) else 0.0
        for offset, amp in ((-450e3, 300.0), (200e3 + move, 300.0), (500e3, 300.0 if burst else 0.0)):
            jitter = self.rng.normal(0, 1e3)
            power += amp * np.exp(-0.5 * ((freq - offset - jitter) / 6e3) ** 2)
        return 10 * np.log10(power), 2 * FS

    def probe(self, centre, limits, order):
        return np.array([track(self.spectrum(centre, 0, on, self.rng.random() < 0.4)[0], centre, limits)
                         for on in order])


def selftest():
    quiet = lambda *_: None
    plan = [((99.0, 101.0), 100e6)]
    found, _, _ = scan(FakeRadio(), np.random.default_rng(1), plan=plan, log=quiet)
    got = {round((s["freq"] - 100e6) / 1e5): s["origin"] for s in found}
    assert got.get(-4) == "NOLINK" or got.get(-5) == "NOLINK", got
    assert got.get(2) == "SELF", got
    assert got.get(5) == "UNSURE", got
    found, _, _ = scan(FakeRadio(null=True), np.random.default_rng(2), plan=plan, log=quiet)
    assert not any(s["origin"] == "SELF" for s in found), found
    old = [{"freq": 1e8, "width": 1e4, "snr": 10, "seen": 1, "origin": "NOLINK"}]
    new = [{"freq": 2e8}]
    assert compare(new, old)[0]["change"] == "GONE" and new[0]["change"] == "NEW"
    timing = (148.5e6, 67.5e3, "test")
    rng = np.random.default_rng(9)

    def sigs(freqs):
        return [{"freq": float(f), "snr": 10.0, "origin": "NOLINK", "why": "", "band": [444, 447]}
                for f in freqs]

    comb = sigs(445.5e6 + 67.5e3 * np.arange(-8, 9) - 2500 + rng.normal(0, 1500, 17))
    assert clock_families(comb, timing)[0]["members"] >= 15
    assert all(not clock_families(sigs(rng.uniform(444e6, 447e6, 30)), timing) for _ in range(500))
    assert not clock_families(sigs(445.5e6 + 56.25e3 * np.arange(-8, 9)), timing), "wrong spacing matched"
    assert len(merge_duplicates(sigs([1e8, 1e8 + 3e3, 1.002e8]))) == 2
    print("selftest passed: line-rate comb found; 500 random sets and a wrong spacing rejected")
    print("selftest passed: steady=NOLINK, moving=SELF, bursty=UNSURE, control=no SELF")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", help="C6 serial port, e.g. /dev/ttyACM0")
    ap.add_argument("--changes-only", action="store_true", help="send only NEW, GONE and SELF signals")
    ap.add_argument("--gain", type=float, default=36.4)
    ap.add_argument("--seed", type=int, help="fix the random order (default: random)")
    ap.add_argument("--null", action="store_true", help="control run: never start the self-load")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()

    seed = args.seed if args.seed is not None else int(time.time())
    radio = RealRadio(args.gain, args.null)
    started = time.time()
    signals, traces, raw_bytes = scan(radio, np.random.default_rng(seed))

    signals = merge_duplicates(signals)
    display = read_display()
    families = clock_families(signals, display)
    for f in families:
        print(f"display family: {f['members']} of {f['tested']} signals near {f['centre']/1e6:.3f} MHz "
              f"on a {f['spacing']/1e3:.3f} kHz grid (p={f['p']:.1e}, offset {f['offset']/1e3:+.1f} kHz)")
    SURVEYS.mkdir(parents=True, exist_ok=True)
    latest = SURVEYS / "latest.json"
    previous = json.loads(latest.read_text()) if latest.exists() else None
    if previous and (previous["gain"] != args.gain or previous["bands"] != [list(b) for b in BANDS]):
        previous = None
    gone = compare(signals, previous["signals"] if previous else None)
    quality = "LOWPOWER" if radio.undervolted else "OK"
    lines = packets(signals, gone, families, quality, args.changes_only)
    now = datetime.datetime.now().astimezone()
    result = {"time": now.isoformat(" ", "seconds"), "null": args.null, "seed": seed, "gain": args.gain,
              "bands": [list(b) for b in BANDS], "families": families,
              "display": display[2] if display else None, "signals": signals, "gone": gone, "traces": traces,
              "raw_bytes": raw_bytes, "report_bytes": sum(len(l) for l in lines),
              "undervolted_captures": radio.undervolted, "captures": radio.captures,
              "seconds": round(time.time() - started)}
    stem = SURVEYS / (now.strftime("%Y%m%d_%H%M%S") + ("_null" if args.null else ""))
    stem.with_suffix(".json").write_text(json.dumps(result))
    stem.with_suffix(".html").write_text(html_report(result))
    (SURVEYS / "report.html").write_text(html_report(result))
    if not args.null:                       # a control run must not become the baseline
        latest.write_text(json.dumps(result))

    link = Link(args.port) if args.port else None
    print()
    for line in lines:
        print(line.strip() + (f"  <- {link.send(line)}" if link else ""))
    print(f"\n{len(signals)} signals, {len(gone)} gone, {result['seconds']} s, "
          f"undervolted captures {radio.undervolted}/{radio.captures}")
    print(f"report: {stem.with_suffix('.html')}")


if __name__ == "__main__":
    main()
