#!/usr/bin/env python3
"""Send a SAVED scan to the C6, to test the link without scanning again.

    python3 tools/send_report.py                      # print only
    python3 tools/send_report.py --port /dev/ttyACM0  # send, show C6 replies

These are old results being replayed, not a live measurement.
"""
import argparse
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "rf"))
from envscan import SURVEYS, packets  # noqa: E402
from hf_detect import Link  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", help="C6 serial port")
    ap.add_argument("--file", help="scan JSON (default: latest normal scan)")
    args = ap.parse_args()
    path = pathlib.Path(args.file) if args.file else SURVEYS / "latest.json"
    scan = json.loads(path.read_text())
    quality = "LOWPOWER" if scan["undervolted_captures"] else "OK"
    lines = packets(scan["signals"], scan["gone"], scan["families"], quality, False)
    print(f"replaying saved scan from {scan['time']}\n")
    link = Link(args.port) if args.port else None
    acked = 0
    for line in lines:
        print(line.strip())
        if link:
            reply = link.send(line)
            acked += reply.startswith("ACK,")
            print(f"   C6: {reply}")
    if link:
        print(f"\n{acked} of {len(lines)} lines acknowledged")
        sys.exit(0 if acked == len(lines) else 1)


if __name__ == "__main__":
    main()
