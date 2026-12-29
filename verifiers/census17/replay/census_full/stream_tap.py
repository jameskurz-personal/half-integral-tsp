"""Copy stdin to stdout unchanged, record its SHA-256 and its "G <graph6>" lines.

usage: stream_tap.py <headers-file> <sha256-file>
"""
import hashlib
import re
import sys


def main():
    sha, rest = hashlib.sha256(), b""
    header = re.compile(rb"^G ([^\n]*)\n", re.M)
    with open(sys.argv[1], "wb") as heads:
        while True:
            block = sys.stdin.buffer.read(1 << 20)
            if not block:
                break
            sha.update(block)
            sys.stdout.buffer.write(block)
            text = rest + block
            cut = text.rfind(b"\n") + 1
            for g in header.findall(text[:cut]):
                heads.write(g + b"\n")
            rest = text[cut:]
    if rest:
        raise SystemExit("stream does not end with a newline")
    sys.stdout.buffer.flush()
    with open(sys.argv[2], "w") as fh:
        fh.write(sha.hexdigest() + "\n")


if __name__ == "__main__":
    main()
