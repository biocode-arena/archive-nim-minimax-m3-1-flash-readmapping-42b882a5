#!/usr/bin/env python3
"""HelixMap front end.

Parses the manifest, decompresses the FASTQ files with the standard library
gzip module (no zlib development headers are available for C/C++) and streams
the records into the native mapper process through pipes.
"""

import gzip
import os
import subprocess
import sys
import threading

HERE = os.path.dirname(os.path.abspath(__file__))
MAPPER = os.path.join(HERE, "mapper")


def parse_manifest(path):
    tech = "illumina"
    files = []
    base = os.path.dirname(os.path.abspath(path))
    with open(path, "r", encoding="utf-8") as handle:
        header = handle.readline().split()
        for line in handle:
            line = line.strip()
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                continue
            tech = fields[1].strip().lower()
            for name in fields[2].split(","):
                name = name.strip()
                if not name:
                    continue
                if os.path.isabs(name):
                    files.append(name)
                else:
                    files.append(os.path.join(base, name))
            break
    if not files:
        raise SystemExit("manifest lists no read files")
    return tech, files


def open_reads(path):
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rb")
    return open(path, "rb")


def feed(path, fd, errors):
    try:
        with open_reads(path) as src:
            with os.fdopen(fd, "wb", closefd=True) as dst:
                while True:
                    chunk = src.read(1 << 20)
                    if not chunk:
                        break
                    dst.write(chunk)
    except BrokenPipeError:
        pass
    except Exception as exc:  # pragma: no cover - diagnostics only
        errors.append("%s: %s" % (path, exc))
    try:
        os.close(fd)
    except OSError:
        pass


def main():
    if len(sys.argv) != 5:
        sys.stderr.write("usage: pipeline.py <ref.fa> <manifest.tsv> <out.sam> <threads>\n")
        return 2
    ref, manifest, out, threads = sys.argv[1:5]
    tech, files = parse_manifest(manifest)
    paired = len(files) >= 2

    r1, w1 = os.pipe()
    r2, w2 = os.pipe()
    argv = [MAPPER, ref, out, str(threads), str(r1), str(r2) if paired else "-1", tech]
    proc = subprocess.Popen(argv, pass_fds=(r1, r2))
    os.close(r1)
    os.close(r2)

    errors = []
    threads_list = []
    t1 = threading.Thread(target=feed, args=(files[0], w1, errors))
    threads_list.append(t1)
    if paired:
        t2 = threading.Thread(target=feed, args=(files[1], w2, errors))
        threads_list.append(t2)
    else:
        os.close(w2)
    for t in threads_list:
        t.start()
    for t in threads_list:
        t.join()
    rc = proc.wait()
    for e in errors:
        sys.stderr.write("[helixmap] read error %s\n" % e)
    return rc


if __name__ == "__main__":
    sys.exit(main())
