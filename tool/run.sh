#!/bin/sh
# HelixMap entry point: mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
DIR="$(cd "$(dirname "$0")" && pwd)"
exec python3 "$DIR/pipeline.py" "$@"
