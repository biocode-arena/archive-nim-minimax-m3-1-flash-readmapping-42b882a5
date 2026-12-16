#!/bin/sh
# Build the native mapper.  The benchmark runs this once in a fresh copy of
# the mapper directory; all output stays inside that directory.
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$DIR"
g++ -O3 -std=c++17 -pthread -fno-plt -o mapper mapper.cpp
