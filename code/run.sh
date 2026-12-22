#!/bin/sh
# Runs the program at Idle priority (on Windows) and writes out/checks39.out; compare with expected/.
set -e
cd "$(dirname "$0")"
mkdir -p out
python idle.py checks39.py > out/checks39.out
if cmp -s expected/checks39.out out/checks39.out; then echo "OK   checks39.out"; else echo "DIFF checks39.out"; fi
