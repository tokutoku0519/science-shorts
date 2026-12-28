#!/bin/sh
set -e
cd "$(dirname "$0")"; mkdir -p sim
S=../../sim/md2e
$S evap 240 30 20 0.02 0.5 900 120 8 sim/open.bin
$S closed 240 30 20 0.02 0.5 900 120 8 sim/closed.bin
