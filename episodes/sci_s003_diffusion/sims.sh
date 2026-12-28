#!/bin/sh
set -e
cd "$(dirname "$0")"; mkdir -p sim
S=../../sim/md2e
$S diffuse 680 30 30 0 0.65 1100 300 21 sim/main.bin
$S diffuse 680 30 30 0 0.5 520 220 22 sim/cold.bin
$S diffuse 680 30 30 0 0.85 520 220 22 sim/hot.bin
