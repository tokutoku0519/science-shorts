#!/bin/sh
# この回の分子シミュレーションを作り直す（sim/*.bin は大きいのでリポジトリには入れていない）
set -e
cd "$(dirname "$0")"; mkdir -p sim
S=../../sim/md2e
gcc -O3 -march=native -o ../../sim/md2e ../../sim/md2e.c -lm
gcc -O3 -march=native -o ../../sim/piston ../../sim/piston.c -lm
$S gas 90 60 80 0 1.0 1500 300 11 sim/main.bin
$S gas 90 60 80 0 1.0 900 300 20 sim/cold.bin
$S gas 90 30 80 0 1.0 900 300 120 sim/half.bin
$S gas 90 60 80 0 1.0 900 300 50 sim/cold2.bin
$S gas 90 60 80 0 2.0 900 300 150 sim/hot.bin
../../sim/piston 60 60 80 60 1.0 2.0 510 1100 300 11 sim/piston.bin
