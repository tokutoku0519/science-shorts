#!/bin/sh
# この回の分子シミュレーションを作り直す（sim/*.bin は大きいのでリポジトリには入れていない）
set -e
cd "$(dirname "$0")"; mkdir -p sim
gcc -O3 -march=native -o ../../sim/md2e ../../sim/md2e.c -lm
S=../../sim/md2e
# 外から何もしない間の平均が 0.71 と 0.86（比 約1.2 = 293 K : 353 K、20℃ と 80℃）になるように、落ち着かせる温度を選んだ
$S nve 680 30 30 0 0.70 900 25 5 sim/cold.bin
$S nve 680 30 30 0 0.87 400 25 6 sim/hot.bin
# 0.70 から 0.01 まで少しずつ冷やす
$S ramp 680 30 30 0 0.70 700 100 7 sim/cool.bin 0.01
