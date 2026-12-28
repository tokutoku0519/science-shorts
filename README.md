# science-shorts

YouTubeショート「1分間でわかる科学」（「1分間でわかる数学」の姉妹チャンネル）の制作ツールと試作動画です。
試作段階のため、公開・予約投稿はしていません。

## 試作動画（`videos/`）

どの回も、表面だけの説明で終わらせず、分子の動きを計算（シミュレーション）して「中で何が起きているか」を見せています。

| ファイル | 内容 | 長さ |
|---|---|---|
| `sci_s001_water_heat.mp4` | 温めた水の中で何が起きている？ 湯気の正体 | 約93秒 |
| `sci_s002_gas_pressure.mp4` | 空気が押す力の正体（圧力＝分子のぶつかり、ボイルの法則、温めた風船） | 約67秒 |
| `sci_s003_diffusion.mp4` | インクはなぜ混ぜなくても広がる？（拡散、温度による違い） | 約57秒 |
| `sci_s004_sweat_cooling.mp4` | 汗をかくと涼しくなるのはなぜ？（蒸発で冷える＝気化熱） | 約56秒 |
| `sci_c001_earth_moon_distance.mp4` | 地球と月は実はこんなに離れている（CG） | 約46秒 |

各動画と同じ名前の `.srt` は字幕、`_概要欄.txt` は概要欄の案（出典・映像についての注意つき）です。

## 中身

- `PIPELINE.md`：制作の手順と原則（説明の原則、視聴者、管理シート）
- `slib/scilib.py`：共通テンプレート（数学チャンネルの mlib を読み込み、科学用の部品を足す）
- `slib/simdraw.py`：分子シミュレーション回の共通描画（分子・通り道・拡大鏡・場面の切り替え）
- `sim/md2e.c`：2次元の分子動力学（gas＝気体、diffuse＝液体、evap／closed＝蒸発あり／ふたあり）。速さと壁への衝突も書き出す
- `sim/md2d.c`：s001 で使った版（液体・沸騰・湯気）
- `episodes/<回>/`：1本ぶんの台本（`lines.py`）と映像（`render.py`）。`sims.sh` でその回のシミュレーションを作り直せる
- `templates/episode/`：1本ぶんのひな形
- `plan/`：企画1000本（管理シート「図で見る科学」と同じ内容）
- `ledger/素材台帳.csv`、`docs/`：素材台帳・GPTへの素材依頼・納品メモ

## 作り直し方（制作環境）

数学チャンネルの math-shorts-tools の `setup.sh` で音声（VOICEVOX:青山龍星）と共通ライブラリを入れたあと：

```
gcc -O3 -march=native -o sim/md2e sim/md2e.c -lm
```

```
sh episodes/sci_s002_gas_pressure/sims.sh
```

```
cd episodes/sci_s002_gas_pressure
```

```
python3 -c "import sys; sys.path.insert(0,'/home/claude/mlib'); import lib; from lines import LINES, SPEED; lib.tts(LINES, speed=SPEED)"
```

```
python3 render.py ../../videos/sci_s002_gas_pressure.mp4
```

（render.py は制作環境のパス `/home/claude/sci-shorts-tools` を前提にしています。s001 はシミュレーション結果 `sim/*.bin` をそのまま入れてあります）
