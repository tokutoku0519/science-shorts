#!/bin/bash
# 「1分間でわかる科学」の制作環境を用意する（新しいセッションで毎回最初に実行）
# 音声エンジン・フォント・BGM・描画ライブラリは数学チャンネルの setup.sh をそのまま使う（数学側のファイルは変更しない）。
set -e
R=$(cd "$(dirname "$0")" && pwd)
MATH=${MATH_TOOLS:-/home/claude/math-shorts-tools}
[ -d "$MATH" ] || { echo "数学チャンネルの math-shorts-tools を $MATH に clone してください"; exit 1; }
bash "$MATH/setup.sh"
mkdir -p /home/claude/final
echo SCI_SETUP_OK
