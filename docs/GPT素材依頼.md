# GPTへの素材調達依頼（2026-12-28 Claude作成）

## REQ-B001-01｜Apollo 15「Hammer-Feather Drop」公式映像（最優先・SCI-B001の完成に必須）

- 状況：Claudeの実行環境では `science.nasa.gov` と `nssdc.gsfc.nasa.gov` への通信が遮断され、取得できませんでした（転載動画での代替はしていません）。
- 取得先（公式。どちらか1つ）：
  1. NASA Science「The Apollo 15 Hammer-Feather Drop」の Downloads → MP4（.m4v、14.39 MB）
     https://science.nasa.gov/resource/the-apollo-15-hammer-feather-drop/
  2. NASA NSSDCA の配布ファイル `AS15_Ham_feath_drop.mp4` または `AS15_Ham_feath_drop3.mp4`
     https://nssdc.gsfc.nasa.gov/planetary/lunar/apollo_15_feather_drop.html
- 依頼内容：
  - ファイル本体を、本人経由またはリポジトリで Claude に渡す（ファイル名はそのまま）
  - 次を記録：取得URL・取得日・ファイルサイズ・再生時間・解像度
  - 手を離す瞬間と着地の瞬間の時刻（秒）。Claude が `DROP_AT` に入れて再出力します
  - 映像内に第三者の素材・ロゴ・字幕が入っていないか
  - 公開・収益化を含む利用可否の判断（NASA Images and Media Usage Guidelines：https://www.nasa.gov/nasa-brand-center/images-and-media/）。宇宙飛行士の肖像・NASA標章を、広告・サムネイル・チャンネルアイコンには使わない前提
- 受け取ったあとの Claude 側の作業：`episodes/sci_b001_moon_feather_hammer/assets/` に置き、`DROP_AT` を設定して再出力（数分）。

## 今後の量産で依頼に回すもの（判断基準）

| 素材 | Claude | GPT・本人へ依頼 |
|---|---|---|
| 図解・グラフ・式・模式図 | 自作する | — |
| 数式・数値で動かすCG・シミュレーション | 自作する | — |
| 公的機関・研究機関の実写・観測映像 | 取得先の特定まで | ファイル取得・利用条件の確認 |
| 実験の実写撮影 | 不可 | 撮影または許諾済み素材の調達 |
| 生成AIによる実験の再現映像 | 作らない | 生成する場合は「AIによる再現（実験映像ではありません）」を常時表示する前提で依頼 |
| 写真（人物・製品・施設） | 使わない | 許諾済み素材の調達 |
