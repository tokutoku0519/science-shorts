"""「1分間でわかる科学」1本ぶんのひな形。コピーして使う（PIPELINE.md 参照）。

変えるのは 3か所だけ：
  1. META（題名・概要・出典・素材）
  2. 上部の問い・式（swap の items）
  3. draw_media()：中央の映像レイヤー（A=図解 / B=実写 / C=CG・シミュレーション）
字幕帯・クレジット・まとめ画面・BGM・SRT・概要欄は共通で、触らない。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib'))
from scilib import *
from lines import LINES

HERE = os.path.dirname(os.path.abspath(__file__))
FORMAT = 'A'                     # 'A' 図解 / 'B' 実写 / 'C' CG
KIND_OF = {'A': 'diagram', 'B': 'live', 'C': 'cg'}[FORMAT]

# B（実写）のとき：素材ファイルと、素材の中の基準時刻（秒）
ASSET = os.path.join(HERE, 'assets', 'source.mp4')
ASSET_SYNC = None                # 例：12.3（この瞬間を区切り2の開始に合わせる）
clip = Clip(ASSET) if (FORMAT == 'B' and ASSET_SYNC is not None) else Clip(None)

META = dict(
    id='SCI-X000', format=FORMAT, title='（題名） #shorts',
    summary='（概要文。重要な条件・数値は省略しない）',
    visual_note='（実写／CG／図解の区別。AI再現なら「AIによる再現（実験映像ではありません）」）',
    sources=['（出典名 URL）'],
    materials=['（素材名・権利者・利用条件・加工内容）'],
    tags=['#科学', '#1分間でわかる科学', '#shorts'],
    placeholder=(FORMAT == 'B' and not clip.available),
)

tl = TL(LINES); L = tl.L
A = mkA(L)
RECAP = len(LINES) - 1           # 最後の行を「まとめ」にする
def at(i, f): return L[i][0] + f * (L[i][1] - L[i][0])

def draw_media(img, t, a):
    """中央の映像レイヤー。MEDIA=(40,470,1040,1350) の中に描く。"""
    if FORMAT == 'B':
        if clip.available:
            clip.draw(img, max(0.0, ASSET_SYNC + (t - L[1][0])), a)
        else:
            placeholder(img, MEDIA, '実写素材待ち', '（素材名）を取得後に差し替え', a)
        source_label(img, '実写：（権利者 / 撮影年）', a)
    else:
        pass                     # A・C：ここに図やCGを描く（episodes/ の3本が見本）

def frame(t):
    img = new_frame()
    rec = A(t, RECAP)
    swap(img, t, L, [
        (0, 0, jp_img('（冒頭2秒の具体的な問い）', 64, WHITE), None),
    ], y=TITLE_Y, end=L[RECAP][0])
    draw_media(img, t, (1 - rec) * ease(prog(t, 0, 0.3)))
    kind_badge(img, KIND_OF, (1 - rec) * ease(prog(t, 0, 0.3)))
    if rec > 0.01:
        recap(img, t, L, RECAP, [(0.3, jp_img('（まとめ1）', 56, WHITE)),
                                 (1.2, jp_img('（まとめ2）', 60, YELLOW))], y0=700, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img

if __name__ == '__main__': sci_main(frame, tl, LINES, META)
