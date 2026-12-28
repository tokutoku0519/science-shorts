"""分子シミュレーション回の共通描画（cairo）。sci_s001 の描き方をまとめたもの。

使い方：from simdraw import *（scilib の内容もまとめて入る）
  Cv()              : 画面全体の cairo キャンバス。最後に img.alpha_composite(cv.to_pil())
  panel(c,box,a)    : 角丸の暗いパネルを塗り、その中に描画を限る（終わったら c.restore()）
  balls(...)        : 分子を丸で描く（色は1色または分子ごと）
  water(...)        : 水分子（赤い O と白い H 2つ。向きは模式）
  trail(...)        : 1つの分子の通り道
  speed_col(v, vmax): 速さ → 青（遅い）〜赤（速い）
  txt(img, ...)     : 文字を置く
  winf(L)           : 区切り i0 の開始で出て i1 の開始の直前に消える重みを作る（場面は重ならない）
"""
import math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scilib import *          # noqa: F401,F403
import numpy as np
import cairocffi as cairo


class Cv:
    def __init__(self):
        self.surf = cairo.ImageSurface(cairo.FORMAT_ARGB32, W, H)
        self.c = cairo.Context(self.surf)

    def to_pil(self):
        a = np.frombuffer(self.surf.get_data(), np.uint8).reshape(H, W, 4)
        return Image.fromarray(a[..., [2, 1, 0, 3]].copy(), 'RGBA')


def rrect(c, box, r=22):
    x0, y0, x1, y1 = box
    c.new_path()
    c.arc(x0 + r, y0 + r, r, math.pi, 1.5 * math.pi); c.arc(x1 - r, y0 + r, r, 1.5 * math.pi, 0)
    c.arc(x1 - r, y1 - r, r, 0, 0.5 * math.pi); c.arc(x0 + r, y1 - r, r, 0.5 * math.pi, math.pi); c.close_path()


def panel(c, box, a, fill=(0.11, 0.125, 0.18)):
    c.save(); rrect(c, box)
    c.set_source_rgba(*fill, a); c.fill_preserve(); c.clip()


def frame_line(c, box, a, col=(1, 1, 1), w=3):
    rrect(c, box); c.set_source_rgba(*col, a); c.set_line_width(w); c.stroke()


def to_screen(pos, box, sx0, sy0, sc):
    return box[0] + (pos[:, 0] - sx0) * sc, box[3] - (pos[:, 1] - sy0) * sc


def balls(c, pos, box, sx0, sy0, sc, a, col=(0.55, 0.80, 1.0), r=0.45, cols=None):
    X, Y = to_screen(pos, box, sx0, sy0, sc)
    rr = r * sc
    for k in range(len(X)):
        cc = col if cols is None else cols[k]
        c.set_source_rgba(cc[0], cc[1], cc[2], a); c.arc(X[k], Y[k], rr, 0, 2 * math.pi); c.fill()
    return X, Y


O_COL = (0.89, 0.33, 0.33); H_COL = (0.93, 0.94, 0.96)


def water(c, pos, ids, t, box, sx0, sy0, sc, a, ring=None, tint=None):
    """水分子。tint を与えると O の色をその色にする（速さの色分けなど）。"""
    x0, y0, x1, y1 = box
    ro, rh, d = 0.40 * sc, 0.25 * sc, 0.36 * sc
    X, Y = to_screen(pos, box, sx0, sy0, sc)
    ids = ids.astype(float)
    th = ids * 2.399 + t * (0.5 + (ids % 7) * 0.12) * np.where(ids % 2, 1, -1)
    vis = (X > x0 - sc) & (X < x1 + sc) & (Y > y0 - sc) & (Y < y1 + sc)
    for k in np.nonzero(vis)[0]:
        px, py, q = X[k], Y[k], th[k]
        c.set_source_rgba(*H_COL, a)
        for dq in (-0.91, 0.91):
            c.arc(px + d * math.cos(q + dq), py + d * math.sin(q + dq), rh, 0, 2 * math.pi); c.fill()
        oc = O_COL if tint is None else tint[k]
        c.set_source_rgba(oc[0], oc[1], oc[2], a); c.arc(px, py, ro, 0, 2 * math.pi); c.fill()
        if ring is not None and ring[k]:
            c.set_source_rgba(1.0, 0.81, 0.29, a * 0.95); c.set_line_width(3)
            c.arc(px, py, ro + 0.5 * sc, 0, 2 * math.pi); c.stroke()
    return X, Y


def trail(c, pts, box, sx0, sy0, sc, a, col=(1.0, 0.81, 0.29), w=4, dot=True):
    if len(pts) < 2 or a <= 0.01:
        return
    X, Y = to_screen(np.asarray(pts), box, sx0, sy0, sc)
    c.set_source_rgba(*col, a); c.set_line_width(w)
    c.move_to(X[0], Y[0])
    for xx, yy in zip(X[1:], Y[1:]): c.line_to(xx, yy)
    c.stroke()
    if dot:
        c.arc(X[-1], Y[-1], 8, 0, 2 * math.pi); c.fill()


def speed_col(v, vmax):
    u = np.clip(np.asarray(v) / vmax, 0, 1)
    # 青 (0.35,0.65,1.0) → 白っぽい → 赤 (1.0,0.35,0.30)
    r = np.where(u < 0.5, 0.35 + 1.3 * u, 1.0)
    g = np.where(u < 0.5, 0.65 + 0.3 * u, 0.80 - 0.9 * (u - 0.5))
    b = np.where(u < 0.5, 1.0 - 0.2 * u, 0.9 - 1.2 * (u - 0.5))
    return list(zip(r, g, b))


def arrow(c, x0, y0, x1, y1, a, col=(1, 1, 1), w=5, head=18):
    c.set_source_rgba(*col, a); c.set_line_width(w)
    c.move_to(x0, y0); c.line_to(x1, y1); c.stroke()
    ang = math.atan2(y1 - y0, x1 - x0)
    c.move_to(x1, y1)
    c.line_to(x1 - head * math.cos(ang - 0.45), y1 - head * math.sin(ang - 0.45))
    c.line_to(x1 - head * math.cos(ang + 0.45), y1 - head * math.sin(ang + 0.45)); c.close_path(); c.fill()


def txt(img, s, size, col, x, y, a=1.0, font=JP):
    if a > 0.01:
        place(img, jp_img(s, size, col, font), x, y, 1, a)


def winf(L):
    def win(t, i0, i1, d=0.4):
        # 前の場面が消えきってから次が出る（重ならない）。区切りの間（0.5〜0.9秒）で切り替える
        on = ease(prog(t, L[i0][0] - d, L[i0][0]))
        return on * (1 - ease(prog(t, L[i1][0] - 2.1 * d, L[i1][0] - d))) if i1 is not None else on
    return win


def track(frames, idx, k0, k1):
    """id=idx の分子の位置を、フレーム k0〜k1 で集める（消えたら打ち切り）。"""
    out = []
    for f in frames[k0:k1 + 1]:
        w = np.nonzero(f[1] == idx)[0]
        if not len(w):
            break
        out.append(f[0][w[0]])
    return np.array(out)


def magnifier(c, mx, my, mr, src, a):
    """拡大鏡の枠と、元の場所 src=(x,y) へ伸びる線。中身は呼び出し側で描く（clip 済みで呼ぶ）。"""
    c.set_source_rgba(1, 1, 1, a * 0.35); c.set_line_width(3)
    c.move_to(*src); c.line_to(mx - mr * 0.72, my - mr * 0.7)
    c.move_to(*src); c.line_to(mx - mr * 0.72, my + mr * 0.7); c.stroke()


def lens_begin(c, mx, my, mr, a):
    c.save(); c.new_path(); c.arc(mx, my, mr, 0, 2 * math.pi)
    c.set_source_rgba(0.11, 0.125, 0.18, a); c.fill_preserve(); c.clip()


def lens_end(c, mx, my, mr, a):
    c.restore(); c.set_source_rgba(1, 1, 1, a); c.set_line_width(6); c.arc(mx, my, mr, 0, 2 * math.pi); c.stroke()
