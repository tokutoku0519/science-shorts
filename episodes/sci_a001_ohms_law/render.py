"""SCI-A001 オームの法則（A：図解アニメーション型）。理想回路・温度一定の計算例。"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib'))
from scilib import *
from lines import LINES

META = dict(
    id='SCI-A001', format='A', title='オームの法則を1分で理解する #shorts',
    summary='同じ抵抗にかける電圧を2倍にすると、電流はどうなる？ 電圧・電流・抵抗の関係（V＝IR）を回路の図で見ていきます。'
            '計算例は、温度一定でオームの法則に従う理想的な抵抗とした場合です。',
    visual_note='回路・グラフはすべて自作の図解です（実物の回路の映像ではありません）。家庭用電源などでの実験は行わないでください。',
    sources=['OpenStax, College Physics 2e, 20.2 Ohm’s Law: Resistance and Simple Circuits '
             'https://openstax.org/books/college-physics/pages/20-2-ohms-law-resistance-and-simple-circuits',
             'OpenStax, University Physics Volume 2, 9.4 Ohm’s Law '
             'https://openstax.org/books/university-physics-volume-2/pages/9-4-ohms-law'],
    tags=['#科学', '#物理', '#オームの法則', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L)
def at(i, f): return L[i][0] + f * (L[i][1] - L[i][0])

# 回路（時計回りの長方形ループ）
CX, CY, RW, RH = W / 2, 880, 680, 500
X0, Y0, X1, Y1 = CX - RW / 2, CY - RH / 2, CX + RW / 2, CY + RH / 2
PER = 2 * (RW + RH)
def loop_pt(s):
    """左下から上へ（電池の+側から出て）時計回り。s は周長に沿った距離。"""
    s %= PER
    if s < RH: return (X0, Y1 - s), (0, -1)
    s -= RH
    if s < RW: return (X0 + s, Y0), (1, 0)
    s -= RW
    if s < RH: return (X1, Y0 + s), (0, 1)
    s -= RH
    return (X1 - s, Y1), (-1, 0)

def volts(t):
    v = 8.0
    v = lerp(v, 16.0, ease(prog(t, 0.9, 1.6)))                 # 冒頭：8V→16V
    v = lerp(v, 8.0, ease(prog(t, L[1][0] - 0.6, L[1][0])))
    v = lerp(v, 16.0, ease(prog(t, at(7, 0.1), at(7, 0.4))))
    return v

R_OHM = 4.0
_phase = {}
def flow_s(t):
    """矢印の進んだ距離（電流に比例する速さで積分）。"""
    n = int(t * FPS)
    if n in _phase: return _phase[n]
    s = 0.0
    for k in range(n):
        tk = k / FPS
        s += (8.0 if tk < L[1][0] else volts(tk)) / R_OHM * 38 / FPS
    _phase[n] = s
    return s

def draw_circuit(img, t, a, hiV=0, hiI=0, hiR=0, show_val=True, mystery=False):
    if a <= 0.01: return
    lay = Image.new('RGBA', (W, H), (0, 0, 0, 0)); d = ImageDraw.Draw(lay)
    wc = WHITE + (int(220 * a),)
    bx, by = X0, CY            # 電池（左辺の中央）
    rx, ry = CX, Y0            # 抵抗（上辺の中央）
    mx, my = X1, CY            # 電流計（右辺の中央）
    d.line([(X0, Y1), (X0, by + 28)], fill=wc, width=6); d.line([(X0, by - 28), (X0, Y0)], fill=wc, width=6)
    d.line([(X0, Y0), (rx - 90, Y0)], fill=wc, width=6); d.line([(rx + 90, Y0), (X1, Y0)], fill=wc, width=6)
    d.line([(X1, Y0), (X1, my - 62)], fill=wc, width=6); d.line([(X1, my + 62), (X1, Y1)], fill=wc, width=6)
    d.line([(X1, Y1), (X0, Y1)], fill=wc, width=6)
    # 電池：長い線が＋（上）
    vc = lerpc(WHITE, YELLOW, hiV)
    d.line([(bx - 60, by - 28), (bx + 60, by - 28)], fill=vc + (int(255 * a),), width=8)
    d.line([(bx - 32, by + 28), (bx + 32, by + 28)], fill=vc + (int(255 * a),), width=14)
    # 抵抗（長方形の記号）
    rc = lerpc(WHITE, ORANGE, hiR)
    d.rectangle([rx - 90, ry - 34, rx + 90, ry + 34], fill=(18, 20, 28, int(255 * a)), outline=rc + (int(255 * a),), width=7)
    # 電流計
    ic = lerpc(WHITE, BLUE, hiI)
    d.ellipse([mx - 62, my - 62, mx + 62, my + 62], fill=(18, 20, 28, int(255 * a)), outline=ic + (int(255 * a),), width=7)
    img.alpha_composite(lay)
    place(img, jp_img('A', 52, ic), mx, my - 4, 1, a)
    place(img, jp_img('＋', 40, vc), bx - 92, by - 30, 1, a)
    place(img, jp_img('－', 40, vc), bx - 92, by + 30, 1, a)
    # 電流の向きの矢印（慣用の電流の向き：＋極から外の回路を通って－極へ）
    s0 = flow_s(t)
    lay = Image.new('RGBA', (W, H), (0, 0, 0, 0)); d = ImageDraw.Draw(lay)
    for k in range(16):
        (px, py), (dx, dy) = loop_pt(s0 + k * PER / 16)
        if abs(px - bx) < 50 and abs(py - by) < 60: continue
        if abs(px - rx) < 100 and abs(py - ry) < 40: continue
        if abs(px - mx) < 70 and abs(py - my) < 70: continue
        nx, ny = -dy, dx
        pts = [(px + dx * 16, py + dy * 16), (px - dx * 10 + nx * 13, py - dy * 10 + ny * 13), (px - dx * 10 - nx * 13, py - dy * 10 - ny * 13)]
        d.polygon(pts, fill=BLUE + (int(255 * a * (0.55 + 0.45 * hiI)),))
    img.alpha_composite(lay)
    if show_val:
        v = volts(t); i = v / R_OHM
        place(img, T(r'%d\,\mathrm{V}' % round(v), YELLOW, 64), bx + 115, by, 1, a)
        place(img, T(r'4\,\Omega', ORANGE, 60), rx, ry - 80, 1, a)
        place(img, T(r'?\,\mathrm{A}' if mystery else r'%g\,\mathrm{A}' % round(i, 1), BLUE, 64), mx - 140, my, 1, a)

def frame(t):
    img = new_frame()
    rec = A(t, 10)
    graph = A(t, 8, 0.6) * (1 - rec)
    circ = ease(prog(t, 0.0, 0.3)) * (1 - graph) * (1 - rec)
    # 上部：問い・式（数学チャンネルと同じ位置）
    swap(img, t, L, [
        (0, 0, JT([('jp', '電圧', WHITE), ('tex', r'\times 2', YELLOW), ('jp', ' → 電流は？', WHITE)], 70), None),
        (1, 0, JT([('jp', '電圧', YELLOW), ('tex', 'V', YELLOW), ('jp', '：電荷を動かすはたらき', WHITE)], 52), None),
        (2, 0, JT([('jp', '電流', BLUE), ('tex', 'I', BLUE), ('jp', '：1秒あたりの電荷の量', WHITE)], 52), None),
        (3, 0, JT([('jp', '抵抗', ORANGE), ('tex', 'R', ORANGE), ('jp', '：流れにくさ', WHITE)], 52), None),
        (4, 0.5, T(r'V = I \times R', YELLOW, 96), None),
        (5, 0.0, JT([('tex', r'V = I \times R', YELLOW), ('jp', '　', WHITE), ('tex', r'I = \frac{V}{R}', BLUE)], 80), None),
        (6, 0.0, T(r'I = \frac{8\,\mathrm{V}}{4\,\Omega} = 2\,\mathrm{A}', WHITE, 80), None),
        (7, 0.0, T(r'I = \frac{16\,\mathrm{V}}{4\,\Omega} = 4\,\mathrm{A}', WHITE, 80), None),
        (8, 0.0, JT([('jp', '電圧', WHITE), ('tex', r'\times 2', YELLOW), ('jp', ' → 電流', WHITE), ('tex', r'\times 2', BLUE)], 70), None),
    ], y=TITLE_Y, end=L[10][0])
    kind_badge(img, 'diagram', (1 - rec) * ease(prog(t, 0, 0.3)), note='理想的な抵抗・温度一定の図解')
    hiV = A(t, 1, 0.4) * (1 - A(t, 2, 0.4))
    hiI = A(t, 2, 0.4) * (1 - A(t, 3, 0.4))
    hiR = A(t, 3, 0.4) * (1 - A(t, 4, 0.4))
    draw_circuit(img, t, circ, hiV, hiI, hiR, show_val=True, mystery=(t < L[1][0] - 0.6 and t > 1.0))
    # 単位の表（区切り3）
    ua = A(t, 5, 0.5) * (1 - A(t, 6, 0.4)) * circ
    if ua > 0.01:
        place(img, JT([('jp', 'ボルト', YELLOW), ('jp', '＝', WHITE), ('jp', 'アンペア', BLUE), ('jp', '×', WHITE), ('jp', 'オーム', ORANGE)], 46), W / 2, Y1 + 100, 1, ua)
    # 電流2倍の強調
    ka = A(t, 7, 0.4, 0.6) * (1 - A(t, 8, 0.4))
    place(img, jp_img('矢印の速さ（電流）も2倍', 46, BLUE), W / 2, Y1 + 100, 1, ka * circ)
    # グラフ（区切り5）
    if graph > 0.01:
        ax = Axes((170, 560, 960, 1250), (0, 20), (0, 5))
        ax.draw_axes(img, graph, labels=None)
        place(img, JT([('jp', '電圧', YELLOW), ('tex', r'V\,[\mathrm{V}]', YELLOW)], 40), 900, 1335, 1, graph)
        place(img, JT([('jp', '電流', BLUE), ('tex', r'I\,[\mathrm{A}]', BLUE)], 40), 320, 590, 1, graph)
        for k in (8, 16):
            px, py = ax.P(k, 0); place(img, T(str(k), GRAY, 40), px, py + 34, 1, graph)
        for k in (2, 4):
            px, py = ax.P(0, k); place(img, T(str(k), GRAY, 40), px - 34, py, 1, graph)
            line(img, ax.P(0, k), ax.P(k * 4, k), GRAY, graph * 0.5, 2, dash=12)
            line(img, ax.P(k * 4, 0), ax.P(k * 4, k), GRAY, graph * 0.5, 2, dash=12)
        ax.curve(img, lambda v: v / 4, YELLOW, graph, 7, xr=(0, 19), upto=ease(prog(t, L[8][0], L[8][0] + 1.2)))
        ax.dot(img, 8, 2, BLUE, graph * A(t, 8, 0.3, 1.2), 14)
        ax.dot(img, 16, 4, BLUE, graph * A(t, 8, 0.3, 1.5), 14)
        place(img, jp_img('原点を通る直線（比例）', 40, YELLOW), 470, 740, 1, graph * A(t, 8, 0.4, 1.8))
        nb = A(t, 9, 0.5)
        # 比例しない部品の例（模式）：抵抗が温度で増える電球などは傾きが小さくなっていく
        ax.curve(img, lambda v: 0.22 * v - 0.0045 * v * v, PINK, graph * nb, 5, xr=(0, 19), upto=ease(prog(t, L[9][0], L[9][0] + 1.0)))
        place(img, jp_img('比例しない部品もある（例：電球・模式）', 36, PINK), 700, 1130, 1, graph * nb)
    if rec > 0.01:
        recap(img, t, L, 10, [(0.3, T(r'V = I \times R', YELLOW, 96)),
                              (1.2, jp_img('抵抗が一定なら', 54, WHITE)),
                              (1.8, jp_img('電流は電圧に比例', 58, BLUE)),
                              (2.6, jp_img('※すべての部品が従うわけではない', 40, GRAY))], y0=640, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img

if __name__ == '__main__': sci_main(frame, tl, LINES, META)
