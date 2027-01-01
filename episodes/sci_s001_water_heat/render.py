"""SCI-S001 温めた水の中で何が起きている？（分子シミュレーション型）

分子の位置はすべて md2d.c（2次元レナード＝ジョーンズ分子動力学）で計算したもの。
  cold.bin / hot.bin : 底にたまった液体。温度 0.42 / 0.52（この単位系。20℃・80℃の「イメージ」）
  edge.bin           : 液体と気体が接する境目（泡の内側と外側にあたる）。温度 0.56
  steam.bin          : 口から吹き出した高温の分子が、外の空気で冷えて集まる
分子の向き（O と H の並び）は描き方の模式で、計算していない。大きさ・数・速さも実際の水分子とは違う。
実際の数値：水の密度 20℃ 998.2 / 80℃ 971.8 / 100℃ 958.4 kg/m³（→20→80℃で約2.7％増）。
          水→水蒸気で体積約1700倍（1気圧、常温の水と比べた目安）。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sim'))
from scilib import *
from lines import LINES
from peek import load
import cairocffi as cairo
import cv2
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = {k: load(os.path.join(HERE, 'sim', k + '.bin')) for k in ('cold', 'hot', 'edge', 'steam')}

META = dict(
    id='SCI-S001', format='C', title='温めた水の中で何が起きている？ 湯気の正体 #shorts',
    summary='水を温めるとカサが増え、100℃で沸騰して水蒸気になり、外で冷えると湯気になる。その間、水分子はどう動いているのかを、'
            '分子のシミュレーションで見ていきます。20℃→80℃の体積の増え方は約3％（密度 998.2→971.8 kg/m³）。'
            '水が水蒸気になると体積は約1700倍（1気圧、常温の水と比べた目安）。湯気は水蒸気が冷えてできた小さな水の粒です。',
    visual_note='分子の動きは2次元の分子動力学シミュレーション（レナード＝ジョーンズ模型）で計算したものです。分子の大きさ・数・速さ・向き、'
                '温度との対応はイメージで、実際の水分子とは違います。カサの増え方は大げさに描いています。ビーカー・やかん・泡は模式図です（小さすぎる泡は計算ではすぐつぶれるため、泡は境目だけを計算で見せています）。',
    sources=['OpenStax, Chemistry 2e, Appendix: Water Properties（水の密度） https://openstax.org/books/chemistry-2e/pages/h-water-properties',
             '大阪市立科学館 研究報告（水→水蒸気で体積約1700倍、湯気と水蒸気の違い） https://www.sci-museum.jp/wp-content/themes/scimuseum2021/pdf/study/research/2010/pb20_129-132.pdf',
             '立命館大学（湯気の吹き出し口付近の透明な部分は水蒸気、湯気は微小な水滴） https://geophys.se.ritsumei.ac.jp/figure/放射線が見えるしくみ.pdf',
             '気象庁 はれるんライブラリー（湯気の正体は小さな水のつぶ） https://www.jma.go.jp/jma/kids/kids/faq/a2_08.html'],
    materials=['分子の動き：Claude作成の2次元分子動力学シミュレーション（md2d.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#水蒸気', '#湯気', '#沸騰', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L)
def at(i, f): return L[i][0] + f * (L[i][1] - L[i][0])
def win(t, i0, i1, d=0.5):
    """区切り i0 の開始で出て、i1 の開始で消える。"""
    return ease(prog(t, L[i0][0] - d, L[i0][0])) * (1 - ease(prog(t, L[i1][0] - d, L[i1][0]))) if i1 is not None else ease(prog(t, L[i0][0] - d, L[i0][0]))

def simframe(key, t, t0, rate=1.0, start=0):
    fr = SIM[key]
    k = int(start + max(0.0, t - t0) * FPS * rate)
    return fr[min(k, len(fr) - 1)], min(k, len(fr) - 1)

# ---------- 描画（cairo） ----------
O_COL = (0.89, 0.33, 0.33); H_COL = (0.93, 0.94, 0.96)

class Cv:
    def __init__(self):
        self.surf = cairo.ImageSurface(cairo.FORMAT_ARGB32, W, H)
        self.c = cairo.Context(self.surf)
    def to_pil(self):
        a = np.frombuffer(self.surf.get_data(), np.uint8).reshape(H, W, 4)
        return Image.fromarray(a[..., [2, 1, 0, 3]].copy(), 'RGBA')

def panel(c, box, a, fill=(0.11, 0.125, 0.18)):
    x0, y0, x1, y1 = box
    c.save(); c.new_path()
    r = 22
    c.arc(x0 + r, y0 + r, r, math.pi, 1.5 * math.pi); c.arc(x1 - r, y0 + r, r, 1.5 * math.pi, 0)
    c.arc(x1 - r, y1 - r, r, 0, 0.5 * math.pi); c.arc(x0 + r, y1 - r, r, 0.5 * math.pi, math.pi); c.close_path()
    c.set_source_rgba(*fill, a); c.fill_preserve(); c.clip()

def mols(c, pos, ids, t, box, sx0, sy0, sc, a, ring=None):
    """水分子（赤い O と白い H 2つ）。向きは模式。ring: 印をつける分子の真偽配列。"""
    x0, y0, x1, y1 = box
    ro, rh, d = 0.40 * sc, 0.25 * sc, 0.36 * sc
    X = x0 + (pos[:, 0] - sx0) * sc; Y = y1 - (pos[:, 1] - sy0) * sc
    th = ids * 2.399 + t * (0.5 + (ids % 7) * 0.12) * np.where(ids % 2, 1, -1)
    vis = (X > x0 - sc) & (X < x1 + sc) & (Y > y0 - sc) & (Y < y1 + sc)
    for k in np.nonzero(vis)[0]:
        px, py, q = X[k], Y[k], th[k]
        c.set_source_rgba(*H_COL, a)
        for dq in (-0.91, 0.91):
            c.arc(px + d * math.cos(q + dq), py + d * math.sin(q + dq), rh, 0, 2 * math.pi); c.fill()
        c.set_source_rgba(*O_COL, a); c.arc(px, py, ro, 0, 2 * math.pi); c.fill()
        if ring is not None and ring[k]:
            c.set_source_rgba(1.0, 0.81, 0.29, a * 0.9); c.set_line_width(2.5)
            c.arc(px, py, ro + 0.5 * sc, 0, 2 * math.pi); c.stroke()
    return X, Y

def neighbors(pos, r=1.45):
    tr = cKDTree(pos); return tr, np.array([len(v) - 1 for v in tr.query_ball_point(pos, r)])

def txt(img, s, size, col, x, y, a=1.0, font=JP):
    if a > 0.01: place(img, jp_img(s, size, col, font), x, y, 1, a)

# ---------- 肉眼の世界（模式図） ----------
def beaker(c, cx, cy, a, t, boil=0.0, level=0.0):
    w, h = 260, 320
    x0, y0 = cx - w / 2, cy - h / 2
    c.set_source_rgba(0.85, 0.30, 0.25, a * (0.5 + 0.3 * boil)); c.rectangle(x0 - 30, y0 + h + 10, w + 60, 24); c.fill()   # 加熱台
    wl = y0 + 90 - level
    c.set_source_rgba(0.25, 0.55, 0.95, a * 0.55); c.rectangle(x0 + 6, wl, w - 12, y0 + h - wl - 6); c.fill()
    rng = np.random.default_rng(5)
    for k in range(int(14 * boil)):                                                            # 泡
        bx = x0 + 30 + rng.random() * (w - 60); ph = (t * (0.6 + rng.random() * 0.5) + rng.random()) % 1.0
        by = y0 + h - 20 - ph * (y0 + h - 20 - wl); br = 5 + 8 * ph
        c.set_source_rgba(0.95, 0.97, 1.0, a * 0.8); c.set_line_width(2.5); c.arc(bx, by, br, 0, 2 * math.pi); c.stroke()
    c.set_source_rgba(0.9, 0.92, 0.96, a); c.set_line_width(6)
    c.move_to(x0, y0); c.line_to(x0, y0 + h); c.line_to(x0 + w, y0 + h); c.line_to(x0 + w, y0); c.stroke()
    return wl

def puffs(c, pts, a, t):
    for (px, py, r, k) in pts:
        g = cairo.RadialGradient(px, py, 0, px, py, r)
        g.add_color_stop_rgba(0, 0.95, 0.96, 0.98, a * k); g.add_color_stop_rgba(1, 0.95, 0.96, 0.98, 0)
        c.set_source(g); c.arc(px, py, r, 0, 2 * math.pi); c.fill()

def kettle(c, a, t, dy=30):
    """やかん：口のすぐ先は透明（水蒸気）、離れると白い湯気（水の粒）。"""
    c.set_source_rgba(0.62, 0.66, 0.74, a)
    c.arc(230, 720 + dy, 120, math.pi, 2 * math.pi); c.line_to(350, 770 + dy); c.line_to(110, 770 + dy); c.close_path(); c.fill()
    c.move_to(330, 680 + dy); c.line_to(440, 625 + dy); c.line_to(452, 645 + dy); c.line_to(352, 712 + dy); c.close_path(); c.fill()
    c.set_source_rgba(0.85, 0.30, 0.25, a * 0.7); c.rectangle(80, 778 + dy, 320, 16); c.fill()
    sx, sy = 452, 632 + dy
    pts = []
    for k in range(26):
        ph = (t * 0.35 + k / 26) % 1.0
        d = 80 + ph * 470                      # 口から 80px 以上離れたところから白くなる
        px = sx + d * 0.98; py = sy - d * 0.12 - 18 * math.sin(k * 1.7 + t)
        pts.append((px, py, 28 + 55 * ph, 0.9 * min(1, (d - 80) / 60 + 0.2) * (1 - ph) ** 0.6))
    puffs(c, pts, a, t)
    return (sx, sy)

def cube(c, cx, cy, s, a, col):
    dx, dy = s * 0.5, s * 0.28
    top = [(cx, cy - s / 2 - dy), (cx + dx, cy - s / 2), (cx, cy - s / 2 + dy), (cx - dx, cy - s / 2)]
    for face, k in ((top, 1.0), ([top[3], top[2], (cx, cy + s / 2 + dy), (cx - dx, cy + s / 2)], 0.75),
                    ([top[2], top[1], (cx + dx, cy + s / 2), (cx, cy + s / 2 + dy)], 0.55)):
        c.set_source_rgba(col[0] * k, col[1] * k, col[2] * k, a); c.move_to(*face[0])
        for p in face[1:]: c.line_to(*p)
        c.close_path(); c.fill()

# ---------- 場面ごとの補助データ ----------
def surface_y(pos):
    _, nb = neighbors(pos)
    ys = pos[nb >= 2, 1]
    return np.percentile(ys, 92) if len(ys) else 0

# 区切り3：動く範囲を見せる分子（液体の真ん中あたりで、典型的な動きのもの）
def pick(key, k0):
    fr = SIM[key]; p0, i0 = fr[k0]
    mid = np.argsort(np.abs(p0[:, 1] - 7) + np.abs(p0[:, 0] - 15))[:12]
    best, bd = None, 1e9
    disp = []
    for j in mid:
        idj = i0[j]
        tr = [f[0][np.nonzero(f[1] == idj)[0][0]] for f in fr[k0:k0 + 120]]
        disp.append((np.ptp(np.array(tr)[:, 0]) + np.ptp(np.array(tr)[:, 1]), idj))
    disp.sort(); return disp[len(disp) // 2][1]
HL = {}
EDGE_Y = surface_y(SIM['edge'][100][0])     # 液面（泡の境目）の高さ。拡大鏡の真ん中に置く

def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, 13)
    s1 = 1 - ease(prog(t, L[1][0] - 0.5, L[1][0]))
    s2 = win(t, 1, 3); s3 = win(t, 3, 7); s4 = win(t, 7, 10); s5 = win(t, 10, 13)
    cube_a = A(t, 9, 0.5) * s4
    labels = []
    # 1) 冒頭：温めたビーカーと、拡大鏡の中の分子
    if s1 > 0.01:
        wl = beaker(c, 300, 960, s1, t, boil=1.0)
        puffs(c, [(300 + 40 * math.sin(t * 1.3 + k), 770 - 220 * ((t * 0.4 + k / 5) % 1.0), 40 + 12 * k, 0.5 * (1 - ((t * 0.4 + k / 5) % 1.0))) for k in range(5)], s1, t)
        mx, my, mr = 760, 900, 230
        c.save(); c.set_source_rgba(1, 1, 1, s1 * 0.35); c.set_line_width(3)
        c.move_to(330, 1000); c.line_to(mx - mr * 0.7, my - mr * 0.7); c.move_to(330, 1000); c.line_to(mx - mr * 0.7, my + mr * 0.7); c.stroke()
        c.new_path(); c.arc(mx, my, mr, 0, 2 * math.pi); c.set_source_rgba(0.11, 0.125, 0.18, s1); c.fill_preserve(); c.clip()
        (p, ids), _ = simframe('hot', t, 0, 1.0, 300)
        mols(c, p, ids.astype(float), t, (mx - mr, my - mr, mx + mr, my + mr), 8, 0.5, 26, s1)
        c.restore(); c.set_source_rgba(1, 1, 1, s1); c.set_line_width(6); c.arc(mx, my, mr, 0, 2 * math.pi); c.stroke()
        labels.append(('拡大すると……', 36, WHITE, mx, my + mr + 40, s1 * ease(prog(t, 0.8, 1.3))))
    # 2) 水分子：いつも動き、引き合っている
    if s2 > 0.01:
        box = (60, 600, 1020, 1272)
        panel(c, box, s2)
        (p, ids), _ = simframe('cold', t, L[1][0], 1.0, 0)
        if A(t, 2, 0.4) > 0.01:                             # 引き合う力（近い分子どうしを結ぶ線・模式）
            tr = cKDTree(p); pairs = tr.query_pairs(1.25, output_type='ndarray')
            X = box[0] + p[:, 0] * 32; Y = box[3] - p[:, 1] * 32
            c.set_source_rgba(0.36, 0.72, 1.0, s2 * A(t, 2, 0.4) * 0.75); c.set_line_width(2.5)
            for i, j in pairs:
                c.move_to(X[i], Y[i]); c.line_to(X[j], Y[j])
            c.stroke()
        mols(c, p, ids.astype(float), t, box, 0, 0, 32, s2)
        c.restore()
        labels.append(('水分子（赤＝酸素、白＝水素）', 34, WHITE, 540, 560, s2 * A(t, 1, 0.4, 0.6)))
        labels.append(('青い線：引き合っている分子どうし（模式）', 32, BLUE, 540, 1305, s2 * A(t, 2, 0.4, 0.4)))
    # 3) 20℃ と 80℃：動く範囲とカサ
    if s3 > 0.01:
        sc = 21.75; SX0 = 5
        boxes = {'cold': (60, 690, 495, 1212), 'hot': (585, 690, 1020, 1212)}
        k0 = 150
        for key, box in boxes.items():
            if key not in HL: HL[key] = pick(key, k0)
            panel(c, box, s3)
            (p, ids), kf = simframe(key, t, L[3][0], 1.0, k0)
            mols(c, p, ids.astype(float), t, box, SX0, 0, sc, s3 * (0.55 if A(t, 4, 0.4) > 0.5 else 1.0))
            ta = A(t, 4, 0.5) * s3
            if ta > 0.01:                                       # 1つの分子の通り道（過去3秒）と動く範囲
                hist = []
                for f in SIM[key][max(k0, kf - 120):kf + 1]:
                    w_ = np.nonzero(f[1] == HL[key])[0]
                    if len(w_): hist.append(f[0][w_[0]])
                hist = np.array(hist)
                X = box[0] + (hist[:, 0] - SX0) * sc; Y = box[3] - hist[:, 1] * sc
                c.set_source_rgba(1.0, 0.81, 0.29, ta); c.set_line_width(4)
                c.move_to(X[0], Y[0])
                for xx, yy in zip(X[1:], Y[1:]): c.line_to(xx, yy)
                c.stroke()
                cxm, cym = X.mean(), Y.mean(); rr = max(14, 2.2 * math.sqrt(((X - cxm) ** 2 + (Y - cym) ** 2).mean()))
                c.set_source_rgba(1.0, 0.81, 0.29, ta * 0.22); c.arc(cxm, cym, rr, 0, 2 * math.pi); c.fill()
                c.set_source_rgba(1.0, 0.81, 0.29, ta * 0.8); c.set_line_width(2); c.arc(cxm, cym, rr, 0, 2 * math.pi); c.stroke()
                c.set_source_rgba(1.0, 0.81, 0.29, ta); c.arc(X[-1], Y[-1], 7, 0, 2 * math.pi); c.fill()
            la = A(t, 5, 0.5) * s3
            if la > 0.01:                                       # 液面の高さ（計算値の上位）
                sy = surface_y(p[p[:, 1] < 30]); yy = box[3] - sy * sc
                c.set_source_rgba(1, 1, 1, la); c.set_line_width(3); c.set_dash([12, 8])
                c.move_to(box[0] + 10, yy); c.line_to(box[2] - 10, yy); c.stroke(); c.set_dash([])
            c.restore()
        labels += [('20℃のイメージ', 40, BLUE, 277, 645, s3), ('80℃のイメージ', 40, ORANGE, 803, 645, s3),
                   ('黄色：1つの分子が4秒間に動いた跡と、その範囲', 32, YELLOW, 540, 1260, s3 * A(t, 4, 0.4, 0.5) * (1 - A(t, 5, 0.4)))]
        labels.append(('点線：水面の高さ', 32, WHITE, 540, 1260, s3 * A(t, 5, 0.4) * (1 - A(t, 6, 0.4))))
        labels.append(('実際は約3％（20℃→80℃）。図は誇張', 34, YELLOW, 540, 1260, s3 * A(t, 6, 0.4)))
    # 4) 沸騰：ビーカーの泡（模式）と、泡の境目の拡大（計算）
    if s4 > 0.01:
        pa = s4 * (1 - cube_a)
        if pa > 0.01:
            beaker(c, 290, 990, pa, t, boil=1.0)
            bx, by, br = 290, 1010, 46                           # 注目する泡
            c.set_source_rgba(1, 1, 1, pa); c.set_line_width(4); c.arc(bx, by, br, 0, 2 * math.pi); c.stroke()
            mx, my, mr = 760, 930, 250
            c.set_source_rgba(1, 1, 1, pa * 0.35); c.set_line_width(3)
            c.move_to(bx + br * 0.7, by + br * 0.7); c.line_to(mx - mr * 0.75, my - mr * 0.66)
            c.move_to(bx + br * 0.7, by + br * 0.7); c.line_to(mx - mr * 0.75, my + mr * 0.66); c.stroke()
            c.save(); c.new_path(); c.arc(mx, my, mr, 0, 2 * math.pi); c.set_source_rgba(0.11, 0.125, 0.18, pa); c.fill_preserve(); c.clip()
            (p, ids), kf = simframe('edge', t, L[7][0], 1.0, 100)
            tr, nb = neighbors(p)
            free = (nb <= 1) & (p[:, 1] > surface_y(p) - 1)
            ring = free if A(t, 8, 0.4) > 0.5 else None
            sc = 25; sx0 = 5; sy0 = EDGE_Y - 8
            mols(c, p, ids.astype(float), t, (mx - mr, my - mr, mx + mr, my + mr), sx0, sy0, sc, pa, ring=ring)
            c.restore(); c.set_source_rgba(1, 1, 1, pa); c.set_line_width(6); c.arc(mx, my, mr, 0, 2 * math.pi); c.stroke()
            labels += [('泡の境目を拡大', 34, WHITE, 290, 1210, pa),
                       ('泡の中（気体）', 34, YELLOW, mx, my - mr - 32, pa * A(t, 7, 0.4, 2.0)),
                       ('まわりの水（液体）', 34, BLUE, mx, my + mr + 36, pa * A(t, 7, 0.4, 2.0)),
                       ('黄色の輪：離ればなれの分子＝水蒸気', 32, YELLOW, 540, 1300, pa * A(t, 8, 0.4))]
        if cube_a > 0.01:                                        # 体積 約1700倍（1 mL → 約1.7 L）
            s_small = 30; s_big = s_small * 1700 ** (1 / 3)
            cube(c, 230, 1050, s_small, cube_a, (0.30, 0.58, 0.96))
            cube(c, 680, 960, s_big, cube_a * 0.85, (0.80, 0.86, 0.94))
            labels += [('水 1 mL', 40, BLUE, 230, 1150, cube_a), ('水蒸気 約1.7 L', 44, WHITE, 680, 1210, cube_a),
                       ('約1700倍', 64, YELLOW, 540, 640, cube_a), ('（1気圧・常温の水と比べた目安）', 30, GRAY, 540, 1270, cube_a)]
    # 5) 湯気：口の近くは透明な水蒸気、冷えて集まると水の粒
    if s5 > 0.01:
        sp = kettle(c, s5, t)
        box = (60, 870, 1020, 1343); sc = 10.67
        panel(c, box, s5)
        (p, ids), kf = simframe('steam', t, L[10][0], 1.0, 260)
        tr, nb = neighbors(p, 1.4)
        mols(c, p, ids.astype(float), t, box, 0, 12, sc, s5)
        c.restore()
        c.set_source_rgba(1, 1, 1, s5 * 0.35); c.set_line_width(2); c.set_dash([8, 6])
        c.move_to(sp[0] + 30, sp[1] + 10); c.line_to(box[0] + 120, box[1]); c.move_to(sp[0] + 400, sp[1] - 40); c.line_to(box[2] - 120, box[1]); c.stroke(); c.set_dash([])
        labels += [('透明（水蒸気）', 32, WHITE, 510, 720, s5 * A(t, 10, 0.4, 1.0)),
                   ('白い湯気（水の粒）', 32, WHITE, 800, 690, s5 * A(t, 12, 0.4)),
                   ('バラバラ＝水蒸気', 32, YELLOW, 250, 1362, s5 * A(t, 10, 0.4, 2.0)),
                   ('冷えて集まる＝水の粒', 32, YELLOW, 790, 1362, s5 * A(t, 11, 0.4, 1.0))]
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    # 上部：問い・要点（数学チャンネルと同じ位置）
    swap(img, t, L, [
        (0, 0, jp_img('温めた水の中で、何が起きている？', 60, WHITE), None),
        (1, 0, jp_img('水＝小さな水分子の集まり', 62, WHITE), None),
        (2, 0, JT([('jp', 'いつも動く', ORANGE), ('jp', '＋', WHITE), ('jp', '引き合う', BLUE)], 66), None),
        (3, 0, JT([('jp', '20℃', BLUE), ('jp', '　と　', WHITE), ('jp', '80℃', ORANGE)], 70), None),
        (4, 0, jp_img('動き回る範囲が広がる', 66, YELLOW), None),
        (5, 0, jp_img('間が広がる → カサが増える', 62, WHITE), None),
        (7, 0, jp_img('100℃（1気圧）で沸騰', 66, WHITE), None),
        (8, 0, jp_img('泡の中身＝水蒸気（気体）', 62, YELLOW), None),
        (9, 0, jp_img('水蒸気になると体積が増える', 60, WHITE), None),
        (10, 0, jp_img('水蒸気は見えない', 66, WHITE), None),
        (11, 0, jp_img('冷えると、また集まる', 66, YELLOW), None),
        (12, 0, jp_img('湯気＝小さな水の粒（液体）', 62, YELLOW), None),
    ], y=TITLE_Y, end=L[13][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    # 映像の種類
    kind_badge(img, 'schematic', s1 * (1 - rec))
    kind_badge(img, 'sim', max(s2, s3, s4 * (1 - cube_a)) * (1 - rec), note=None)
    kind_badge(img, 'schematic', cube_a * (1 - rec))
    kind_badge(img, 'sim', s5 * (1 - rec))
    simnote = max(s2, s3, s4 * (1 - cube_a), s5) * (1 - rec)
    txt(img, '分子の大きさ・数・速さ・向きは模式（実際の水分子とは違います）', 24, GRAY, 540, 1396, simnote, JPR)
    if rec > 0.01:
        recap(img, t, L, 13, [(0.3, jp_img('温める → 分子の動く範囲が広がる → カサ増', 46, WHITE)),
                              (1.4, jp_img('100℃で沸騰 → 泡＝水蒸気（見えない）', 46, ORANGE)),
                              (2.6, jp_img('冷えて集まる → 湯気＝水の粒（見える）', 46, YELLOW))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img

if __name__ == '__main__': sci_main(frame, tl, LINES, META)
