"""SCI-S010 氷はなぜ水に浮く？すき間だらけの結晶（分子シミュレーション型）

分子の位置・向きはすべて mb2.c で計算したもの（2次元の水のモデル「メルセデス・ベンツ模型」、336個）。
  水分子＝円板＋120°ずつの3本の腕。腕どうしが向き合い、距離が1のときだけ強く引き合う（水素結合の模式）。ほかに向きによらない弱い引き合い。
  パラメータは Silverstein・Haymet・Dill（1998）と同じ：ε_HB=1、r_HB=1、σ=0.085、ε_LJ=0.1、σ_LJ=0.7。すべての向きでつながった境界、圧力0.19に保つ（箱の大きさが変わる）。
  ice17_*.bin : 氷（六角形の網目から始める）を温度0.17で。乱数の種3つ。種1を画面に使う
  liq17_*.bin : 一度温度0.27でとかして液体にしてから、同じ温度0.17・同じ圧力で。乱数の種3つ。種1を画面に使う
  heat.bin    : 氷を温度0.15から0.24へ少しずつ温める（とける様子と、箱が縮む様子）
「詰まり具合」＝ 分子の数 ÷ 箱の面積。同じ温度0.17で3回ずつの平均：氷 0.796、液体 0.982（render の DENS に計算）。
水素結合の線：2つの分子の水素結合のエネルギーが −0.4 より強い（低い）もの。
このモデルは、氷が液体より軽いことは再現するが、差は実際より大きい（計算では約0.81倍、実際の氷は水の約0.92倍）。
実際の数値：0℃の氷 0.9168 g/cm³、0℃の水 0.9998 g/cm³（CK-12 / LibreTexts 表）→ 約92%。氷山の約9割は水面の下（USGS）。
"""
import os, sys, glob; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib'))
from simdraw import *
from lines import LINES
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
SG = 0.085


def load(p):
    """mb2.c の出力。各フレーム：(pos[n,2], 向き[n], 速さ[n], Lx, Ly, 温度の目標, 水素結合のエネルギーの合計)"""
    b = open(p, 'rb').read(); o = 0; fr = []
    while o + 4 <= len(b):
        n = int(np.frombuffer(b, np.int32, 1, o)[0]); o += 4
        a = np.frombuffer(b, np.float32, n * 4, o).reshape(n, 4); o += n * 16
        e = np.frombuffer(b, np.float32, 4, o).tolist(); o += 16
        fr.append((a[:, :2].copy(), a[:, 2].copy(), a[:, 3].copy(), *e))
    return fr


def hb_energy(pi, ti, pj, tj):
    """水素結合のエネルギー（mb2.c と同じ式）。pi,pj：位置（j−i の向きで）、ti,tj：向き。配列可。"""
    d = pj - pi; r = np.linalg.norm(d, axis=-1); u = d / r[..., None]
    A = np.exp(-(r - 1) ** 2 / (2 * SG ** 2))
    Bi = sum(np.exp(-((np.cos(ti + k * 2 * np.pi / 3) * u[..., 0] + np.sin(ti + k * 2 * np.pi / 3) * u[..., 1]) - 1) ** 2 / (2 * SG ** 2)) for k in range(3))
    Bj = sum(np.exp(-((np.cos(tj + k * 2 * np.pi / 3) * u[..., 0] + np.sin(tj + k * 2 * np.pi / 3) * u[..., 1]) + 1) ** 2 / (2 * SG ** 2)) for k in range(3))
    return -A * Bi * Bj


def bonds(f):
    p, th = f[0], f[1]; Lx, Ly = f[3], f[4]
    q = np.c_[p[:, 0] % Lx, p[:, 1] % Ly]
    pr = cKDTree(q, boxsize=[Lx, Ly]).query_pairs(1.4, output_type='ndarray')
    d = q[pr[:, 1]] - q[pr[:, 0]]; d[:, 0] -= Lx * np.round(d[:, 0] / Lx); d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
    e = hb_energy(np.zeros_like(d), th[pr[:, 0]], d, th[pr[:, 1]])
    m = e < -0.4
    return pr[m], d[m]


ICE = load(os.path.join(HERE, 'sim', 'ice17_1.bin'))
LIQ = load(os.path.join(HERE, 'sim', 'liq17_1.bin'))
HEAT = load(os.path.join(HERE, 'sim', 'heat.bin'))
N = len(ICE[0][0])


def dens(fr):
    return float(np.mean([N / (f[3] * f[4]) for f in fr]))


DENS = {k: [dens(load(f)) for f in sorted(glob.glob(os.path.join(HERE, 'sim', f'{k}17_*.bin')))] for k in ('ice', 'liq')}
D_ICE, D_LIQ = float(np.mean(DENS['ice'])), float(np.mean(DENS['liq']))
NB_ICE = float(np.mean([len(bonds(f)[0]) * 2 / N for f in ICE[::20]]))
NB_LIQ = float(np.mean([len(bonds(f)[0]) * 2 / N for f in LIQ[::20]]))
HD = np.array([N / (f[3] * f[4]) for f in HEAT])
HDs = np.array([HD[max(0, k - 8):k + 9].mean() for k in range(len(HD))])


def _hexagon():
    """氷の画面用：箱の真ん中近くの六角形（真ん中から距離約1に6個の分子が並ぶ所）を1つ選ぶ。"""
    f = ICE[0]; p = f[0]; Lx, Ly = f[3], f[4]
    best = None
    for i in range(12):
        for j in range(7):
            for cx0, cy0 in ((0.25 * 3 ** .5, 1.25), (0.75 * 3 ** .5, 2.75)):
                c = np.array([(i * 3 ** .5 + cx0) * Lx / (12 * 3 ** .5), (j * 3 + cy0) * Ly / 21])
                d = p - c; d[:, 0] -= Lx * np.round(d[:, 0] / Lx); d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
                r = np.linalg.norm(d, axis=1); idx = np.argsort(r)[:6]
                if abs(r[idx] - 1).max() > 0.3:
                    continue
                sc = np.linalg.norm(c - np.array([Lx / 2, Ly / 2]))
                if best is None or sc < best[0]:
                    best = (sc, idx)
    return best[1]


HEX = _hexagon()


def hex_center(f):
    p = f[0]; Lx, Ly = f[3], f[4]
    q = p[HEX].copy(); q -= q[0]; q[:, 0] -= Lx * np.round(q[:, 0] / Lx); q[:, 1] -= Ly * np.round(q[:, 1] / Ly)
    return p[HEX[0]] + q.mean(0), q + p[HEX[0]]


def window_count(f, side):
    """箱の真ん中の side×side の正方形の中にある分子の数（同じ広さで比べる）。"""
    p = f[0]; Lx, Ly = f[3], f[4]
    q = np.c_[p[:, 0] % Lx, p[:, 1] % Ly]
    return int(((np.abs(q[:, 0] - Lx / 2) < side / 2) & (np.abs(q[:, 1] - Ly / 2) < side / 2)).sum())


WS = 7.0
CNT_ICE = float(np.mean([window_count(f, WS) for f in ICE]))
CNT_LIQ = float(np.mean([window_count(f, WS) for f in LIQ]))

META = dict(
    id='SCI-S010', format='C', title='氷はなぜ水に浮く？ すき間だらけの結晶を分子の計算で見る #shorts',
    summary='氷が水に浮くのは、同じ体積なら氷の方が軽い（密度が小さい）からです。水分子は、決まった向きにだけ強く結びつく「水素結合」をつくります。'
            '氷では、どの分子もまわりの分子と水素結合でつながり、六角形の網目になります。腕の向きが決まっているので、六角形の真ん中はすき間のまま残ります。'
            '温めてとかすと、水素結合の一部が切れ、分子がすき間に入り込むので、同じ数の分子がより狭い所に詰まります。だから液体の水の方がぎっしりで重く、氷は浮きます。'
            '実際の0℃の氷の密度は約0.917 g/cm³で、0℃の水（約1.000 g/cm³）の約92%。氷山の約9割は水面の下にあります。',
    visual_note='分子の動きは、2次元の水のモデル（メルセデス・ベンツ模型：3本の腕で水素結合する円板）で計算したものです。実際の氷は3次元の六角形の並びで、水分子の形もこの絵とは違います。'
                '分子の数・大きさ・温度・圧力の値は計算の中の値です（実際の℃や気圧ではありません）。このモデルでは氷と液体の密度の差が実際より大きく出ます（計算では約0.81倍、実際は約0.92倍）。'
                '同じ温度・同じ圧力で、氷と液体をそれぞれ3回ずつ計算し、平均で比べています。コップと氷の図は模式図です（沈む割合は実際の密度から）。',
    sources=['K. A. T. Silverstein, A. D. J. Haymet, K. A. Dill, "A Simple Model of Water and the Hydrophobic Effect", Journal of the American Chemical Society 120, 3166–3175 (1998)（3本の水素結合の腕をもつ2次元の水のモデル・密度の異常と、密度の小さい六角形の氷を再現） https://researchconnect.stonybrook.edu/en/publications/a-simple-model-of-water-and-the-hydrophobic-effect/',
             'CK-12 / LibreTexts, Introductory Chemistry 15.2 Structure of Ice（水素結合が六角形の網目をつくり、真ん中にすき間があるので氷は水より密度が小さく浮く・0℃の氷0.9168、0℃の水0.9998 g/cm³） https://chem.libretexts.org/Bookshelves/Introductory_Chemistry/Introductory_Chemistry_(CK-12)/15:_Water/15.02:_Structure_of_Ice',
             'USGS Water Science School, Water Density（氷は液体の水より密度が小さいので浮く・凍ると密度が約9%下がる） https://www.usgs.gov/water-science-school/science/water-density',
             'USGS, Ninety percent of an iceberg is below the waterline.（氷山の約9割は水面の下） https://www.usgs.gov/media/images/ninety-percent-iceberg-below-waterline'],
    materials=['分子の動き：Claude作成の2次元分子動力学シミュレーション（mb2.c、メルセデス・ベンツ模型）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#氷', '#水素結合', '#密度', '#分子', '#1分間でわかる科学', '#shorts'],
)
KIND['mb'] = ('分子シミュレーション（2次元の水のモデル）', ORANGE)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 9

MOLC = (0.55, 0.78, 1.0); ARMC = (0.95, 0.96, 0.98); HBC = (1.0, 0.81, 0.29)


def mol(c, X, Y, th, sc, a, col=MOLC, arm=ARMC, r=0.22, la=0.40):
    for k in range(3):
        q = th + k * 2 * math.pi / 3
        c.set_source_rgba(*arm, a); c.set_line_width(max(2.0, 0.09 * sc))
        c.move_to(X, Y); c.line_to(X + la * sc * math.cos(q), Y - la * sc * math.sin(q)); c.stroke()
    c.set_source_rgba(*col, a); c.arc(X, Y, r * sc, 0, 2 * math.pi); c.fill()


def draw_box(c, f, box, sc, a, show_hb=True, hexa=None, hexa_a=0.0, tint=None, fixed_center=True):
    """計算の箱を、本当の大きさの比のまま（sc で）描く。box は描ける範囲。箱は範囲の真ん中に置く。"""
    p, th = f[0], f[1]; Lx, Ly = f[3], f[4]
    cx, cy = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
    x0, y0 = cx - Lx / 2 * sc, cy - Ly / 2 * sc
    q = np.c_[p[:, 0] % Lx, p[:, 1] % Ly]
    X = x0 + q[:, 0] * sc; Y = cy + Ly / 2 * sc - q[:, 1] * sc
    c.save(); c.rectangle(x0, y0, Lx * sc, Ly * sc); c.clip()
    c.set_source_rgba(0.11, 0.125, 0.18, a); c.rectangle(x0, y0, Lx * sc, Ly * sc); c.fill()
    if hexa is not None and hexa_a > 0.01:
        cen, pts = hexa
        hx, hy = x0 + (cen[0] % Lx) * sc, cy + Ly / 2 * sc - (cen[1] % Ly) * sc
        c.set_source_rgba(1.0, 0.45, 0.40, a * hexa_a * 0.55); c.arc(hx, hy, 0.70 * sc, 0, 2 * math.pi); c.fill()
        c.set_source_rgba(1.0, 0.45, 0.40, a * hexa_a); c.set_line_width(4); c.arc(hx, hy, 1.45 * sc, 0, 2 * math.pi); c.stroke()
    if show_hb:
        pr, d = bonds(f)
        c.set_source_rgba(*HBC, a * 0.85); c.set_line_width(max(2.0, 0.08 * sc))
        for (i, j), dd in zip(pr, d):
            c.move_to(X[i], Y[i]); c.line_to(X[i] + dd[0] * sc, Y[i] - dd[1] * sc); c.stroke()
    for k in range(len(X)):
        col = MOLC if tint is None else tint[k]
        mol(c, X[k], Y[k], th[k], sc, a, col=col)
    c.restore()
    c.set_source_rgba(1, 1, 1, a * 0.6); c.set_line_width(2); c.rectangle(x0, y0, Lx * sc, Ly * sc); c.stroke()
    return x0, y0, Lx * sc, Ly * sc


def glass(c, labels, a, cx=540, cy=980, frac=0.917):
    """コップの水に浮かぶ氷（模式図）。水面より下の割合 = 氷の密度 ÷ 水の密度。"""
    c.set_source_rgba(0.45, 0.65, 1.0, a * 0.28); c.rectangle(cx - 230, cy - 60, 460, 300); c.fill()
    s = 190; top = cy - 60 - s * (1 - frac)
    c.set_source_rgba(0.85, 0.95, 1.0, a * 0.92); rrect(c, (cx - s / 2, top, cx + s / 2, top + s), 14); c.fill()
    c.set_source_rgba(0.45, 0.65, 1.0, a * 0.35); c.rectangle(cx - s / 2, cy - 60, s, s * frac); c.fill()
    c.set_source_rgba(0.9, 0.92, 0.96, a); c.set_line_width(6)
    c.move_to(cx - 250, cy - 260); c.line_to(cx - 235, cy + 245); c.line_to(cx + 235, cy + 245); c.line_to(cx + 250, cy - 260); c.stroke()
    c.set_source_rgba(1, 1, 1, a * 0.7); c.set_line_width(3); c.move_to(cx - 232, cy - 60); c.line_to(cx + 232, cy - 60); c.stroke()
    labels += [('氷', 44, WHITE, cx, top + s * 0.45, a), ('水', 40, BLUE, cx - 170, cy + 160, a)]


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    s1 = 1 - ease(prog(t, L[1][0] - 0.84, L[1][0] - 0.4))
    s2 = win(t, 1, 3); s3 = win(t, 3, 5); s4 = win(t, 5, 6); s4b = win(t, 6, 7); s5 = win(t, 7, 8); s6 = win(t, 8, REC)
    labels = []
    if s1 > 0.01:
        glass(c, labels, s1)
    # 2) 2つの分子：向きを変えると、引き合う強さ（モデルの式）が変わる
    if s2 > 0.01:
        sc = 170; cx, cy = 540, 860
        u = clamp((t - L[1][0]) / (L[3][0] - 1.0 - L[1][0]))
        ph = math.radians(70) * math.cos(u * 2.5 * math.pi) * (1 - ease(clamp((u - 0.7) / 0.25)))
        pi, pj = np.array([0.0, 0.0]), np.array([1.0, 0.0])
        ti, tj = 0.0, math.pi + ph
        e = float(hb_energy(pi, ti, pj, tj))
        X0, X1 = cx - 0.5 * sc, cx + 0.5 * sc
        if e < -0.4:
            c.set_source_rgba(*HBC, s2 * clamp((-e - 0.4) / 0.4)); c.set_line_width(10); c.move_to(X0, cy); c.line_to(X1, cy); c.stroke()
        mol(c, X0, cy, ti, sc, s2, r=0.3, la=0.5); mol(c, X1, cy, tj, sc, s2, r=0.3, la=0.5)
        bx0, bw = 190, 600
        c.set_source_rgba(1, 1, 1, s2 * 0.35); c.set_line_width(2); rrect(c, (bx0, 1140, bx0 + bw, 1180), 18); c.stroke()
        c.set_source_rgba(*HBC, s2); rrect(c, (bx0, 1140, bx0 + bw * max(0.04, -e), 1180), 18); c.fill()
        labels += [('引き合う強さ（モデルの式で計算）', 30, WHITE, 540, 1100, s2), (f'{-e:.2f}', 34, YELLOW, bx0 + bw + 70, 1160, s2),
                   ('円板＋3本の腕＝水分子の模式（腕は120°ずつ）', 30, WHITE, 540, 600, s2),
                   ('腕どうしが一直線に向き合うときだけ強い', 30, YELLOW, 540, 1240, s2 * A(t, 2, 0.5))]
    # 3) 氷：六角形の網目とすき間
    if s3 > 0.01:
        k = int(clamp((t - L[3][0] + 0.4) / (L[5][0] - L[3][0]) * (len(ICE) - 1), 0, len(ICE) - 1))
        f = ICE[k]
        draw_box(c, f, (90, 610, 990, 1290), 32, s3, hexa=hex_center(f), hexa_a=A(t, 4, 0.5))
        labels += [('氷（計算・温度0.17）　黄色の線：水素結合', 30, WHITE, 540, 575, s3),
                   (f'1つの分子の水素結合：平均 {NB_ICE:.1f}本', 30, YELLOW, 540, 1325, s3 * (1 - A(t, 4, 0.4))),
                   ('赤い丸：六角形の真ん中のすき間（大きな輪は、その六角形）', 30, (255, 120, 110), 540, 1325, s3 * A(t, 4, 0.4))]
    # 4) 温めてとかす：箱が縮む
    if s4 > 0.01:
        k0, k1 = 120, len(HEAT) - 1
        k = int(k0 + (k1 - k0) * clamp((t - L[5][0] + 0.3) / (L[6][0] - 0.9 - L[5][0])))
        f = HEAT[k]
        draw_box(c, f, (90, 610, 990, 1230), 30, s4)
        labels += [(f'温めてとかす（温度 {f[5]:.2f}）　黄色の線：水素結合', 30, WHITE, 540, 575, s4),
                   (f'詰まり具合（分子の数÷箱の広さ） {HDs[k]:.2f}', 32, YELLOW, 540, 1275, s4),
                   ('箱の大きさは、押す力がつり合うよう計算で変わる（同じ圧力）', 24, GRAY, 540, 1320, s4)]
    # 4b) 同じ温度・同じ圧力で、氷と液体を並べる（同じ大きさの縮尺）
    if s4b > 0.01:
        for j, (fr, name, dm, tc) in enumerate(((ICE, '氷', D_ICE, BLUE), (LIQ, '液体の水', D_LIQ, ORANGE))):
            kk = int(clamp((t - L[6][0] + 0.4) * FPS, 0, len(fr) - 1))
            f = fr[kk]
            bx = (60 + j * 490, 660, 530 + j * 490, 1130)
            x0, y0, w, h = draw_box(c, f, bx, 20, s4b, show_hb=True)
            c.set_source_rgba(1, 1, 1, s4b); c.set_line_width(4); c.set_dash([10, 8])
            cxw, cyw = x0 + w / 2, y0 + h / 2
            c.rectangle(cxw - WS / 2 * 20, cyw - WS / 2 * 20, WS * 20, WS * 20); c.stroke(); c.set_dash([])
            labels += [(name, 36, tc, (bx[0] + bx[2]) / 2, 615, s4b),
                       (f'詰まり具合 {dm:.2f}', 32, tc, (bx[0] + bx[2]) / 2, 1175, s4b)]
        labels += [(f'同じ数（{N}個）・同じ温度・同じ圧力。3回の計算の平均', 26, GRAY, 540, 1225, s4b),
                   (f'点線の四角の中：氷 約{CNT_ICE:.0f}個　液体 約{CNT_LIQ:.0f}個', 30, YELLOW, 540, 1280, s4b * A(t, 6, 0.5, 1.5))]
    # 5) 同じ体積なら氷の方が軽い → 浮く（模式図、割合は実際の密度から）
    sG = win(t, 7, REC)              # コップの図は場面5・6で続けて出す（間で消さない）
    if sG > 0.01:
        a = sG
        glass(c, labels, a, cy=1000)
        labels.append(('同じ体積なら、氷の方が軽い → 浮く', 34, YELLOW, 540, 640, s5))
        labels += [('0℃の氷 0.917 g/cm³　0℃の水 1.000 g/cm³', 32, WHITE, 540, 615, s6),
                   ('氷の約92%が水面の下（コップの図はこの割合）', 28, WHITE, 540, 668, s6),
                   ('海の氷山も、約9割は水面の下', 28, GRAY, 540, 1300, s6)]
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('氷は、なぜ水に浮く？', 70, WHITE), None),
        (1, 0, jp_img('水分子：3本の腕で結びつく', 64, WHITE), None),
        (2, 0, jp_img('向き合うと強く引き合う＝水素結合', 56, YELLOW), None),
        (3, 0, jp_img('氷：六角形の網目', 70, WHITE), None),
        (4, 0, jp_img('真ん中は、すき間のまま', 66, YELLOW), None),
        (5, 0, jp_img('とけると、すき間に入り込む', 62, WHITE), None),
        (6, 0, jp_img('液体の方が、ぎっしり', 68, ORANGE), None),
        (7, 0, jp_img('同じ体積なら、氷が軽い', 66, YELLOW), None),
        (8, 0, jp_img('実際：氷の密度は水の約92%', 62, WHITE), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    kind_badge(img, 'schematic', max(s1, sG) * (1 - rec))
    kind_badge(img, 'diagram', s2 * (1 - rec))
    kind_badge(img, 'mb', max(s3, s4, s4b) * (1 - rec))
    txt(img, '平面のモデル。氷と液体の差は実際より大きく出る（計算0.81倍、実際0.92倍）', 24, GRAY, 540, 1405,
        max(s3, s4, s4b) * (1 - rec), JPR)
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('水分子は、決まった向きにだけ結びつく', 46, WHITE)),
                               (1.4, jp_img('氷は六角形の網目＝すき間だらけ', 46, YELLOW)),
                               (2.6, jp_img('だから氷は水より軽く、浮く', 46, ORANGE))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
