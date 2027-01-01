"""SCI-S007 氷はなぜ0℃でとけ続けても温度が上がらない？（分子シミュレーション型）

分子の位置・速さ・エネルギーはすべて melt3.c で計算したもの（3次元のレナード＝ジョーンズ固体、960個）。
  melt.bin : 面心立方格子 8×6×5 個の単位胞。横（x・z）はつながった境界（大きな固体の一部を切り出したもの）、下と上は壁、弱い重力。
             温度0.2で落ち着かせたあと、熱を一定の速さで加え続ける（毎ステップ、全体の運動エネルギーを同じ量ずつ増やす＝均等に温める）。
  2次元の計算では小さな系のとけ方がなだらかになりやすいので、とける温度がはっきりする3次元で計算し、画面には手前の厚さ約1.6の層（断面）を出す。
温度（この単位系）＝ 運動エネルギーの平均 × 2/3。グラフは約0.7秒ぶんでならした値。
「並んでいる分子」＝ 近くの分子の向きのそろい方（q6 をまわりと平均した値）が 0.35 より大きいもの。はじめ100%、液体では0〜2%。
確認した値：固体のあいだは加えた熱に比例して温度が上がり、並びがくずれていく間（並んだ分子 80%→10%）は温度がほぼ一定（約0.57〜0.62）、
           液体になるとまた上がる（画面のグラフは計算値そのまま）。
実際の数値：水の融解熱 334 J/g（OpenStax College Physics 2e 表14.2：334 kJ/kg、79.8 kcal/kg）、水の比熱 4.19 J/(g·℃)（OpenStax University Physics 2, 表1.3：4186 J/(kg·℃)）
           → 334 ÷ 4.19 ≈ 80℃。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sim'))
from simdraw import *
from lines import LINES
from peek2 import load_melt3
from scipy.spatial import cKDTree
from scipy.special import sph_harm_y

HERE = os.path.dirname(os.path.abspath(__file__))
FR = load_melt3(os.path.join(HERE, 'sim', 'melt.bin'))
N = len(FR[0][0]); LX, LY, LZ = 12.48, 14.0, 7.8
KIND['sim3'] = ('分子シミュレーション（3次元の計算・手前の層）', ORANGE)

Q = np.array([f[4] for f in FR]) / N
_T = np.array([f[2] for f in FR]) / N * 2 / 3
TS = np.array([_T[max(0, k - 10):k + 11].mean() for k in range(len(_T))])


def _order(p):
    """並んでいる（固体の）分子か：近く（1.35以内）の分子の向きのそろい方 q6 を、まわりの分子と平均した値（Lechner–Dellago）が 0.35 より大きいもの。"""
    q = p.copy(); q[:, 0] %= LX; q[:, 2] %= LZ; q[:, 1] = np.clip(q[:, 1], 0, 999)
    tr = cKDTree(q, boxsize=[LX, 1000.0, LZ]); pr = tr.query_pairs(1.35, output_type='ndarray')
    d = q[pr[:, 1]] - q[pr[:, 0]]; d[:, 0] -= LX * np.round(d[:, 0] / LX); d[:, 2] -= LZ * np.round(d[:, 2] / LZ)
    r = np.linalg.norm(d, axis=1); th = np.arccos(np.clip(d[:, 1] / r, -1, 1)); ph = np.arctan2(d[:, 2], d[:, 0])
    n = len(q)
    Y = np.array([sph_harm_y(6, m, th, ph) for m in range(-6, 7)]).T
    Yr = np.array([sph_harm_y(6, m, np.pi - th, ph + np.pi) for m in range(-6, 7)]).T
    qlm = np.zeros((n, 13), complex); cnt = np.zeros(n)
    np.add.at(qlm, pr[:, 0], Y); np.add.at(qlm, pr[:, 1], Yr); np.add.at(cnt, pr[:, 0], 1); np.add.at(cnt, pr[:, 1], 1)
    qlm /= np.maximum(cnt, 1)[:, None]
    qb = qlm.copy(); c2 = np.ones(n)
    np.add.at(qb, pr[:, 0], qlm[pr[:, 1]]); np.add.at(qb, pr[:, 1], qlm[pr[:, 0]]); np.add.at(c2, pr[:, 0], 1); np.add.at(c2, pr[:, 1], 1)
    qb /= c2[:, None]
    return np.sqrt(4 * np.pi / 13 * (np.abs(qb) ** 2).sum(1)) > 0.35


ORD = [_order(f[0]) for f in FR]
CR = np.array([o.mean() for o in ORD])
CRs = np.array([CR[max(0, k - 10):k + 11].mean() for k in range(len(CR))])
CR0 = CRs[:30].mean()
# 場面の区切り：並んだ分子がはじめの80%を切ったところ＝とけ始め、10%を切ったところ＝ほぼ液体
K_MELT = int(np.argmax(CRs < 0.8 * CR0))
K_LIQ = int(np.argmax(CRs < 0.1 * CR0))
T_MELT = TS[K_MELT:K_LIQ].mean()

META = dict(
    id='SCI-S007', format='C', title='氷はなぜ0℃でとけ続けても温度が上がらない？ 分子で見る融解熱 #shorts',
    summary='氷を温め続けても、とけている間は0℃のまま温度が上がりません。固体の分子は引き合って、きちんと並んでいます。'
            '熱を加えると分子はその場で激しくふるえ、温度が上がります。ところが、とける温度になると、加えた熱は引き合う分子どうしを引きはがして並びをくずすのに使われ、'
            '動きの激しさ（＝温度）はほとんど上がりません。並びがすべてくずれて液体になると、また温度が上がり始めます。'
            '実際の氷では、1gをとかすのに約334J（融解熱）が必要で、これは同じ量の水を約80℃温められる熱にあたります（水の比熱 約4.19J/(g·℃)）。',
    visual_note='分子の動きは3次元の分子動力学シミュレーション（レナード＝ジョーンズ分子）で計算し、手前の層だけを表示しています。'
                '分子の大きさ・数・並び方・温度の値はイメージで、実際の水分子や氷の並び（すき間の多い六角形の並び）とは違います。温度の値は計算の中の値で、実際の℃ではありません。'
                '計算では熱を全体に均等に加えています（実際の氷は外側から温まります）。ビーカー・温度のグラフ（冒頭）・棒の図は模式図です。',
    sources=['OpenStax, College Physics 2e, 14.3 Phase Change and Latent Heat（固体をとかすには分子どうしの結びつきを切るエネルギーが要る・状態が変わる間は温度が変わらない・水の融解熱 334 kJ/kg） https://openstax.org/books/college-physics-2e/pages/14-3-phase-change-and-latent-heat',
             'OpenStax, University Physics Volume 2, 1.4 Heat Transfer, Specific Heat, and Calorimetry（水の比熱 4186 J/(kg·℃)） https://openstax.org/books/university-physics-volume-2/pages/1-4-heat-transfer-specific-heat-and-calorimetry',
             'OpenStax, College Physics 2e, 13.4 Kinetic Theory（温度と分子の運動エネルギーの平均） https://openstax.org/books/college-physics-2e/pages/13-4-kinetic-theory-atomic-and-molecular-explanation-of-pressure-and-temperature'],
    materials=['分子の動き：Claude作成の3次元分子動力学シミュレーション（melt3.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#状態変化', '#融解熱', '#氷', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 8

# 画面の時刻 → 計算のフレーム（区切りに合わせて区間ごとに速さを変える。途中で止めたり戻したりはしない）
_TK = [(L[1][0] - 0.4, 0), (L[2][0] - 0.2, 45), (L[3][0] - 0.2, K_MELT), (L[6][0] - 0.3, K_LIQ), (L[7][0] - 0.9, len(FR) - 1)]


def kt(t):
    if t <= _TK[0][0]:
        return 0
    for (t0, k0), (t1, k1) in zip(_TK, _TK[1:]):
        if t <= t1:
            return int(k0 + (k1 - k0) * (t - t0) / (t1 - t0))
    return len(FR) - 1


ICE = (0.78, 0.92, 1.0); LIQ = (0.33, 0.58, 1.0)
ZC = LZ / 4 + 0.39                 # 手前の層の真ん中（格子の2層ぶん）


def slab(c, k, box, sc, a, sx0=0.0, sy0=0.0):
    p = FR[k][0]; o = ORD[k]
    dz = (p[:, 2] - ZC + LZ / 2) % LZ - LZ / 2
    w = np.clip(1 - (np.abs(dz) - 0.55) / 0.45, 0, 1)
    idx = np.nonzero(w > 0.02)[0]
    idx = idx[np.argsort(w[idx])]
    X, Y = to_screen(p[idx][:, :2], box, sx0, sy0, sc)
    for j, i in enumerate(idx):
        col = ICE if o[i] else LIQ
        c.set_source_rgba(col[0], col[1], col[2], a * (0.25 + 0.75 * w[i]))
        c.arc(X[j], Y[j], 0.40 * sc, 0, 2 * math.pi); c.fill()


def graph(c, labels, box, k, a):
    x0, y0, x1, y1 = box
    QM, TM0, TM1 = Q[-1], 0.15, 0.85

    def P(q, T): return x0 + (x1 - x0) * q / QM, y1 - (y1 - y0) * (T - TM0) / (TM1 - TM0)
    c.set_source_rgba(1, 1, 1, a * 0.5); c.set_line_width(2)
    c.move_to(x0, y0); c.line_to(x0, y1); c.line_to(x1, y1); c.stroke()
    pa = a * ease(clamp((k - K_MELT) / 40))
    if pa > 0.01:                                  # とけている間の帯
        xa = P(Q[K_MELT], 0)[0]; xb = P(Q[min(k, K_LIQ)], 0)[0]
        c.set_source_rgba(1.0, 0.81, 0.29, pa * 0.14); c.rectangle(xa, y0, xb - xa, y1 - y0); c.fill()
        labels.append(('とけている間', 26, YELLOW, (xa + P(Q[K_LIQ], 0)[0]) / 2, y0 + 24, pa))
    c.set_source_rgba(0.95, 0.40, 0.35, a); c.set_line_width(5)
    c.move_to(*P(Q[0], TS[0]))
    for j in range(1, k + 1, 2): c.line_to(*P(Q[j], TS[j]))
    c.stroke()
    c.arc(*P(Q[k], TS[k]), 10, 0, 2 * math.pi); c.fill()
    labels += [('温度（計算）', 26, WHITE, x0 + 20, y0 - 26, a), ('加えた熱 →', 26, WHITE, x1 - 70, y1 + 26, a)]


def beaker(c, labels, a, t):
    """冒頭：氷の入ったビーカーと温度計、実際の温度の変わり方（模式図）。"""
    c.set_source_rgba(0.9, 0.92, 0.96, a); c.set_line_width(6)
    c.move_to(120, 700); c.line_to(130, 1060); c.line_to(400, 1060); c.line_to(410, 700); c.stroke()
    c.set_source_rgba(0.45, 0.65, 1.0, a * 0.3); c.rectangle(133, 880, 264, 177); c.fill()
    for (x, y) in ((170, 890), (250, 860), (320, 900), (210, 960), (300, 980)):
        c.set_source_rgba(0.85, 0.95, 1.0, a * 0.9); rrect(c, (x - 36, y - 36, x + 36, y + 36), 10); c.fill()
    c.set_source_rgba(1, 1, 1, a); c.set_line_width(4); rrect(c, (345, 620, 373, 1000), 14); c.stroke()
    c.set_source_rgba(0.95, 0.35, 0.30, a); rrect(c, (352, 900, 366, 990), 7); c.fill(); c.arc(359, 1010, 20, 0, 2 * math.pi); c.fill()
    labels.append(('0℃', 40, BLUE, 359, 585, a))
    # 温度の変わり方（模式図）
    gx0, gy0, gx1, gy1 = 520, 650, 1010, 1080

    def P(u, T): return gx0 + (gx1 - gx0) * u, gy1 - (gy1 - gy0) * (T + 30) / 80
    c.set_source_rgba(1, 1, 1, a * 0.5); c.set_line_width(2); c.move_to(gx0, gy0); c.line_to(gx0, gy1); c.line_to(gx1, gy1); c.stroke()
    y0 = P(0, 0)[1]
    c.set_dash([8, 8]); c.move_to(gx0, y0); c.line_to(gx1, y0); c.stroke(); c.set_dash([])
    pts = [(0.0, -20), (0.2, 0), (0.75, 0), (1.0, 40)]
    u = ease(prog(t, 0.6, 5.5))
    c.set_source_rgba(0.95, 0.40, 0.35, a); c.set_line_width(6)
    c.move_to(*P(*pts[0]))
    last = P(*pts[0])
    for (ua, Ta), (ub, Tb) in zip(pts, pts[1:]):
        if u <= ua:
            break
        uu = min(u, ub); T = Ta + (Tb - Ta) * (uu - ua) / (ub - ua)
        last = P(uu, T); c.line_to(*last)
    c.stroke(); c.arc(*last, 10, 0, 2 * math.pi); c.fill()
    labels += [('0℃', 28, BLUE, gx0 - 36, y0, a), ('温度', 26, WHITE, gx0 + 30, gy0 - 24, a), ('加えた熱 →', 26, WHITE, gx1 - 70, gy1 + 26, a),
               ('とけている間', 28, YELLOW, P(0.475, 0)[0], y0 - 34, a * ease(prog(u, 0.25, 0.35)))]


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    s1 = 1 - ease(prog(t, L[1][0] - 0.84, L[1][0] - 0.4))
    s2 = win(t, 1, 7); s5 = win(t, 7, REC)
    labels = []
    if s1 > 0.01:
        beaker(c, labels, s1, t)
        labels.append(('実際の氷を温めたときの温度（模式図）', 30, WHITE, 760, 1140, s1))
    if s2 > 0.01:
        k = kt(t)
        sc = 38; box = (50, 600, 50 + LX * sc, 600 + LY * sc)
        panel(c, box, s2)
        slab(c, k, box, sc, s2)
        c.restore(); frame_line(c, box, s2 * 0.5, w=2)
        graph(c, labels, (630, 640, 1020, 1120), k, s2)
        # 並んでいる分子の割合
        fr_ = CRs[k] / CR0
        c.set_source_rgba(1, 1, 1, s2 * 0.4); c.set_line_width(2); rrect(c, (90, 1215, 690, 1249), 16); c.stroke()
        c.set_source_rgba(*ICE, s2); rrect(c, (90, 1215, 90 + 600 * clamp(fr_), 1249), 16); c.fill()
        labels += [(f'並んだままの分子 {fr_ * 100:.0f}%', 32, WHITE, 875, 1232, s2),
                   ('水色：並んでいる分子　青：並びがくずれた分子', 30, WHITE, 540, 565, s2),
                   ('熱は全体に均等に加えている（計算の決まり）', 26, GRAY, 540, 1300, s2 * (1 - A(t, 3, 0.3))),
                   (f'とけている間の温度 約{T_MELT:.2f}（計算の値。実際の0℃とは別）', 26, GRAY, 540, 1300, s2 * A(t, 3, 0.3, 0.35))]
    if s5 > 0.01:
        bx0, bw = 150, 560
        for j, (name, val, col, note) in enumerate([('1gの氷をとかす', 334, (0.78, 0.92, 1.0), '334 J'),
                                                     ('1gの水を 約80℃ 温める', 335, (0.95, 0.45, 0.38), '約335 J')]):
            y = 760 + j * 230
            a = s5 * A(t, 7, 0.5, 0.2 + 1.6 * j)
            labels.append((name, 40, WHITE, 540, y - 60, a))
            c.set_source_rgba(*col, a); rrect(c, (bx0, y, bx0 + bw * val / 340, y + 60), 20); c.fill()
            labels.append((note, 44, YELLOW, bx0 + bw + 130, y + 30, a))
        labels += [('水の比熱 4.19 J/(g·℃) × 80℃ ≈ 335 J', 32, GRAY, 540, 1180, s5 * A(t, 7, 0.5, 3.4)),
                   ('同じくらいの熱が、温度を上げずに「とかす」ことだけに使われる', 32, WHITE, 540, 1260, s5 * A(t, 7, 0.5, 4.5))]
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('とけている間、なぜ0℃のまま？', 62, WHITE), None),
        (1, 0, jp_img('固体：分子が並んでいる', 66, WHITE), None),
        (2, 0, jp_img('熱を加える → ふるえて温度↑', 62, ORANGE), None),
        (3, 0, jp_img('熱は、並びをくずすのに使われる', 60, YELLOW), None),
        (4, 0, jp_img('引き合う分子を引きはがす', 64, YELLOW), None),
        (5, 0, jp_img('温度は、ほとんど上がらない', 64, WHITE), None),
        (6, 0, jp_img('液体になると、また上がる', 64, ORANGE), None),
        (7, 0, jp_img('実際の氷：融解熱 334 J/g', 64, YELLOW), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    kind_badge(img, 'schematic', max(s1, s5) * (1 - rec))
    kind_badge(img, 'sim3', s2 * (1 - rec))
    txt(img, '分子の大きさ・数・並び方は模式（本物の氷はすき間の多い六角形の並び）。数値は計算の中の値', 24, GRAY, 540, 1400, s2 * (1 - rec), JPR)
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('固体：分子は引き合って並んでいる', 46, WHITE)),
                               (1.4, jp_img('とけている間、熱は並びをくずすのに使われる', 44, YELLOW)),
                               (2.6, jp_img('だから温度は上がらない（融解熱 334 J/g）', 44, ORANGE))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
