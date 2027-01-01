"""SCI-S005 温度って、そもそも何？（分子シミュレーション型）

分子の位置・速さはすべて md2e.c で計算したもの（2次元のレナード＝ジョーンズ液体、30×30 の箱に680個）。
  cold.bin : nve モード。温度 0.70（この単位系）で落ち着かせたあとは外から何もしない。分子の速さはぶつかり合いだけで変わる
             （外から何もしない間の平均は 0.71）
  hot.bin  : 同じで、落ち着かせる温度 0.87（外から何もしない間の平均 0.86）。
             0.71 : 0.86 ≒ 293 K : 353 K（20℃ と 80℃ の絶対温度の比 約1.2）になるように選んだ
  cool.bin : ramp モード。温度の目標を 0.70 から 0.01 まで少しずつ下げる（途中で固体になる）
「動きの激しさ」＝ 1個の分子の運動エネルギー ½mv²（質量1）。温度（この単位系）＝ その平均（2次元なので ½m<v²> = kT）。
確認した値：cold の全体の平均は 0.71±0.01、1個の分子の値は 0〜約3 の間で激しく変わる。
           hot / cold の平均の比は約1.2（計算値を画面で表示）。cool は最後に平均 0.01 程度まで下がる。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sim'))
from simdraw import *
from lines import LINES
from peek2 import load2

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = {k: load2(os.path.join(HERE, 'sim', k + '.bin')) for k in ('cold', 'hot', 'cool')}
LX = LY = 30
VMAX = 2.0


def _mean_ke(fr):
    m = np.array([(f[2] ** 2).mean() / 2 for f in fr])
    return np.array([m[max(0, k - 15):k + 16].mean() for k in range(len(m))]), m


KE = {k: _mean_ke(fr) for k, fr in SIM.items()}
# 冷やしていくときの回転の進み（見た目の向きは模式。動きが小さいほどゆっくり回す）
PH = np.cumsum(np.sqrt(np.clip(KE['cool'][0] / 0.7, 0, 1))) / FPS
TC = KE['cold'][1].mean()

META = dict(
    id='SCI-S005', format='C', title='温度って、そもそも何？ 分子の動きで見る温度の正体 #shorts',
    summary='水の中では、分子がいつも動き回り、ぶつかっては速くなったり遅くなったりしています。1つの分子の速さは一瞬ごとに変わるので、1つの分子に「温度」は決まりません。'
            'ところが、たくさんの分子の動きの激しさ（運動エネルギー）を平均すると、ほぼ一定の値になります。これが温度の正体です。'
            '温かい水ほど、この平均が大きくなります。物理では、分子1個の運動エネルギーの平均は絶対温度に比例します（気体の場合 3/2kT）。'
            '冷やしていくと分子の動きはどんどん小さくなり、これより下がない温度が絶対零度（−273.15℃＝0K）です。絶対零度から測った温度が絶対温度（K＝℃＋273.15）です。'
            '（実際には量子力学の効果で、絶対零度でも分子の動きは完全にはゼロになりません）',
    visual_note='分子の動きは2次元の分子動力学シミュレーションで計算したものです。分子の大きさ・数・速さ・向きはイメージで、実際の水分子とは違います（水分子の向きは模式）。'
                '冷たい水と温かい水は、計算の温度の比を 20℃ と 80℃ の絶対温度の比（293K：353K＝約1.2）にそろえています。'
                '冷やしていく計算では、途中で固体になります（並び方は模式で、本物の氷の並びとは違います）。温度計・コップ・目盛りの図は模式図です。',
    sources=['OpenStax, College Physics 2e, 13.4 Kinetic Theory（分子の運動エネルギーの平均は絶対温度に関係する：3/2kT） https://openstax.org/books/college-physics-2e/pages/13-4-kinetic-theory-atomic-and-molecular-explanation-of-pressure-and-temperature',
             'OpenStax, College Physics 2e, 13.1 Temperature（絶対零度 −273.15℃＝0K、K＝℃＋273.15） https://openstax.org/books/college-physics-2e/pages/13-1-temperature'],
    materials=['分子の動き：Claude作成の2次元分子動力学シミュレーション（md2e.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#温度', '#分子', '#絶対零度', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 10


def kf(key, t, t0, start=0, rate=1.0):
    fr = SIM[key]; return min(len(fr) - 1, int(start + max(0.0, t - t0) * FPS * rate))


def _pick():
    """追いかける分子：箱の真ん中近くにいて、画面に出る間に速さの変化が大きいもの。"""
    fr = SIM['cold']; p, ids = fr[0][0], fr[0][1]
    d = ((p - 15) ** 2).sum(1)
    best = None
    for ii in ids[np.argsort(d)[:40]].tolist():
        v = np.array([f[2][f[1] == ii][0] for f in fr[:600]])
        tr = track(fr, ii, 0, 600)
        if np.abs(tr - 15).max() > 11:
            continue
        sc = np.ptp(v ** 2 / 2)
        if best is None or sc > best[0]:
            best = (sc, ii)
    return best[1]


TID = _pick()
TKE = np.array([(f[2][f[1] == TID][0] ** 2) / 2 for f in SIM['cold']])
K2 = int((L[2][0] - L[1][0]) * FPS)      # 区切り2の2行目から追いかけ始める


def mols(c, pos, v, box, sx0, sy0, sc, a, dim=1.0):
    balls(c, pos, box, sx0, sy0, sc, a * dim, r=0.42, cols=speed_col(v, VMAX))


def liquid(c, key, k, box, sc, a, t, ph=None):
    pos, ids, v, _, _ = SIM[key][k]
    panel(c, box, a)
    mols(c, pos, v, box, 0, 0, sc, a)
    c.restore(); frame_line(c, box, a * 0.5, w=2)
    return pos, ids, v


def ke_graph(c, labels, box, k, a, show_mean, show_temp):
    """1つの分子の運動エネルギー（黄）と、全体の平均（白）。横軸は時間。"""
    x0, y0, x1, y1 = box
    n0, n1 = K2, K2 + 600
    YM = 2.6
    c.set_source_rgba(1, 1, 1, a * 0.5); c.set_line_width(2)
    c.move_to(x0, y1); c.line_to(x1, y1); c.move_to(x0, y0); c.line_to(x0, y1); c.stroke()

    def P(j, val): return x0 + (x1 - x0) * (j - n0) / (n1 - n0), y1 - (y1 - y0) * min(val, YM) / YM
    kk = min(k, n1)
    if kk > n0 + 1:
        c.set_source_rgba(1.0, 0.81, 0.29, a * (1 - 0.4 * show_mean)); c.set_line_width(3)
        c.move_to(*P(n0, TKE[n0]))
        for j in range(n0 + 1, kk + 1): c.line_to(*P(j, TKE[j]))
        c.stroke()
        if show_mean > 0.01:
            c.set_source_rgba(1, 1, 1, a * show_mean); c.set_line_width(7)
            c.move_to(*P(n0, KE['cold'][1][n0]))
            for j in range(n0 + 1, kk + 1): c.line_to(*P(j, KE['cold'][1][j]))
            c.stroke()
    labels.append(('黄：1つの分子の動きの激しさ（½mv²）', 28, YELLOW, (x0 + x1) / 2, y0 - 22, a * (1 - show_mean)))
    labels.append(('黄：1つの分子　　白：680個の平均', 28, WHITE, (x0 + x1) / 2, y0 - 22, a * show_mean * (1 - show_temp)))
    labels.append((f'白い線（平均 {TC:.2f}）が「温度」', 30, YELLOW, (x0 + x1) / 2, y0 - 22, a * show_temp))
    labels.append(('時間 →', 24, GRAY, x1 - 50, y1 + 22, a))


def bar(c, labels, x0, y, w, val, vmax, a, col=(0.95, 0.40, 0.35), label=None):
    c.set_source_rgba(1, 1, 1, a * 0.4); c.set_line_width(2); rrect(c, (x0, y, x0 + w, y + 34), 16); c.stroke()
    u = clamp(val / vmax, 0, 1)
    if u > 0.02:
        c.set_source_rgba(*col, a); rrect(c, (x0, y, x0 + w * u, y + 34), 16); c.fill()
    if label:
        labels.append((label, 34, WHITE, x0 + w / 2, y + 70, a))


def cup(c, cx, cy, a, warm):
    """コップの水と温度計（模式）。"""
    col = (0.95, 0.55, 0.40) if warm else (0.40, 0.62, 0.95)
    c.set_source_rgba(*col, a * 0.35); c.rectangle(cx - 120, cy - 110, 240, 260); c.fill()
    c.set_source_rgba(0.9, 0.92, 0.96, a); c.set_line_width(6)
    c.move_to(cx - 130, cy - 170); c.line_to(cx - 120, cy + 150); c.line_to(cx + 120, cy + 150); c.line_to(cx + 130, cy - 170); c.stroke()
    tx = cx + 60
    c.set_source_rgba(1, 1, 1, a * 0.9); c.set_line_width(4); rrect(c, (tx - 14, cy - 260, tx + 14, cy + 90), 14); c.stroke()
    h = 250 if warm else 110
    c.set_source_rgba(0.95, 0.35, 0.30, a); rrect(c, (tx - 7, cy + 70 - h, tx + 7, cy + 84), 7); c.fill()
    c.arc(tx, cy + 100, 22, 0, 2 * math.pi); c.fill()


def scale_fig(c, labels, a):
    """℃ と K の目盛り（図解）。"""
    xc, xk, ytop, ybot = 380, 700, 640, 1300
    def Y(kel): return ybot - (ybot - ytop) * kel / 373.15
    for x in (xc, xk):
        c.set_source_rgba(1, 1, 1, a * 0.8); c.set_line_width(4); c.move_to(x, Y(0)); c.line_to(x, Y(373.15)); c.stroke()
    rows = [(0, '−273℃', '0 K', YELLOW, 0), (273.15, '0℃', '273 K', BLUE, 20), (293.15, '20℃', '293 K', WHITE, -20), (353.15, '80℃', '353 K', ORANGE, 0)]
    for kel, sc_, sk, col, dy in rows:
        y = Y(kel)
        cc = tuple(v / 255 for v in col)
        c.set_source_rgba(*cc, a); c.set_line_width(3); c.move_to(xc - 20, y); c.line_to(xk + 20, y); c.stroke()
        labels.append((sc_, 36, col, xc - 110, y + dy, a)); labels.append((sk, 36, col, xk + 110, y + dy, a))
    labels += [('セ氏（℃）', 34, GRAY, xc, ytop - 60, a), ('絶対温度（K）', 34, GRAY, xk, ytop - 60, a),
               ('絶対零度', 34, YELLOW, 540, Y(0) + 40, a)]


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    s1 = 1 - ease(prog(t, L[1][0] - 0.84, L[1][0] - 0.4))
    s2 = win(t, 1, 6); s3 = win(t, 6, 7); s4 = win(t, 7, 9); s5 = win(t, 9, REC)
    labels = []
    # 1) 冒頭：20℃ と 80℃ の水を拡大（中の分子は計算）
    if s1 > 0.01:
        for cx, key, warm, lab, col in ((270, 'cold', False, '20℃', BLUE), (810, 'hot', True, '80℃', ORANGE)):
            cup(c, cx, 1130, s1, warm)
            mx, my, mr = cx, 760, 190
            magnifier(c, mx, my, mr, (cx - 20, 1060), s1)
            lens_begin(c, mx, my, mr, s1)
            k = kf(key, t, 0, 0)
            p, i, v, _, _ = SIM[key][k]
            mols(c, p, v, (mx - mr, my - mr, mx + mr, my + mr), 15 - mr / 26, 15 - mr / 26, 26, s1)
            lens_end(c, mx, my, mr, s1)
            labels.append((lab, 48, col, cx - 150, 1130, s1))
        labels.append(('中の分子を拡大（色：速さ　青＝遅い　赤＝速い）', 30, WHITE, 540, 1340, s1 * ease(prog(t, 0.8, 1.3))))
    # 2) 分子は動き回る。1つを追う → 速さは決まらない → 平均は一定
    if s2 > 0.01:
        sc = 17; box = (285, 600, 285 + LX * sc, 600 + LY * sc)
        k = kf('cold', t, L[1][0], 0)
        ta = A(t, 2, 0.4) * s2
        p, ids, v = SIM['cold'][k][0], SIM['cold'][k][1], SIM['cold'][k][2]
        panel(c, box, s2)
        mols(c, p, v, box, 0, 0, sc, s2, 1 - 0.45 * ta)
        if ta > 0.01:
            tr = track(SIM['cold'], TID, max(K2, k - 60), k)
            trail(c, tr, box, 0, 0, sc, ta * 0.9, w=4, dot=False)
            m = ids == TID
            balls(c, p[m], box, 0, 0, sc, ta, cols=speed_col(v[m], VMAX), r=0.6)
            X, Y = to_screen(p[m], box, 0, 0, sc)
            c.set_source_rgba(1.0, 0.81, 0.29, ta); c.set_line_width(5); c.arc(X[0], Y[0], 1.3 * sc, 0, 2 * math.pi); c.stroke()
        c.restore(); frame_line(c, box, s2 * 0.5, w=2)
        labels.append(('色：分子の速さ（青＝遅い　赤＝速い）', 32, WHITE, 540, 565, s2 * A(t, 1, 0.4, 0.3) * (1 - ta)))
        labels.append(('黄色の輪：追いかけている1つの分子', 32, YELLOW, 540, 565, ta))
        if ta > 0.01:
            ke_graph(c, labels, (110, 1175, 970, 1340), k, ta, A(t, 4, 0.5), A(t, 5, 0.4))
    # 3) 冷たい水と温かい水
    if s3 > 0.01:
        sc = 14.5
        bc = (60, 650, 60 + LX * sc, 650 + LY * sc); bh = (585, 650, 585 + LX * sc, 650 + LY * sc)
        for key, box, lab, col in (('cold', bc, '20℃の水のイメージ', BLUE), ('hot', bh, '80℃の水のイメージ', ORANGE)):
            k = kf(key, t, L[6][0] - 0.4, 0 if key == 'hot' else 650)
            liquid(c, key, k, box, sc, s3, t)
            val = KE[key][0][k]
            bar(c, labels, box[0], 1110, box[2] - box[0], val, 1.0, s3, label=f'平均 {val:.2f}')
            labels.append((lab, 36, col, (box[0] + box[2]) / 2, 610, s3))
        rat = KE['hot'][0][kf('hot', t, L[6][0] - 0.4)] / KE['cold'][0][kf('cold', t, L[6][0] - 0.4, 650)]
        labels += [('赤い棒：動きの激しさの平均（計算値）', 30, WHITE, 540, 1235, s3),
                   (f'温かい方が 約{rat:.1f}倍（293K と 353K の比 約1.2 にそろえた計算）', 28, GRAY, 540, 1290, s3 * A(t, 6, 0.4, 1.2))]
    # 4) 冷やし続ける
    if s4 > 0.01:
        sc = 20; box = (140, 610, 140 + LX * sc, 610 + LY * sc)
        k = kf('cool', t, L[7][0] - 0.4, 0, (len(SIM['cool']) - 1) / ((L[9][0] - 0.9 - L[7][0] + 0.4) * FPS))
        liquid(c, 'cool', k, box, sc, s4, t, ph=PH[k])
        val = KE['cool'][0][k]
        # 縦の棒（平均）
        x = 900; y0, y1 = 700, 1150
        c.set_source_rgba(1, 1, 1, s4 * 0.8); c.set_line_width(4); rrect(c, (x - 24, y0, x + 24, y1), 22); c.stroke()
        hh = (y1 - y0 - 12) * clamp(val / 0.75, 0, 1)
        if hh > 2:
            c.set_source_rgba(0.95, 0.40, 0.35, s4); rrect(c, (x - 16, y1 - 6 - hh, x + 16, y1 - 6), 14); c.fill()
        labels += [(f'{val:.2f}', 44, WHITE, x, y0 - 40, s4), ('平均', 30, GRAY, x, y1 + 40, s4),
                   ('少しずつ冷やしていく計算（早送り）', 32, WHITE, 540, 572, s4),
                   ('途中で並んで固体になる（並び方は模式）', 28, GRAY, 540, 1290, s4 * A(t, 8, 0.4))]
    # 5) ℃ と K
    if s5 > 0.01:
        scale_fig(c, labels, s5)
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('温度って、そもそも何？', 66, WHITE), None),
        (1, 0, jp_img('分子は、いつも動き回る', 66, WHITE), None),
        (2, 0, jp_img('ぶつかるたびに、速さが変わる', 62, YELLOW), None),
        (3, 0, jp_img('1つの分子では、決まらない', 64, WHITE), None),
        (4, 0, jp_img('たくさんの平均は、ほぼ一定', 64, WHITE), None),
        (5, 0, JT([('jp', '温度', YELLOW), ('jp', '＝動きの激しさの平均', WHITE)], 62), None),
        (6, 0, JT([('jp', '冷たい', BLUE), ('jp', '　と　', WHITE), ('jp', '温かい', ORANGE)], 70), None),
        (7, 0, jp_img('冷やし続けると？', 70, BLUE), None),
        (8, 0, jp_img('いちばん下：絶対零度', 66, YELLOW), None),
        (9, 0, JT([('jp', '−273℃', YELLOW), ('jp', '＝', WHITE), ('jp', '0 K', YELLOW)], 72), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    kind_badge(img, 'sim', max(s1, s2, s3, s4) * (1 - rec))
    kind_badge(img, 'diagram', s5 * (1 - rec))
    txt(img, '分子の大きさ・数・速さ・向きは模式（実際の水分子とは違います）。数値は計算の中の値', 24, GRAY, 540, 1400, max(s2, s3, s4) * (1 - rec), JPR)
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('分子はいつも動き、速さは一瞬ごとに変わる', 44, WHITE)),
                               (1.4, jp_img('温度＝たくさんの分子の動きの激しさの平均', 44, YELLOW)),
                               (2.6, jp_img('いちばん下が絶対零度（−273℃＝0 K）', 44, ORANGE))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
