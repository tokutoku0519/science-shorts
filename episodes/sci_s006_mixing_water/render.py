"""SCI-S006 熱いお湯と冷たい水を混ぜると、なぜぬるくなる？（分子シミュレーション型）

分子の位置・速さはすべて md2e.c で計算したもの（2次元のレナード＝ジョーンズ液体、30×30 の箱に680個）。
  main.bin : mix モード。左半分を温度1.4（お湯）、右半分を0.7（水）で落ち着かせ、そのあとは外から何もしない（エネルギー一定）。
             はじめの1100フレーム（4ステップごとに書き出し）は熱を通さない仕切りを残し、そのあと外す。
             画面ではふだん5フレームに1つ（20ステップごと）を使い、ぶつかる場面だけ全フレームをゆっくり再生する。
  less.bin : 同じで、お湯を左の 1/3 にしたもの（はじめの100フレームは仕切りあり）
  eq_*.bin / lq_*.bin : 同じ条件で乱数の種だけ変えた6回ずつ。落ち着いた温度のばらつきを調べるためのもの（画面には出さない）
画面の「お湯」「水」の値は、仕切りがある間（外から何もしない）の平均。落ち着かせた温度 1.4 / 0.7 より少し高くなる。
「動きの激しさ」＝ 1個の分子の運動エネルギー ½mv²。温度（この単位系）＝ その平均。
確認した値（6回ずつ）：混ぜた後の平均は、量で重みをつけた平均より 同じ量で +0.02±0.01、お湯1/3で +0.02±0.01 だけ高い。
  画面の計算：同じ量 1.51 と 0.76 → 1.19（重みつき平均 1.15）、お湯1/3 1.44 と 0.76 → 1.01（同 0.99）。
  液体では、引き合う力の位置のエネルギーも温度で少し変わるので、ぴったり真ん中にはならない（画面では「ほぼ真ん中」）。
温度差は見やすいように大きくしている（計算の温度で2倍。実際の 80℃ と 20℃ の絶対温度の比は約1.2）。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sim'))
from simdraw import *
from lines import LINES
from peek2 import load2
import glob

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = load2(os.path.join(HERE, 'sim', 'main.bin'))
SIM = {'main': RAW[::5], 'less': load2(os.path.join(HERE, 'sim', 'less.bin'))}
LX = LY = 30
VMAX = 2.4
NW = 1100 // 5                    # 仕切りを外す画面フレーム


def _hot_ids(fr, xw):
    p, i = fr[0][0], fr[0][1]
    return set(i[p[:, 0] < xw].tolist())


HOT = {'main': _hot_ids(RAW, 15), 'less': _hot_ids(SIM['less'], 10)}


def _group(fr, hot):
    h, c, a = [], [], []
    for p, i, v, _, _ in fr:
        m = np.array([ii in hot for ii in i.tolist()])
        e = v ** 2 / 2
        h.append(e[m].mean()); c.append(e[~m].mean()); a.append(e.mean())
    return np.array(h), np.array(c), np.array(a)


def _smooth(x, w):
    return np.array([x[max(0, k - w):k + w + 1].mean() for k in range(len(x))])


GH, GC, GA = _group(SIM['main'], HOT['main'])
GHs, GCs = _smooth(GH, 22), _smooth(GC, 22)     # 約1.5秒ぶんでならす（はじめの押し合いによる揺れをならす）
LH, LC, LA = _group(SIM['less'], HOT['less'])
NWL = 100                         # less の仕切りを外すフレーム
FIN = {'main': GA[-300:].mean(), 'less': LA[-250:].mean()}
START = {'main': (GH[:NW].mean(), GC[:NW].mean()), 'less': (LH[:NWL].mean(), LC[:NWL].mean())}
FRAC = {'main': len(HOT['main']) / len(RAW[0][1]), 'less': len(HOT['less']) / len(SIM['less'][0][1])}
REF = {k: START[k][0] * FRAC[k] + START[k][1] * (1 - FRAC[k]) for k in FIN}


def _seeds(pat, xw):
    """乱数の種を変えた計算：混ぜた後の平均 − 量で重みをつけた平均（はじめの値から）の平均。"""
    out = []
    for f in sorted(glob.glob(os.path.join(HERE, 'sim', pat))):
        fr = load2(f); hot = _hot_ids(fr, xw); h, c, a = _group(fr, hot)
        fr_ = len(hot) / len(fr[0][1])
        out.append(a[60:].mean() - (h[:10].mean() * fr_ + c[:10].mean() * (1 - fr_)))
    return (float(np.mean(out)), float(np.std(out))) if out else None


SEED = {'main': _seeds('eq_*.bin', 15), 'less': _seeds('lq_*.bin', 10)}


def _collision():
    """仕切りを外したあとで、お湯だった分子と水だった分子がぶつかり、速い方が遅く・遅い方が速くなる場面を探す。"""
    best = None
    ke = {}
    for f in range(1100, 2600, 2):
        p, i, v, _, _ = RAW[f]
        hot = np.array([ii in HOT['main'] for ii in i.tolist()])
        from scipy.spatial import cKDTree
        tr = cKDTree(p)
        for a, b in tr.query_pairs(0.98):
            if hot[a] == hot[b]:
                continue
            h, c = (a, b) if hot[a] else (b, a)
            ih, ic = int(i[h]), int(i[c])
            def e(ff, ii):
                q = RAW[ff]; return float(q[2][q[1] == ii][0] ** 2 / 2)
            dh = e(f + 10, ih) - e(f - 10, ih); dc = e(f + 10, ic) - e(f - 10, ic)
            if e(f - 10, ih) > e(f - 10, ic) and dh < 0 and dc > 0:
                sc = min(-dh, dc)
                if best is None or sc > best[0]:
                    best = (sc, f, ih, ic)
    return best


_c = _collision()
CF, CH, CC = _c[1], _c[2], _c[3]


def e_of(f, ii):
    q = RAW[f]; return float(q[2][q[1] == ii][0] ** 2 / 2)


def pos_of(f, ii):
    q = RAW[f]; return q[0][q[1] == ii][0]


CEN = (pos_of(CF, CH) + pos_of(CF, CC)) / 2

META = dict(
    id='SCI-S006', format='C', title='お湯と水を混ぜるとなぜぬるくなる？ 分子のぶつかり合いで見る #shorts',
    summary='お湯の分子は速く、冷たい水の分子はゆっくり動いています。混ぜると速い分子と遅い分子がぶつかり合い、ぶつかるたびに速い方は遅く、遅い方は速くなります。'
            '動きの激しさ（運動エネルギー）が少しずつ受け渡され、やがてお湯だった分子も水だった分子も同じ平均＝同じ温度になります。これが「ぬるくなる」の正体で、熱が高い方から低い方へ移る仕組みです。'
            '受け渡すだけなので合計は変わらず（外へ熱が逃げないとき）、同じ量なら、ほぼ真ん中の温度に落ち着きます。例：80℃の湯100gと20℃の水100gなら約50℃。お湯が少ないと、冷たい水に近い温度になります。',
    visual_note='分子の動きは2次元の分子動力学シミュレーションで計算したものです。分子の大きさ・数・速さはイメージで、実際の水分子とは違います。'
                '見やすいように温度差を大きくしています（計算の温度で2倍。実際の80℃と20℃の絶対温度の比は約1.2）。数値は計算の中の値です。'
                '液体では引き合う力のエネルギーも温度で少し変わるため、計算の結果はぴったり真ん中ではなく「ほぼ真ん中」になります。実際のお湯と水では、流れ（対流）でも混ざります。コップの図は模式図です。',
    sources=['OpenStax, University Physics Volume 2, 1.4 Heat Transfer, Specific Heat, and Calorimetry（熱は温度の高い方から低い方へ、同じ温度になるまで移る・水の比熱） https://openstax.org/books/university-physics-volume-2/pages/1-4-heat-transfer-specific-heat-and-calorimetry',
             'OpenStax, College Physics 2e, 13.4 Kinetic Theory（分子の運動エネルギーの平均は絶対温度に関係する） https://openstax.org/books/college-physics-2e/pages/13-4-kinetic-theory-atomic-and-molecular-explanation-of-pressure-and-temperature'],
    materials=['分子の動き：Claude作成の2次元分子動力学シミュレーション（md2e.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#熱', '#温度', '#分子', '#中学受験', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 9
T0 = L[1][0] - 0.4                 # 画面フレーム0を出す時刻（仕切りあり）


def kf(key, t, t0, start=0, rate=1.0):
    fr = SIM[key]; return min(len(fr) - 1, int(start + max(0.0, t - t0) * FPS * rate))


HOTC = (1.0, 0.62, 0.30); COLDC = (0.40, 0.66, 1.0)


def box_sim(c, key, k, box, sc, a, by_origin=False, wall=False, sx0=0, sy0=0):
    p, i, v, _, _ = SIM[key][k]
    panel(c, box, a)
    if by_origin:
        cols = [HOTC if ii in HOT[key] else COLDC for ii in i.tolist()]
    else:
        cols = speed_col(v, VMAX)
    balls(c, p, box, sx0, sy0, sc, a, r=0.42, cols=cols)
    c.restore(); frame_line(c, box, a * 0.5, w=2)
    if wall:
        x = box[0] + 15 * sc
        c.set_source_rgba(0.92, 0.94, 0.98, a); c.set_line_width(7); c.move_to(x, box[1]); c.line_to(x, box[3]); c.stroke()


def hbar(c, labels, x0, y, w, val, vmax, col, a, text, tcol=WHITE):
    c.set_source_rgba(1, 1, 1, a * 0.35); c.set_line_width(2); rrect(c, (x0, y - 16, x0 + w, y + 16), 14); c.stroke()
    u = clamp(val / vmax, 0, 1)
    c.set_source_rgba(*col, a); rrect(c, (x0, y - 16, x0 + w * u, y + 16), 14); c.fill()
    labels.append((text, 30, tcol, x0 + w + 95, y, a))


def cup(c, cx, cy, a, col):
    c.set_source_rgba(*col, a * 0.35); c.rectangle(cx - 110, cy - 100, 220, 230); c.fill()
    c.set_source_rgba(0.9, 0.92, 0.96, a); c.set_line_width(6)
    c.move_to(cx - 120, cy - 150); c.line_to(cx - 110, cy + 130); c.line_to(cx + 110, cy + 130); c.line_to(cx + 120, cy - 150); c.stroke()


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    s1 = 1 - ease(prog(t, L[1][0] - 0.84, L[1][0] - 0.4))
    s2 = win(t, 1, 3); s3 = win(t, 3, 4); s3b = win(t, 4, 5); s4 = win(t, 5, 7); s5 = win(t, 7, REC)
    labels = []
    # 1) 冒頭：お湯と水（中の分子は計算）
    if s1 > 0.01:
        for cx, x0, col, lab, tc in ((250, 7.5, HOTC, '熱いお湯', ORANGE), (830, 22.5, COLDC, '冷たい水', BLUE)):
            cup(c, cx, 1130, s1, col)
            mx, my, mr = cx, 760, 180
            magnifier(c, mx, my, mr, (cx, 1050), s1)
            lens_begin(c, mx, my, mr, s1)
            p, i, v, _, _ = SIM['main'][kf('main', t, 0)]
            balls(c, p, (mx - mr, my - mr, mx + mr, my + mr), x0 - mr / 26, 15 - mr / 26, 26, s1, r=0.42, cols=speed_col(v, VMAX))
            lens_end(c, mx, my, mr, s1)
            labels.append((lab, 40, tc, cx, 1310, s1))
        arrow(c, 430, 1130, 650, 1130, s1 * A(t, 0, 0.5, 1.0), (1, 1, 1), 6, 22)
        labels.append(('混ぜると？', 40, WHITE, 540, 1075, s1 * A(t, 0, 0.5, 1.0)))
        labels.append(('色：分子の速さ（青＝遅い　赤＝速い）', 30, WHITE, 540, 565, s1 * ease(prog(t, 0.8, 1.3))))
    # 2) 仕切りあり → 外す
    if s2 > 0.01:
        sc = 22; box = (210, 620, 210 + LX * sc, 620 + LY * sc)
        k = kf('main', t, T0)
        wall_a = 1 - ease(prog(k, NW - 6, NW))
        box_sim(c, 'main', k, box, sc, s2, wall=False)
        if wall_a > 0.01:
            x = box[0] + 15 * sc
            c.set_source_rgba(0.92, 0.94, 0.98, s2 * wall_a); c.set_line_width(8); c.move_to(x, box[1]); c.line_to(x, box[3]); c.stroke()
        labels += [('色：分子の速さ（青＝遅い　赤＝速い）', 32, WHITE, 540, 580, s2),
                   ('お湯', 38, ORANGE, box[0] + 7.5 * sc, box[3] + 32, s2), ('水', 38, BLUE, box[0] + 22.5 * sc, box[3] + 32, s2),
                   ('白い線：熱を通さない仕切り（計算の決まり）', 28, GRAY, 540, 1358, s2 * wall_a)]
    # 3) ぶつかる瞬間（ゆっくり再生）
    if s3 > 0.01:
        mx, my, mr = 540, 880, 300
        span = (L[4][0] - 0.9) - L[3][0]
        f = int(CF - 40 + 80 * clamp((t - L[3][0] + 0.3) / span, 0, 1))
        p, i, v, _, _ = RAW[f]
        lens_begin(c, mx, my, mr, s3)
        zs = 60; sx0, sy0 = CEN[0] - mr / zs, CEN[1] - mr / zs
        bx = (mx - mr, my - mr, mx + mr, my + mr)
        balls(c, p, bx, sx0, sy0, zs, s3 * 0.55, r=0.42, cols=speed_col(v, VMAX))
        for ii, col in ((CH, HOTC), (CC, COLDC)):
            tr = np.array([pos_of(ff, ii) for ff in range(max(CF - 40, f - 30), f + 1)])
            trail(c, tr, bx, sx0, sy0, zs, s3 * 0.8, col=col, w=4, dot=False)
            m = i == ii
            balls(c, p[m], bx, sx0, sy0, zs, s3, r=0.42, cols=speed_col(v[m], VMAX))
            X, Y = to_screen(p[m], bx, sx0, sy0, zs)
            c.set_source_rgba(*col, s3); c.set_line_width(5); c.arc(X[0], Y[0], 0.75 * zs, 0, 2 * math.pi); c.stroke()
        lens_end(c, mx, my, mr, s3)
        eh, ec = e_of(f, CH), e_of(f, CC)
        hbar(c, labels, 150, 1240, 560, eh, 2.6, HOTC, s3, f'{eh:.2f}', ORANGE)
        hbar(c, labels, 150, 1300, 560, ec, 2.6, COLDC, s3, f'{ec:.2f}', BLUE)
        labels += [('ぶつかる所を拡大（ゆっくり再生）', 32, WHITE, 540, 548, s3),
                   ('オレンジの輪：お湯だった分子　青の輪：水だった分子', 28, WHITE, 540, 1200, s3),
                   ('棒：それぞれの動きの激しさ（½mv²、計算値）', 26, GRAY, 540, 1345, s3)]
    # 3b) 全体で少しずつ受け渡される（色が混ざっていく）
    if s3b > 0.01:
        sc = 22; box = (210, 620, 210 + LX * sc, 620 + LY * sc)
        k = kf('main', t, L[4][0] - 0.4, NW + 40)
        box_sim(c, 'main', k, box, sc, s3b)
        labels += [('色：分子の速さ（青＝遅い　赤＝速い）', 32, WHITE, 540, 580, s3b),
                   ('あちこちで、ぶつかるたびに受け渡される', 30, YELLOW, 540, 1345, s3b)]
    # 4) お湯だった分子と水だった分子の平均
    if s4 > 0.01:
        sc = 13; box = (345, 575, 345 + LX * sc, 575 + LY * sc)
        kk = kf('main', t, L[5][0] - 0.4, NW + 80, 2.2)
        box_sim(c, 'main', kk, box, sc, s4, by_origin=True)
        gx0, gy0, gx1, gy1 = 130, 1040, 960, 1310
        n0, n1 = 0, len(GH) - 1
        def P(j, val): return gx0 + (gx1 - gx0) * (j - n0) / (n1 - n0), gy1 - (gy1 - gy0) * (val - 0.4) / 1.2
        c.set_source_rgba(1, 1, 1, s4 * 0.5); c.set_line_width(2); c.move_to(gx0, gy1); c.line_to(gx1, gy1); c.move_to(gx0, gy0); c.line_to(gx0, gy1); c.stroke()
        xw = P(NW, 0)[0]
        c.set_source_rgba(1, 1, 1, s4 * 0.35); c.set_dash([8, 8]); c.move_to(xw, gy0); c.line_to(xw, gy1); c.stroke(); c.set_dash([])
        for G, col in ((GHs, HOTC), (GCs, COLDC)):
            c.set_source_rgba(*col, s4); c.set_line_width(5)
            c.move_to(*P(0, G[0]))
            for j in range(1, kk + 1): c.line_to(*P(j, G[j]))
            c.stroke()
            c.arc(*P(kk, G[kk]), 9, 0, 2 * math.pi); c.fill()
        labels += [('オレンジ＝お湯だった分子　青＝水だった分子', 30, WHITE, 540, 548, s4),
                   ('動きの激しさの平均（計算値・約1.5秒ごとにならした値）', 28, WHITE, 540, 1010, s4),
                   ('仕切りを外す', 24, GRAY, xw + 80, gy0 + 20, s4),
                   ('はじめの揺れ：お湯側が広がろうとして押し合うため（計算に出る動き）', 24, GRAY, 540, gy1 + 50, s4),
                   ('時間 →', 24, GRAY, gx1 - 50, gy1 + 20, s4)]
        if A(t, 6, 0.4) > 0.01:
            labels.append((f'同じ平均 {FIN["main"]:.2f} に', 34, YELLOW, gx1 - 150, P(n1, FIN['main'])[1] - 40, s4 * A(t, 6, 0.4)))
    # 5) 合計は変わらない：同じ量と、お湯が少ないとき
    if s5 > 0.01:
        rows = [('main', 760, '同じ量', A(t, 7, 0.4)), ('less', 1060, 'お湯が 1/3', A(t, 8, 0.4))]
        for key, y, name, ra in rows:
            a = s5 * ra
            if a < 0.01:
                continue
            t0 = L[7][0] - 0.4 if key == 'main' else L[8][0] - 0.4
            k = kf(key, t, t0, len(SIM[key]) - 1 - int((L[REC][0] - t0) * FPS))
            box_sim(c, key, k, (60, y - 110, 280, y + 110), 220 / 30, a, by_origin=True)
            hbar(c, labels, 340, y - 70, 470, START[key][0], 1.7, HOTC, a, f'お湯 {START[key][0]:.2f}', ORANGE)
            hbar(c, labels, 340, y - 10, 470, START[key][1], 1.7, COLDC, a, f'水 {START[key][1]:.2f}', BLUE)
            fin = FIN[key]
            hbar(c, labels, 340, y + 50, 470, fin, 1.7, (0.95, 0.95, 0.95), a, f'混ぜた後 {fin:.2f}', YELLOW)
            ref = REF[key]
            xr = 340 + 470 * ref / 1.7
            c.set_source_rgba(1.0, 0.81, 0.29, a); c.set_line_width(4); c.move_to(xr, y + 26); c.line_to(xr, y + 74); c.stroke()
            labels.append((name, 34, WHITE, 170, y - 145, a))
            labels.append((f'黄色の線：量で重みをつけた平均 {ref:.2f}', 24, GRAY, 575, y + 98, a))
        labels.append(('例：80℃の湯100g＋20℃の水100g → 約50℃（熱が外へ逃げないとき）', 28, WHITE, 540, 1310, s5 * A(t, 7, 0.4, 1.5)))
        labels.append(('数値：動きの激しさの平均（計算値）', 28, GRAY, 540, 1250, s5))
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('お湯＋水 → なぜ、ぬるい？', 66, WHITE), None),
        (1, 0, JT([('jp', 'お湯：速い', ORANGE), ('jp', '　水：遅い', BLUE)], 66), None),
        (2, 0, jp_img('仕切りを外すと？', 70, WHITE), None),
        (3, 0, jp_img('ぶつかると、速さが変わる', 64, YELLOW), None),
        (4, 0, jp_img('少しずつ、受け渡される', 66, WHITE), None),
        (5, 0, jp_img('2つの平均が近づく', 68, WHITE), None),
        (6, 0, jp_img('同じ平均＝同じ温度', 70, YELLOW), None),
        (7, 0, jp_img('合計は変わらない', 70, WHITE), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    kind_badge(img, 'sim', max(s1, s2, s3, s3b, s4, s5) * (1 - rec))
    txt(img, '分子の大きさ・数・速さは模式。温度差は見やすく大きくしています（計算の温度で2倍）', 24, GRAY, 540, 1400, max(s2, s3, s3b, s4, s5) * (1 - rec), JPR)
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('速い分子と遅い分子がぶつかり合う', 46, WHITE)),
                               (1.4, jp_img('動きの激しさが少しずつ受け渡される', 46, YELLOW)),
                               (2.6, jp_img('平均がそろう＝同じ温度（合計は変わらない）', 44, ORANGE))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
