"""SCI-S008 熱平衡：温度計はなぜ水と同じ温度を指す？（分子シミュレーション型）

分子の位置・速さはすべて probe2.c で計算したもの（2次元のレナード＝ジョーンズ分子、30×30 の箱）。
  main.bin : 真ん中の半径6の円に固体（温度計の先の模式、109個。固体どうしは強さ4で強く引き合う）、まわりに液体（お湯の模式、560個）。
             液体を温度1.0、固体を0.5で別々に落ち着かせてから触れさせ（触れさせる間だけ温度を保つ仕組みを使う）、
             そのあとは外から何もしない（エネルギー一定）。10ステップ（時間0.04）ごとに2000フレーム。乱数の種5。
  eq_*.bin : 同じ条件で乱数の種だけ変えた8回（画面には出さない。ばらつきを調べるため）。
「動きの激しさ」＝ 1個の分子の運動エネルギー ½mv²（質量1）。温度（この単位系）＝ その平均。
確認した値（8回の平均±ばらつき）：
  触れた直後  温度計 0.55±0.02、お湯 0.96±0.02
  落ち着いた後（最後の1000フレームの平均） 温度計 0.860±0.019、お湯 0.868±0.020 → 同じ（差はばらつきの範囲）
  差がはじめの1割になるまでのフレーム 343±122（時間 約14±5）。main（種5）は 0.56/0.95 → 0.85/0.86、331フレームで、平均に近い。
  お湯も温度計の分だけ少し冷える（0.96 → 0.87）。
温度差は見やすいように大きくしている（計算の温度で約1.7倍。実際の20℃と60℃の絶対温度の比は約1.14）。
温度計の液の高さ（場面5）は模式図。高さは計算の温度計の分子の平均（約1.3秒ぶんでならした値）に合わせて動かしている。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sim'))
from simdraw import *
from lines import LINES
from peek2 import load2
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = load2(os.path.join(HERE, 'sim', 'main.bin'))
NB = 109
LX = LY = 30
VMAX = 2.0


def _temps(fr):
    tb = np.array([(f[2][f[1] < NB] ** 2 / 2).mean() for f in fr])
    ta = np.array([(f[2][f[1] >= NB] ** 2 / 2).mean() for f in fr])
    return tb, ta


def _smooth(x, w):
    c = np.concatenate([[0], np.cumsum(x)])
    return np.array([(c[min(len(x), k + w + 1)] - c[max(0, k - w)]) / (min(len(x), k + w + 1) - max(0, k - w)) for k in range(len(x))])


TB, TA = _temps(RAW)
# 色分け用：1個1個の分子の動きの激しさ ½mv² を、前後12フレーム（計算の時間 約1）で平均した値（分子の番号は全フレームで同じ並び）
_E = np.array([f[2] ** 2 / 2 for f in RAW])
_C = np.vstack([np.zeros((1, _E.shape[1])), np.cumsum(_E, 0)])
EAV = np.array([(_C[min(len(_E), k + 13)] - _C[max(0, k - 12)]) / (min(len(_E), k + 13) - max(0, k - 12)) for k in range(len(_E))])
E_LO, EMAX = 0.3, 1.2                # 色の範囲：0.3以下＝青、1.2以上＝赤
TBs, TAs = _smooth(TB, 16), _smooth(TA, 16)
START = (TB[:20].mean(), TA[:20].mean())
FIN = (TB[-1000:].mean(), TA[-1000:].mean())
_d = TAs - TBs
K_EQ = int(np.argmax(_d < 0.1 * (START[1] - START[0])))


def _collision():
    """はじめの200フレームで、お湯の分子が温度計の外側の分子にぶつかる場面を探す。
    液体の中の1個の分子の ½mv² はまわりとのぶつかり合いで細かく揺れるので、ぶつかる前（f-20〜f-8）と後（f+8〜f+20）の平均で比べ、
    お湯の分子が遅くなり、温度計の分子が速くなったもののうち、変化のいちばん大きいものを選ぶ。"""
    best = None
    def em(ii, a, b):
        return float(np.mean([RAW[ff][2][RAW[ff][1] == ii][0] ** 2 / 2 for ff in range(a, b + 1)]))
    for f in range(22, 200, 2):
        p, i, v, _, _ = RAW[f]
        tr = cKDTree(p)
        for a, b in tr.query_pairs(1.02):
            if (i[a] < NB) == (i[b] < NB):
                continue
            pb, pw = (a, b) if i[a] < NB else (b, a)
            ib, iw = int(i[pb]), int(i[pw])
            eb0, ew0, eb1, ew1 = em(ib, f - 20, f - 8), em(iw, f - 20, f - 8), em(ib, f + 8, f + 20), em(iw, f + 8, f + 20)
            if ew0 > eb0 and eb1 > eb0 and ew1 < ew0:
                sc = min(eb1 - eb0, ew0 - ew1)
                if best is None or sc > best[0]:
                    best = (sc, f, ib, iw, eb0, ew0, eb1, ew1)
    return best


_c = _collision()
CF, CB, CW = _c[1], _c[2], _c[3]
CEB0, CEW0, CEB1, CEW1 = _c[4:]


def e_of(f, ii):
    q = RAW[f]; return float(q[2][q[1] == ii][0] ** 2 / 2)


def pos_of(f, ii):
    q = RAW[f]; return q[0][q[1] == ii][0]


CEN = (pos_of(CF, CB) + pos_of(CF, CW)) / 2

META = dict(
    id='SCI-S008', format='C', title='温度計はなぜお湯と同じ温度を指す？ 分子で見る熱平衡 #shorts',
    summary='温度計をお湯に入れると、はじめ温度計の先の分子はゆっくり、まわりのお湯の分子は速く動いています。'
            '境目で速いお湯の分子が温度計の分子にぶつかって揺さぶり、その揺れはとなりの分子へ伝わって、温度計の分子がだんだん速くなります。'
            '動きの激しさ（運動エネルギー）の平均を比べると、少しずつ近づき、やがてそろいます。そろうと、受け渡しは行ったり来たりで差し引きゼロになり、これを熱平衡といいます。'
            '温度計が示しているのは、じつは温度計自身の温度です。お湯と熱平衡になって同じ温度になったから、お湯の温度がわかるのです。'
            'そろうまでは目盛りが動き続けるので、止まってから読みます。温度計の分だけ、お湯もほんの少し冷えます。',
    visual_note='分子の動きは2次元の分子動力学シミュレーションで計算したものです。温度計の先はガラスと中の液体でできていますが、計算では「強く引き合う小さな固体」で表しています。'
                '分子の大きさ・数・速さはイメージで、実際の分子とは違います。見やすいように温度差を大きくしています（計算の温度で約1.7倍。実際の20℃と60℃の絶対温度の比は約1.14）。数値は計算の中の値です。'
                '計算では、はじめに温度計とお湯を別々の温度に落ち着かせてから触れさせ、そのあとは外から何もしていません。同じ条件で8回計算すると、落ち着いた後の平均は温度計0.86・お湯0.87で、ばらつきの範囲で同じでした。'
                '実際の温度計は分子の数がけた違いに多いため、そろうまでにもっと長くかかります。コップ・温度計の液の高さは模式図です（液の高さは計算の温度に合わせて動かしています）。',
    sources=['OpenStax, University Physics Volume 2, 1.1 Temperature and Thermal Equilibrium（熱平衡にある2つの物体は同じ温度・熱平衡ではエネルギーをやりとりしない・温度計は自分自身の温度を測る・熱力学第0法則） https://openstax.org/books/university-physics-volume-2/pages/1-1-temperature-and-thermal-equilibrium',
             'OpenStax, College Physics 2e, 13.4 Kinetic Theory（分子の運動エネルギーの平均は絶対温度に関係する） https://openstax.org/books/college-physics-2e/pages/13-4-kinetic-theory-atomic-and-molecular-explanation-of-pressure-and-temperature',
             '東京都 計量検定所 資料「温度計と体温計」（液体温度計は、温まると液体がふくらみ管の上へ押し上げられることで温度を示す） https://www.shouhiseikatu.metro.tokyo.lg.jp/keiryo/koza/documents/ondokei-taionkei.pdf'],
    materials=['分子の動き：Claude作成の2次元分子動力学シミュレーション（probe2.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#熱', '#温度', '#熱平衡', '#分子', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 9
T0 = 0.3                           # 計算のフレーム0（触れた瞬間）を出す時刻。冒頭の拡大鏡から場面2まで続けて再生する
RATE = 0.45                        # 画面1フレームあたりの計算フレーム（ゆっくり再生。1秒で計算の時間0.54）


def kf(t, t0, start=0, rate=RATE):
    return int(clamp(start + max(0.0, t - t0) * FPS * rate, 0, len(RAW) - 1))


K2_END = kf(L[3][0] - 0.4, T0)       # 場面2の最後のフレーム（場面3bはここから続ける）
HOTC = (1.0, 0.62, 0.30); PROBEC = (0.40, 0.66, 1.0)


def box_sim(c, k, box, sc, a, sx0=0, sy0=0, rings=True, by_kind=False, r=0.42):
    p, i, v, _, _ = RAW[k]
    panel(c, box, a)
    pb = i < NB
    cols = [PROBEC if b else HOTC for b in pb] if by_kind else speed_col(EAV[k][i] - E_LO, EMAX - E_LO)
    balls(c, p, box, sx0, sy0, sc, a, r=r, cols=cols)
    if rings:
        X, Y = to_screen(p[pb], box, sx0, sy0, sc)
        c.set_source_rgba(0.85, 0.87, 0.92, a * 0.55); c.set_line_width(max(1.2, sc * 0.06))
        for xx, yy in zip(X, Y):
            c.arc(xx, yy, (r + 0.1) * sc, 0, 2 * math.pi); c.stroke()
    c.restore(); frame_line(c, box, a * 0.5, w=2)


def hbar(c, labels, x0, y, w, val, vmax, col, a, text, tcol=WHITE):
    c.set_source_rgba(1, 1, 1, a * 0.35); c.set_line_width(2); rrect(c, (x0, y - 16, x0 + w, y + 16), 14); c.stroke()
    u = clamp(val / vmax, 0, 1)
    c.set_source_rgba(*col, a); rrect(c, (x0, y - 16, x0 + w * max(u, 0.06), y + 16), 14); c.fill()
    labels.append((text, 30, tcol, x0 + w + 95, y, a))


def cup(c, cx, cy, a):
    c.set_source_rgba(1.0, 0.55, 0.25, a * 0.22); c.rectangle(cx - 150, cy - 110, 300, 250); c.fill()
    c.set_source_rgba(0.9, 0.92, 0.96, a); c.set_line_width(6)
    c.move_to(cx - 165, cy - 190); c.line_to(cx - 150, cy + 140); c.line_to(cx + 150, cy + 140); c.line_to(cx + 165, cy - 190); c.stroke()


def thermo(c, x, ytop, ybot, level, a, bulb_r=24):
    """棒温度計（模式図）。level 0〜1 で液の高さ。"""
    c.set_source_rgba(1, 1, 1, a); c.set_line_width(4); rrect(c, (x - 16, ytop, x + 16, ybot), 16); c.stroke()
    h = (ybot - ytop - 30) * clamp(level)
    c.set_source_rgba(0.95, 0.35, 0.30, a); rrect(c, (x - 7, ybot - 10 - h, x + 7, ybot), 7); c.fill()
    c.arc(x, ybot + bulb_r - 6, bulb_r, 0, 2 * math.pi); c.fill()
    c.set_source_rgba(1, 1, 1, a); c.arc(x, ybot + bulb_r - 6, bulb_r + 3, 0, 2 * math.pi); c.stroke()


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    s1 = 1 - ease(prog(t, L[1][0] - 0.84, L[1][0] - 0.4))
    s2 = win(t, 1, 3); s3 = win(t, 3, 4); s3b = win(t, 4, 5); s4 = win(t, 5, 7); s5 = win(t, 7, REC)
    labels = []
    # 1) 冒頭：お湯に温度計を入れる（模式図）と、温度計の先の拡大（計算）
    if s1 > 0.01:
        cx, cy = 300, 1080
        cup(c, cx, cy, s1)
        u = ease(prog(t, 0.3, 4.5))
        thermo(c, cx, 640, 1110, 0.25 + 0.5 * u, s1)
        labels += [('お湯', 40, ORANGE, cx - 90, cy + 90, s1), ('温度計', 34, WHITE, cx + 80, 640, s1)]
        mx, my, mr = 760, 900, 250
        magnifier(c, mx, my, mr, (cx, 1128), s1)
        lens_begin(c, mx, my, mr, s1)
        zs = 22
        box_sim(c, kf(t, T0), (mx - mr, my - mr, mx + mr, my + mr), zs, s1, 15 - mr / zs, 15 - mr / zs)
        lens_end(c, mx, my, mr, s1)
        labels += [('温度計の先を拡大（計算）', 32, WHITE, mx, my + mr + 40, s1),
                   ('色：1個1個の動きの激しさ（青＝ゆっくり　赤＝激しい）', 30, WHITE, 540, 565, s1 * ease(prog(t, 0.8, 1.3)))]
    # 2) 触れた直後から（ふだんの速さで再生）
    if s2 > 0.01 or s3b > 0.01:
        a = max(s2, s3b)
        sc = 22; box = (210, 620, 210 + LX * sc, 620 + LY * sc)
        k = kf(t, T0) if s2 > 0.01 else kf(t, L[4][0] - 0.4, K2_END)
        box_sim(c, k, box, sc, a)
        labels += [('色：1個1個の動きの激しさ（青＝ゆっくり　赤＝激しい）', 30, WHITE, 540, 580, a),
                   ('白い輪：温度計の先の分子（ゆっくり再生）', 30, WHITE, 540, 1308, a)]
        tb = TBs[k]; ta = TAs[k]
        labels.append((f'平均の激しさ（計算値）　温度計 {tb:.2f}　お湯 {ta:.2f}', 30, YELLOW, 540, 1352, a * A(t, 2, 0.5)))
    # 3) ぶつかる瞬間（ゆっくり再生）
    if s3 > 0.01:
        mx, my, mr = 540, 880, 300
        span = (L[4][0] - 0.9) - L[3][0]
        f = int(CF - 20 + 40 * clamp((t - L[3][0] + 0.3) / span, 0, 1))
        p, i, v, _, _ = RAW[f]
        lens_begin(c, mx, my, mr, s3)
        zs = 55; sx0, sy0 = CEN[0] - mr / zs, CEN[1] - mr / zs
        bx = (mx - mr, my - mr, mx + mr, my + mr)
        box_sim(c, f, bx, zs, s3 * 0.45, sx0, sy0)
        for ii, col in ((CB, PROBEC), (CW, HOTC)):
            tr = np.array([pos_of(ff, ii) for ff in range(max(CF - 20, f - 14), f + 1)])
            trail(c, tr, bx, sx0, sy0, zs, s3 * 0.8, col=col, w=4, dot=False)
            m = i == ii
            balls(c, p[m], bx, sx0, sy0, zs, s3, r=0.42, cols=speed_col(EAV[f][i[m]] - E_LO, EMAX - E_LO))
            X, Y = to_screen(p[m], bx, sx0, sy0, zs)
            c.set_source_rgba(*col, s3); c.set_line_width(5); c.arc(X[0], Y[0], 0.72 * zs, 0, 2 * math.pi); c.stroke()
        lens_end(c, mx, my, mr, s3)
        u = ease(clamp((f - CF + 4) / 8))
        eb, ew = CEB0 + (CEB1 - CEB0) * u, CEW0 + (CEW1 - CEW0) * u
        lab = 'ぶつかる前' if u < 0.5 else 'ぶつかった後'
        hbar(c, labels, 150, 1240, 560, ew, 1.6, HOTC, s3, f'{ew:.2f}', ORANGE)
        hbar(c, labels, 150, 1300, 560, eb, 1.6, PROBEC, s3, f'{eb:.2f}', BLUE)
        labels.append((lab, 30, YELLOW, 880, 1200, s3))
        labels += [('境目のぶつかる所を拡大（ゆっくり再生）', 32, WHITE, 540, 548, s3),
                   ('オレンジの輪：お湯の分子　青の輪：温度計の分子', 28, WHITE, 430, 1200, s3),
                   ('棒：それぞれの動きの激しさ（½mv²の、ぶつかる前後 約0.5の時間の平均・計算値）', 24, GRAY, 540, 1345, s3)]
    # 4) 平均が近づき、そろう
    if s4 > 0.01:
        sc = 13; box = (345, 575, 345 + LX * sc, 575 + LY * sc)
        span = (L[6][0] + 1.5) - (L[5][0] - 0.4)
        kk = int(clamp((t - L[5][0] + 0.4) / span) * (len(RAW) - 1))
        box_sim(c, kk, box, sc, s4, by_kind=True, rings=False)
        gx0, gy0, gx1, gy1 = 130, 1040, 960, 1300
        n1 = len(RAW) - 1
        def P(j, val): return gx0 + (gx1 - gx0) * j / n1, gy1 - (gy1 - gy0) * (val - 0.4) / 0.7
        c.set_source_rgba(1, 1, 1, s4 * 0.5); c.set_line_width(2); c.move_to(gx0, gy0); c.line_to(gx0, gy1); c.line_to(gx1, gy1); c.stroke()
        for G, col in ((TAs, HOTC), (TBs, PROBEC)):
            c.set_source_rgba(*col, s4); c.set_line_width(5)
            c.move_to(*P(0, G[0]))
            for j in range(4, kk + 1, 4): c.line_to(*P(j, G[j]))
            c.stroke()
            c.arc(*P(kk, G[kk]), 9, 0, 2 * math.pi); c.fill()
        labels += [('オレンジ＝お湯の分子　青＝温度計の分子', 30, WHITE, 540, 548, s4),
                   ('動きの激しさの平均（計算値・約1.3秒ごとにならした値）', 28, WHITE, 540, 1005, s4),
                   ('時間 →', 24, GRAY, gx1 - 50, gy1 + 22, s4),
                   (f'お湯 {START[1]:.2f}', 28, ORANGE, gx0 + 80, P(0, START[1])[1] - 28, s4),
                   (f'温度計 {START[0]:.2f}', 28, BLUE, gx0 + 95, P(0, START[0])[1] + 30, s4)]
        ea = s4 * A(t, 6, 0.4)
        if ea > 0.01:
            fm = (FIN[0] + FIN[1]) / 2
            labels += [(f'そろう（約{fm:.2f}）', 32, YELLOW, gx1 - 130, P(n1, fm)[1] - 44, ea),
                       ('そろった後も、1個1個はぶつかり合っている（受け渡しが行ったり来たり）', 24, GRAY, 540, gy1 + 56, ea)]
    # 5) 温度計が示すのは自分の温度（液の高さは計算の温度に合わせた模式図）
    if s5 > 0.01:
        span = (L[8][0] + 2.0) - (L[7][0] - 0.4)
        kk = int(clamp((t - L[7][0] + 0.4) / span) * (K_EQ + 400))
        kk = min(kk, len(RAW) - 1)
        lev = lambda T: (T - 0.4) / 0.7
        cup(c, 300, 1080, s5)
        thermo(c, 300, 620, 1110, lev(TBs[kk]), s5)
        # 目盛り（計算の温度）
        for T in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
            yy = 1100 - (1110 - 620 - 30) * lev(T)
            c.set_source_rgba(1, 1, 1, s5 * 0.6); c.set_line_width(2); c.move_to(320, yy); c.line_to(340, yy); c.stroke()
            labels.append((f'{T:.1f}', 22, GRAY, 365, yy, s5))
        sc = 11; box = (620, 640, 620 + LX * sc, 640 + LY * sc)
        box_sim(c, kk, box, sc, s5, by_kind=True, rings=False)
        labels.append(('分子の計算', 26, GRAY, 785, 615, s5))
        labels += [('温度計の分子の平均', 30, BLUE, 785, 1035, s5), (f'{TBs[kk]:.2f}', 52, BLUE, 785, 1090, s5),
                   ('お湯の分子の平均', 30, ORANGE, 785, 1165, s5), (f'{TAs[kk]:.2f}', 52, ORANGE, 785, 1220, s5),
                   ('液の高さ：温度計の分子の平均に合わせた模式図', 26, GRAY, 540, 1318, s5),
                   ('お湯も、温度計の分だけ少し冷える', 28, WHITE, 540, 1360, s5 * A(t, 8, 0.4, 1.0))]
        if kk >= K_EQ:
            labels.append(('止まった＝そろった', 34, YELLOW, 300, 575, s5 * ease(clamp((kk - K_EQ) / 60))))
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('温度計は、なぜお湯と同じ温度？', 62, WHITE), None),
        (1, 0, JT([('jp', '温度計：遅い', BLUE), ('jp', '　お湯：速い', ORANGE)], 64), None),
        (3, 0, jp_img('ぶつかって、揺さぶる', 68, YELLOW), None),
        (4, 0, jp_img('揺れが伝わり、速くなる', 66, WHITE), None),
        (5, 0, jp_img('2つの平均が近づく', 68, WHITE), None),
        (6, 0, jp_img('そろう＝熱平衡', 72, YELLOW), None),
        (7, 0, jp_img('温度計は「自分の温度」を示す', 60, WHITE), None),
        (8, 0, jp_img('目盛りが止まってから読む', 64, YELLOW), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        if s:
            txt(img, s, size, col, x, y, a)
    kind_badge(img, 'sim', max(s2, s3, s3b, s4) * (1 - rec))
    kind_badge(img, 'schematic', max(s1, s5) * (1 - rec))
    txt(img, '分子の大きさ・数・速さは模式。温度差は見やすく大きくしています（計算の温度で約1.7倍）', 24, GRAY, 540, 1405, max(s2, s3, s3b, s4, s5) * (1 - rec), JPR)
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('境目で分子がぶつかり、激しさが伝わる', 46, WHITE)),
                               (1.4, jp_img('平均がそろう＝熱平衡（差し引きゼロ）', 46, YELLOW)),
                               (2.6, jp_img('温度計は、そろった自分の温度を示す', 46, ORANGE))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
