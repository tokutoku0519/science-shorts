"""SCI-S004 汗をかくと涼しくなるのはなぜ？（分子シミュレーション型）

分子の位置・速さはすべて md2e.c で計算したもの（2次元のレナード＝ジョーンズ液体、30×20 の箱に240個、弱い重力つき）。
  open.bin   : evap モード。温度 0.5 で落ち着かせたあとは、外から温めも冷やしもしない。上の端に届いた分子は外へ出たとみなして消す
  closed.bin : 同じ始まり方で、上の端で跳ね返す（ふたをした）もの
温度は「液体の中の分子（近くに3個以上の分子がいるもの）の、運動エネルギーの平均」を2秒分ならした値を、はじめを100として表示。
open では約900フレームで約80まで下がり、closed では100前後のまま（計算値）。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sim'))
from simdraw import *
from lines import LINES
from peek2 import load2
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = {k: load2(os.path.join(HERE, 'sim', k + '.bin')) for k in ('open', 'closed')}
LX, LY = 30, 20

LIQ, TREL, VANISH = {}, {}, {}
for key, fr in SIM.items():
    liq, T = [], []
    for p, i, v, h, imp in fr:
        tr = cKDTree(p); nb = np.array([len(q) - 1 for q in tr.query_ball_point(p, 1.5)]); m = nb >= 3
        liq.append(m); T.append((v[m] ** 2).mean() / 2)
    T = np.array(T); Ts = np.array([T[max(0, k - 30):k + 31].mean() for k in range(len(T))])
    LIQ[key] = liq; TREL[key] = Ts / Ts[:31].mean() * 100
    last = {}
    for k, f in enumerate(fr):
        for ii in f[1].tolist(): last[ii] = k
    VANISH[key] = {ii: k for ii, k in last.items() if k < len(fr) - 1}

META = dict(
    id='SCI-S004', format='C', title='汗をかくと涼しくなるのはなぜ？ 気化熱の正体 #shorts',
    summary='水の分子はみんな同じ速さではなく、速いものも遅いものも混ざっています。その動きの激しさの平均が温度です。'
            '水面から外へ飛び出せる（蒸発できる）のは、引き合う力をふり切れる特に速い分子だけ。速い分子が抜けると、残った分子の平均が下がり、温度が下がります。'
            'ふたをして飛び出せなくすると温度はほとんど下がりません。汗も同じで、蒸発するときに肌から熱を持ち去るので体が冷えます（気化熱）。',
    visual_note='分子の動きは2次元の分子動力学シミュレーションで計算したものです。分子の大きさ・数・速さ・向き、温度との対応はイメージで、'
                '実際の水分子とは違います。温度の値は計算の中の値を、はじめを100として表したもので、実際の℃ではありません。腕と汗は模式図です。',
    sources=['OpenStax, Chemistry 2e, 10.3 Phase Transitions（十分なエネルギーを持つ分子だけが引き合う力をふり切って蒸発する・汗の蒸発で体が冷える） https://openstax.org/books/chemistry-2e/pages/10-3-phase-transitions',
             'OpenStax, College Physics 2e, 13.4 Kinetic Theory（温度＝分子の運動エネルギーの平均） https://openstax.org/books/college-physics-2e/pages/13-4-kinetic-theory-atomic-and-molecular-explanation-of-pressure-and-temperature',
             '環境省 熱中症環境保健マニュアル（汗が蒸発する際の気化熱によって皮膚から冷やされる） https://www.env.go.jp/chemi/heat_stroke/manual/003-2.pdf'],
    materials=['分子の動き：Claude作成の2次元分子動力学シミュレーション（md2e.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#気化熱', '#蒸発', '#汗', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 8
VMAX = 2.0


def kf(key, t, t0, start=0, rate=1.0):
    fr = SIM[key]; return min(len(fr) - 1, int(start + max(0.0, t - t0) * FPS * rate))


def liquid_panel(c, key, k, box, sc, a, t, esc=False):
    pos, ids, v, _, _ = SIM[key][k]
    panel(c, box, a)
    ring = None
    if esc:
        ring = np.array([(VANISH[key].get(ii, 10 ** 9) - k) < 36 for ii in ids.tolist()])
        for ii in ids[ring].tolist():
            tr = track(SIM[key], ii, max(0, k - 20), k)
            trail(c, tr, box, 0, 0, sc, a * 0.8, w=3, dot=False)
    water(c, pos, ids, t, box, 0, 0, sc, a, ring=ring, tint=speed_col(v, VMAX))
    c.restore(); frame_line(c, box, a * 0.5, w=2)
    return pos, ids, v


def hist(c, v, box, a, mean_a=0.0):
    x0, y0, x1, y1 = box
    bins = np.linspace(0, 2.6, 27); hcount, _ = np.histogram(v, bins)
    top = max(1, hcount.max())
    bw = (x1 - x0) / (len(bins) - 1)
    cols = speed_col((bins[:-1] + bins[1:]) / 2, VMAX)
    for j, n in enumerate(hcount):
        h = (y1 - y0) * n / top
        c.set_source_rgba(*cols[j], a); c.rectangle(x0 + j * bw + 2, y1 - h, bw - 4, h); c.fill()
    c.set_source_rgba(1, 1, 1, a * 0.6); c.set_line_width(2); c.move_to(x0, y1); c.line_to(x1, y1); c.stroke()
    if mean_a > 0.01:
        mv = math.sqrt((v ** 2).mean())        # 運動エネルギーの平均にあたる速さ
        xm = x0 + (x1 - x0) * mv / 2.6
        c.set_source_rgba(1.0, 0.81, 0.29, a * mean_a); c.set_line_width(4); c.move_to(xm, y0 - 10); c.line_to(xm, y1 + 6); c.stroke()
        return xm
    return None


def thermo(c, img_labels, x, y0, y1, val, a, label='温度'):
    """縦の温度計。val は はじめを100とした値（80〜102を目盛りに）。"""
    c.set_source_rgba(1, 1, 1, a * 0.8); c.set_line_width(4); rrect(c, (x - 22, y0, x + 22, y1), 20); c.stroke()
    u = clamp((val - 75) / 27, 0, 1)
    yy = y1 - 30 - (y1 - y0 - 60) * u
    c.set_source_rgba(0.95, 0.40, 0.35, a); rrect(c, (x - 12, yy, x + 12, y1 - 14), 12); c.fill()
    c.arc(x, y1 + 10, 30, 0, 2 * math.pi); c.fill()
    img_labels.append((f'{val:.0f}', 44, WHITE, x, y0 - 40, a))
    img_labels.append((label, 28, GRAY, x, y1 + 70, a))


def arm(c, a, t, dry=0.0):
    """腕の皮ふと汗のつぶ（模式）。dry=1 で乾いて小さくなる。"""
    c.set_source_rgba(0.93, 0.76, 0.62, a); rrect(c, (60, 1030, 1020, 1200), 70); c.fill()
    rng = np.random.default_rng(4)
    for k in range(9):
        x = 140 + k * 100 + rng.random() * 30; r = (22 + 10 * rng.random()) * (1 - 0.65 * dry)
        c.set_source_rgba(0.70, 0.85, 1.0, a * 0.9); c.arc(x, 1030 - r * 0.4, r, math.pi, 2 * math.pi); c.fill()
        if dry > 0.0:
            for j in range(2):
                ph = (t * 0.6 + k * 0.17 + j * 0.5) % 1.0
                yy = 990 - 240 * ph
                c.set_source_rgba(1.0, 0.55, 0.35, a * (1 - ph) * 0.95); c.set_line_width(6)
                c.move_to(x - 12, yy + 60)
                c.curve_to(x + 22, yy + 40, x - 22, yy + 20, x + 8, yy); c.stroke()
                arrow(c, x + 8, yy + 4, x + 10, yy - 8, a * (1 - ph) * 0.95, (1.0, 0.55, 0.35), 6, 16)


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    s1 = 1 - ease(prog(t, L[1][0] - 0.84, L[1][0] - 0.4))
    s2 = win(t, 1, 3); s3 = win(t, 3, 6); s4 = win(t, 6, 7); s5 = win(t, 7, REC)
    labels = []
    BOX = (60, 640, 60 + LX * 27, 640 + LY * 27)
    # 1) 冒頭：腕の汗を拡大
    if s1 > 0.01:
        arm(c, s1, t)
        mx, my, mr = 700, 720, 200
        magnifier(c, mx, my, mr, (400, 1010), s1)
        lens_begin(c, mx, my, mr, s1)
        k = kf('closed', t, 0, 0)
        p, i, v, _, _ = SIM['closed'][k]
        water(c, p, i, t, (mx - mr, my - mr, mx + mr, my + mr), 8, 3, 26, s1, tint=speed_col(v, VMAX))
        lens_end(c, mx, my, mr, s1)
        labels.append(('汗のつぶを拡大', 34, WHITE, mx, my + mr + 40, s1 * ease(prog(t, 0.8, 1.3))))
    # 2) 速さはばらばら。平均が温度
    if s2 > 0.01:
        k = kf('closed', t, L[1][0], 0)
        pos, ids, v = liquid_panel(c, 'closed', k, BOX, 27, s2, t)
        xm = hist(c, v[LIQ['closed'][k]], (90, 1235, 840, 1345), s2, A(t, 2, 0.4))
        labels += [('色：分子の速さ（青＝遅い　赤＝速い）', 32, WHITE, 465, 600, s2 * A(t, 1, 0.4, 0.4)),
                   ('速さごとの分子の数', 28, GRAY, 465, 1380, s2 * A(t, 1, 0.4, 1.0) * (1 - A(t, 2, 0.4)))]
        if xm is not None:
            labels.append(('黄色の線：平均（＝温度）', 30, YELLOW, 465, 1380, s2 * A(t, 2, 0.4)))
    # 3) 速い分子が飛び出し、残りの平均が下がる
    if s3 > 0.01:
        k = kf('open', t, L[3][0], 0)
        pos, ids, v = liquid_panel(c, 'open', k, BOX, 27, s3, t, esc=True)
        hist(c, v[LIQ['open'][k]], (90, 1235, 840, 1345), s3, 1.0)
        thermo(c, labels, 960, 720, 1150, TREL['open'][k], s3 * A(t, 4, 0.4, -0.6), '残った水の温度')
        labels += [('黄色の輪：これから外へ飛び出す分子', 32, YELLOW, 465, 600, s3),
                   ('上の端まで行った分子は外へ出たとみなす（計算の決まり）', 26, GRAY, 465, 1380, s3 * (1 - A(t, 4, 0.4))),
                   ('温度：はじめを100とした計算値', 26, GRAY, 465, 1380, s3 * A(t, 4, 0.4))]
    # 4) ふたをすると下がらない
    if s4 > 0.01:
        sc = 14.5
        bo = (60, 760, 60 + LX * sc, 760 + LY * sc); bc = (585, 760, 585 + LX * sc, 760 + LY * sc)
        ko = kf('open', t, L[6][0] - 0.4, 0, 3.0); kc = kf('closed', t, L[6][0] - 0.4, 0, 3.0)
        liquid_panel(c, 'open', ko, bo, sc, s4, t)
        liquid_panel(c, 'closed', kc, bc, sc, s4, t)
        c.set_source_rgba(0.9, 0.92, 0.96, s4); c.set_line_width(8); c.move_to(bc[0] - 6, bc[1] - 4); c.line_to(bc[2] + 6, bc[1] - 4); c.stroke()
        for (b, key, kk) in ((bo, 'open', ko), (bc, 'closed', kc)):
            val = TREL[key][kk]
            u = clamp((val - 75) / 27, 0, 1)
            c.set_source_rgba(1, 1, 1, s4 * 0.4); rrect(c, (b[0], 1110, b[2], 1140), 14); c.stroke()
            c.set_source_rgba(0.95, 0.40, 0.35, s4); rrect(c, (b[0], 1110, b[0] + (b[2] - b[0]) * u, 1140), 14); c.fill()
            labels.append((f'温度 {val:.0f}', 40, WHITE, (b[0] + b[2]) / 2, 1190, s4))
        labels += [('ふたなし（飛び出せる）', 34, YELLOW, (bo[0] + bo[2]) / 2, 715, s4), ('ふたあり', 34, BLUE, (bc[0] + bc[2]) / 2, 715, s4),
                   ('同じところから3倍の早送り（計算値）', 28, GRAY, 540, 1250, s4)]
    # 5) 汗が乾くとき、肌から熱を持ち去る（模式）
    if s5 > 0.01:
        d = 0.02 + 0.98 * ease(prog(t, L[7][0], L[7][1]))
        arm(c, s5, t, dry=d)
        labels += [('蒸発する水分子が、熱を持ち去る', 38, ORANGE, 540, 760, s5 * A(t, 7, 0.4, 0.8)),
                   ('肌', 34, (120, 80, 60), 540, 1250, s5)]
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('汗が乾くと、なぜ涼しい？', 64, WHITE), None),
        (1, 0, jp_img('分子の速さは、ばらばら', 66, WHITE), None),
        (2, 0, JT([('jp', '平均', YELLOW), ('jp', '＝温度', WHITE)], 70), None),
        (3, 0, jp_img('飛び出せるのは速い分子だけ', 62, YELLOW), None),
        (4, 0, jp_img('残りの平均が下がる', 66, WHITE), None),
        (5, 0, jp_img('蒸発で冷える', 70, YELLOW), None),
        (6, 0, jp_img('ふたをすると？', 70, BLUE), None),
        (7, 0, jp_img('汗も同じ：肌の熱を持ち去る', 62, ORANGE), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    kind_badge(img, 'sim', max(s1, s2, s3, s4) * (1 - rec))
    kind_badge(img, 'schematic', s5 * (1 - rec))
    txt(img, '分子の大きさ・数・速さ・向きは模式（実際の水分子とは違います）', 24, GRAY, 540, 1428, max(s2, s3, s4) * (1 - rec), JPR)
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('分子の速さはばらばら。平均＝温度', 46, WHITE)),
                               (1.4, jp_img('速い分子だけが飛び出す（蒸発）', 46, YELLOW)),
                               (2.6, jp_img('残りの平均が下がる → 冷える（気化熱）', 46, ORANGE))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
