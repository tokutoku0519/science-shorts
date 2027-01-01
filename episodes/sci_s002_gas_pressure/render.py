"""SCI-S002 空気が押す力の正体（分子シミュレーション型）

分子の位置・速さ・壁への衝突はすべて md2e.c（gas モード：反発だけの粒子の2次元分子動力学）で計算したもの。
  main.bin : 60×80 の箱に90個、温度 1（この単位系）。粒の直径1に対して箱が大きい＝うすい気体
             （画面では粒を実際の2倍の大きさで描いている）
  cold.bin / half.bin : 同じ90個を、同じ温度で、幅60と幅30の箱に入れたもの（ボイルの法則）
  cold2.bin / hot.bin : 温度 1 と 2。押す力（右の壁が受けた力積）は約2倍、ぶつかる回数は約1.4倍になる
  piston.bin : piston.c。動く仕切り（質量20）の左に60個（風船の中）、右に60個（外の空気）。
             左右とも温度1で落ち着かせ、フレーム510から左だけ温度2にする（右は温度1のまま）。再生はフレーム300から、温めた後は1.5倍の早送り。
             押す力の棒：温める前は、はじめからの平均（ばらつきをならすため）、温めた後は直近3秒の平均（どちらも計算値）。
             仕切りは内と外の押す力（力積）の差で動き、広がって内側がまばらになると、また力がつり合う。
             ゴムの縮もうとする力は入れていない（仕切りの揺れを止める弱い摩擦だけ）。
  ※回数はばらつくので、画面に出る区間で平均に近い値になる乱数の種を選んだ
    （多数回の平均：半分の広さで約2.2倍、温度2倍で押す力 約2倍）
画面の「ぶつかった回数」「押す力」は、この計算の値をそのまま数えている。
実際の数値：常温の空気の分子の速さ 約500 m/s（二乗平均速さ。OpenStax Chemistry 2e 9.5）。
          1気圧 ≒ 1cm四方に約1kgのおもり（JAXA）。
"""
import os, sys; sys.path.insert(0, '/home/claude/sci-shorts-tools/slib'); sys.path.insert(0, '/home/claude/sci-shorts-tools/sim')
from simdraw import *
from lines import LINES
from peek2 import load2, load_piston

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = {k: load2(os.path.join(HERE, 'sim', k + '.bin')) for k in ('main', 'cold', 'half', 'cold2', 'hot')}
PIS = load_piston(os.path.join(HERE, 'sim', 'piston.bin'))
PNL = 60                         # id < 60 が中（左）の分子
HEAT = 510                       # この番のフレームから中だけ温度2倍（sims.sh と同じ値）
P0 = 300                         # 区切り9の少し前に、このフレームから再生する
_il = np.array([f[6] for f in PIS]); _ir = np.array([f[7] for f in PIS])

META = dict(
    id='SCI-S002', format='C', title='空気が押す力の正体 圧力＝分子のぶつかり #shorts',
    summary='空気は目に見えない分子が飛び回り、壁にぶつかっては押している。それが圧力（気圧）の正体です。'
            '同じ数の分子を半分の広さに入れると、ぶつかる回数が約2倍になり圧力も約2倍（ボイルの法則）。'
            '温めると分子が速くなり、ぶつかる回数も1回の強さも増えて、押す力が強くなります。'
            '風船は外の空気にも押されていて、ふだんは内と外の押す力がつり合っています。中だけ温めると内側が押し勝って広がり、中の分子がまばらになると、またつり合って止まります。'
            '常温の空気の分子の速さは秒速約500m、地上の気圧は1cm四方に約1kgのおもりをのせたほどの大きさです。',
    visual_note='分子の動きは2次元の分子動力学シミュレーションで計算したものです。分子の大きさ・数・速さ・間隔はイメージで、'
                '実際の空気では分子どうしはもっと離れています。画面の回数・押す力は計算した値です。ペットボトル・おもり・風船は模式図です。動く仕切りの計算では、ゴムの縮もうとする力を入れていません。',
    sources=['OpenStax, Chemistry 2e, 9.5 The Kinetic-Molecular Theory（気体の分子の速さ・圧力の分子論） https://openstax.org/books/chemistry-2e/pages/9-5-the-kinetic-molecular-theory',
             'OpenStax, College Physics 2e, 13.4 Kinetic Theory（分子の衝突が圧力を生む） https://openstax.org/books/college-physics-2e/pages/13-4-kinetic-theory-atomic-and-molecular-explanation-of-pressure-and-temperature',
             'JAXA 宇宙教育センター（大気圧は1cm四方に約1kgのおもり） https://edu.jaxa.jp/contents/soratobi/assets/ST062%20hosoku.pdf',
             '気象庁 はれるんライブラリー（気圧はあらゆる方向から押している） https://www.jma.go.jp/jma/kids/kids/faq/b1_17.html'],
    materials=['分子の動き：Claude作成の2次元分子動力学シミュレーション（md2e.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#気圧', '#圧力', '#ボイルの法則', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 12


def kf(key, t, t0, start=0):
    fr = SIM[key]
    return min(len(fr) - 1, int(start + max(0.0, t - t0) * FPS))


def hits_between(key, a, b):
    fr = SIM[key]; return sum(len(fr[j][3]) for j in range(a, b + 1))


def imp_between(key, a, b):
    fr = SIM[key]; return sum(fr[j][4] for j in range(a, b + 1))


def gasbox(c, key, k, box, sc, a, Lx, Ly, col=None, flash=True, vmax=None, ring_id=None, tr=None):
    """箱の中の分子と、右の壁へのぶつかり（黄色く光る）。"""
    pos, ids, v, _, _ = SIM[key][k]
    panel(c, box, a)
    if tr is not None and len(tr) > 1:
        trail(c, tr, box, 0, 0, sc, a * 0.9)
    cols = speed_col(v, vmax) if vmax else None
    balls(c, pos, box, 0, 0, sc, a, col=col or (0.55, 0.80, 1.0), r=1.0, cols=cols)
    if ring_id is not None:
        X, Y = to_screen(pos[ids == ring_id], box, 0, 0, sc)
        if len(X):
            c.set_source_rgba(1.0, 0.81, 0.29, a); c.set_line_width(4); c.arc(X[0], Y[0], 1.9 * sc, 0, 2 * math.pi); c.stroke()
    c.restore()
    x1 = box[0] + Lx * sc
    c.set_source_rgba(0.95, 0.61, 0.29, a); c.set_line_width(7); c.move_to(x1, box[1] + 6); c.line_to(x1, box[3] - 6); c.stroke()
    if flash:
        for back in range(0, 9):
            j = k - back
            if j < 0: break
            f = SIM[key][j]
            for hid in f[3]:
                y = box[3] - f[0][ids == hid][0][1] * sc if np.any(ids == hid) else None
                if y is None: continue
                g = (1 - back / 9)
                c.set_source_rgba(1.0, 0.85, 0.3, a * g); c.arc(x1, y, 10 + 22 * (back / 9), 0, 2 * math.pi); c.set_line_width(4); c.stroke()
    frame_line(c, box, a * 0.6, w=2)


def bottle(c, cx, cy, a, squeeze=0.0):
    w, h = 170, 360
    c.set_source_rgba(0.75, 0.88, 1.0, a * 0.25)
    x0, y0 = cx - w / 2, cy - h / 2 + 70
    rrect(c, (x0 + squeeze * 20, y0, x0 + w - squeeze * 20, y0 + h - 70), 40); c.fill_preserve()
    c.set_source_rgba(0.85, 0.92, 1.0, a); c.set_line_width(5); c.stroke()
    c.rectangle(cx - 40, y0 - 70, 80, 70); c.set_source_rgba(0.85, 0.92, 1.0, a * 0.8); c.stroke()
    c.set_source_rgba(0.95, 0.61, 0.29, a); c.rectangle(cx - 46, y0 - 100, 92, 34); c.fill()


def weight_diagram(c, a, t):
    """1cm四方の板と、その上の約1kgのおもり（模式）。"""
    cx, cy = 540, 1000
    c.set_source_rgba(0.36, 0.72, 1.0, a); c.rectangle(cx - 120, cy + 80, 240, 30); c.fill()
    s = ease(prog(t, L[4][0] + 0.3, L[4][0] + 1.2))
    yy = cy - 260 + 230 * s
    c.set_source_rgba(0.62, 0.66, 0.74, a)
    c.move_to(cx - 110, yy + 150); c.line_to(cx + 110, yy + 150); c.line_to(cx + 80, yy); c.line_to(cx - 80, yy); c.close_path(); c.fill()
    c.set_source_rgba(0.62, 0.66, 0.74, a); c.set_line_width(12); c.arc(cx, yy - 24, 40, math.pi, 2 * math.pi); c.stroke()
    return yy


def balloon(c, cx, cy, r, a, col):
    c.set_source_rgba(*col, a * 0.35); c.arc(cx, cy, r, 0, 2 * math.pi); c.fill_preserve()
    c.set_source_rgba(*col, a); c.set_line_width(5); c.stroke()
    c.move_to(cx, cy + r); c.line_to(cx - 14, cy + r + 24); c.line_to(cx + 14, cy + r + 24); c.close_path(); c.fill()
    c.set_line_width(3); c.move_to(cx, cy + r + 24); c.curve_to(cx - 20, cy + r + 80, cx + 20, cy + r + 120, cx, cy + r + 170); c.stroke()


# 区切り2で追いかける分子：区切り2の少し後に右の壁にぶつかるもの
K2 = int((L[2][0] - L[1][0]) * FPS) + 60
def _pick():
    fr = SIM['main']
    for j in range(K2 + 20, K2 + 90):
        for hid in fr[j][3]:
            return int(hid), j
    return 0, K2
RID, RHIT = _pick()


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    s1 = 1 - ease(prog(t, L[1][0] - 0.84, L[1][0] - 0.4))
    s2 = win(t, 1, 4); s3 = win(t, 4, 5); s4 = win(t, 5, 7); s5 = win(t, 7, 8); s6 = win(t, 8, 9); s7 = win(t, 9, REC)
    labels = []
    # 1) 冒頭：ペットボトルの中の空気を拡大
    if s1 > 0.01:
        bottle(c, 270, 950, s1)
        mx, my, mr = 740, 930, 250
        magnifier(c, mx, my, mr, (330, 950), s1)
        lens_begin(c, mx, my, mr, s1)
        k = kf('main', t, 0, 0)
        pos = SIM['main'][k][0]
        balls(c, pos, (mx - mr, my - mr, mx + mr, my + mr), 6, 6, 9, s1, r=1.0)
        lens_end(c, mx, my, mr, s1)
        labels.append(('中の空気を拡大', 34, WHITE, mx, my + mr + 40, s1 * ease(prog(t, 0.6, 1.2))))
    # 2) 分子が飛び回り、右の壁にぶつかる
    if s2 > 0.01:
        sc = 8.5; box = (285, 590, 285 + 60 * sc, 590 + 80 * sc)
        k = kf('main', t, L[1][0], 0)
        ra = A(t, 2, 0.4) * (1 - A(t, 3, 0.5))
        tr = track(SIM['main'], RID, max(0, k - 45), k) if ra > 0.01 else None
        gasbox(c, 'main', k, box, sc, s2, 60, 80, ring_id=RID if ra > 0.5 else None, tr=tr if ra > 0.01 else None)
        k0 = int((L[3][0] - L[1][0]) * FPS)
        n = hits_between('main', k0, k) if k >= k0 else 0
        labels += [('空気の分子（大きさ・数は模式）', 32, BLUE, 540, 562, s2 * A(t, 1, 0.4, 0.5)),
                   ('黄色：右の壁にぶつかった分子', 32, YELLOW, 540, 1320, s2 * A(t, 2, 0.4) * (1 - A(t, 3, 0.4)))]
        if A(t, 3, 0.4) > 0.01:
            labels.append((f'右の壁にぶつかった回数：{n}', 40, YELLOW, 540, 1320, s2 * A(t, 3, 0.4)))
    # 3) 気圧の大きさ：1cm四方に約1kg
    if s3 > 0.01:
        weight_diagram(c, s3, t)
        rng = np.random.default_rng(3)
        for kk in range(14):                              # まわりから押す分子（模式）
            ang = rng.random() * 2 * math.pi; ph = (t * 0.8 + rng.random()) % 1.0
            rr = 330 - 160 * ph; px, py = 540 + rr * math.cos(ang), 980 + rr * math.sin(ang) * 0.9
            c.set_source_rgba(0.55, 0.80, 1.0, s3 * (1 - ph) * 0.8); c.arc(px, py, 9, 0, 2 * math.pi); c.fill()
        labels += [('約1kg', 56, WHITE, 540, 840, s3 * A(t, 4, 0.4, 1.0)),
                   ('1cm四方', 40, BLUE, 540, 1145, s3 * A(t, 4, 0.4, 0.6)),
                   ('地上の気圧＝1cm四方に約1kgのおもり', 40, YELLOW, 540, 1250, s3 * A(t, 4, 0.4, 1.6)),
                   ('四方八方から押しているので、ふだんはつり合っている', 30, GRAY, 540, 1310, s3 * A(t, 4, 0.4, 2.6))]
    # 4) 半分の広さ → ぶつかる回数 約2倍
    if s4 > 0.01:
        sc = 7.5
        bf = (90, 640, 90 + 60 * sc, 640 + 80 * sc); bh = (700, 640, 700 + 30 * sc, 640 + 80 * sc)
        kc = kf('cold', t, L[5][0], 0); kh = kf('half', t, L[5][0], 0)
        gasbox(c, 'cold', kc, bf, sc, s4, 60, 80)
        gasbox(c, 'half', kh, bh, sc, s4, 30, 80)
        k0 = int((L[6][0] - L[5][0]) * FPS) - 15
        ca = A(t, 6, 0.4, -0.5) * s4
        nf = hits_between('cold', k0, kc) if kc >= k0 else 0
        nh = hits_between('half', k0, kh) if kh >= k0 else 0
        labels += [('もとの広さ・90個', 34, WHITE, (bf[0] + bf[2]) / 2, 600, s4), ('半分の広さ・90個', 34, WHITE, (bh[0] + bh[2]) / 2, 600, s4),
                   (f'ぶつかった回数 {nf}', 36, YELLOW, (bf[0] + bf[2]) / 2, 1285, ca), (f'{nh}', 36, YELLOW, (bh[0] + bh[2]) / 2, 1285, ca)]
    # 5) 温める：速くなる → 回数も強さも増える
    if s5 > 0.01:
        sc = 7.5
        bc = (70, 640, 70 + 60 * sc, 640 + 80 * sc); bw = (560, 640, 560 + 60 * sc, 640 + 80 * sc)
        k1 = kf('cold2', t, L[7][0], 400); k2 = kf('hot', t, L[7][0], 0)
        gasbox(c, 'cold2', k1, bc, sc, s5, 60, 80, vmax=3.2)
        gasbox(c, 'hot', k2, bw, sc, s5, 60, 80, vmax=3.2)
        k0 = int(0.6 * FPS)
        ca = A(t, 7, 0.4, 1.0) * s5
        n1 = hits_between('cold2', 400 + k0, k1) if k1 >= 400 + k0 else 0
        n2 = hits_between('hot', k0, k2) if k2 >= k0 else 0
        i1 = imp_between('cold2', 400 + k0, k1) if k1 >= 400 + k0 else 0
        i2 = imp_between('hot', k0, k2) if k2 >= k0 else 0
        top = max(1.0, i2, i1)
        for (bx, ii) in ((bc, i1), (bw, i2)):            # 押す力（右の壁が受けた力積）の合計を棒で
            w_ = (bx[2] - bx[0] - 40) * ii / max(top, 1e-6)
            c.set_source_rgba(0.95, 0.61, 0.29, ca); c.rectangle(bx[0] + 20, 1320, w_, 22); c.fill()
        labels += [('ふつう', 38, BLUE, (bc[0] + bc[2]) / 2, 600, s5), ('温めた（温度2倍）', 38, ORANGE, (bw[0] + bw[2]) / 2, 600, s5),
                   (f'ぶつかった回数 {n1}', 32, YELLOW, (bc[0] + bc[2]) / 2, 1280, ca), (f'ぶつかった回数 {n2}', 32, YELLOW, (bw[0] + bw[2]) / 2, 1280, ca),
                   ('オレンジの棒：壁を押した力の合計（計算値）', 28, ORANGE, 540, 1372, ca)]
    # 6) 風船は外からも押されている（模式）
    if s6 > 0.01:
        cx, cy, r0 = 540, 890, 190
        balloon(c, cx, cy, r0, s6, (0.95, 0.45, 0.35))
        rng = np.random.default_rng(8)
        for kk in range(12):
            ang = kk / 12 * 2 * math.pi + 0.2
            ca_, sa_ = math.cos(ang), math.sin(ang)
            arrow(c, cx + (r0 - 90) * ca_, cy + (r0 - 90) * sa_, cx + (r0 - 18) * ca_, cy + (r0 - 18) * sa_, s6 * A(t, 8, 0.4, 0.2), (1.0, 0.62, 0.3), 5, 16)
            arrow(c, cx + (r0 + 95) * ca_, cy + (r0 + 95) * sa_, cx + (r0 + 20) * ca_, cy + (r0 + 20) * sa_, s6 * A(t, 8, 0.4, 1.4), (0.45, 0.75, 1.0), 5, 16)
        labels += [('中の空気が押す', 36, ORANGE, cx, cy - 10, s6 * A(t, 8, 0.4, 0.2)),
                   ('外の空気も押している', 40, BLUE, cx, 600, s6 * A(t, 8, 0.4, 1.4)),
                   ('風船の大きさは、内と外の押し合いで決まる', 34, YELLOW, cx, 1345, s6 * A(t, 8, 0.4, 3.0))]
    # 7) 動く仕切りで、内と外の押し合いを計算する
    if s7 > 0.01:
        sc = 11.0; box = (100, 620, 100 + 80 * sc, 620 + 60 * sc)
        tp = max(0.0, t - (L[9][0] - 0.4)); th = (HEAT - P0) / FPS       # 温めるまでは等速、温めた後は1.5倍の早送り
        k = min(len(PIS) - 1, P0 + int(tp * FPS if tp < th else (HEAT - P0) + (tp - th) * FPS * 1.5))
        pos, ids, v, xw, *_ = PIS[k]
        panel(c, box, s7)
        hx = box[0] + xw * sc
        warm = clamp((k - HEAT) / 30, 0, 1)
        c.set_source_rgba(0.95, 0.45, 0.30, s7 * 0.16 * warm); c.rectangle(box[0], box[1], hx - box[0], box[3] - box[1]); c.fill()
        inside = ids < PNL
        cols = [((1.0, 0.62, 0.30) if q else (0.55, 0.80, 1.0)) for q in inside]
        balls(c, pos, box, 0, 0, sc, s7, r=0.9, cols=cols)
        c.restore()
        c.set_source_rgba(0.93, 0.93, 0.96, s7); c.rectangle(hx - 6, box[1] + 4, 12, box[3] - box[1] - 8); c.fill()
        frame_line(c, box, s7 * 0.6, w=2)
        j0 = 0 if k < HEAT else max(HEAT, k - 90)      # 温める前：はじめからの平均　温めた後：直近3秒
        fl = _il[j0:k + 1].sum() / max(1, (k + 1 - j0)) * 30; fr_ = _ir[j0:k + 1].sum() / max(1, (k + 1 - j0)) * 30
        top = 75.0
        for yy, val, col in ((1312, fl, (1.0, 0.62, 0.30)), (1352, fr_, (0.45, 0.75, 1.0))):
            c.set_source_rgba(1, 1, 1, s7 * 0.25); c.rectangle(330, yy, 650, 24); c.fill()
            c.set_source_rgba(*col, s7); c.rectangle(330, yy, 650 * clamp(val / top, 0, 1), 24); c.fill()
        labels += [('中（風船の中）', 34, ORANGE, 100 + (xw / 2) * sc, 590, s7), ('外の空気', 34, BLUE, 100 + (xw + (80 - xw) / 2) * sc, 590, s7),
                   ('内から押す力', 28, ORANGE, 215, 1324, s7), ('外から押す力', 28, BLUE, 215, 1364, s7),
                   ('白い板：動く仕切り（ゴムのかわり）', 28, WHITE, 540, 1290, s7 * (1 - A(t, 10, 0.4))),
                   ('中だけ温度2倍（外はそのまま）・1.5倍の早送り', 30, ORANGE, 540, 1290, s7 * A(t, 10, 0.4) * (1 - A(t, 11, 0.4))),
                   ('同じ数の分子が広い場所に → まばら（1.5倍の早送り）', 30, YELLOW, 540, 1290, s7 * A(t, 11, 0.4))]
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('空気は、ものを押している', 64, WHITE), None),
        (1, 0, jp_img('空気＝飛び回る分子', 66, WHITE), None),
        (2, 0, jp_img('ぶつかるたびに、壁を押す', 64, YELLOW), None),
        (3, 0, jp_img('数が多い → 大きな力', 66, WHITE), None),
        (4, 0, JT([('jp', '気圧', YELLOW), ('jp', '＝1cm四方に約1kg', WHITE)], 62), None),
        (5, 0, jp_img('半分の広さに閉じこめると？', 62, WHITE), None),
        (6, 0, JT([('jp', '回数 約2倍 → 圧力 約2倍', YELLOW)], 62), None),
        (7, 0, jp_img('温めると？', 70, ORANGE), None),
        (8, 0, jp_img('外からも押されているのに？', 62, BLUE), None),
        (9, 0, JT([('jp', '内', ORANGE), ('jp', '＝', WHITE), ('jp', '外', BLUE), ('jp', ' → 止まる', WHITE)], 66), None),
        (10, 0, JT([('jp', '内', ORANGE), ('jp', '＞', WHITE), ('jp', '外', BLUE), ('jp', ' → 広がる', WHITE)], 66), None),
        (11, 0, JT([('jp', 'まばらになり', WHITE), ('jp', '内＝外', YELLOW)], 66), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    kind_badge(img, 'schematic', max(s1 * 0, s3, s6) * (1 - rec))
    kind_badge(img, 'sim', max(s1, s2, s4, s5, s7) * (1 - rec))
    simnote = max(s2, s4, s5, s7) * (1 - rec)
    txt(img, '分子の大きさ・数・間隔は模式（実際の空気では分子どうしはもっと離れています）', 23, GRAY, 540, 1400, simnote, JPR)
    txt(img, '秒速 約500m（常温の空気）', 34, WHITE, 540, 1365, s2 * A(t, 1, 0.4, 1.2) * (1 - A(t, 2, 0.3)))
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('圧力＝分子が壁にぶつかって押す力', 46, WHITE)),
                               (1.4, jp_img('せまい（数が多い）→ 回数が増える', 46, YELLOW)),
                               (2.6, jp_img('温める（速い）→ 回数も強さも増える', 46, ORANGE)),
                               (3.8, jp_img('内と外の押す力の差で、ものは動く', 46, BLUE))], y0=680, dy=160)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
