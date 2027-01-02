"""SCI-S009 結晶はなぜ表面からとける？融点と過熱（分子シミュレーション型・大学院）

分子の位置・速さ・エネルギーはすべて melt3s.c で計算したもの（3次元のレナード＝ジョーンズ分子、面心立方格子 6×6×6 個の単位胞＝864個）。
  slab.bin : 表面あり。左右・前後はつながった境界、上下は真空（上と下に (100) 面の表面がある板）。横の箱の長さは 6×1.61（融点近くの格子の一辺）。
  bulk.bin : 表面なし。上下・左右・前後すべてつながった境界。圧力がほぼ0になるよう箱の大きさをゆっくり変える（とけて体積が増えても押し合わない）。
  どちらも温度0.2で落ち着かせたあと、同じ速さで熱を加え続ける（毎ステップ全体の運動エネルギーを同じ量ずつ増やす＝均等に温める）。200ステップごとに1400フレーム。
  bulk_2.bin・bulk_3.bin : 表面なしを乱数の種だけ変えて計算したもの（過熱の温度のばらつきを調べるため。画面には出さない）。
温度（この単位系）＝ 運動エネルギーの平均 × 2/3。グラフは前後10フレームでならした値。
「並んでいる分子」＝ 近く（1.40以内）の分子の向きのそろい方 q6 を、まわりと平均した値（Lechner–Dellago）が 0.35 より大きいもの（SCI-S007 と同じ）。
確認した値：
  まわりの分子の数（低温）：中 12個、表面（いちばん外の層）8個。
  ふれ幅（約5の時間の間の位置のばらつき、重心の動きを除く）：温度0.39で 表面 0.19、中 0.13（約1.5倍）。温度0.28で 0.13 と 0.09。
  表面あり：温度0.50ごろから表面の並びがくずれ始め、とけた層が内側へ広がる。並んだ分子が 90%→10% の間の温度の平均＝この計算の融点（T_M、画面に表示）。
  表面なし：T_M を越えても並んだまま、温度約0.78まで上がってから一気にくずれ、温度が約0.61へ下がる（画面の値は計算から）。
  種を変えた3回の、くずれる直前の最高温度は render の BULK_PEAKS（画面の注に平均を出す）。
実際の数値：鉛の (110) 面は、融点より約40 K低い温度から表面がとけ始める（Frenken & van der Veen, PRL 54, 134 (1985) の要旨）。
           鉛の融点 600.7 K（Pluis ほか, PRL 59, 2678 (1987) 図2）＝ 約327.5℃。
"""
import os, sys, glob; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib'))
from simdraw import *
from lines import LINES
from scipy.spatial import cKDTree
from scipy.special import sph_harm_y

HERE = os.path.dirname(os.path.abspath(__file__))
KIND['sim3'] = ('分子シミュレーション（3次元の計算・手前の層）', ORANGE)


def load(p):
    """melt3s.c の出力。各フレーム：(pos[n,3], speed[n], 運動エネルギーの合計, 位置のエネルギーの合計, 加えた熱の合計, Lx, Ly, Lz)"""
    b = open(p, 'rb').read(); o = 0; fr = []
    while o + 4 <= len(b):
        n = int(np.frombuffer(b, np.int32, 1, o)[0])
        if o + 4 + n * 16 + 24 > len(b):
            break
        o += 4; a = np.frombuffer(b, np.float32, n * 4, o).reshape(n, 4); o += n * 16
        e = np.frombuffer(b, np.float32, 6, o).tolist(); o += 24
        fr.append((a[:, :3].copy(), a[:, 3].copy(), *e))
    return fr


def order(p, L, pery):
    q = p.copy(); q[:, 0] %= L[0]; q[:, 2] %= L[2]
    if pery:
        q[:, 1] %= L[1]; bs = [L[0], L[1], L[2]]
    else:
        q[:, 1] = np.clip(q[:, 1], 0, 999); bs = [L[0], 1000.0, L[2]]
    tr = cKDTree(q, boxsize=bs); pr = tr.query_pairs(1.40, output_type='ndarray')
    d = q[pr[:, 1]] - q[pr[:, 0]]
    for k in (0, 1, 2):
        if k == 1 and not pery:
            continue
        d[:, k] -= bs[k] * np.round(d[:, k] / bs[k])
    r = np.linalg.norm(d, axis=1); th = np.arccos(np.clip(d[:, 1] / r, -1, 1)); ph = np.arctan2(d[:, 2], d[:, 0]); n = len(q)
    Y = np.array([sph_harm_y(6, m, th, ph) for m in range(-6, 7)]).T
    Yr = np.array([sph_harm_y(6, m, np.pi - th, ph + np.pi) for m in range(-6, 7)]).T
    qlm = np.zeros((n, 13), complex); cnt = np.zeros(n)
    np.add.at(qlm, pr[:, 0], Y); np.add.at(qlm, pr[:, 1], Yr); np.add.at(cnt, pr[:, 0], 1); np.add.at(cnt, pr[:, 1], 1)
    qlm /= np.maximum(cnt, 1)[:, None]; qb = qlm.copy(); c2 = np.ones(n)
    np.add.at(qb, pr[:, 0], qlm[pr[:, 1]]); np.add.at(qb, pr[:, 1], qlm[pr[:, 0]]); np.add.at(c2, pr[:, 0], 1); np.add.at(c2, pr[:, 1], 1)
    qb /= c2[:, None]
    return np.sqrt(4 * np.pi / 13 * (np.abs(qb) ** 2).sum(1)) > 0.35


def orders(fr, pery, cache):
    if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(cache.replace('_order', '').replace('.npy.bin', '.bin')):
        o = np.load(open(cache, 'rb'))
        if len(o) == len(fr):
            return o
    o = np.array([order(f[0], f[5:8], pery) for f in fr])
    np.save(open(cache, 'wb'), o)
    return o


SL = load(os.path.join(HERE, 'sim', 'slab.bin'))
BK = load(os.path.join(HERE, 'sim', 'bulk.bin'))
NF = min(len(SL), len(BK))
SL, BK = SL[:NF], BK[:NF]
N = len(SL[0][0])
OSL = orders(SL, 0, os.path.join(HERE, 'sim', 'slab_order.npy.bin'))
OBK = orders(BK, 1, os.path.join(HERE, 'sim', 'bulk_order.npy.bin'))


def _sm(x, w=10):
    c = np.concatenate([[0], np.cumsum(x)])
    return np.array([(c[min(len(x), k + w + 1)] - c[max(0, k - w)]) / (min(len(x), k + w + 1) - max(0, k - w)) for k in range(len(x))])


Q = np.array([f[4] for f in SL]) / N
TSL = _sm(np.array([f[2] for f in SL]) / N * 2 / 3)
TBK = _sm(np.array([f[2] for f in BK]) / N * 2 / 3)
CSL = _sm(OSL.mean(1).astype(float), 5)
CBK = _sm(OBK.mean(1).astype(float), 5)
K_SL0 = int(np.argmax(CSL < 0.97))                  # 表面の並びがくずれ始める
K_SL1, K_SL2 = int(np.argmax(CSL < 0.9)), int(np.argmax(CSL < 0.1))
T_M = float(TSL[K_SL1:K_SL2].mean())               # この計算の融点（表面からとけていく間の温度）
K_BK1 = int(np.argmax(CBK < 0.9))                  # 表面なしがくずれ始める
_dT = TBK[40:] - TBK[:-40]
K_DROP = int(np.argmin(_dT)) + 40                   # 温度がいちばん急に下がる所（一気にくずれる）
K_BPEAK = max(0, K_DROP - 80) + int(np.argmax(TBK[max(0, K_DROP - 80):K_DROP]))
T_BPEAK = float(TBK[K_BPEAK])                      # くずれる直前の最高温度
K_BK2 = int(np.argmax(CBK < 0.1))
T_BAFTER = float(TBK[K_BK2:K_BK2 + 60].mean())


def _peaks():
    out = []
    for f in sorted(glob.glob(os.path.join(HERE, 'sim', 'bulk*.bin'))):
        if 'order' in f:
            continue
        fr = load(f)
        t = _sm(np.array([x[2] for x in fr]) / N * 2 / 3)
        pe = _sm(np.array([x[3] for x in fr]) / N)
        # くずれる瞬間：位置のエネルギーが急に上がり、温度が急に下がる所。その直前の最高温度
        dT = t[40:] - t[:-40]
        if dT.min() > -0.06:
            continue
        k = int(np.argmin(dT)) + 40
        out.append(float(t[max(0, k - 80):k].max()))
    return out


BULK_PEAKS = _peaks()


def com_y(fr, k):
    return float(np.median(fr[k][0][:, 1]))


CY = _sm(np.array([com_y(SL, k) for k in range(NF)]), 15)

META = dict(
    id='SCI-S009', format='C', title='結晶はなぜ表面からとける？ 融点と過熱を分子の計算で見る #shorts',
    summary='結晶をとかすと、ふつうは表面からとけ始めます。中の分子はまわりを12個の分子に囲まれ、四方から引かれてその場にとどまりますが、'
            '表面の分子は引き合う相手が少なく（この計算の並びでは8個）、外へふらつきやすい（ふれ幅は中の約1.5倍）。温めると表面から並びがくずれ、とけた層が内側へ広がります。'
            '一方、上下も左右もつながった箱で計算した「表面のない結晶」は、融点を越えても並んだまま温度が上がり続けます。これを過熱といいます。'
            'やがてあちこちで一気にくずれ、とけるのに熱を使うので温度が下がります。表面は、とけ始めのきっかけ（種）になっているのです。'
            '実際の鉛の(110)面でも、融点（約327℃）より約40℃低い温度から表面がとけ始めることが測定されています。',
    visual_note='分子の動きは3次元の分子動力学シミュレーション（レナード＝ジョーンズ分子、864個）で計算し、手前の層だけを表示しています。'
                '分子の大きさ・数・温度の値はイメージで、実際の鉛などの原子とは違います。温度の値は計算の中の値です（実際の℃ではありません）。'
                '計算では熱を全体に均等に加えています。表面のない結晶は、上下左右前後がつながった箱（周期境界）で表しています（大きな結晶の内部の模式）。'
                '過熱の大きさは温める速さや大きさで変わります。最後の鉛の図は模式図です。面の向きによっては、融点の近くまで表面がとけない面もあります。',
    sources=['J. W. M. Frenken, J. F. van der Veen, "Observation of Surface Melting", Physical Review Letters 54, 134 (1985)（鉛の(110)面は融点より約40 K低い温度から表面がとけ始める） https://doi.org/10.1103/PhysRevLett.54.134',
             'B. Pluis, A. W. Denier van der Gon, J. W. M. Frenken, J. F. van der Veen, "Crystal-Face Dependence of Surface Melting", Physical Review Letters 59, 2678 (1987)（表面の乱れた層の厚さは融点に近づくと増える・鉛の融点600.7 K） https://core.ac.uk/download/388705904.pdf',
             'D. Alfè, C. Cazorla, M. J. Gillan, "The kinetics of homogeneous melting beyond the limit of superheating", arXiv:1104.2147 (2011)（とけるのはふつう表面から始まる・過熱は表面のない固体でしか起こりにくい） https://arxiv.org/abs/1104.2147',
             'F. D. Di Tolla, F. Ercolessi, E. Tosatti, "Maximum Overheating and Partial Wetting of Nonmelting Solid Surfaces", arXiv:cond-mat/9412097（表面の融解がとけ始めの種になる・とけにくい面は過熱されうる） https://arxiv.org/abs/cond-mat/9412097'],
    materials=['分子の動き：Claude作成の3次元分子動力学シミュレーション（melt3s.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#物理', '#物性', '#融解', '#過熱', '#分子', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 9

# 画面の時刻 → 計算のフレーム（表面あり・なしで同じ番号＝同じだけ熱を加えた所）。区切りごとに速さを変える（戻さない）
K_A = 330
_TK = [(0.2, 0), (L[3][0] - 0.4, K_A), (L[5][0] - 0.4, K_A), (L[6][0] - 0.3, K_SL2 + 20), (L[8][0] - 0.9, NF - 1)]


def kt(t):
    if t <= _TK[0][0]:
        return 0
    for (t0, k0), (t1, k1) in zip(_TK, _TK[1:]):
        if t <= t1:
            return int(k0 + (k1 - k0) * (t - t0) / (t1 - t0)) if t1 > t0 else k1
    return NF - 1


ORDC = (0.72, 0.89, 1.0); DISC = (1.0, 0.56, 0.30)
SC = 32
BOX_SL = (90, 615, 90 + 9.66 * SC, 1095)
BOX_BK = (600, 615, 990, 1095)


def layer(fr, ordr, k, zc, lz):
    p = fr[k][0]
    dz = (p[:, 2] - zc + lz / 2) % lz - lz / 2
    w = np.clip(1 - (np.abs(dz) - 0.55) / 0.45, 0, 1)
    idx = np.nonzero(w > 0.02)[0]
    return idx[np.argsort(w[idx])], w


def draw_slab(c, k, a, box=BOX_SL, sc=SC, hl=None):
    p = SL[k][0]; o = OSL[k]; Lx, Lz = SL[k][5], SL[k][7]
    idx, w = layer(SL, OSL, k, Lz / 4 + 0.4, Lz)
    cy = CY[k]; ymid = (box[1] + box[3]) / 2
    panel(c, box, a)
    X = box[0] + (p[idx, 0] % Lx) * sc; Y = ymid - (p[idx, 1] - cy) * sc
    for j, i in enumerate(idx):
        col = ORDC if o[i] else DISC
        c.set_source_rgba(col[0], col[1], col[2], a * (0.25 + 0.75 * w[i])); c.arc(X[j], Y[j], 0.40 * sc, 0, 2 * math.pi); c.fill()
    c.restore(); frame_line(c, box, a * 0.5, w=2)
    return X, Y, idx


def draw_bulk(c, k, a, box=BOX_BK, sc=SC):
    p = BK[k][0]; o = OBK[k]; Lx, Ly, Lz = BK[k][5], BK[k][6], BK[k][7]
    idx, w = layer(BK, OBK, k, Lz / 4 + 0.4, Lz)
    cx, cy = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
    panel(c, box, a)
    x = p[idx, 0] % Lx; y = p[idx, 1] % Ly
    for gx in (-1, 0, 1):
        for gy in (-1, 0, 1):
            ga = 1.0 if gx == 0 and gy == 0 else 0.28
            X = cx + (x + gx * Lx - Lx / 2) * sc; Y = cy - (y + gy * Ly - Ly / 2) * sc
            for j, i in enumerate(idx):
                if X[j] < box[0] - sc or X[j] > box[2] + sc or Y[j] < box[1] - sc or Y[j] > box[3] + sc:
                    continue
                col = ORDC if o[i] else DISC
                c.set_source_rgba(col[0], col[1], col[2], a * ga * (0.25 + 0.75 * w[i])); c.arc(X[j], Y[j], 0.40 * sc, 0, 2 * math.pi); c.fill()
    # 箱のふち（ここでつながっている）
    c.set_source_rgba(1, 1, 1, a * 0.7); c.set_line_width(2); c.set_dash([8, 6])
    c.rectangle(cx - Lx / 2 * sc, cy - Ly / 2 * sc, Lx * sc, Ly * sc); c.stroke(); c.set_dash([])
    c.restore(); frame_line(c, box, a * 0.5, w=2)


def graph(c, labels, box, k, a, show_bk=True):
    x0, y0, x1, y1 = box
    QM, TM0, TM1 = Q[-1], 0.15, 0.85

    def P(q, T): return x0 + (x1 - x0) * q / QM, y1 - (y1 - y0) * (T - TM0) / (TM1 - TM0)
    c.set_source_rgba(1, 1, 1, a * 0.5); c.set_line_width(2); c.move_to(x0, y0); c.line_to(x0, y1); c.line_to(x1, y1); c.stroke()
    ym = P(0, T_M)[1]
    c.set_source_rgba(1.0, 0.81, 0.29, a * 0.6); c.set_dash([8, 8]); c.move_to(x0, ym); c.line_to(x1, ym); c.stroke(); c.set_dash([])
    labels.append((f'融点 {T_M:.2f}', 24, YELLOW, x0 + 60, ym - 18, a))
    for T, col, on in ((TSL, (0.55, 0.85, 1.0), True), (TBK, (1.0, 0.45, 0.40), show_bk)):
        if not on:
            continue
        c.set_source_rgba(*col, a); c.set_line_width(4)
        c.move_to(*P(Q[0], T[0]))
        for j in range(2, k + 1, 2): c.line_to(*P(Q[j], T[j]))
        c.stroke(); c.arc(*P(Q[k], T[k]), 8, 0, 2 * math.pi); c.fill()
    labels += [('温度（計算）', 24, WHITE, x0 + 60, y0 - 20, a), ('加えた熱 →', 24, WHITE, x1 - 60, y1 + 22, a),
               ('水色の線：表面あり', 24, BLUE, x0 + 170, y1 + 22, a), ('赤の線：表面なし', 24, (255, 120, 110), x0 + 420, y1 + 22, a * (1 if show_bk else 0))]


def neighbors_slab(k, i):
    p = SL[k][0]; Lx, Lz = SL[k][5], SL[k][7]
    d = p - p[i]; d[:, 0] -= Lx * np.round(d[:, 0] / Lx); d[:, 2] -= Lz * np.round(d[:, 2] / Lz)
    r = np.linalg.norm(d, axis=1)
    return np.nonzero((r < 1.40) & (r > 0))[0], d


# 場面3：中の分子と表面の分子を1つずつ選ぶ（フレーム0、手前の層の、真ん中あたり）
def _pick():
    p = SL[0][0]; Lz = SL[0][7]; y = p[:, 1]
    dz = (p[:, 2] - Lz / 4 - 0.4 + Lz / 2) % Lz - Lz / 2
    front = np.abs(dz) < 0.3
    xm = np.abs(p[:, 0] - 4.8) < 1.2
    top = y.max()
    s = np.nonzero(front & xm & (y > top - 0.3))[0]
    mid = np.nonzero(front & xm & (np.abs(y - (top - 2.4)) < 0.3))[0]
    return int(s[0]), int(mid[0])


I_SURF, I_MID = _pick()
NB_SURF = len(neighbors_slab(0, I_SURF)[0]); NB_MID = len(neighbors_slab(0, I_MID)[0])


def _amp(k0, n=6):
    """重心の動きを除いた、n フレームの間の位置のばらつき（ふれ幅）。表面（いちばん外の層）と中（中心から3層以内）の平均。"""
    P = np.array([f[0] for f in SL[k0:k0 + n]]); Lx, Lz = SL[0][5], SL[0][7]
    P = P - P.mean(1, keepdims=True)
    d = P - P[0]; d[:, :, 0] -= Lx * np.round(d[:, :, 0] / Lx); d[:, :, 2] -= Lz * np.round(d[:, :, 2] / Lz)
    rms = np.sqrt(((d - d.mean(0)) ** 2).sum(2).mean(0))
    y0 = SL[k0][0][:, 1] - SL[k0][0][:, 1].mean(); lay = np.round(y0 / 0.805).astype(int)
    return float(rms[(lay == lay.max()) | (lay == lay.min())].mean()), float(rms[np.abs(lay) <= 3].mean())


K_AMP = 250
_am = np.array([_amp(K_AMP + j) for j in range(0, 30, 6)])
AMP_S, AMP_M = _am.mean(0)
T_AMP = float(TSL[K_AMP:K_AMP + 30].mean())


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    sP = max(win(t, 0, 3), win(t, 5, 8))
    sZ = win(t, 3, 5); sE = win(t, 8, REC)
    labels = []
    k = kt(t)
    if sP > 0.01:
        draw_slab(c, k, sP)
        draw_bulk(c, k, sP)
        labels += [('表面あり（上下は真空）', 32, BLUE, (BOX_SL[0] + BOX_SL[2]) / 2, BOX_SL[1] - 22, sP),
                   ('表面なし（つながった箱）', 32, (255, 120, 110), (BOX_BK[0] + BOX_BK[2]) / 2, BOX_BK[1] - 22, sP),
                   ('水色：並んでいる分子　オレンジ：並びがくずれた分子', 28, WHITE, 540, 548, sP)]
        ga = sP * A(t, 2, 0.5, 1.0)
        if t < L[3][0]:
            labels.append(('点線の箱のふちで、反対側とつながっている（うすい分子＝となりの箱の続き）', 24, GRAY, 540, 1130, ga))
        if t >= L[5][0] - 0.5:
            graph(c, labels, (110, 1190, 990, 1320), k, sP, show_bk=True)
        if t >= L[6][0] - 0.3 and k >= K_BK2:
            labels.append((f'一気にくずれ、温度が {T_BPEAK:.2f} → {T_BAFTER:.2f} に', 28, YELLOW, 540, 1130, sP * ease(clamp((k - K_BK2) / 25))))
        elif t >= L[6][0] - 0.3 and k > K_SL2:
            labels.append(('表面なし：融点を越えても並んだまま（過熱）', 28, YELLOW, 540, 1130, sP))
        elif t >= L[5][0] - 0.5 and k > K_SL0:
            labels.append(('表面から並びがくずれ、内側へ広がる', 28, YELLOW, 540, 1130, sP))
    if sZ > 0.01:
        # 表面近くを拡大。中の分子と表面の分子、それぞれのまわりの分子（3次元で近いもの）に線を引く
        zb = (90, 630, 990, 1140); zs = 62
        kk = kt(t)
        p = SL[0][0]; Lx = SL[0][5]
        cxw, cyw = (p[I_MID, 0] + p[I_SURF, 0]) / 2, (p[I_SURF, 1] + p[I_MID, 1]) / 2
        panel(c, zb, sZ)
        idx, w = layer(SL, OSL, 0, SL[0][7] / 4 + 0.4, SL[0][7])
        mx, my = (zb[0] + zb[2]) / 2, (zb[1] + zb[3]) / 2
        def S(q): return mx + (q[0] - cxw) * zs, my - (q[1] - cyw) * zs
        show_amp = t >= L[4][0] + 2.3
        # ふれ幅の場面では、動く様子（K_AMP から）を見せる
        fk = K_AMP + int(clamp((t - L[4][0] - 2.3) * FPS * 0.5, 0, 29)) if show_amp else 0
        pp = SL[fk][0] - (np.median(SL[fk][0], 0) - np.median(SL[0][0], 0))
        for j, i in enumerate(idx):
            X, Y = S(pp[i])
            c.set_source_rgba(ORDC[0], ORDC[1], ORDC[2], sZ * (0.18 + 0.5 * w[i])); c.arc(X, Y, 0.40 * zs, 0, 2 * math.pi); c.fill()
        for ii, col, na in ((I_MID, (0.55, 0.85, 1.0), A(t, 3, 0.5, 0.6)), (I_SURF, (1.0, 0.81, 0.29), A(t, 4, 0.5, -0.2))):
            nb, d = neighbors_slab(0, ii)
            if not show_amp:
                X0, Y0 = S(p[ii])
                for jn in nb:
                    X1, Y1 = X0 + d[jn, 0] * zs, Y0 - d[jn, 1] * zs
                    c.set_source_rgba(*col, sZ * na * 0.9); c.set_line_width(4); c.move_to(X0, Y0); c.line_to(X1, Y1); c.stroke()
                    c.arc(X1, Y1, 7, 0, 2 * math.pi); c.fill()
            tr = [S(SL[f][0][ii] - (np.median(SL[f][0], 0) - np.median(SL[0][0], 0))) for f in range(K_AMP, fk + 1)] if show_amp else []
            if len(tr) > 1:
                c.set_source_rgba(*col, sZ * 0.9); c.set_line_width(3); c.move_to(*tr[0])
                for q in tr[1:]: c.line_to(*q)
                c.stroke()
            X0, Y0 = S(pp[ii])
            c.set_source_rgba(*col, sZ); c.arc(X0, Y0, 0.40 * zs, 0, 2 * math.pi); c.fill()
        c.restore(); frame_line(c, zb, sZ * 0.5, w=2)
        Xs, Ys = S(p[I_SURF]); Xm, Ym = S(p[I_MID])
        if not show_amp:
            labels += [(f'中の分子（青）：まわりに {NB_MID}個', 34, BLUE, 540, 1185, sZ * A(t, 3, 0.5, 0.6)),
                       (f'表面の分子（黄）：{NB_SURF}個', 34, YELLOW, 540, 1240, sZ * A(t, 4, 0.5, -0.2))]
        else:
            ba = sZ * A(t, 4, 0.5, 2.5)
            for j, (name, val, col, tc) in enumerate((('表面', AMP_S, (1.0, 0.81, 0.29), YELLOW), ('中', AMP_M, (0.55, 0.85, 1.0), BLUE))):
                y = 1215 + j * 55
                c.set_source_rgba(*col, ba); rrect(c, (220, y - 18, 220 + 560 * val / 0.25, y + 18), 14); c.fill()
                labels += [(name, 30, tc, 160, y, ba), (f'{val:.2f}', 30, tc, 880, y, ba)]
            labels.append((f'ふれ幅（計算・温度{T_AMP:.2f}）：表面は中の約{AMP_S / AMP_M:.1f}倍', 26, WHITE, 540, 1330, ba))
        labels += [('表面の近くを拡大（3次元の計算・手前の層）', 30, WHITE, 540, 565, sZ),
                   ('線：3次元で、となり合う分子（奥と手前の分子も含む）', 24, GRAY, 540, 1300, sZ * (0 if show_amp else 1)),
                   ('線：分子の通り道（ゆっくり再生）', 24, GRAY, 540, 1170, sZ * (1 if show_amp else 0))]
    if sE > 0.01:
        # 実際の鉛：表面のとけた層（模式図）と温度
        T = 560 + 40.5 * ease(prog(t, L[8][0], L[8][0] + 4.2))
        bx0, bx1, by0, by1 = 200, 880, 830, 1070
        th = 6 + 110 * clamp((T - 560.7) / 40) ** 3
        c.set_source_rgba(0.65, 0.68, 0.75, sE); c.rectangle(bx0, by0, bx1 - bx0, by1 - by0); c.fill()
        c.set_source_rgba(*DISC, sE * 0.85); c.rectangle(bx0, by0 - th, bx1 - bx0, th); c.fill()
        labels += [('鉛の結晶（110面）', 32, WHITE, 540, by1 - 40, sE), ('とけた層', 30, ORANGE, bx1 + 80, by0 - th / 2, sE * clamp((T - 562) / 6)),
                   (f'{min(T - 273.15, 327.0):.0f}℃', 64, YELLOW, 540, 640, sE),
                   ('融点 約327℃（600.7 K）。その約40℃下から表面がとけ始める', 28, WHITE, 540, 1130, sE),
                   ('層の厚さは、融点に近づくほど増える（模式図）', 26, GRAY, 540, 1180, sE),
                   ('面の向きによっては、融点近くまで表面がとけない面もある', 26, GRAY, 540, 1225, sE),
                   ('測定：Frenken と van der Veen（1985）', 24, GRAY, 540, 1290, sE)]
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('結晶は、なぜ表面からとける？', 62, WHITE), None),
        (1, 0, JT([('jp', '表面あり', BLUE), ('jp', '　と　', WHITE), ('jp', '表面なし', (255, 120, 110))], 66), None),
        (3, 0, jp_img('中：まわりを12個に囲まれる', 62, WHITE), None),
        (4, 0, jp_img('表面：相手が少なく、ふらつく', 60, YELLOW), None),
        (5, 0, jp_img('表面から、くずれていく', 66, WHITE), None),
        (6, 0, jp_img('表面なし：融点を越えても並ぶ＝過熱', 54, YELLOW), None),
        (7, 0, jp_img('一気にくずれ、温度が下がる', 62, WHITE), None),
        (8, 0, jp_img('実際の鉛：融点の約40℃下から', 60, YELLOW), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    kind_badge(img, 'sim3', max(sP, sZ) * (1 - rec))
    kind_badge(img, 'schematic', sE * (1 - rec))
    note = '分子の大きさ・数は模式。温度は計算の中の値（実際の℃ではない）。過熱の大きさは温める速さでも変わる'
    if BULK_PEAKS:
        note = f'分子の大きさ・数は模式。温度は計算の値。表面なしがくずれる直前の温度は{len(BULK_PEAKS)}回の計算で平均{np.mean(BULK_PEAKS):.2f}'
    txt(img, note, 24, GRAY, 540, 1405, max(sP, sZ) * (1 - rec), JPR)
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('表面の分子は引き合う相手が少なく、ふらつく', 44, WHITE)),
                               (1.4, jp_img('だから表面から並びがくずれ、とけ始める', 44, YELLOW)),
                               (2.6, jp_img('表面がないと、融点を越えても並ぶ（過熱）', 44, ORANGE))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
