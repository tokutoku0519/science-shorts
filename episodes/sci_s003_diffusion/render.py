"""SCI-S003 インクはなぜ混ぜなくても広がる？（分子シミュレーション型）

分子の位置はすべて md2e.c（diffuse モード：引き合う粒子でできた2次元の液体。温度を一定に保つ）で計算したもの。
  main.bin        : 30×30 の箱に680個。温度 0.65（この単位系）
  cold.bin/hot.bin: 同じ箱で温度 0.5 と 0.85（冷たい水・温かい水のイメージ）
「インク」は、最初に真ん中の円（半径5）の中にいた分子に色をつけただけで、力のかかり方は水の分子と同じ。
画面の「出た・入った」の数、広がりの円は、この計算から数えたもの。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sim'))
from simdraw import *
from lines import LINES
from peek2 import load2

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = {k: load2(os.path.join(HERE, 'sim', k + '.bin')) for k in ('main', 'cold', 'hot')}
CEN = np.array([15.0, 15.0]); R0 = 5.0
INK = {}
for k, fr in SIM.items():
    p, i = fr[0][0], fr[0][1]
    INK[k] = set(i[np.hypot(*(p - CEN).T) < R0].tolist())

META = dict(
    id='SCI-S003', format='C', title='インクはなぜ混ぜなくても広がる？ 拡散の正体 #shorts',
    summary='水にたらしたインクが、かき混ぜなくても広がるのはなぜか。水の分子もインクの分子も、いつもでたらめに動き回り、'
            'ぶつかっては向きを変えています。インクの多い所からは出ていく分子が入ってくる分子より多いので、全体として広がり、濃さの差がならされます（拡散）。'
            '温かい水ほど分子が速く動くので、早く広がります。実際のコップでは、水の流れ（対流）も混ざるのを手伝っています。',
    visual_note='分子の動きは2次元の分子動力学シミュレーションで計算したものです。分子の大きさ・数・速さ・向き、温度との対応はイメージで、'
                '実際の水やインクの分子とは違います。インクは「最初に真ん中にいた分子」に色をつけたもので、計算上は水の分子と同じ粒です。コップとインクの雲は模式図です。',
    sources=['東京大学 理学部物理学科 研究室紹介ポスター（拡散＝粒子のランダムな運動で全体として広がる現象・元に戻らない） https://event.phys.s.u-tokyo.ac.jp/physlab2022/poster/bp-poster04.pdf',
             'JavaLab, Diffusion of ink in cold and hot water（温かい水ほどインクが速く広がる） https://javalab.org/en/cold_warm_water_en/',
             'SERC Carleton College, Investigating Diffusion of Molecules in Liquid（温度と分子の動きの速さ） https://serc.carleton.edu/sp/mnstep/activities/34936.html'],
    materials=['分子の動き：Claude作成の2次元分子動力学シミュレーション（md2e.c）。既存の画像・映像は不使用。'],
    tags=['#科学', '#理科', '#拡散', '#分子', '#水溶液', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L); win = winf(L)
REC = 8
INK_COL = (0.80, 0.45, 1.0)


def kf(key, t, t0, start=0):
    fr = SIM[key]; return min(len(fr) - 1, int(start + max(0.0, t - t0) * FPS))


def liquid(c, key, k, box, sx0, sy0, sc, a, t, sprites=True):
    pos, ids, v, _, _ = SIM[key][k]
    ink = np.array([i in INK[key] for i in ids.tolist()])
    if sprites:
        water(c, pos[~ink], ids[~ink], t, box, sx0, sy0, sc, a * 0.55)
    else:
        balls(c, pos[~ink], box, sx0, sy0, sc, a * 0.5, col=(0.36, 0.62, 0.95), r=0.42)
    X, Y = balls(c, pos[ink], box, sx0, sy0, sc, a, col=INK_COL, r=0.5)
    return pos, ids, ink


def _inside(key, k):
    p, i = SIM[key][k][0], SIM[key][k][1]
    return {ii for ii, pp in zip(i.tolist(), p) if ii in INK[key] and np.hypot(*(pp - CEN)) < R0}


# 真ん中の円から出たインク・入ったインクを、1秒ごとの様子を比べて数える（細かいゆれを数えすぎないため）
STEP = 30
_ins = [_inside('main', k) for k in range(0, len(SIM['main']), STEP)]
CUM = [(0, 0)]
for a_, b_ in zip(_ins[:-1], _ins[1:]):
    CUM.append((CUM[-1][0] + len(a_ - b_), CUM[-1][1] + len(b_ - a_)))
def flows_at(k):
    j = min(len(CUM) - 1, k // STEP); return CUM[j][0], CUM[j][1], len(_ins[j])


# 区切り2で追う分子：真ん中近くのインク分子のうち、動きがふつうくらいのもの
def _pick():
    fr = SIM['main']; k0 = int((L[2][0] - L[1][0]) * FPS)
    p, i = fr[k0][0], fr[k0][1]
    cand = [ii for ii, pp in zip(i.tolist(), p) if ii in INK['main'] and np.hypot(*(pp - CEN)) < 3]
    best = []
    for ii in cand[:20]:
        tr = track(fr, ii, k0, k0 + 150)
        best.append((np.ptp(tr[:, 0]) + np.ptp(tr[:, 1]), ii))
    best.sort(); return best[len(best) // 2][1]
TID = _pick()


def spread(key, k):
    p, i = SIM[key][k][0], SIM[key][k][1]
    m = np.array([ii in INK[key] for ii in i.tolist()])
    return float(np.sqrt(((p[m] - CEN) ** 2).sum(1).mean()))


def frame(t):
    img = new_frame()
    cv = Cv(); c = cv.c
    rec = A(t, REC)
    s1 = 1 - ease(prog(t, L[1][0] - 0.84, L[1][0] - 0.4))
    s2 = win(t, 1, 6); s4 = win(t, 6, REC)
    labels = []
    hide_note = 0.0
    # 1) 冒頭：コップの水にインクを1滴（模式）
    if s1 > 0.01:
        cx, cy = 270, 960
        c.set_source_rgba(0.36, 0.62, 0.95, s1 * 0.35); c.rectangle(cx - 140, cy - 150, 280, 330); c.fill()
        g = ease(prog(t, 0.3, L[0][1]))
        rr = 30 + 110 * g
        gr = cairo.RadialGradient(cx, cy, 0, cx, cy, rr)
        gr.add_color_stop_rgba(0, *INK_COL, s1 * (0.9 - 0.45 * g)); gr.add_color_stop_rgba(1, *INK_COL, 0)
        c.set_source(gr); c.arc(cx, cy, rr, 0, 2 * math.pi); c.fill()
        c.set_source_rgba(0.9, 0.92, 0.96, s1); c.set_line_width(6)
        c.move_to(cx - 150, cy - 220); c.line_to(cx - 140, cy + 180); c.line_to(cx + 140, cy + 180); c.line_to(cx + 150, cy - 220); c.stroke()
        mx, my, mr = 760, 930, 240
        magnifier(c, mx, my, mr, (cx + 20, cy), s1)
        lens_begin(c, mx, my, mr, s1)
        liquid(c, 'main', 0, (mx - mr, my - mr, mx + mr, my + mr), CEN[0] - mr / 30, CEN[1] - mr / 30, 30, s1, t, sprites=False)
        lens_end(c, mx, my, mr, s1)
        labels.append(('インクのまわりを拡大', 34, WHITE, mx, my + mr + 40, s1 * ease(prog(t, 0.8, 1.3))))
    # 2〜3) 液体の中：でたらめな動き・ジグザグ・出ていく数と入ってくる数
    if s2 > 0.01:
        sc = 24; box = (180, 590, 180 + 30 * sc, 590 + 30 * sc)
        k = kf('main', t, L[1][0], 0)
        panel(c, box, s2)
        pos, ids, ink = liquid(c, 'main', k, box, 0, 0, sc, s2, t, sprites=False)
        ta = A(t, 2, 0.4) * (1 - A(t, 3, 0.5)) * s2
        if ta > 0.01:
            k0 = int((L[2][0] - L[1][0]) * FPS)
            tr = track(SIM['main'], TID, max(k0, k - 150), k)
            trail(c, tr, box, 0, 0, sc, ta, w=4)
        ca = A(t, 4, 0.4, -0.3) * s2 * (1 - A(t, 5, 0.4))
        if ca > 0.01:                                  # 真ん中の円
            X, Y = to_screen(CEN[None, :], box, 0, 0, sc)
            c.set_source_rgba(1, 1, 1, ca); c.set_line_width(3); c.set_dash([12, 8]); c.arc(X[0], Y[0], R0 * sc, 0, 2 * math.pi); c.stroke(); c.set_dash([])
        sa = A(t, 5, 0.4) * s2
        if sa > 0.01:                                  # 広がりの円（インク分子の真ん中からの平均的な距離）
            X, Y = to_screen(CEN[None, :], box, 0, 0, sc)
            c.set_source_rgba(1.0, 0.81, 0.29, sa * 0.9); c.set_line_width(3); c.arc(X[0], Y[0], spread('main', k) * sc, 0, 2 * math.pi); c.stroke()
        c.restore(); frame_line(c, box, s2 * 0.5, w=2)
        labels += [('青＝水の分子　紫＝インクの分子', 34, WHITE, 540, 560, s2 * A(t, 1, 0.4, 0.4)),
                   ('黄色：1つのインク分子の通り道（5秒）', 32, YELLOW, 540, 1352, ta)]
        if ca > 0.01:
            hide_note = ca
            o, i, n = flows_at(k)
            labels.append((f'点線の円から 出たインク {o}　入ったインク {i}', 36, YELLOW, 540, 1352, ca))
            labels.append((f'（はじめから1秒ごとに数えた合計。円の中のインク：{len(INK["main"])}個 → {n}個）', 26, GRAY, 540, 1394, ca))
        labels.append(('黄色の円：インクの広がり（計算値）', 32, YELLOW, 540, 1352, sa))
    # 4) 冷たい水と温かい水
    if s4 > 0.01:
        sc = 14.5
        bc = (60, 690, 60 + 30 * sc, 690 + 30 * sc); bh = (585, 690, 585 + 30 * sc, 690 + 30 * sc)
        for key, box in (('cold', bc), ('hot', bh)):
            k = kf(key, t, L[6][0] - 0.4, 0)
            panel(c, box, s4)
            liquid(c, key, k, box, 0, 0, sc, s4, t, sprites=False)
            X, Y = to_screen(CEN[None, :], box, 0, 0, sc)
            c.set_source_rgba(1.0, 0.81, 0.29, s4 * 0.9); c.set_line_width(3); c.arc(X[0], Y[0], spread(key, k) * sc, 0, 2 * math.pi); c.stroke()
            c.restore(); frame_line(c, box, s4 * 0.5, w=2)
        labels += [('冷たい水のイメージ', 38, BLUE, (bc[0] + bc[2]) / 2, 650, s4), ('温かい水のイメージ', 38, ORANGE, (bh[0] + bh[2]) / 2, 650, s4),
                   ('黄色の円：インクの広がり（同じ時間）', 32, YELLOW, 540, 1180, s4),
                   ('実際は水の流れ（対流）でも混ざる', 36, WHITE, 540, 1270, s4 * A(t, 7, 0.4)),
                   ('（この計算には水の流れは入っていません）', 28, GRAY, 540, 1320, s4 * A(t, 7, 0.4, 0.6))]
    if rec > 0.01:
        c.set_source_rgba(0.07, 0.08, 0.11, rec * 0.85); c.paint()
    img.alpha_composite(cv.to_pil())
    swap(img, t, L, [
        (0, 0, jp_img('混ぜなくても、インクは広がる', 62, WHITE), None),
        (1, 0, jp_img('分子は、いつもでたらめに動く', 62, WHITE), None),
        (2, 0, jp_img('ぶつかってはジグザグ', 66, YELLOW), None),
        (3, 0, jp_img('目指していないのに、広がる', 62, WHITE), None),
        (4, 0, JT([('jp', '出ていく', YELLOW), ('jp', '＞', WHITE), ('jp', '入ってくる', BLUE)], 66), None),
        (5, 0, jp_img('濃さの差がならされる', 66, YELLOW), None),
        (6, 0, JT([('jp', '冷たい', BLUE), ('jp', '　と　', WHITE), ('jp', '温かい', ORANGE)], 70), None),
        (7, 0, jp_img('実際は、水の流れも手伝う', 62, WHITE), None),
    ], y=TITLE_Y, end=L[REC][0])
    for s, size, col, x, y, a in labels:
        txt(img, s, size, col, x, y, a)
    kind_badge(img, 'sim', max(s1, s2, s4) * (1 - rec))
    txt(img, '分子の大きさ・数・速さ・向きは模式（実際の水やインクの分子とは違います）', 24, GRAY, 540, 1432, max(s2, s4) * (1 - rec) * (1 - hide_note), JPR)
    if rec > 0.01:
        recap(img, t, L, REC, [(0.3, jp_img('分子はいつも、でたらめに動いている', 46, WHITE)),
                               (1.4, jp_img('多い所から出ていく分子の方が多い → 広がる', 44, YELLOW)),
                               (2.6, jp_img('温かいほど速く動く → 早く広がる', 46, ORANGE))], y0=720, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img


if __name__ == '__main__': sci_main(frame, tl, LINES, META)
