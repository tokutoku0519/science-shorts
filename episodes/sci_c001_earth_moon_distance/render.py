"""SCI-C001 地球と月は実はこんなに離れている（C：3DCG・シミュレーション型）

球体の描画は GPT 作成の C01_render.py（同梱補助素材）の手続き的な模様をもとに、
1080×1920・30fps で描き直したもの。正投影・共通縮尺。地形は架空の模様で、実際の地図ではない。
数値：地球の平均半径 6371 km（直径 12742 km）、月の半径 約1740 km（直径 約3480 km）、
     中心間の平均距離 384400 km（NASA Science）。384400 / 12742 = 30.17。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib'))
from scilib import *
from lines import LINES

R_E, R_M, DIST = 6371.0, 1740.0, 384400.0
RATIO = R_M / R_E                     # 0.2731
DN = DIST / R_E                       # 中心間距離（地球半径単位）60.34
META = dict(
    id='SCI-C001', format='C', title='地球と月は実はこんなに離れている #shorts',
    summary='地球の直径は約1万2742km、月の直径は約3480km。では、地球と月の中心どうしの平均距離は地球の直径いくつ分？'
            '大きさと距離を同じ縮尺にしたCGで見てみます。中心間の平均距離は約38万4400kmで、地球の直径の約30倍（30.17倍）です。'
            '距離は平均値で、実際には月の位置によって変わります。',
    visual_note='地球と月はCG・模式表現です（正投影・共通縮尺。表面の模様は架空で、実際の地図ではありません）。観測映像ではありません。',
    sources=['NASA Science, Moon Facts（月の半径 約1740km、平均距離 384400km） https://science.nasa.gov/moon/facts/',
             'NASA Science, Solar System Sizes（地球の平均半径 6371km） https://science.nasa.gov/resource/solar-system-sizes/'],
    materials=['地球・月のCG：GPT作成の手続き的CG（C01_render.py）をもとにClaudeが再描画。既存の画像・映像・音楽は不使用。'],
    tags=['#科学', '#天文', '#月', '#地球', '#1分間でわかる科学', '#shorts'],
)

tl = TL(LINES); L = tl.L
A = mkA(L)
def at(i, f): return L[i][0] + f * (L[i][1] - L[i][0])

# ---------- 背景（星は中央レイヤーの中だけ、薄く） ----------
rng = np.random.default_rng(603)
BGA = np.zeros((H, W, 3), np.uint8); BGA[:] = BG
for _ in range(900):
    x, y = rng.integers(MEDIA[0], MEDIA[2]), rng.integers(MEDIA[1], 1420)
    v = int(rng.integers(40, 120)); BGA[y, x] = [v, v, min(255, v + 20)]

def sphere(img, cx, cy, r, moon=False):
    """C01_render.py の手続き的な球（光源・模様）を移植。img は HxWx3 uint8。"""
    if r < 0.6: return
    x0 = max(0, int(cx - r - 2)); x1 = min(W, int(cx + r + 3)); y0 = max(0, int(cy - r - 2)); y1 = min(H, int(cy + r + 3))
    if x0 >= x1 or y0 >= y1: return
    x, y = np.meshgrid((np.arange(x0, x1) - cx) / r, (np.arange(y0, y1) - cy) / r)
    q = x * x + y * y; z = np.sqrt(np.clip(1 - q, 0, 1))
    lit = np.clip(-.45 * x - .35 * y + .82 * z, 0, 1)
    lon = np.arctan2(x, z); lat = np.arcsin(np.clip(y, -1, 1))
    field = np.sin(lon * 5 + lat * 3) + .48 * np.sin(lon * 11 - lat * 9) + .35 * np.cos(lon * 19 + lat * 13)
    if moon:
        g = 128 + 18 * field + 14 * np.cos(lon * 34) * np.sin(lat * 26); rgb = np.stack([g, g, g * 1.04], -1)
    else:
        ocean = np.broadcast_to([24, 83, 150], (*q.shape, 3)); land = np.broadcast_to([65, 126, 86], (*q.shape, 3))
        rgb = np.where((field > .30)[..., None], land, ocean).astype(float)
        cloud = np.clip((np.sin(lon * 13 + lat * 7) + .6 * np.cos(lat * 25 - lon * 8) - .97) * .45, 0, .65)
        rgb = rgb * (1 - cloud[..., None]) + np.array([215, 232, 244]) * cloud[..., None]
        ice = np.clip((abs(y) - .83) * 7, 0, 1); rgb = rgb * (1 - ice[..., None]) + np.array([222, 235, 246]) * ice[..., None]
    shade = .14 + .86 * lit; rgb = rgb * shade[..., None]
    rim = (1 - z) ** 3 * (0 if moon else .50); rgb += rim[..., None] * np.array([40, 105, 200])
    alpha = np.clip((1 - np.sqrt(q)) * r + .5, 0, 1)[..., None]
    dst = img[y0:y1, x0:x1]; dst[:] = np.clip(dst * (1 - alpha) + rgb * alpha, 0, 255).astype(np.uint8)

# ---------- 配置 ----------
TOP_E = 500            # 実際の縮尺で地球中心を置く y
FIN_R = 13.0           # 実際の縮尺での地球半径（px）→ 中心間距離 60.34×13 = 784 px（下の注記と重ならない）

def layout(t):
    """返り値：地球(cx,cy,r), 月(cx,cy,r), u（0=大きさ比較, 1=実際の距離）"""
    u = ease(prog(t, L[3][0] + 0.3, L[3][0] + 4.5))
    # 大きさ比較（横並び、距離は縮尺外）
    e0 = (380, 880, 250.0); m0 = (800, 880, 250.0 * RATIO)
    # 冒頭の「近すぎる図」から大きさ比較へ、なめらかに移る（以前はここで絵が跳んでいた）
    h = ease(prog(t, L[1][0] - 0.5, L[1][0] + 0.7))
    eh = (400, 900, 210.0); mh = (760, 760, 95.0)
    e0 = tuple(lerp(a, b, h) for a, b in zip(eh, e0)); m0 = tuple(lerp(a, b, h) for a, b in zip(mh, m0))
    if u <= 0:
        return e0, m0, 0.0
    r = 250.0 * (FIN_R / 250.0) ** u
    ecx, ecy = lerp(e0[0], W / 2, u), lerp(e0[1], TOP_E, u)
    mcx = lerp(m0[0], W / 2, u)
    mcy_true = ecy + DN * r
    mcy = lerp(m0[1], mcy_true, u) if u < 1 else mcy_true
    return (ecx, ecy, r), (mcx, mcy, r * RATIO), u

def km(v): return f'{v:,.0f}'

def frame(t):
    arr = BGA.copy()
    hook = 1 - A(t, 1, 0.5)
    rec = A(t, 7)
    inset = A(t, 5, 0.5) * (1 - rec)
    scene = (1 - hook) * (1 - rec)
    (ex, ey, er), (mx, my, mr), u = layout(t)
    if inset > 0.01:                               # 区切り4：左に「よく見る図」（フェードイン）、右に実際の縮尺
        sx = lerp(W / 2, 760, inset)
        sphere(arr, sx, TOP_E, FIN_R); sphere(arr, sx, TOP_E + DN * FIN_R, FIN_R * RATIO, moon=True)
        lay = arr.copy(); sphere(lay, 290, 760, 120); sphere(lay, 380, 960, 55, moon=True)
        arr = (arr * (1 - inset) + lay * inset).astype(np.uint8)
    else:
        sphere(arr, ex, ey, er); sphere(arr, mx, my, mr, moon=True)
    if rec > 0.01:
        arr = (arr.astype(np.float32) * (1 - 0.75 * rec) + np.array(BG, np.float32) * 0.75 * rec).astype(np.uint8)
    img = Image.fromarray(arr).convert('RGBA')

    swap(img, t, L, [
        (0, 0, jp_img('月までの距離は、地球いくつ分？', 62, WHITE), None),
        (1, 0, JT([('jp', '地球の直径', BLUE), ('jp', '約12,742km', WHITE)], 60), None),
        (2, 0, JT([('jp', '月の直径', GRAY), ('jp', '約3,480km（約27%）', WHITE)], 56), None),
        (3, 0, JT([('jp', '中心間の平均距離', YELLOW), ('jp', '約384,400km', WHITE)], 56), None),
        (4, 0, JT([('jp', '地球の直径の', WHITE), ('jp', '約30個分', YELLOW)], 66), None),
        (5, 0, jp_img('同じ縮尺にすると……', 62, WHITE), None),
    ], y=TITLE_Y, end=L[7][0])

    if hook > 0.01:
        pill(img, '縮尺外', ORANGE, 600, 1080, 34, hook * ease(prog(t, 0.3, 0.8)))
    kind_badge(img, 'cg', ease(prog(t, 0, 0.3)) * (1 - rec), note='CG・模式表現（模様は架空。実際の地図ではありません）')

    # 大きさ比較の寸法
    sa = scene * A(t, 1, 0.5) * (1 - ease(prog(t, L[3][0], L[3][0] + 0.6)))
    if sa > 0.01:
        line(img, (380 - 250, 1170), (380 + 250, 1170), BLUE, sa, 4)
        place(img, jp_img('直径 12,742 km', 40, BLUE), 380, 1215, 1, sa)
        ma = sa * A(t, 2, 0.5)
        line(img, (800 - 68, 1170), (800 + 68, 1170), WHITE, ma, 4)
        place(img, jp_img('3,480 km', 40, WHITE), 800, 1215, 1, ma)
        place(img, jp_img('約27%', 56, YELLOW), 800, 760, 1, ma)
        pill(img, '距離は縮尺外', ORANGE, W / 2, 1290, 30, sa, anchor='c')
    # 実際の距離：中心間の寸法線と直径ごとの目盛り（区切り3）
    da = scene * ease(prog(t, L[3][0] + 4.0, L[3][0] + 4.6)) * (1 - inset)
    if da > 0.01:
        xL = W / 2 - 70
        line(img, (xL, ey), (xL, my), YELLOW, da, 4)
        line(img, (xL - 14, ey), (xL + 14, ey), YELLOW, da, 4); line(img, (xL - 14, my), (xL + 14, my), YELLOW, da, 4)
        line(img, (W / 2, ey), (xL, ey), GRAY, da * 0.6, 2, dash=8); line(img, (W / 2, my), (xL, my), GRAY, da * 0.6, 2, dash=8)
        lb = jp_img('中心間 約384,400 km', 40, YELLOW)
        place(img, lb, xL - 24 - lb.width / 2, (ey + my) / 2, 1, da)
        place(img, jp_img('地球', 36, BLUE), W / 2 + 80, ey, 1, da)
        place(img, jp_img('月', 36, WHITE), W / 2 + 70, my + 2, 1, da)
        # 地球の直径ごとの目盛り（区切り4で数える）
        cnt = int(clamp(prog(t, L[4][0], L[4][0] + 2.4)) * 30)
        d = 2 * er
        for k in range(1, cnt + 1):
            yk = ey + k * d
            line(img, (W / 2 + 120, yk), (W / 2 + 150, yk), BLUE, da, 3)
        yl = ey + max(cnt, 1) * d
        if cnt > 0:
            lb2 = jp_img(f'地球の直径 × {cnt}', 40, BLUE)
            place(img, lb2, W / 2 + 175 + lb2.width / 2, yl, 1, da)
        lb3 = jp_img('（正確には 30.17 倍）', 32, GRAY, JPR)
        place(img, lb3, W / 2 + 175 + lb3.width / 2, yl - 50, 1, da * A(t, 4, 0.4, 1.4))
    if inset > 0.01:
        pill(img, 'よく見る図（縮尺外）', ORANGE, 330, 1100, 32, inset, anchor='c')
        pill(img, '同じ縮尺', YELLOW, 760, 1100, 32, inset * A(t, 6, 0.4), anchor='c')
        place(img, jp_img('地球', 32, BLUE), 760 + 70, TOP_E, 1, inset)
        place(img, jp_img('月', 32, WHITE), 760 + 50, TOP_E + DN * FIN_R, 1, inset)
    if rec > 0.01:
        recap(img, t, L, 7, [(0.3, jp_img('地球の直径 約12,742km', 52, BLUE)),
                             (0.9, jp_img('中心間の平均距離 約384,400km', 52, YELLOW)),
                             (1.6, jp_img('＝ 地球の直径の約30倍', 62, WHITE)),
                             (2.4, jp_img('※距離は平均値。実際には変わります', 40, GRAY))], y0=640, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img

if __name__ == '__main__': sci_main(frame, tl, LINES, META)
