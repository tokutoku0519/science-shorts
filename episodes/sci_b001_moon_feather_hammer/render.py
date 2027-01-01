"""SCI-B001 月では羽とハンマーが同時に落ちる？（B：実写実験映像＋科学解説型）

実写素材：NASA「The Apollo 15 Hammer-Feather Drop」（Credit: NASA）
  ASSET に公式配布ファイルを置くと中央レイヤーに差し込まれる（音声はミュート、縦横比を保持、切り抜きなし）。
  置かれていなければ「実写素材待ち」の枠になる（本人確認用。公開不可）。
  DROP_AT：素材の中で手を離す瞬間の秒数（取得後にフレームを見て設定する）。
"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'slib'))
from scilib import *
from lines import LINES

HERE = os.path.dirname(os.path.abspath(__file__))
ASSET = os.path.join(HERE, 'assets', 'AS15_Ham_feath_drop3_2.m4v')
DROP_AT = None          # 例：58.4（素材取得後にフレームを確認して記入）
CLIP_BOX = (40, 560, 1040, 1310)

tl = TL(LINES); L = tl.L
A = mkA(L)
def at(i, f): return L[i][0] + f * (L[i][1] - L[i][0])

clip = Clip(ASSET, box=CLIP_BOX) if DROP_AT is not None else Clip(None)
META = dict(
    id='SCI-B001', format='B', title='月では羽とハンマーが同時に落ちる？ #shorts',
    summary='1971年、アポロ15号のデイヴィッド・スコット船長が月面でハンマーと羽を同時に落とした実験を、実際の映像で見ていきます。'
            '空気抵抗がほとんどない月面では、2つはほぼ同時に着地します。',
    visual_note='実写映像：NASA / Apollo 15（1971年）。地球と月の比較・加速度の図は自作の模式図です。',
    sources=['NASA Science, The Apollo 15 Hammer-Feather Drop https://science.nasa.gov/resource/the-apollo-15-hammer-feather-drop/',
             'NASA NSSDCA, Apollo 15 Hammer-Feather Drop https://nssdc.gsfc.nasa.gov/planetary/lunar/apollo_15_feather_drop.html',
             'NASA Science, Moon Facts（月面の重力は地球の約6分の1） https://science.nasa.gov/moon/facts/'],
    materials=['実写：The Apollo 15 Hammer-Feather Drop（Credit: NASA）。NASA Images and Media Usage Guidelines に従い、'
               '教育・解説目的で使用。NASAの標章・宇宙飛行士の肖像を広告やサムネイルに使用しない。'],
    tags=['#科学', '#物理', '#アポロ15号', '#月', '#1分間でわかる科学', '#shorts'],
    placeholder=not clip.available,
)

# ---------- 小物の絵 ----------
def hammer(img, x, y, a=1.0, s=1.0, col=(176, 182, 196)):
    lay = Image.new('RGBA', (W, H), (0, 0, 0, 0)); d = ImageDraw.Draw(lay); al = int(255 * a)
    d.rounded_rectangle([x - 7 * s, y - 10 * s, x + 7 * s, y + 70 * s], 5, fill=(150, 112, 72, al))
    d.rounded_rectangle([x - 34 * s, y - 34 * s, x + 34 * s, y - 6 * s], 6, fill=col + (al,))
    img.alpha_composite(lay)

def feather(img, x, y, a=1.0, s=1.0, ang=0.0):
    lay = Image.new('RGBA', (W, H), (0, 0, 0, 0)); d = ImageDraw.Draw(lay); al = int(255 * a)
    pts = []
    for k in range(25):
        u = k / 24; yy = -50 + 100 * u; ww = 20 * math.sin(math.pi * u) ** 0.8
        pts.append((ww, yy))
    shape = pts + [(-p[0], p[1]) for p in reversed(pts)]
    ca, sa = math.cos(ang), math.sin(ang)
    P = [(x + s * (px * ca - py * sa), y + s * (px * sa + py * ca)) for px, py in shape]
    d.polygon(P, fill=(236, 236, 228, al))
    d.line([(x + s * 60 * sa, y - s * 60 * ca), (x - s * 50 * sa, y + s * 50 * ca)], fill=(170, 160, 140, al), width=max(2, int(3 * s)))
    img.alpha_composite(lay)

# ---------- 模式図：地球と月の比較（区切り4） ----------
H0 = 1.6                                    # 落とした高さ（NASA：約1.6 m）
G_E, G_M = 9.8, 9.8 / 6                     # 月面の重力は地球の約1/6（NASA Moon Facts）
VT_FEATHER = 0.5                            # 地球での羽の終端速度（模式。値は一例）
def fall_y(g, tt): return min(H0, 0.5 * g * tt * tt)
def feather_earth_y(tt):
    tau = VT_FEATHER / G_E                  # 速さに比例する抵抗の単純モデル
    y = VT_FEATHER * (tt - tau * (1 - math.exp(-tt / tau)))
    return min(H0, y)

def compare_panel(img, t, a):
    if a <= 0.01: return
    t0 = L[3][0]
    cyc = 4.2
    tt = ((t - t0) % cyc) - 0.6
    tt = max(0.0, tt)
    top, bot = 800, 1250
    sc = (bot - top) / H0
    for k, (name, sub, xc) in enumerate([('地球', '空気あり', 290), ('月面', 'ほぼ真空', 790)]):
        x0, x1 = xc - 220, xc + 220
        poly(img, [(x0, top - 200), (x1, top - 200), (x1, bot + 20), (x0, bot + 20)], fill=(28, 32, 46), alpha=a)
        place(img, JT([('jp', name, WHITE), ('jp', '（' + sub + '）', GRAY)], 44), xc, top - 150, 1, a)
        line(img, (x0 + 20, bot + 6), (x1 - 20, bot + 6), GRAY, a, 4)
        if k == 0:
            yh = fall_y(G_E, tt); yf = feather_earth_y(tt)
            for j in range(9):                       # 空気（模式の点）
                px = x0 + 40 + (j * 53) % 360; py = top + ((j * 97 + (t - t0) * 30) % (bot - top))
                place(img, jp_img('·', 40, GRAY), px, py, 1, a * 0.6)
        else:
            yh = yf = fall_y(G_M, tt)
        hammer(img, xc - 90, top + yh * sc - 60, a, 0.9)
        feather(img, xc + 90, top + yf * sc - 46, a, 0.9, ang=(0.25 * math.sin(tt * 5) if k == 0 else 0))

def accel_panel(img, t, a):
    if a <= 0.01: return
    hammer(img, 380, 760, a, 1.4)
    feather(img, 700, 770, a, 1.4)
    for x in (380, 700):
        line(img, (x, 880), (x, 1120), YELLOW, a, 10)
        poly(img, [(x - 28, 1110), (x + 28, 1110), (x, 1160)], fill=YELLOW, alpha=a)
    place(img, jp_img('同じ加速度', 56, YELLOW), 540, 1220, 1, a)
    na = A(t, 6, 0.5)
    place(img, JT([('jp', '地球', WHITE), ('tex', r'9.8\,\mathrm{m/s^2}', BLUE), ('jp', '　月面', WHITE), ('tex', r'\approx 1.6\,\mathrm{m/s^2}', ORANGE)], 44), 540, 640, 1, a * na)
    place(img, jp_img('（月面の重力は地球の約6分の1）', 36, GRAY, JPR), 540, 1290, 1, a * na)

def frame(t):
    img = new_frame()
    rec = A(t, 7)
    comp = A(t, 3, 0.5) * (1 - A(t, 5, 0.5))
    acc = A(t, 5, 0.5) * (1 - rec)
    live = ease(prog(t, 0, 0.3)) * (1 - A(t, 3, 0.5))
    swap(img, t, L, [
        (0, 0, jp_img('羽とハンマー、先に落ちるのは？', 64, WHITE), None),
        (1, 0, jp_img('1971年　アポロ15号・月面', 64, WHITE), None),
        (2, 0, jp_img('ほぼ同時に着地', 70, YELLOW), None),
        (3, 0, jp_img('地球で羽が遅れるのは空気抵抗', 56, WHITE), None),
        (5, 0, jp_img('質量によらず、同じ加速度', 62, YELLOW), None),
    ], y=TITLE_Y, end=L[7][0])
    # 中央レイヤー：実写（または素材待ちの枠）
    if live > 0.01:
        if clip.available:
            ts = DROP_AT + (t - L[2][0])
            clip.draw(img, max(0.0, ts), live)
        else:
            placeholder(img, CLIP_BOX, '実写素材待ち', 'NASA公式「Apollo 15 Hammer-Feather Drop」\n（1971年）を取得後に差し替え', live)
            hammer(img, 380, 1180, live * 0.9, 0.8); feather(img, 700, 1180, live * 0.9, 0.8)
        kind_badge(img, 'live', live)
        source_label(img, '実写：NASA / Apollo 15（1971年）', live)
    if comp > 0.01:
        compare_panel(img, t, comp)
        kind_badge(img, 'schematic', comp, note='模式図（地球の羽の落ち方は一例）')
    if acc > 0.01:
        accel_panel(img, t, acc)
        kind_badge(img, 'schematic', acc)
    if rec > 0.01:
        recap(img, t, L, 7, [(0.3, jp_img('地球で羽が遅れる → 空気抵抗', 52, WHITE)),
                             (1.3, jp_img('空気がなければ', 56, WHITE)),
                             (2.0, jp_img('羽もハンマーも同時に落ちる', 60, YELLOW))], y0=700, dy=170)
    tl.credit(img, t); tl.caption(img, t, y=CAPTION_Y); return img

if __name__ == '__main__': sci_main(frame, tl, LINES, META)
