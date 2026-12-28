"""「1分間でわかる科学」共通テンプレート。

数学チャンネルの /home/claude/mlib（lib.py・easy.py：画面サイズ・配色・字幕・LaTeX・音声・書き出し）を
そのまま使い、科学用に次だけを足す。
  - 映像の種類ラベル（図解 / 実写 / CG・模式 / AIによる再現）と出典ラベル
  - 中央の映像レイヤー（MEDIA 枠）に実写・CG動画を差し込む仕組みと、素材待ちの枠
  - SRT・概要欄の書き出し、BGM の自動ミックス
画面の上部（問い・式）、字幕帯、クレジット、まとめ画面は数学チャンネルと共通。
A/B/C で変わるのは中央の映像レイヤーだけ。
"""
import json, os, subprocess, sys
sys.path.insert(0, '/home/claude/mlib')
from easy import *          # noqa: F401,F403  （lib / geo / easy の関数・色・TL など）
import lib
import numpy as np
from PIL import Image, ImageDraw

CHANNEL = '1分間でわかる科学'
BGM_KEY = CHANNEL            # 全話同じキー → 全話同じBGM（数学の mix_one.py を流用）
TITLE_Y = 300                # 上部の問い・式（数学と同じ位置）
MEDIA = (40, 470, 1040, 1350)   # 中央の映像レイヤー（x0, y0, x1, y1）
CAPTION_Y = 1500             # 字幕帯（数学と同じ）

KIND = {
    'diagram': ('図解', BLUE),
    'live': ('実写', GREEN),
    'cg': ('CG・模式', PURPLE),
    'schematic': ('模式図', TEAL),
    'ai': ('AIによる再現（実験映像ではありません）', PINK),
    'sim': ('分子シミュレーション（2次元・模式）', ORANGE),
}


def pill(img, text, col, x, y, size=30, alpha=1.0, anchor='l'):
    if alpha <= 0.01:
        return
    t = jp_img(text, size, (18, 20, 28))
    w, h = t.width + 24, int(size * 1.55)
    lay = Image.new('RGBA', (w, h), (0, 0, 0, 0))
    ImageDraw.Draw(lay).rounded_rectangle([0, 0, w - 1, h - 1], h // 2, fill=col + (255,))
    lay.alpha_composite(t, (12, (h - t.height) // 2))
    cx = x + w / 2 if anchor == 'l' else (x - w / 2 if anchor == 'r' else x)
    place(img, lay, cx, y, 1, alpha)


def kind_badge(img, kind, alpha=1.0, note=None):
    """映像の種類を中央レイヤーの左上に出す。kind は KIND のキー。"""
    label, col = KIND[kind]
    pill(img, label, col, MEDIA[0] + 20, MEDIA[1] + 34, 30, alpha)
    if note:
        place(img, jp_img(note, 26, GRAY, JPR), W / 2, MEDIA[3] + 30, 1, alpha)


def source_label(img, text, alpha=1.0):
    """出典（実写素材など）を中央レイヤーの右下に出す。"""
    if alpha <= 0.01:
        return
    t = jp_img(text, 28, WHITE, JPR)
    lay = Image.new('RGBA', (t.width + 24, t.height + 8), (0, 0, 0, 170))
    lay.alpha_composite(t, (12, 4))
    place(img, lay, MEDIA[2] - 20 - lay.width / 2, MEDIA[3] - 30, 1, alpha)


def placeholder(img, box, title, sub, alpha=1.0):
    """素材が未着のときの枠。完成版に残してはいけない（render 側で警告を出す）。"""
    if alpha <= 0.01:
        return
    x0, y0, x1, y1 = box
    lay = Image.new('RGBA', (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(lay)
    a = int(255 * alpha)
    d.rectangle(box, fill=(34, 38, 52, a))
    for x in range(int(x0), int(x1), 28):
        d.line([(x, y0), (min(x + 14, x1), y0)], fill=GRAY + (a,), width=3)
        d.line([(x, y1), (min(x + 14, x1), y1)], fill=GRAY + (a,), width=3)
    for y in range(int(y0), int(y1), 28):
        d.line([(x0, y), (x0, min(y + 14, y1))], fill=GRAY + (a,), width=3)
        d.line([(x1, y), (x1, min(y + 14, y1))], fill=GRAY + (a,), width=3)
    img.alpha_composite(lay)
    place(img, jp_img(title, 50, YELLOW), (x0 + x1) / 2, (y0 + y1) / 2 - 40, 1, alpha)
    place(img, jp_img(sub, 32, WHITE, JPR), (x0 + x1) / 2, (y0 + y1) / 2 + 40, 1, alpha)


class Clip:
    """実写・CG動画を中央レイヤーに差し込む。縦横比は保ち、切り抜かない（レターボックス）。

    path が無ければ available=False になり、呼び出し側は placeholder を出す。
    frame(t) は素材内の時刻 t の画像（RGBA、box に収まる大きさ）を返す。
    """

    def __init__(self, path, box=MEDIA, fps=30, start=0.0, end=None, mute=True):
        self.path, self.box, self.fps = path, box, fps
        self.available = bool(path) and os.path.exists(path)
        self.frames = []
        if not self.available:
            return
        bw, bh = box[2] - box[0], box[3] - box[1]
        info = json.loads(subprocess.check_output(['ffprobe', '-v', 'error', '-select_streams', 'v:0', '-show_entries',
                                                   'stream=width,height', '-of', 'json', path]))['streams'][0]
        sw, sh = info['width'], info['height']
        s = min(bw / sw, bh / sh)
        self.w, self.h = int(sw * s) // 2 * 2, int(sh * s) // 2 * 2
        args = ['ffmpeg', '-v', 'error', '-ss', str(start)] + (['-to', str(end)] if end else []) + \
               ['-i', path, '-vf', f'fps={fps},scale={self.w}:{self.h}:flags=lanczos', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-']
        raw = subprocess.check_output(args)
        n = len(raw) // (self.w * self.h * 3)
        arr = np.frombuffer(raw, np.uint8)[:n * self.w * self.h * 3].reshape(n, self.h, self.w, 3)
        self.frames = arr
        self.duration = n / fps

    def draw(self, img, t, alpha=1.0, cx=None, cy=None):
        if not self.available or len(self.frames) == 0 or alpha <= 0.01:
            return
        k = int(clamp(t * self.fps, 0, len(self.frames) - 1))
        im = Image.fromarray(self.frames[k]).convert('RGBA')
        x0, y0, x1, y1 = self.box
        place(img, im, cx if cx is not None else (x0 + x1) / 2, cy if cy is not None else (y0 + y1) / 2, 1, alpha)


# ---------- 書き出し ----------
def _ts(s):
    h, r = divmod(s, 3600)
    m, r = divmod(r, 60)
    return f'{int(h):02d}:{int(m):02d}:{int(r):02d},{int(round((r % 1) * 1000)) % 1000:03d}'


def write_srt(tl, lines, path):
    with open(path, 'w') as f:
        for i, ((a, b), (_, cap, _)) in enumerate(zip(tl.L, lines)):
            f.write(f'{i + 1}\n{_ts(max(0, a - 0.1))} --> {_ts(b + 0.25)}\n{cap}\n\n')


def write_desc(meta, path):
    """概要欄の案。meta は episode の META 辞書。"""
    out = [meta['title'], '', meta.get('summary', ''), '']
    if meta.get('visual_note'):
        out += ['【映像について】', meta['visual_note'], '']
    out += ['【出典】'] + [f'・{s}' for s in meta.get('sources', [])] + ['']
    if meta.get('materials'):
        out += ['【使用素材】'] + [f'・{s}' for s in meta['materials']] + ['']
    out += ['音声：VOICEVOX:青山龍星', 'BGM：オリジナル（自作）', '', ' '.join(meta.get('tags', ['#科学', '#1分間でわかる科学', '#shorts']))]
    open(path, 'w').write('\n'.join(out) + '\n')


def sci_main(frame, tl, lines, meta, default_stills=None):
    """python3 render.py stills t1 t2 ... / info / <出力.mp4>
    出力時は BGM を重ね、同じ場所に .srt と _概要欄.txt も書き出す。"""
    if len(sys.argv) > 1 and sys.argv[1] in ('stills', 'info'):
        return lib.main(frame, tl, default_stills)
    out = sys.argv[1]
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    raw = out[:-4] + '_nobgm.mp4'
    lib.build(frame, tl, raw, chunks=4)
    subprocess.run(['python3', '/home/claude/bgm/mix_one.py', raw, out, BGM_KEY], check=True, stdin=subprocess.DEVNULL)
    os.remove(raw)
    write_srt(tl, lines, out[:-4] + '.srt')
    write_desc(meta, out[:-4] + '_概要欄.txt')
    if meta.get('placeholder'):
        print('WARNING: 素材待ちの枠が入っています（本人確認用。公開不可）')
