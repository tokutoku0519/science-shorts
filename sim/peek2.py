"""md2e.c の出力を読む。各フレーム: (pos[n,2], ids[n], speed[n], hit_ids[nh], impulse)"""
import numpy as np
def load2(p):
    b = open(p, 'rb').read(); o = 0; fr = []
    while o < len(b):
        n = int(np.frombuffer(b, np.int32, 1, o)[0]); o += 4
        a = np.frombuffer(b, np.float32, n * 4, o).reshape(n, 4); o += n * 16
        nh = int(np.frombuffer(b, np.int32, 1, o)[0]); o += 4
        h = np.frombuffer(b, np.int32, nh, o).copy(); o += nh * 4
        imp = float(np.frombuffer(b, np.float32, 1, o)[0]); o += 4
        fr.append((a[:, :2].copy(), a[:, 2].view(np.int32).copy(), a[:, 3].copy(), h, imp))
    return fr


def load_piston(p):
    """piston.c の出力を読む。各フレーム: (pos[n,2], ids[n], speed[n], 仕切りの位置, 左からの数, 右からの数, 左の力積, 右の力積)"""
    b = open(p, 'rb').read(); o = 0; fr = []
    while o < len(b):
        n = int(np.frombuffer(b, np.int32, 1, o)[0]); o += 4
        a = np.frombuffer(b, np.float32, n * 4, o).reshape(n, 4); o += n * 16
        xw = float(np.frombuffer(b, np.float32, 1, o)[0]); o += 4
        hl, hr = np.frombuffer(b, np.int32, 2, o).tolist(); o += 8
        il, ir = np.frombuffer(b, np.float32, 2, o).tolist(); o += 8
        fr.append((a[:, :2].copy(), a[:, 2].view(np.int32).copy(), a[:, 3].copy(), xw, hl, hr, il, ir))
    return fr


def load_melt3(p):
    """melt3.c の出力を読む。各フレーム: (pos[n,3], speed[n], 運動エネルギーの合計, 位置のエネルギーの合計, 加えた熱の合計)。分子の番号は並び順"""
    b = open(p, 'rb').read(); o = 0; fr = []
    while o < len(b):
        n = int(np.frombuffer(b, np.int32, 1, o)[0]); o += 4
        a = np.frombuffer(b, np.float32, n * 4, o).reshape(n, 4); o += n * 16
        ke, pe, q = np.frombuffer(b, np.float32, 3, o).tolist(); o += 12
        fr.append((a[:, :3].copy(), a[:, 3].copy(), ke, pe, q))
    return fr
