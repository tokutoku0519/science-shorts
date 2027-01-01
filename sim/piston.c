// 動く仕切り（ピストン）で左右に分けた2次元の気体。「1分間でわかる科学」用。
// 左＝風船の中、右＝外の空気のモデル。粒は反発だけ（md2e の gas と同じ）。
// 仕切りは質量 M の板で、粒とのぶつかりは1次元の弾性衝突で計算する（運動量とエネルギーが保存）。
// 左右それぞれ、ごく弱いランジュバン熱浴で温度を保つ（強くすると熱浴が運動量を運んでしまい、仕切りが受ける力が正しく出ない）（左＝中をヒーターで温める、右＝外の大気は温度一定、の模式）。
// フレーム heat から左の目標温度を T0 → T1 に変える。
// 使い方: piston <NL> <NR> <Lx> <Ly> <T0> <T1> <heat> <frames> <steps/frame> <seed> <out.bin>
// 出力（1フレームごと）: int32 n, n×(float x, float y, int32 id, float 速さ),
//   float 仕切りの位置, int32 左からぶつかった数, int32 右からぶつかった数, float 左からの力積, float 右からの力積
// id < NL が左（中）の分子。
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define MAXN 2000
static double x[MAXN], y[MAXN], vx[MAXN], vy[MAXN], fx[MAXN], fy[MAXN];
static int side[MAXN];
static int N;
static double Lx, Ly;
static const double RC = 1.122462048309373, RC2 = 1.2599210498948732;

static unsigned long long rs = 88172645463325252ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
static double gauss(void) { double u = urand() + 1e-12, v = urand(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }

static void forces(void) {   // 粒の数が少ないので全部の組を調べる
    for (int i = 0; i < N; i++) { fx[i] = 0; fy[i] = 0; }
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
        if (side[i] != side[j]) continue;
        double rx = x[i] - x[j], ry = y[i] - y[j], r2 = rx * rx + ry * ry;
        if (r2 >= RC2) continue;
        if (r2 < 0.64) r2 = 0.64;
        double i2 = 1 / r2, i6 = i2 * i2 * i2, f = 24 * i6 * (2 * i6 - 1) * i2;
        fx[i] += f * rx; fy[i] += f * ry; fx[j] -= f * rx; fy[j] -= f * ry;
    }
}

int main(int argc, char **argv) {
    if (argc < 12) { fprintf(stderr, "usage\n"); return 1; }
    int NL = atoi(argv[1]), NR = atoi(argv[2]); N = NL + NR;
    Lx = atof(argv[3]); Ly = atof(argv[4]);
    double T0 = atof(argv[5]), T1 = atof(argv[6]);
    int heat = atoi(argv[7]), frames = atoi(argv[8]), spf = atoi(argv[9]);
    rs ^= (unsigned long long)atoi(argv[10]) * 2654435761ULL;
    FILE *out = fopen(argv[11], "wb");
    const double dt = 0.002, M = 20.0, gam = 0.05, wall_drag = 0.6;
    double xw = Lx / 2, vw = 0;
    for (int k = 0; k < N; k++) {
        side[k] = k < NL ? 0 : 1;
        double lo = side[k] ? xw + 1 : 1, hi = side[k] ? Lx - 1 : xw - 1;
        for (int tries = 0; tries < 10000; tries++) {
            x[k] = lo + urand() * (hi - lo); y[k] = 1 + urand() * (Ly - 2); int ok = 1;
            for (int j = 0; j < k; j++) if ((x[k] - x[j]) * (x[k] - x[j]) + (y[k] - y[j]) * (y[k] - y[j]) < 1.4) { ok = 0; break; }
            if (ok) break;
        }
        vx[k] = sqrt(T0) * gauss(); vy[k] = sqrt(T0) * gauss();
    }
    int equil = 20000, total = equil + frames * spf;
    int hl = 0, hr = 0; double il = 0, ir = 0;
    forces();
    for (int s = 0; s < total; s++) {
        int fr = s >= equil ? (s - equil) / spf : -1;
        double TL = (fr >= heat) ? T1 : T0;
        for (int i = 0; i < N; i++) {
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            x[i] += dt * vx[i]; y[i] += dt * vy[i];
            if (y[i] < 0.5) { y[i] = 1.0 - y[i]; vy[i] = fabs(vy[i]); }
            if (y[i] > Ly - 0.5) { y[i] = 2 * (Ly - 0.5) - y[i]; vy[i] = -fabs(vy[i]); }
            if (side[i] == 0 && x[i] < 0.5) { x[i] = 1.0 - x[i]; vx[i] = fabs(vx[i]); }
            if (side[i] == 1 && x[i] > Lx - 0.5) { x[i] = 2 * (Lx - 0.5) - x[i]; vx[i] = -fabs(vx[i]); }
        }
        xw += dt * vw;
        if (xw < 8) { xw = 8; vw = fabs(vw); } if (xw > Lx - 8) { xw = Lx - 8; vw = -fabs(vw); }
        for (int i = 0; i < N; i++) {   // 仕切りとのぶつかり（粒の中心が仕切りから0.5以内に入ったら）
            int hit = side[i] == 0 ? (x[i] > xw - 0.5 && vx[i] > vw) : (x[i] < xw + 0.5 && vx[i] < vw);
            if (!hit) continue;
            double v0 = vx[i];
            double v1 = ((1 - M) * v0 + 2 * M * vw) / (1 + M);
            vw = ((M - 1) * vw + 2 * v0) / (1 + M);
            vx[i] = v1;
            x[i] = side[i] == 0 ? fmin(x[i], xw - 0.5) : fmax(x[i], xw + 0.5);
            if (s >= equil) { if (side[i] == 0) { hl++; il += v0 - v1; } else { hr++; ir += v1 - v0; } }
        }
        vw *= exp(-wall_drag * dt);     // 仕切りの揺れを少しずつ止める（ゴムの内部の摩擦の模式）
        forces();
        for (int i = 0; i < N; i++) {
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            double T = side[i] == 0 ? TL : T0;
            double c1 = exp(-gam * dt), c2 = sqrt((1 - c1 * c1) * T);
            vx[i] = c1 * vx[i] + c2 * gauss(); vy[i] = c1 * vy[i] + c2 * gauss();
        }
        if (s >= equil && (s - equil) % spf == spf - 1) {
            fwrite(&N, 4, 1, out);
            for (int i = 0; i < N; i++) {
                float p[2] = {(float)x[i], (float)y[i]}; float v = (float)sqrt(vx[i] * vx[i] + vy[i] * vy[i]);
                fwrite(p, 4, 2, out); fwrite(&i, 4, 1, out); fwrite(&v, 4, 1, out);
            }
            float fw = (float)xw, fil = (float)il, fir = (float)ir;
            fwrite(&fw, 4, 1, out); fwrite(&hl, 4, 1, out); fwrite(&hr, 4, 1, out); fwrite(&fil, 4, 1, out); fwrite(&fir, 4, 1, out);
            hl = hr = 0; il = ir = 0;
        }
    }
    fclose(out);
    return 0;
}
