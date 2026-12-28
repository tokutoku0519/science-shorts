// 2次元の分子動力学（レナード＝ジョーンズ相互作用）。「1分間でわかる科学」の分子モデル用。
// 単位：粒子の直径σ=1、引き合う強さε=1、質量=1。温度Tはこの単位系（実際の℃ではない）。
// 使い方: md2d <mode> <N> <Lx> <Ly> <g> <T0> <T1> <frames> <steps/frame> <seed> <out.bin>
//   mode liquid : 底にためた液体。全体を温度 T0→T1 へ（最初の1/3でゆっくり変える）
//   mode boil   : 液体を T0 で落ち着かせたあと、底の層だけを T1 で加熱（泡＝気体のすき間ができる）
//   mode steam  : 左下の口から高温の気体分子を吹き出し、右上ほど冷える空気の中で集まる様子
// 出力: 各フレームについて int32 n, その後 n 個の (float x, float y, int32 id)
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 4000
#ifndef STEAM_EVERY
#define STEAM_EVERY 12
#endif
static double x[MAXN], y[MAXN], vx[MAXN], vy[MAXN], fx[MAXN], fy[MAXN];
static int id[MAXN], alive[MAXN];
static int N, NMAX;
static double Lx, Ly, G;
static const double RC = 2.5, RC2 = 6.25;
static double ECUT;

static unsigned long long rs = 88172645463325252ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
static double gauss(void) { double u = urand() + 1e-12, v = urand(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }

// セルリスト
#define MAXC 40000
static int head[MAXC], nxt[MAXN];
static int ncx, ncy;
static void forces(void) {
    ncx = (int)(Lx / RC); if (ncx < 1) ncx = 1; ncy = (int)(Ly / RC); if (ncy < 1) ncy = 1;
    if (ncx * ncy > MAXC) { fprintf(stderr, "too many cells\n"); exit(1); }
    for (int c = 0; c < ncx * ncy; c++) head[c] = -1;
    for (int i = 0; i < N; i++) {
        fx[i] = 0; fy[i] = -G; if (!alive[i]) continue;
        int cx = (int)(x[i] / Lx * ncx), cy = (int)(y[i] / Ly * ncy);
        if (cx < 0) cx = 0; if (cx >= ncx) cx = ncx - 1; if (cy < 0) cy = 0; if (cy >= ncy) cy = ncy - 1;
        int c = cy * ncx + cx; nxt[i] = head[c]; head[c] = i;
    }
    for (int cy = 0; cy < ncy; cy++) for (int cx = 0; cx < ncx; cx++) {
        for (int i = head[cy * ncx + cx]; i >= 0; i = nxt[i]) {
            for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
                int ax = cx + dx, ay = cy + dy;
                if (ax < 0 || ay < 0 || ax >= ncx || ay >= ncy) continue;
                for (int j = head[ay * ncx + ax]; j >= 0; j = nxt[j]) {
                    if (j <= i) continue;
                    double rx = x[i] - x[j], ry = y[i] - y[j], r2 = rx * rx + ry * ry;
                    if (r2 >= RC2) continue;
                    if (r2 < 0.64) r2 = 0.64;
                    double i2 = 1 / r2, i6 = i2 * i2 * i2, f = 24 * i6 * (2 * i6 - 1) * i2;
                    fx[i] += f * rx; fy[i] += f * ry; fx[j] -= f * rx; fy[j] -= f * ry;
                }
            }
        }
    }
}

static void walls(int i, int open_right_top) {
    if (open_right_top && (x[i] < 0.2 || y[i] < 0.2)) { alive[i] = 0; return; }
    if (x[i] < 0.5) { x[i] = 0.5; if (vx[i] < 0) vx[i] = -vx[i]; }
    if (y[i] < 0.5) { y[i] = 0.5; if (vy[i] < 0) vy[i] = -vy[i]; }
    if (open_right_top) {
        if (x[i] > Lx - 0.5 || y[i] > Ly - 0.5) alive[i] = 0;
    } else {
        if (x[i] > Lx - 0.5) { x[i] = Lx - 0.5; if (vx[i] > 0) vx[i] = -vx[i]; }
        if (y[i] > Ly - 0.5) { y[i] = Ly - 0.5; if (vy[i] > 0) vy[i] = -vy[i]; }
    }
}

int main(int argc, char **argv) {
    if (argc < 12) { fprintf(stderr, "usage\n"); return 1; }
    const char *mode = argv[1];
    NMAX = atoi(argv[2]); Lx = atof(argv[3]); Ly = atof(argv[4]); G = atof(argv[5]);
    double T0 = atof(argv[6]), T1 = atof(argv[7]);
    int frames = atoi(argv[8]), spf = atoi(argv[9]);
    rs ^= (unsigned long long)atoi(argv[10]) * 2654435761ULL;
    FILE *out = fopen(argv[11], "wb");
    const double dt = 0.004, gamma_ = 1.0;
    int steam = !strcmp(mode, "steam"), boil = !strcmp(mode, "boil") || !strcmp(mode, "bubble");
    int bubble = !strcmp(mode, "bubble");
    // bubble：液体の底近くに泡の芽（空洞）を3つ置いた状態から始める
    double bcx[3] = {0.25, 0.55, 0.8}, bcy = 4.5, brad = 3.2;
    if (NMAX > MAXN) NMAX = MAXN;
    // 初期配置
    N = steam ? 0 : NMAX;
    if (!steam) {
        int cols = (int)((Lx - 1) / 1.12); int k = 0;
        for (int r = 0; k < N; r++) for (int c = 0; c < cols && k < N; c++) {
            double px = 0.8 + c * 1.12 + (r % 2) * 0.56, py = 0.8 + r * 0.97; int skip = 0;
            if (bubble) for (int b = 0; b < 3; b++) if (hypot(px - bcx[b] * Lx, py - bcy) < brad) skip = 1;
            if (skip) continue;
            x[k] = px; y[k] = py;
            vx[k] = sqrt(T0) * gauss(); vy[k] = sqrt(T0) * gauss(); id[k] = k; alive[k] = 1; k++;
        }
    }
    int nextid = 0;
    // 予備計算（落ち着かせる）
    int equil = steam ? 0 : (bubble ? 300 : 30000);
    int total = equil + frames * spf;
    forces();
    for (int s = 0; s < total; s++) {
        double tf = s < equil ? 0 : (double)(s - equil) / (frames * spf);
        if (steam && s % STEAM_EVERY == 0 && N < NMAX) {          // 口から吹き出す
            int i = N++;
            x[i] = 1.0 + urand() * 0.5; y[i] = Ly * 0.25 + urand() * 3.0;
            vx[i] = 4.0 + 0.8 * gauss(); vy[i] = 1.6 + 0.8 * gauss(); id[i] = nextid++; alive[i] = 1;
            fx[i] = fy[i] = 0;
        }
        for (int i = 0; i < N; i++) {
            if (!alive[i]) continue;
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            x[i] += dt * vx[i]; y[i] += dt * vy[i];
            walls(i, steam);
        }
        forces();
        for (int i = 0; i < N; i++) {
            if (!alive[i]) continue;
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            double T = -1, gam = gamma_;
            if (steam) {
                // 口から離れるほど冷える空気（気体分子をゆっくり冷やす）
                double d = x[i] / Lx;
                T = T1 + (T0 - T1) * exp(-d * 5.0);
                if (x[i] < 4) T = -1;
            } else if (boil) {
                if (s < equil) T = T0;
                else if (y[i] < 2.5 && (fabs(x[i] - Lx * 0.25) < HSPOT || fabs(x[i] - Lx * 0.55) < HSPOT || fabs(x[i] - Lx * 0.8) < HSPOT)) T = T1;  // 底の3か所（泡のできる場所）を加熱
                else { T = T0; gam = 0.02; }          // 周りはごく弱く元の温度へ（熱が逃げる）
            } else {
                double u = tf < 1.0 / 3 ? tf * 3 : 1.0;
                T = s < equil ? T0 : T0 + (T1 - T0) * u;
            }
            if (T > 0) {
                // steam：空気の流れ (ux, uy) に対して冷やす（流れごと止めてしまわないように）
                double ux = steam ? 2.2 : 0, uy = steam ? 0.9 : 0;
                double c1 = exp(-gam * dt), c2 = sqrt((1 - c1 * c1) * T);
                vx[i] = ux + c1 * (vx[i] - ux) + c2 * gauss(); vy[i] = uy + c1 * (vy[i] - uy) + c2 * gauss();
            }
        }
        if (steam && N == NMAX) {                       // 消えた分子の枠を詰める
            int k = 0;
            for (int i = 0; i < N; i++) if (alive[i]) {
                x[k] = x[i]; y[k] = y[i]; vx[k] = vx[i]; vy[k] = vy[i]; fx[k] = fx[i]; fy[k] = fy[i]; id[k] = id[i]; alive[k] = 1; k++;
            }
            N = k;
        }
        if (s >= equil && (s - equil) % spf == 0) {
            int n = 0; for (int i = 0; i < N; i++) if (alive[i]) n++;
            fwrite(&n, 4, 1, out);
            for (int i = 0; i < N; i++) if (alive[i]) { float p[2] = {(float)x[i], (float)y[i]}; fwrite(p, 4, 2, out); fwrite(&id[i], 4, 1, out); }
        }
    }
    fclose(out);
    return 0;
}
