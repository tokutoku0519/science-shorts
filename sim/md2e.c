// 2次元の分子動力学（第2版）。速さと壁への衝突も書き出す。「1分間でわかる科学」用。
// 単位：粒子の直径σ=1、引き合う強さε=1、質量=1。温度Tはこの単位系（実際の℃ではない）。
// 使い方: md2e <mode> <N> <Lx> <Ly> <g> <T0> <frames> <steps/frame> <seed> <out.bin>
//   gas     : 反発だけの粒子（気体のモデル）。箱いっぱいにばらまき、温度 T0 で落ち着かせたあとは外から何もしない
//   diffuse : 箱いっぱいの液体（引き合う粒子）。ずっと温度 T0 に保つ
//   closed  : evap と同じ液体を、ふたをして（上の端で跳ね返して）外から何もしない
//   evap    : 底にためた液体。T0 で落ち着かせたあとは外から温めも冷やしもしない。上の端に届いた分子は外へ出たとみなして消す
//   nve     : 箱いっぱいの液体。T0 で落ち着かせたあとは外から何もしない（エネルギー一定。ぶつかり合いだけで速さが変わる）
//   ramp    : 箱いっぱいの液体。温度の目標を T0 から T1 へ少しずつ変える（冷やす・温める）。追加の引数 T1
//   mix     : 箱を位置 f·Lx の仕切りで分け、左を T0、右を T1 で落ち着かせる。そのあと外から何もしない。追加の引数 T1 f [nw]
//             はじめの nw フレームは仕切りを残し（仕切りは熱を通さない：左右の分子どうしは力をおよぼし合わない）、そのあと仕切りを外す
//             追加の引数 M（>0）を与えると、落ち着かせる間、仕切りは左右から押される力の差で動き（質量 M、ゆるいブレーキつき）、
//             押し合いがつり合う位置に近づく。そのあとは止めておく。仕切りの位置は標準エラーに出す。M を与えないときは真ん中に固定
// 出力（1フレームごと）:
//   int32 n, n×(float x, float y, int32 id, float 速さ)
//   int32 nh, nh×int32 id（このフレームの間に右の壁にぶつかった分子）, float 右の壁が受けた力積
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 4000
static double x[MAXN], y[MAXN], vx[MAXN], vy[MAXN], fx[MAXN], fy[MAXN];
static int id[MAXN], alive[MAXN];
static int N;
static double Lx, Ly, G, RC, RC2;
static int repulsive;
static int wallon, side[MAXN];

static unsigned long long rs = 88172645463325252ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
static double gauss(void) { double u = urand() + 1e-12, v = urand(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }

#define MAXC 40000
static int head[MAXC], nxt[MAXN];
static void forces(void) {
    int ncx = (int)(Lx / RC), ncy = (int)(Ly / RC);
    if (ncx < 1) ncx = 1; if (ncy < 1) ncy = 1;
    if (ncx * ncy > MAXC) { fprintf(stderr, "too many cells\n"); exit(1); }
    for (int c = 0; c < ncx * ncy; c++) head[c] = -1;
    for (int i = 0; i < N; i++) {
        fx[i] = 0; fy[i] = -G; if (!alive[i]) continue;
        int cx = (int)(x[i] / Lx * ncx), cy = (int)(y[i] / Ly * ncy);
        if (cx < 0) cx = 0; if (cx >= ncx) cx = ncx - 1; if (cy < 0) cy = 0; if (cy >= ncy) cy = ncy - 1;
        int c = cy * ncx + cx; nxt[i] = head[c]; head[c] = i;
    }
    for (int cy = 0; cy < ncy; cy++) for (int cx = 0; cx < ncx; cx++)
        for (int i = head[cy * ncx + cx]; i >= 0; i = nxt[i])
            for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
                int ax = cx + dx, ay = cy + dy;
                if (ax < 0 || ay < 0 || ax >= ncx || ay >= ncy) continue;
                for (int j = head[ay * ncx + ax]; j >= 0; j = nxt[j]) {
                    if (j <= i) continue;
                    if (wallon && side[i] != side[j]) continue;
                    double rx = x[i] - x[j], ry = y[i] - y[j], r2 = rx * rx + ry * ry;
                    if (r2 >= RC2) continue;
                    if (r2 < 0.64) r2 = 0.64;
                    double i2 = 1 / r2, i6 = i2 * i2 * i2, f = 24 * i6 * (2 * i6 - 1) * i2;
                    fx[i] += f * rx; fy[i] += f * ry; fx[j] -= f * rx; fy[j] -= f * ry;
                }
            }
}

int main(int argc, char **argv) {
    if (argc < 11) { fprintf(stderr, "usage\n"); return 1; }
    const char *mode = argv[1];
    N = atoi(argv[2]); Lx = atof(argv[3]); Ly = atof(argv[4]); G = atof(argv[5]);
    double T0 = atof(argv[6]);
    int frames = atoi(argv[7]), spf = atoi(argv[8]);
    rs ^= (unsigned long long)atoi(argv[9]) * 2654435761ULL;
    FILE *out = fopen(argv[10], "wb");
    int gas = !strcmp(mode, "gas"), evap = !strcmp(mode, "evap"), closed = !strcmp(mode, "closed");
    int nve = !strcmp(mode, "nve"), ramp = !strcmp(mode, "ramp"), mix = !strcmp(mode, "mix");
    double T1 = argc > 11 ? atof(argv[11]) : T0, fw = argc > 12 ? atof(argv[12]) : 0.5;
    int nw = argc > 13 ? atoi(argv[13]) : 0;
    double Mw = argc > 14 ? atof(argv[14]) : 0;
    repulsive = gas;
    RC = gas ? pow(2.0, 1.0 / 6) : 2.5; RC2 = RC * RC;
    if (N > MAXN) N = MAXN;
    const double dt = gas ? 0.002 : 0.004;
    if (gas) {      // ばらまく（重ならないように）
        for (int k = 0; k < N; k++) {
            for (int tries = 0; tries < 10000; tries++) {
                x[k] = 1 + urand() * (Lx - 2); y[k] = 1 + urand() * (Ly - 2); int ok = 1;
                for (int j = 0; j < k; j++) if ((x[k] - x[j]) * (x[k] - x[j]) + (y[k] - y[j]) * (y[k] - y[j]) < 1.4) { ok = 0; break; }
                if (ok) break;
            }
            vx[k] = sqrt(T0) * gauss(); vy[k] = sqrt(T0) * gauss(); id[k] = k; alive[k] = 1;
        }
    } else {        // 三角格子に並べる（下から）
        int cols = (int)((Lx - 1) / 1.12), k = 0;
        for (int r = 0; k < N; r++) for (int c = 0; c < cols && k < N; c++) {
            x[k] = 0.8 + c * 1.12 + (r % 2) * 0.56; y[k] = 0.8 + r * 0.97;
            vx[k] = sqrt(T0) * gauss(); vy[k] = sqrt(T0) * gauss(); id[k] = k; alive[k] = 1; k++;
        }
    }
    double xw = fw * Lx;
    for (int k = 0; k < N; k++) side[k] = x[k] > xw;
    wallon = mix;
    double vw = 0, Fl = 0, Fr = 0;
    if (mix) for (int k = 0; k < N; k++) { double sT = side[k] ? T1 : T0; vx[k] = sqrt(sT) * gauss(); vy[k] = sqrt(sT) * gauss(); }
    int equil = gas ? 2000 : 30000;
    int total = equil + frames * spf;
    double imp = 0; static int hits[MAXN]; int nh = 0;
    forces();
    for (int s = 0; s < total; s++) {
        if (mix && s >= equil + nw * spf) wallon = 0;
        for (int i = 0; i < N; i++) {
            if (!alive[i]) continue;
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            x[i] += dt * vx[i]; y[i] += dt * vy[i];
            if (x[i] < 0.5) { x[i] = 1.0 - x[i]; vx[i] = fabs(vx[i]); }
            if (x[i] > Lx - 0.5) { x[i] = 2 * (Lx - 0.5) - x[i]; if (vx[i] > 0) { imp += 2 * vx[i]; if (s >= equil && nh < MAXN) hits[nh++] = id[i]; } vx[i] = -fabs(vx[i]); }
            if (y[i] < 0.5) { y[i] = 1.0 - y[i]; vy[i] = fabs(vy[i]); }
            if (wallon) {       // 仕切り（動く壁として跳ね返す）
                if (!side[i] && x[i] > xw - 0.5) { double rel = vx[i] - vw; if (rel > 0) { vx[i] = vw - rel; Fl += 2 * rel; } x[i] = 2 * (xw - 0.5) - x[i]; }
                if (side[i] && x[i] < xw + 0.5) { double rel = vx[i] - vw; if (rel < 0) { vx[i] = vw - rel; Fr -= 2 * rel; } x[i] = 2 * (xw + 0.5) - x[i]; }
            }
            if (y[i] > Ly - 0.5) {
                if (evap && s >= equil) alive[i] = 0;           // 外へ飛び出した
                else { y[i] = 2 * (Ly - 0.5) - y[i]; vy[i] = -fabs(vy[i]); }
            }
        }
        if (mix && Mw > 0 && s < equil) { vw += (Fl - Fr) / Mw; vw *= 0.995; xw += vw * dt; }
        else vw = 0;
        Fl = Fr = 0;
        if (mix && s == equil) fprintf(stderr, "wall %.4f\n", xw);
        forces();
        int thermo = (!gas && !evap && !closed && !nve && !mix) || s < equil;
        double Tt = T0;
        if (ramp && s >= equil) Tt = T0 + (T1 - T0) * (double)(s - equil) / (frames * spf);
        for (int i = 0; i < N; i++) {
            if (!alive[i]) continue;
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            if (thermo) {
                double Ti = (mix && side[i]) ? T1 : Tt;
                double c1 = exp(-1.0 * dt), c2 = sqrt((1 - c1 * c1) * Ti);
                vx[i] = c1 * vx[i] + c2 * gauss(); vy[i] = c1 * vy[i] + c2 * gauss();
            }
        }
        if (s == equil - 1) imp = 0;
        if (s >= equil && (s - equil) % spf == spf - 1) {
            int n = 0; for (int i = 0; i < N; i++) if (alive[i]) n++;
            fwrite(&n, 4, 1, out);
            for (int i = 0; i < N; i++) if (alive[i]) {
                float p[2] = {(float)x[i], (float)y[i]}; float v = (float)sqrt(vx[i] * vx[i] + vy[i] * vy[i]);
                fwrite(p, 4, 2, out); fwrite(&id[i], 4, 1, out); fwrite(&v, 4, 1, out);
            }
            fwrite(&nh, 4, 1, out); fwrite(hits, 4, nh, out);
            float fi = (float)imp; fwrite(&fi, 4, 1, out);
            nh = 0; imp = 0;
        }
    }
    fclose(out);
    return 0;
}
