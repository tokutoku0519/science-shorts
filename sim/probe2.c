// 2次元の分子動力学：温かい液体（水の模式）の中に、冷たい小さな固体（温度計の先の模式）を入れる。「1分間でわかる科学」用。
// 単位は md2e.c と同じ（直径σ=1、引き合う強さε=1、質量=1、ボルツマン定数=1）。温度 T = 運動エネルギーの平均（2次元）。
// 使い方: probe2 <N液体> <Lx> <Ly> <R> <Tw> <Tp> <epsBB> <frames> <steps/frame> <seed> <out.bin>
//   箱の真ん中に半径 R の円の中へ三角格子で固体の分子（番号 0〜NB-1）を並べ、残りの場所に液体の分子を N 個まで並べる。
//   固体どうしは強く引き合う（epsBB）。固体と液体・液体どうしは ε=1。
//   落ち着かせる間（equil ステップ）は、固体と液体は力をおよぼし合わず（液体は円の外に見えない壁で押し返す＝熱が移らない）、
//   液体を Tw、固体を Tp に別々に保つ。後半で壁を外し、固体と液体の力をゆっくり強めて触れさせる（この間は固体を強く Tp に保つ）。
//   落ち着かせ終わった瞬間＝温度計を入れた瞬間として、ここから外から何もしない。
//   そのあとは外から何もしない（エネルギー一定）。ぶつかり合いだけで動きの激しさが受け渡される。
//   固体は、全体の重心だけを真ん中にゆるいばねで引き留める（温度計を手で支えている代わり。分子どうしの動きには影響しない）。
// 出力（1フレームごと。md2e.c と同じ形式で peek2.load2 で読める）:
//   int32 n, n×(float x, float y, int32 id, float 速さ), int32 0, float 0
//   標準エラーに固体の分子の数 NB を出す
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define MAXN 4000
static double x[MAXN], y[MAXN], vx[MAXN], vy[MAXN], fx[MAXN], fy[MAXN];
static int N, NB;
static double Lx, Ly, EBB, RW, LAM = 1; static int sep;
static const double RC = 2.5, RC2 = 6.25;

static unsigned long long rs = 88172645463325252ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
static double gauss(void) { double u = urand() + 1e-12, v = urand(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }

#define MAXC 40000
static int head[MAXC], nxt[MAXN];
static void forces(void) {
    int ncx = (int)(Lx / RC), ncy = (int)(Ly / RC);
    for (int c = 0; c < ncx * ncy; c++) head[c] = -1;
    for (int i = 0; i < N; i++) {
        fx[i] = fy[i] = 0;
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
                    if (sep && (i < NB) != (j < NB)) continue;
                    double rx = x[i] - x[j], ry = y[i] - y[j], r2 = rx * rx + ry * ry;
                    if (r2 >= RC2) continue;
                    if (r2 < 0.64) r2 = 0.64;
                    double e = (i < NB && j < NB) ? EBB : ((i < NB) != (j < NB) ? LAM : 1.0);
                    double i2 = 1 / r2, i6 = i2 * i2 * i2, f = 24 * e * i6 * (2 * i6 - 1) * i2;
                    fx[i] += f * rx; fy[i] += f * ry; fx[j] -= f * rx; fy[j] -= f * ry;
                }
            }
    // 落ち着かせる間は、液体を円の外に押し返す見えない壁（固体と液体は力をおよぼし合わない＝熱が移らない）
    if (sep) for (int i = NB; i < N; i++) {
        double dx = x[i] - Lx / 2, dy = y[i] - Ly / 2, r = sqrt(dx * dx + dy * dy), d = r - RW;
        if (d < 1.122) { if (d < 0.8) d = 0.8; double i6 = pow(d, -6), f = 24 * i6 * (2 * i6 - 1) / d; fx[i] += f * dx / r; fy[i] += f * dy / r; }
    }
    // 固体の重心をゆるいばねで真ん中に引き留める（全員に同じ力を分ける）
    double cxm = 0, cym = 0;
    for (int i = 0; i < NB; i++) { cxm += x[i]; cym += y[i]; }
    cxm /= NB; cym /= NB;
    double k = 2.0, gx = -k * (cxm - Lx / 2) / NB * NB, gy = -k * (cym - Ly / 2) / NB * NB;
    for (int i = 0; i < NB; i++) { fx[i] += gx / NB; fy[i] += gy / NB; }
}

int main(int argc, char **argv) {
    if (argc < 12) { fprintf(stderr, "usage: probe2 N Lx Ly R Tw Tp epsBB frames spf seed out\n"); return 1; }
    int NL = atoi(argv[1]); Lx = atof(argv[2]); Ly = atof(argv[3]);
    double R = atof(argv[4]), Tw = atof(argv[5]), Tp = atof(argv[6]); EBB = atof(argv[7]);
    int frames = atoi(argv[8]), spf = atoi(argv[9]);
    rs ^= (unsigned long long)atoi(argv[10]) * 2654435761ULL;
    FILE *out = fopen(argv[11], "wb");
    const double dt = 0.004, a = 1.10;          // 固体の三角格子の間隔（強く引き合う固体の落ち着く間隔に近い）
    N = 0;
    for (int r = -20; r <= 20; r++) for (int c = -20; c <= 20; c++) {
        double px = (c + 0.5 * (r & 1)) * a, py = r * a * sqrt(3) / 2;
        if (px * px + py * py <= R * R) { x[N] = Lx / 2 + px; y[N] = Ly / 2 + py; N++; }
    }
    NB = N;
    fprintf(stderr, "NB %d\n", NB);
    int cols = (int)((Lx - 1) / 1.12);
    for (int r = 0; N < NB + NL; r++) {
        double py = 0.8 + r * 0.97; if (py > Ly - 0.6) break;
        for (int c = 0; c < cols && N < NB + NL; c++) {
            double px = 0.8 + c * 1.12 + (r % 2) * 0.56;
            double dx = px - Lx / 2, dy = py - Ly / 2;
            if (sqrt(dx * dx + dy * dy) < R + 1.0) continue;
            x[N] = px; y[N] = py; N++;
        }
    }
    fprintf(stderr, "NL %d\n", N - NB);
    for (int i = 0; i < N; i++) { double T = i < NB ? Tp : Tw; vx[i] = sqrt(T) * gauss(); vy[i] = sqrt(T) * gauss(); }
    int equil = 30000, total = equil + frames * spf;
    RW = R + 0.3; sep = 1;
    forces();
    for (int s = 0; s < total; s++) {
        // 触れさせる準備：落ち着かせる間の後半で見えない壁を外し、固体と液体の力を 0 から 1 へゆっくり強める。
        // 触れた所で引き合って出るエネルギー（ぬれるときの熱）は、この間だけ温度を保つ仕組みが吸い取る。固体は強く Tp に保つ
        if (s == equil - 12000) sep = 0;
        LAM = s < equil - 12000 ? 0 : fmin(1.0, (s - (equil - 12000)) / 6000.0);
        for (int i = 0; i < N; i++) {
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            x[i] += dt * vx[i]; y[i] += dt * vy[i];
            if (x[i] < 0.5) { x[i] = 1.0 - x[i]; vx[i] = fabs(vx[i]); }
            if (x[i] > Lx - 0.5) { x[i] = 2 * (Lx - 0.5) - x[i]; vx[i] = -fabs(vx[i]); }
            if (y[i] < 0.5) { y[i] = 1.0 - y[i]; vy[i] = fabs(vy[i]); }
            if (y[i] > Ly - 0.5) { y[i] = 2 * (Ly - 0.5) - y[i]; vy[i] = -fabs(vy[i]); }
        }
        forces();
        for (int i = 0; i < N; i++) {
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            if (s < equil) {     // 落ち着かせる間だけ、液体と固体を別々の温度に保つ
                double T = i < NB ? Tp : Tw, c1 = exp(-(i < NB && !sep ? 20.0 : 1.0) * dt), c2 = sqrt((1 - c1 * c1) * T);
                vx[i] = c1 * vx[i] + c2 * gauss(); vy[i] = c1 * vy[i] + c2 * gauss();
            }
        }
        if (s == equil) {   // 温度計を入れた瞬間＝ここから外から何もしない
            double kb = 0, ka = 0; for (int i = 0; i < N; i++) { double e = 0.5 * (vx[i] * vx[i] + vy[i] * vy[i]); if (i < NB) kb += e; else ka += e; }
            fprintf(stderr, "T0 probe %.3f liquid %.3f\n", kb / NB, ka / (N - NB));
        }
        if (s >= equil && (s - equil) % spf == spf - 1) {
            fwrite(&N, 4, 1, out);
            for (int i = 0; i < N; i++) {
                float p[2] = {(float)x[i], (float)y[i]}; float v = (float)sqrt(vx[i] * vx[i] + vy[i] * vy[i]);
                fwrite(p, 4, 2, out); fwrite(&i, 4, 1, out); fwrite(&v, 4, 1, out);
            }
            int z = 0; float fz = 0; fwrite(&z, 4, 1, out); fwrite(&fz, 4, 1, out);
        }
    }
    fclose(out);
    return 0;
}
