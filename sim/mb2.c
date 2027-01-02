// 2次元の水のモデル（メルセデス・ベンツ模型：Ben-Naim 1971、Silverstein・Haymet・Dill 1998）の分子動力学。「1分間でわかる科学」用。
// 1つの水分子＝円板＋120°ずつの3本の腕。腕どうしが向き合って距離 r_HB=1 のときだけ強く引き合う（水素結合）。
//   U_HB = ε_HB · G(r−1) · Σ_k G(a_ik·u−1) · Σ_l G(a_jl·u+1)、G(x)=exp(−x²/2σ²)、σ=0.085、ε_HB=−1
//   ほかに、向きによらない弱い引き合い（レナード＝ジョーンズ、ε=0.1、σ_LJ=0.7）
// 単位：ε_HB=1、r_HB=1、質量=1、ボルツマン定数=1。温度・圧力はこの単位系（実際の℃・気圧ではない）。
// 分子は位置と向き θ の両方で動く（慣性モーメント I）。全方向つながった境界（周期境界）。
// 使い方: mb2 <nx> <ny> <T0> <T1> <P> <equil> <frames> <steps/frame> <seed> <out.bin>
//   はじめに六角形の網目（氷の並び：となりとの距離 1、腕が向き合う向き）に 2·nx·ny 個を並べる。
//   equil ステップは温度 T0 で落ち着かせ、そのあと frames×steps の間に温度の目標を T0 から T1 へ少しずつ変える。
//   圧力が P になるよう、箱の大きさを押す力に合わせてゆっくり変える（ベレンゼンの方法。縦と横は別々に）。温度はランジュバン法で保つ。
//   追加の引数 pre（>0）：はじめに pre ステップだけ温度0.27で温めて氷をとかし（液体にし）、そのあと上の手順に進む。
// 出力（1フレームごと）: int32 n, n×(float x, float y, float θ, float 速さ), float Lx, float Ly, float 温度の目標, float 水素結合のエネルギーの合計
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define MAXN 3000
static double x[MAXN], y[MAXN], th[MAXN], vx[MAXN], vy[MAXN], w[MAXN], fx[MAXN], fy[MAXN], tq[MAXN];
static int N;
static double Lx, Ly, EHB, VXX, VYY;
static const double SG = 0.085, ELJ = 0.1, SLJ = 0.7, RC = 1.75, RC2 = 1.75 * 1.75, INER = 0.05;

static unsigned long long rs = 88172645463325252ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
static double gauss(void) { double u = urand() + 1e-12, v = urand(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }

#define MAXC 40000
static int head[MAXC], nxt[MAXN];
static void pair(int i, int j) {
    double rx = x[j] - x[i], ry = y[j] - y[i];
    rx -= Lx * rint(rx / Lx); ry -= Ly * rint(ry / Ly);
    double r2 = rx * rx + ry * ry;
    if (r2 >= RC2) return;
    double r = sqrt(r2); if (r < 0.3) r = 0.3;
    double ux = rx / r, uy = ry / r, Fx = 0, Fy = 0;         // F = j が受ける力（i は −F）
    // レナード＝ジョーンズ
    { double s2 = SLJ * SLJ / (r * r), s6 = s2 * s2 * s2, f = 24 * ELJ * s6 * (2 * s6 - 1) / r; Fx += f * ux; Fy += f * uy; }
    // 水素結合
    double dr = r - 1.0;
    if (fabs(dr) < 6 * SG) {
        double A = exp(-dr * dr / (2 * SG * SG)), Ap = -dr / (SG * SG) * A;
        double Bi = 0, Bj = 0, dBi_t = 0, dBj_t = 0, gBix = 0, gBiy = 0, gBjx = 0, gBjy = 0;
        for (int k = 0; k < 3; k++) {
            double ti = th[i] + k * 2 * M_PI / 3, ax = cos(ti), ay = sin(ti);
            double c = ax * ux + ay * uy, g = exp(-(c - 1) * (c - 1) / (2 * SG * SG)), gp = -(c - 1) / (SG * SG) * g;
            Bi += g; dBi_t += gp * (-sin(ti) * ux + cos(ti) * uy);
            gBix += gp * (ax - c * ux) / r; gBiy += gp * (ay - c * uy) / r;     // d(c)/d(r_j) = (a − c u)/r
            double tj = th[j] + k * 2 * M_PI / 3, bx = cos(tj), by = sin(tj);
            double e = bx * ux + by * uy, h = exp(-(e + 1) * (e + 1) / (2 * SG * SG)), hp = -(e + 1) / (SG * SG) * h;
            Bj += h; dBj_t += hp * (-sin(tj) * ux + cos(tj) * uy);
            gBjx += hp * (bx - e * ux) / r; gBjy += hp * (by - e * uy) / r;
        }
        double E = -1.0 * A * Bi * Bj;
        EHB += E;
        // dE/d(r_j)
        double dEx = -1.0 * (Ap * ux * Bi * Bj + A * gBix * Bj + A * Bi * gBjx);
        double dEy = -1.0 * (Ap * uy * Bi * Bj + A * gBiy * Bj + A * Bi * gBjy);
        Fx -= dEx; Fy -= dEy;
        tq[i] -= -1.0 * A * dBi_t * Bj; tq[j] -= -1.0 * A * Bi * dBj_t;
    }
    fx[j] += Fx; fy[j] += Fy; fx[i] -= Fx; fy[i] -= Fy;
    VXX += rx * Fx; VYY += ry * Fy;
}

static void forces(void) {
    int ncx = (int)(Lx / RC), ncy = (int)(Ly / RC);
    if (ncx < 3 || ncy < 3) { fprintf(stderr, "box too small\n"); exit(1); }
    for (int c = 0; c < ncx * ncy; c++) head[c] = -1;
    EHB = VXX = VYY = 0;
    for (int i = 0; i < N; i++) {
        fx[i] = fy[i] = tq[i] = 0;
        int cx = (int)(x[i] / Lx * ncx), cy = (int)(y[i] / Ly * ncy);
        if (cx < 0) cx = 0; if (cx >= ncx) cx = ncx - 1; if (cy < 0) cy = 0; if (cy >= ncy) cy = ncy - 1;
        int c = cy * ncx + cx; nxt[i] = head[c]; head[c] = i;
    }
    for (int cy = 0; cy < ncy; cy++) for (int cx = 0; cx < ncx; cx++)
        for (int i = head[cy * ncx + cx]; i >= 0; i = nxt[i])
            for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
                int ax = (cx + dx + ncx) % ncx, ay = (cy + dy + ncy) % ncy;
                for (int j = head[ay * ncx + ax]; j >= 0; j = nxt[j]) if (j > i) pair(i, j);
            }
}

int main(int argc, char **argv) {
    if (argc < 11) { fprintf(stderr, "usage: mb2 nx ny T0 T1 P equil frames spf seed out\n"); return 1; }
    int nx = atoi(argv[1]), ny = atoi(argv[2]);
    double T0 = atof(argv[3]), T1 = atof(argv[4]), P0 = atof(argv[5]);
    int equil = atoi(argv[6]), frames = atoi(argv[7]), spf = atoi(argv[8]);
    rs ^= (unsigned long long)atoi(argv[9]) * 2654435761ULL;
    FILE *out = fopen(argv[10], "wb");
    int pre = argc > 11 ? atoi(argv[11]) : 0;
    // 六角形の網目（蜂の巣）：長方形の単位胞 (√3, 3) に4個。となりとの距離 1
    double s3 = sqrt(3.0);
    Lx = nx * s3; Ly = ny * 3.0; N = 0;
    const double bx[4] = {0, s3 / 2, s3 / 2, 0}, by[4] = {0, 0.5, 1.5, 2.0};
    // 腕の向き：A・C は 30°,150°,270°、B・D は 90°,210°,330°（どれも、となりの分子の方向を向く）
    const double bt[4] = {M_PI / 6, M_PI / 2, M_PI / 6, M_PI / 2};
    for (int i = 0; i < nx; i++) for (int j = 0; j < ny; j++) for (int b = 0; b < 4; b++) {
        x[N] = (i + 0.25) * s3 + bx[b]; y[N] = j * 3.0 + 0.25 + by[b]; th[N] = bt[b]; N++;
    }
    fprintf(stderr, "N %d Lx %.3f Ly %.3f\n", N, Lx, Ly);
    for (int k = 0; k < N; k++) { vx[k] = sqrt(T0) * gauss(); vy[k] = sqrt(T0) * gauss(); w[k] = sqrt(T0 / INER) * gauss(); }
    const double dt = 0.001;
    int total = pre + equil + frames * spf;
    forces();
    for (int ss = 0; ss < total; ss++) {
        int s = ss - pre;
        for (int i = 0; i < N; i++) {
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i]; w[i] += 0.5 * dt * tq[i] / INER;
            x[i] += dt * vx[i]; y[i] += dt * vy[i]; th[i] += dt * w[i];
            if (x[i] < 0) x[i] += Lx; if (x[i] >= Lx) x[i] -= Lx;
            if (y[i] < 0) y[i] += Ly; if (y[i] >= Ly) y[i] -= Ly;
        }
        forces();
        double Tt = s < 0 ? 0.27 : s < equil ? T0 : T0 + (T1 - T0) * (double)(s - equil) / ((double)frames * spf);
        double KX = 0, KY = 0;
        for (int i = 0; i < N; i++) {
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i]; w[i] += 0.5 * dt * tq[i] / INER;
            double c1 = exp(-2.0 * dt), c2 = sqrt((1 - c1 * c1) * Tt);
            vx[i] = c1 * vx[i] + c2 * gauss(); vy[i] = c1 * vy[i] + c2 * gauss(); w[i] = c1 * w[i] + c2 / sqrt(INER) * gauss();
            KX += vx[i] * vx[i]; KY += vy[i] * vy[i];
        }
        {   // 圧力を P0 に保つ（縦と横を別々に）
            double V = Lx * Ly, Pxx = (KX + VXX) / V, Pyy = (KY + VYY) / V;
            double mx = 1 + 2e-3 * (Pxx - P0), my = 1 + 2e-3 * (Pyy - P0);
            if (mx > 1.001) mx = 1.001; if (mx < 0.999) mx = 0.999; if (my > 1.001) my = 1.001; if (my < 0.999) my = 0.999;
            Lx *= mx; Ly *= my;
            for (int i = 0; i < N; i++) { x[i] *= mx; y[i] *= my; }
        }
        if (s >= equil && (s - equil) % spf == spf - 1) {
            fwrite(&N, 4, 1, out);
            for (int i = 0; i < N; i++) {
                float p[4] = {(float)x[i], (float)y[i], (float)th[i], (float)sqrt(vx[i] * vx[i] + vy[i] * vy[i])};
                fwrite(p, 4, 4, out);
            }
            float e[4] = {(float)Lx, (float)Ly, (float)Tt, (float)EHB}; fwrite(e, 4, 4, out);
        }
    }
    fclose(out);
    return 0;
}
