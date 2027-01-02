// 3次元の分子動力学：表面のある結晶と、表面のない結晶に、同じ速さで熱を加えてとかし比べる。「1分間でわかる科学」用。
// 単位は md2e.c・melt3.c と同じ（直径σ=1、引き合う強さε=1、質量=1、ボルツマン定数=1）。温度 T = 運動エネルギーの平均×2/3。
// 使い方: melt3s <mode> <nx> <ny> <nz> <a> <T0> <power> <frames> <steps/frame> <seed> <out.bin> [Ly]
//   面心立方格子（nx×ny×nz 個の単位胞、格子の一辺 a、4nx·ny·nz 個の分子）を温度 T0 で落ち着かせ、
//   そのあと毎ステップ「power×dt」だけ全体の運動エネルギーを増やす（速さを同じ割合で少し大きくする）＝熱を一定の速さで均等に加える。
//   bulk : 上下・左右・前後すべてつながった境界（周期境界）。どこにも表面がない結晶（大きな結晶の内部を切り出したもの）。
//          圧力がほぼ0に保たれるよう、箱の大きさを押す力に合わせてゆっくり変える（ベレンゼンの方法。とけて体積が増えても押し合わない）。
//   slab : 左右・前後はつながった境界で、上下は真空（高さ Ly の箱の上下の壁は遠くにある）。上と下に表面がある板状の結晶。
//          左右・前後の箱の長さは a·nx・a·nz に固定（a は bulk の計算で融点近くの格子の一辺にそろえる）。
//   落ち着かせる間（20000ステップ）は温度 T0 に保つ。重力なし。y が上下。
// 出力（1フレームごと）:
//   int32 n, n×(float x, float y, float z, float 速さ), float 運動エネルギーの合計, float 位置のエネルギーの合計, float 加えた熱の合計,
//   float Lx, float Ly, float Lz（箱の大きさ）
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 4000
static double x[MAXN], y[MAXN], z[MAXN], vx[MAXN], vy[MAXN], vz[MAXN], fx[MAXN], fy[MAXN], fz[MAXN];
static int N, pery;
static double Lx, Ly, Lz, PE, VIR;
static const double RC = 2.5, RC2 = 6.25;
static double ECUT;

static unsigned long long rs = 88172645463325252ULL;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
static double gauss(void) { double u = urand() + 1e-12, v = urand(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }

#define MAXC 200000
static int head[MAXC], nxt[MAXN];
static void forces(void) {
    int ncx = (int)(Lx / RC), ncy = (int)(Ly / RC), ncz = (int)(Lz / RC);
    if (ncx < 3 || ncz < 3 || (pery && ncy < 3)) { fprintf(stderr, "box too small\n"); exit(1); }
    if (ncy < 1) ncy = 1;
    for (int c = 0; c < ncx * ncy * ncz; c++) head[c] = -1;
    PE = 0; VIR = 0;
    for (int i = 0; i < N; i++) {
        fx[i] = fy[i] = fz[i] = 0;
        int cx = (int)(x[i] / Lx * ncx), cy = (int)(y[i] / Ly * ncy), cz = (int)(z[i] / Lz * ncz);
        if (cx < 0) cx = 0; if (cx >= ncx) cx = ncx - 1; if (cy < 0) cy = 0; if (cy >= ncy) cy = ncy - 1; if (cz < 0) cz = 0; if (cz >= ncz) cz = ncz - 1;
        int c = (cz * ncy + cy) * ncx + cx; nxt[i] = head[c]; head[c] = i;
    }
    for (int cz = 0; cz < ncz; cz++) for (int cy = 0; cy < ncy; cy++) for (int cx = 0; cx < ncx; cx++)
        for (int i = head[(cz * ncy + cy) * ncx + cx]; i >= 0; i = nxt[i])
            for (int dz = -1; dz <= 1; dz++) for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
                int ax = (cx + dx + ncx) % ncx, ay = cy + dy, az = (cz + dz + ncz) % ncz;
                if (pery) ay = (ay + ncy) % ncy; else if (ay < 0 || ay >= ncy) continue;
                for (int j = head[(az * ncy + ay) * ncx + ax]; j >= 0; j = nxt[j]) {
                    if (j <= i) continue;
                    double rx = x[i] - x[j], ry = y[i] - y[j], rz = z[i] - z[j];
                    rx -= Lx * rint(rx / Lx); rz -= Lz * rint(rz / Lz); if (pery) ry -= Ly * rint(ry / Ly);
                    double r2 = rx * rx + ry * ry + rz * rz;
                    if (r2 >= RC2) continue;
                    if (r2 < 0.64) r2 = 0.64;
                    double i2 = 1 / r2, i6 = i2 * i2 * i2, f = 24 * i6 * (2 * i6 - 1) * i2;
                    PE += 4 * i6 * (i6 - 1) - ECUT; VIR += f * r2;
                    fx[i] += f * rx; fy[i] += f * ry; fz[i] += f * rz; fx[j] -= f * rx; fy[j] -= f * ry; fz[j] -= f * rz;
                }
            }
}

int main(int argc, char **argv) {
    if (argc < 12) { fprintf(stderr, "usage: melt3s mode nx ny nz a T0 power frames spf seed out [Ly]\n"); return 1; }
    int bulk = !strcmp(argv[1], "bulk");
    int nx = atoi(argv[2]), ny = atoi(argv[3]), nz = atoi(argv[4]);
    double a0 = atof(argv[5]), T0 = atof(argv[6]), P = atof(argv[7]);
    int frames = atoi(argv[8]), spf = atoi(argv[9]);
    rs ^= (unsigned long long)atoi(argv[10]) * 2654435761ULL;
    FILE *out = fopen(argv[11], "wb");
    pery = bulk;
    Lx = nx * a0; Lz = nz * a0; Ly = bulk ? ny * a0 : (argc > 12 ? atof(argv[12]) : ny * a0 * 2.5);
    { double i6 = 1 / pow(RC2, 3); ECUT = 4 * i6 * (i6 - 1); }
    const double dt = 0.004;
    const double bx[4] = {0, .5, .5, 0}, by[4] = {0, .5, 0, .5}, bz[4] = {0, 0, .5, .5};
    double oy = bulk ? a0 / 4 : Ly / 2 - ny * a0 / 2 + a0 / 4;
    N = 0;
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) for (int k = 0; k < nz; k++) for (int b = 0; b < 4; b++) {
        if (N >= MAXN) break;
        x[N] = a0 / 4 + (i + bx[b]) * a0; y[N] = oy + (j + by[b]) * a0; z[N] = a0 / 4 + (k + bz[b]) * a0;
        vx[N] = sqrt(T0) * gauss(); vy[N] = sqrt(T0) * gauss(); vz[N] = sqrt(T0) * gauss(); N++;
    }
    int equil = 20000, total = equil + frames * spf;
    double Q = 0;
    forces();
    for (int s = 0; s < total; s++) {
        for (int i = 0; i < N; i++) {
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i]; vz[i] += 0.5 * dt * fz[i];
            x[i] += dt * vx[i]; y[i] += dt * vy[i]; z[i] += dt * vz[i];
            if (x[i] < 0) x[i] += Lx; if (x[i] >= Lx) x[i] -= Lx;
            if (z[i] < 0) z[i] += Lz; if (z[i] >= Lz) z[i] -= Lz;
            if (bulk) { if (y[i] < 0) y[i] += Ly; if (y[i] >= Ly) y[i] -= Ly; }
            else {
                if (y[i] < 0.5) { y[i] = 1.0 - y[i]; vy[i] = fabs(vy[i]); }
                if (y[i] > Ly - 0.5) { y[i] = 2 * (Ly - 0.5) - y[i]; vy[i] = -fabs(vy[i]); }
            }
        }
        forces();
        double KE = 0;
        for (int i = 0; i < N; i++) {
            vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i]; vz[i] += 0.5 * dt * fz[i];
            if (s < equil) {
                double c1 = exp(-1.0 * dt), c2 = sqrt((1 - c1 * c1) * T0);
                vx[i] = c1 * vx[i] + c2 * gauss(); vy[i] = c1 * vy[i] + c2 * gauss(); vz[i] = c1 * vz[i] + c2 * gauss();
            }
            KE += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
        }
        if (bulk) {       // 圧力をほぼ0に保つ（箱と分子の位置を同じ割合で少しだけ大きく・小さくする）
            double V = Lx * Ly * Lz, Pr = (2 * KE + VIR) / (3 * V);
            double mu = 1 + 1.5e-4 * Pr; if (mu > 1.002) mu = 1.002; if (mu < 0.998) mu = 0.998;
            Lx *= mu; Ly *= mu; Lz *= mu;
            for (int i = 0; i < N; i++) { x[i] *= mu; y[i] *= mu; z[i] *= mu; }
        }
        if (s >= equil && P > 0) {
            double dE = P * dt, f = sqrt((KE + dE) / KE);
            for (int i = 0; i < N; i++) { vx[i] *= f; vy[i] *= f; vz[i] *= f; }
            KE += dE; Q += dE;
        }
        if (s >= equil && (s - equil) % spf == spf - 1) {
            fwrite(&N, 4, 1, out);
            for (int i = 0; i < N; i++) {
                float p[4] = {(float)x[i], (float)y[i], (float)z[i], (float)sqrt(vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i])};
                fwrite(p, 4, 4, out);
            }
            float e[6] = {(float)KE, (float)PE, (float)Q, (float)Lx, (float)Ly, (float)Lz}; fwrite(e, 4, 6, out);
        }
    }
    fclose(out);
    return 0;
}
