/* 4. sahne: kozmik ağ. Parçacıklar yerel yoğunluğa göre boy ve renk alır; büyük lekeler küçük tuvallere basılıp büyütülür. */
#include "ortak.h"
#define M 14
#define NB 288
#define SV 6
static float *S[M]; static long n; static float cik[M] = {.0467,.0734,.104,.139,.176,.222,.277,.333,.407,.481,.583,.703,.842,1.};
int main(int ac, char **av) {
  int k0 = atoi(av[1]), k1 = atoi(av[2]), ad = atoi(av[3]); float SN = 11.5f;
  for (int j = 0; j < M; j++) { char f[32]; sprintf(f, "s%02d.npy", j); FILE *p = fopen(f, "rb"); if (!p) { fprintf(stderr, "yok %s\n", f); return 1; } fseek(p, 0, SEEK_END); long b = ftell(p) - 128; n = b / 16; S[j] = malloc(b); fseek(p, 128, SEEK_SET); if (fread(S[j], 1, b, p) != (size_t)b) return 1; fclose(p); }
  F = malloc(sizeof(float) * 3 * W * H); float *B[2][SV]; int bw[SV], bh[SV]; for (int l = 0; l < SV; l++) { bw[l] = (W >> l) + 8; bh[l] = (H >> l) + 8; for (int q = 0; q < 2; q++) B[q][l] = malloc(sizeof(float) * 3 * bw[l] * bh[l]); }
  for (int kare = k0; kare < k1; kare += ad) {
    float t = kare / (float)FPS, u = t / SN, a = mix(.075f, .52f, powf(ss(-.12f, 1.02f, u), 1.35f)); int j = 0; while (j < M - 2 && cik[j+1] < a) j++; float w = cl((a - cik[j]) / (cik[j+1] - cik[j]), 0, 1); float *P = S[j], *R = S[j+1];
    float az = .35f + .055f * t, el = .30f + .02f * t, uz = mix(262, 178, ss(0, 1, u)), odak = W * .98f; V ge = v3(cosf(el) * sinf(az), sinf(el), cosf(el) * cosf(az)), sag = nrm(cross(v3(0,1,0), ge)), yuk = cross(ge, sag); V me = v3(144, 150, 140);
    for (int q = 0; q < 2; q++) for (int l = 0; l < SV; l++) memset(B[q][l], 0, sizeof(float) * 3 * bw[l] * bh[l]);
    #pragma omp parallel for num_threads(2) schedule(static)
    for (int q = 0; q < 2; q++) for (long p = q; p < n; p += 2) {
      float ro = mix(P[4*p+3], R[4*p+3], w); V x = v3(mix(P[4*p], R[4*p], w), mix(P[4*p+1], R[4*p+1], w), mix(P[4*p+2], R[4*p+2], w)); x = sub(x, me); x.x -= NB * floorf(x.x / NB + .5f); x.y -= NB * floorf(x.y / NB + .5f); x.z -= NB * floorf(x.z / NB + .5f);
      float d = uz + dot(x, ge); if (d < 60) continue; float s = odak / d, X = W * .5f + s * dot(x, sag), Y = H * .5f - s * dot(x, yuk); float dz = dot(x, ge), ag = expf(-dz * dz / (2 * 34.f * 34.f)) * ss(-125, -60, -fabsf(dz));  if (ag <= 0) continue;
      float h = 1.75f * powf(10, -ro / 3); h = cl(h, .30f, 5.f); float sg = h * s * .62f; if (sg < .75f) sg = .75f; if (X < -3*sg || Y < -3*sg || X > W + 3*sg || Y > H + 3*sg) continue;
      V c = vmix(v3(.035f, .055f, .19f), v3(.13f, .13f, .42f), ss(-1, .1f, ro)); c = vmix(c, v3(.36f, .235f, .60f), ss(.0f, .8f, ro)); c = vmix(c, v3(1.05f, .50f, .30f), ss(.7f, 1.6f, ro)); c = vmix(c, v3(1.9f, 1.45f, .92f), ss(1.5f, 2.5f, ro));
      c = mul(c, ag * s * s * .030f / (2 * PI * sg * sg) * (1 + 1.6f * ss(1.9f, 3.0f, ro)));
      int l = 0; float g = sg; while (g >= 2 && l < SV - 1) { g *= .5f; l++; } float o = 1.f / (1 << l), xx = X * o + 4, yy = Y * o + 4; int r = (int)(2.5f * g) + 1, x0 = (int)xx - r, x1 = (int)xx + r, y0 = (int)yy - r, y1 = (int)yy + r; if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0; if (x1 >= bw[l]) x1 = bw[l] - 1; if (y1 >= bh[l]) y1 = bh[l] - 1; float e = -.5f / (g*g), wx[16]; if (x1 - x0 > 15) continue; for (int i = x0; i <= x1; i++) { float dx = i + .5f - xx; wx[i-x0] = expf(e*dx*dx); }
      for (int yq = y0; yq <= y1; yq++) { float dy = yq + .5f - yy, wy = expf(e*dy*dy); float *f = B[q][l] + ((long)yq * bw[l] + x0) * 3; for (int i = 0; i <= x1 - x0; i++, f += 3) { float v = wy * wx[i]; f[0] += c.x * v; f[1] += c.y * v; f[2] += c.z * v; } }
    }
    #pragma omp parallel for
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { float c[3] = {0,0,0};
      for (int l = 0; l < SV; l++) { float o = 1.f / (1 << l), X = (x + .5f) * o + 3.5f, Y = (y + .5f) * o + 3.5f; int i = X, jj = Y; float uu = X - i, vv = Y - jj; if (l == 0) uu = vv = 0; for (int q = 0; q < 2; q++) { float *p = B[q][l] + ((long)jj * bw[l] + i) * 3, *r = p + 3 * bw[l]; for (int k = 0; k < 3; k++) c[k] += mix(mix(p[k], p[k+3], uu), mix(r[k], r[k+3], uu), vv); } }
      float L = .3f * c[0] + .45f * c[1] + .25f * c[2], g = powf(L * 1.0f + 1e-6f, -.30f); g = g > 6 ? 6 : g; float *f = F + ((long)y * W + x) * 3; float tb = ss(0, .05f, L); for (int k = 0; k < 3; k++) f[k] = c[k] * g * mix(.55f, 1, tb); }
    parla(.9f, .35f, .28f, .16f); yaz(kare, .34f); fprintf(stderr, "\r%d a=%.2f ", kare, a);
  }
}
