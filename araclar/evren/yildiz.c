/* 3: karanlık çağın sonunda ilk yıldızlar. Gaz: kütle çekimi hesabının yoğunluk ızgarası (g4.npy); yıldızlar en yoğun düğümlerde yanar. */
#include "ortak.h"
#define N 288
#define LN 72
#define w2 (W / 2)
#define h2 (H / 2)
#define ODAK 1.05f
#define MY 46
static float *D, *Lk; static V yl[MY]; static float yt[MY], yg[MY];
static inline float al(const float *g, int n, float x, float y, float z) { int i = floorf(x), j = floorf(y), k = floorf(z); float u = x-i, v = y-j, w = z-k; 
  #define MD(a) (((a) % n + n) % n)
  int i0 = MD(i), j0 = MD(j), k0 = MD(k), I = i0+1==n?0:i0+1, J = j0+1==n?0:j0+1, K = k0+1==n?0:k0+1;
  #define G(a,b,c) g[((long)(a)*n+(b))*n+(c)]
  return mix(mix(mix(G(i0,j0,k0), G(I,j0,k0), u), mix(G(i0,J,k0), G(I,J,k0), u), v), mix(mix(G(i0,j0,K), G(I,j0,K), u), mix(G(i0,J,K), G(I,J,K), u), v), w); }
int main(int ac, char **av) {
  int k0 = atoi(av[1]), k1 = atoi(av[2]), ad = atoi(av[3]); doku_kur(4, 8); D = malloc(4L*N*N*N); FILE *f = fopen("g4.npy", "rb"); fseek(f, 128, SEEK_SET); if (fread(D, 4, (long)N*N*N, f) != (size_t)N*N*N) return 1; fclose(f);
  F = malloc(sizeof(float)*3*W*H); float *Q = malloc(sizeof(float)*3*w2*h2); Lk = malloc(sizeof(float)*LN*LN*LN);
  V me = v3(150, 140, 96); float KN = 92;                         /* incelenen küpün kenarı */
  /* en yoğun yerler, aralarında en az 9 hücre */
  int n = N, sy = 0; while (sy < MY) { float en = 0; int b[3] = {0,0,0}; for (int i = me.x-46; i < me.x+46; i++) for (int j = me.y-24; j < me.y+24; j++) for (int k = me.z-26; k < me.z+34; k++) { float q = D[((long)MD(i)*N+MD(j))*N+MD(k)]; if (q <= en) continue; int ok = 1; for (int m = 0; m < sy; m++) { V e = sub(v3(i,j,k), yl[m]); if (dot(e,e) < 34) ok = 0; } if (ok) { en = q; b[0] = i; b[1] = j; b[2] = k; } } yl[sy] = v3(b[0], b[1], b[2]); uint32_t s = hs(sy * 31 + 3); yg[sy] = .30f + 1.0f * powf(fsr(&s), 2); yt[sy] = sy == 5 ? 1.5f : 2.0f + 6.0f * powf(fsr(&s), .8f); sy++; }
  #undef G
  for (int kare = k0; kare < k1; kare += ad) {
    float t = kare / (float)FPS; float P[MY]; for (int m = 0; m < MY; m++) { float e = t - yt[m]; uint32_t s = hs(m + 9); P[m] = e < 0 ? 0 : yg[m] * (ss(0, 1.1f, e) + 1.5f * expf(-3.2f * e) * ss(0, .12f, e)) * (1 + .05f * sinf(5 * t + 6 * fsr(&s))); }
    #pragma omp parallel for
    for (int i = 0; i < LN; i++) for (int j = 0; j < LN; j++) for (int k = 0; k < LN; k++) { V p = add(me, v3((i + .5f) / LN * KN - KN/2, (j + .5f) / LN * KN - KN/2, (k + .5f) / LN * KN - KN/2)); float l = 0; for (int m = 0; m < MY; m++) if (P[m] > 0) { V e = sub(p, yl[m]); float r2 = dot(e, e); l += P[m] * expf(-sqrtf(r2) / 15) / (r2 + 1.3f); } Lk[(i*LN + j)*LN + k] = l; }
    float az = .10f + .016f * t; V ge = v3(sinf(az), .07f, -cosf(az)); ge = nrm(ge); V sag = nrm(cross(ge, v3(0,1,0))), yk = cross(sag, ge); V goz = sub(me, mul(ge, 74 - 1.7f * t));
    #pragma omp parallel for schedule(dynamic, 6)
    for (int y = 0; y < h2; y++) for (int x = 0; x < w2; x++) { V d = nrm(add(add(mul(sag, (x + .5f - w2*.5f) / w2), mul(yk, -(y + .5f - h2*.5f) / w2)), mul(ge, ODAK))); float T = 1, jt = fmodf(52.9829189f * fmodf(.06711056f * x + .00583715f * y, 1), 1); V c = v3(0,0,0);
      for (int i = 0; i < 54 && T > .02f; i++) { float s = 26 + (i + jt) * 1.55f; V p = add(goz, mul(d, s)); float nz = tx(p.x * .045f, p.y * .045f + .01f * t, p.z * .045f), ro = al(D, N, p.x + 5 * (nz - .5f), p.y + 5 * (tx(p.z*.05f, p.x*.05f, p.y*.05f) - .5f), p.z); { float ince = tx(p.x * .11f, p.y * .11f, p.z * .11f + .3f); ro = powf(fmaxf(ro, 0), 1.45f) * (.25f + 1.6f * ss(.34f, .66f, nz)) * (.45f + 1.2f * ss(.36f, .66f, ince)); } if (ro > 14) ro = 14 + .1f * (ro - 14); float a = 1 - expf(-ro * .024f * 1.5f);
        V q = sub(p, me); float l = 0, u = (q.x / KN + .5f) * LN - .5f, v = (q.y / KN + .5f) * LN - .5f, w = (q.z / KN + .5f) * LN - .5f; if (u > 0 && v > 0 && w > 0 && u < LN-1.01f && v < LN-1.01f && w < LN-1.01f) l = al(Lk, LN, u, v, w);
        V e = v3(.020f, .030f, .066f); e = add(e, mul(vmix(v3(.95f, .38f, .40f), v3(.42f, .74f, 1.55f), ss(.006f, .13f, l)), 8.5f * l / (1 + 1.1f * l))); c = add(c, mul(e, T * a)); T *= 1 - a * .55f; }
      float *o = Q + (y*w2 + x)*3; o[0] = c.x; o[1] = c.y; o[2] = c.z; }
    bulan(Q, w2, h2, 1);
    #pragma omp parallel for
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { float X = cl((x+.5f)*.5f - .5f, 0, w2-1.001f), Y = cl((y+.5f)*.5f - .5f, 0, h2-1.001f); int i = X, j = Y; float u = X-i, v = Y-j; float *a = Q + (j*w2+i)*3, *b = a + 3*w2; for (int k = 0; k < 3; k++) F[((long)y*W+x)*3+k] = mix(mix(a[k], a[k+3], u), mix(b[k], b[k+3], u), v); }
    for (int m = 0; m < MY; m++) if (P[m] > 0) { V e = sub(yl[m], goz); float z = dot(e, ge); if (z < 8) continue; float s = ODAK * W / z, X = W*.5f + s*dot(e, sag), Y = H*.5f - s*dot(e, yk), b = P[m] * powf(66 / z, 1.2f); nokta(F, X, Y, 1.25f + .75f * b, mul(v3(17, 20, 27), b)); nokta(F, X, Y, 6 + 4 * b, mul(v3(.5f, .75f, 1.4f), b * .6f)); }
    parla(.8f, .30f, .32f, .22f); yaz(kare, .85f); fprintf(stderr, "\r%d ", kare);
  }
}
