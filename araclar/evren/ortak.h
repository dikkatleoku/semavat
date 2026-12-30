#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#ifndef W
#define W 1440
#define H 792
#endif
#define FPS 24
#define PI 3.14159265f
typedef struct { float x, y, z; } V;
static inline V v3(float x, float y, float z) { V a = {x, y, z}; return a; }
static inline V add(V a, V b) { return v3(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline V sub(V a, V b) { return v3(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline V mul(V a, float s) { return v3(a.x * s, a.y * s, a.z * s); }
static inline V had(V a, V b) { return v3(a.x * b.x, a.y * b.y, a.z * b.z); }
static inline float dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V cross(V a, V b) { return v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static inline V nrm(V a) { return mul(a, 1.f / sqrtf(dot(a, a) + 1e-20f)); }
static inline float cl(float x, float a, float b) { return x < a ? a : x > b ? b : x; }
static inline float ss(float a, float b, float x) { x = cl((x - a) / (b - a), 0, 1); return x * x * (3 - 2 * x); }
static inline float mix(float a, float b, float t) { return a + (b - a) * t; }
static inline V vmix(V a, V b, float t) { return v3(mix(a.x, b.x, t), mix(a.y, b.y, t), mix(a.z, b.z, t)); }
static inline uint32_t hs(uint32_t x) { x ^= x >> 16; x *= 0x7feb352dU; x ^= x >> 15; x *= 0x846ca68bU; x ^= x >> 16; return x; }
static inline float fsr(uint32_t *s) { *s = *s * 1664525u + 1013904223u; return (hs(*s) >> 8) / 16777216.f; }
static inline float nor(uint32_t *s) { float a = fsr(s) + 1e-7f, b = fsr(s); return sqrtf(-2 * logf(a)) * cosf(2 * PI * b); }

/* ---- tekrarlanan 3B gürültü dokusu: hızlı fbm (0-1, ortalama 0,5) */
#define TN 128
static float *TX;
static inline float egm(int x, int y, int z, int per, int sd, float u, float v, float w) { x &= per - 1; y &= per - 1; z &= per - 1; uint32_t h = hs(x * 73856093u ^ hs(y * 19349663u ^ hs(z * 83492791u + sd * 7919u))); float a = (h & 1023) / 1023.f * 2 - 1, f = (h >> 10 & 2047) / 2047.f * 2 * PI, r = sqrtf(1 - a * a); return u * r * cosf(f) + v * r * sinf(f) + w * a; }
static void doku_kur(int okt, int per0) {
  TX = malloc(sizeof(float) * TN * TN * TN);
  #pragma omp parallel for
  for (int k = 0; k < TN; k++) for (int j = 0; j < TN; j++) for (int i = 0; i < TN; i++) {
    float s = 0, a = .5f, n = 0; int per = per0;
    for (int o = 0; o < okt; o++) { float f = per / (float)TN, x = i * f, y = j * f, z = k * f; int xi = x, yi = y, zi = z; float u = x - xi, v = y - yi, w = z - zi; u = u*u*u*(u*(u*6-15)+10); v = v*v*v*(v*(v*6-15)+10); w = w*w*w*(w*(w*6-15)+10);
      float q = 0, uu = x - xi, vv = y - yi, ww = z - zi; for (int c = 0; c < 8; c++) q += egm(xi + (c & 1), yi + (c >> 1 & 1), zi + (c >> 2), per, o, uu - (c & 1), vv - (c >> 1 & 1), ww - (c >> 2)) * (c & 1 ? u : 1-u) * (c >> 1 & 1 ? v : 1-v) * (c >> 2 ? w : 1-w);
      s += a * q; n += a; a *= .56f; per *= 2; }
    TX[(k * TN + j) * TN + i] = .5f + .95f * s / n; }
}
static inline float tx(float x, float y, float z) {      /* 1 birim = dokunun bir tekrarı */
  x *= TN; y *= TN; z *= TN; int i = floorf(x), j = floorf(y), k = floorf(z); float u = x - i, v = y - j, w = z - k; i &= TN-1; j &= TN-1; k &= TN-1; int I = (i+1) & (TN-1), J = (j+1) & (TN-1), K = (k+1) & (TN-1);
  #define Q(a,b,c) TX[((c) * TN + (b)) * TN + (a)]
  return mix(mix(mix(Q(i,j,k), Q(I,j,k), u), mix(Q(i,J,k), Q(I,J,k), u), v), mix(mix(Q(i,j,K), Q(I,j,K), u), mix(Q(i,J,K), Q(I,J,K), u), v), w);
}

/* ---- kare: HDR birikim, parlama, renk */
static float *F;                                  /* W*H*3 */
static void bulan(float *a, int w, int h, float s) {  /* 3 kez kutu ortalaması ~ gauss */
  int r = (int)(s * .98f + .5f); if (r < 1) r = 1; 
  for (int it = 0; it < 3; it++) {
    #pragma omp parallel
    { float *t = malloc(sizeof(float) * 3 * (w > h ? w : h)); float iv = 1.f / (2 * r + 1);
      #pragma omp for
      for (int y = 0; y < h; y++) { float *p = a + (long)y * w * 3, c[3] = {0,0,0}; for (int i = -r; i <= r; i++) for (int k = 0; k < 3; k++) c[k] += p[3 * (i < 0 ? 0 : i >= w ? w-1 : i) + k];
        for (int x = 0; x < w; x++) for (int k = 0; k < 3; k++) { t[3*x+k] = c[k] * iv; int q = x+r+1 >= w ? w-1 : x+r+1, o = x-r < 0 ? 0 : x-r; c[k] += p[3*q+k] - p[3*o+k]; } memcpy(p, t, sizeof(float) * 3 * w); }
      #pragma omp for
      for (int x = 0; x < w; x++) { float *p = a + 3*x, c[3] = {0,0,0}; long st = 3L * w; for (int i = -r; i <= r; i++) for (int k = 0; k < 3; k++) c[k] += p[st * (i < 0 ? 0 : i >= h ? h-1 : i) + k];
        for (int y = 0; y < h; y++) for (int k = 0; k < 3; k++) { t[3*y+k] = c[k] * iv; int q = y+r+1 >= h ? h-1 : y+r+1, o = y-r < 0 ? 0 : y-r; c[k] += p[st*q+k] - p[st*o+k]; } for (int y = 0; y < h; y++) for (int k = 0; k < 3; k++) p[st*y+k] = t[3*y+k]; }
      free(t); } }
}
static void parla(float esik, float g1, float g2, float g3) {    /* ışığın taşması: üç genişlikte */
  int w = W / 4, h = H / 4; static float *A, *B; if (!A) { A = malloc(sizeof(float)*3*w*h); B = malloc(sizeof(float)*3*w*h); }
  #pragma omp parallel for
  for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) for (int k = 0; k < 3; k++) { float s = 0; for (int j = 0; j < 4; j++) for (int i = 0; i < 4; i++) s += fminf(fmaxf(F[((long)(4*y+j)*W + 4*x+i)*3+k] - esik, 0), 60); A[(y*w+x)*3+k] = s / 16; }
  float gs[3] = {g1, g2, g3}, sg[3] = {2.2f, 8, 30};
  for (int q = 0; q < 3; q++) { if (gs[q] <= 0) continue; memcpy(B, A, sizeof(float)*3*w*h); bulan(B, w, h, sg[q]);
    #pragma omp parallel for
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { float X = cl((x + .5f) / 4 - .5f, 0, w - 1.001f), Y = cl((y + .5f) / 4 - .5f, 0, h - 1.001f); int i = X, j = Y; float u = X - i, v = Y - j; for (int k = 0; k < 3; k++) F[((long)y*W+x)*3+k] += gs[q] * mix(mix(B[(j*w+i)*3+k], B[(j*w+i+1)*3+k], u), mix(B[((j+1)*w+i)*3+k], B[((j+1)*w+i+1)*3+k], u), v); } }
}
static inline float ton(float c) { c = fmaxf(c, 0); c = c * (2.51f * c + .03f) / (c * (2.43f * c + .59f) + .14f); c = cl(c, 0, 1); return c <= .0031308f ? 12.92f * c : 1.055f * powf(c, 1 / 2.4f) - .055f; }
static void yaz(int kare, float poz) {             /* F -> stdout; çok az gren: koyu geçişlerde bant oluşmasın */
  static uint8_t *o; if (!o) o = malloc(W*H*3);
  #pragma omp parallel for
  for (int y = 0; y < H; y++) { uint32_t s = hs(kare * 7919 + y); for (int x = 0; x < W; x++) { float *p = F + ((long)y*W+x)*3, m = fmaxf(p[0], fmaxf(p[1], p[2])), as = ss(2, 40, m) * .55f, g = (fsr(&s) + fsr(&s) - 1) * 1.15f; for (int k = 0; k < 3; k++) o[((long)y*W+x)*3+k] = cl(255 * ton(poz * mix(p[k], m, as)) + g + .5f, 0, 255); } }
  fwrite(o, 3, W*H, stdout);
}
/* yumuşak nokta */
static inline void nokta(float *f, float x, float y, float r, V c) {
  int x0 = (int)(x - 2.6f*r), x1 = (int)(x + 2.6f*r) + 1, y0 = (int)(y - 2.6f*r), y1 = (int)(y + 2.6f*r) + 1; if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0; if (x1 > W-1) x1 = W-1; if (y1 > H-1) y1 = H-1; float q = -.5f / (r*r);
  for (int j = y0; j <= y1; j++) { float dy = j + .5f - y, wy = expf(q*dy*dy); float *p = f + ((long)j*W + x0)*3; for (int i = x0; i <= x1; i++, p += 3) { float dx = i + .5f - x, w = wy * expf(q*dx*dx); p[0] += c.x*w; p[1] += c.y*w; p[2] += c.z*w; } }
}
