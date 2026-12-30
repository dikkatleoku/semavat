#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef struct { float x, y, z; } V;
static inline V v3(float x, float y, float z) { V a = {x, y, z}; return a; }
static inline V add(V a, V b) { return v3(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline V mul(V a, float s) { return v3(a.x * s, a.y * s, a.z * s); }
static inline float dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V nrm(V a) { return mul(a, 1.f / sqrtf(dot(a, a) + 1e-20f)); }
static inline float cl(float x, float a, float b) { return x < a ? a : x > b ? b : x; }
static inline float ss(float a, float b, float x) { x = cl((x - a) / (b - a), 0, 1); return x * x * (3 - 2 * x); }
static inline float mix(float a, float b, float t) { return a + (b - a) * t; }
static inline V vmix(V a, V b, float t) { return v3(mix(a.x, b.x, t), mix(a.y, b.y, t), mix(a.z, b.z, t)); }
static inline uint32_t hs(uint32_t x) { x ^= x >> 16; x *= 0x7feb352dU; x ^= x >> 15; x *= 0x846ca68bU; x ^= x >> 16; return x; }
static inline float h3(int x, int y, int z) { return (hs(x * 73856093u ^ hs(y * 19349663u ^ hs(z * 83492791u + 11u))) >> 8) / 16777216.f; }
static float vn(float x, float y, float z) {      /* değer gürültüsü 0-1 */
  int i = floorf(x), j = floorf(y), k = floorf(z); float u = x - i, v = y - j, w = z - k;
  u = u * u * u * (u * (u * 6 - 15) + 10); v = v * v * v * (v * (v * 6 - 15) + 10); w = w * w * w * (w * (w * 6 - 15) + 10);
#define H(a, b, c) h3(i + a, j + b, k + c)
  return mix(mix(mix(H(0,0,0), H(1,0,0), u), mix(H(0,1,0), H(1,1,0), u), v), mix(mix(H(0,0,1), H(1,0,1), u), mix(H(0,1,1), H(1,1,1), u), v), w);
#undef H
}
static float fbm(float x, float y, float z, int o) { float s = 0, a = .5f, n = 0; while (o--) { s += a * vn(x, y, z); n += a; a *= .5f; x = x * 2.03f + 17.1f; y = y * 2.03f + 5.3f; z = z * 2.03f + 9.7f; } return s / n; }
static inline float fsr(uint32_t *s) { *s = *s * 1664525u + 1013904223u; return (*s >> 8) / 16777216.f; }
static float ton(float c) { c = fmaxf(c, 0); c = c * (2.51f * c + .03f) / (c * (2.43f * c + .59f) + .14f); c = cl(c, 0, 1); return c <= .0031308f ? 12.92f * c : 1.055f * powf(c, 1 / 2.4f) - .055f; }
