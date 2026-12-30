/* yer: aşınmış dağ, kıyı, deniz. Eş ölçekli bakış, 5,5 derece yukarıdan. Çıktı RGBA8 (gök saydam). */
#include "ortak.h"
#define OL 4                                   /* çıktı: birim başına piksel */
#define NX (904 * 4 + 8)
#define NZ 1240
#define HC .25f
static float H[NZ][NX], B[NZ][NX];
static float hs2(float *g, float x, float z) { x = cl(x, 0, NX - 1.01f); z = cl(z, 0, NZ - 1.01f); int i = x, k = z; float u = x - i, w = z - k; float *p = g + k * (long)NX + i;
  return mix(mix(p[0], p[1], u), mix(p[NX], p[NX + 1], u), w); }
static float yuk(float X, float Z) {           /* birim cinsinden; fx: ince ayrıntı */
  float h = hs2(&H[0][0], X / HC, Z / HC), d = fbm(X * .55f, Z * .55f, 3, 4) - .5f; return h + d * (h > .15f ? mix(.25f, 1.0f, ss(6, 40, h)) : 0);
}
int main(int ac, char **av) {
  uint32_t s = 5; int i, k;
  for (k = 0; k < NZ; k++) for (i = 0; i < NX; i++) {
    float x = i * HC, z = k * HC, wx = x + 26 * (fbm(x * .02f, z * .02f, 1, 4) - .5f), wz = z + 26 * (fbm(x * .02f, z * .02f, 7, 4) - .5f), r = 0, a = 1, f = .017f, n = 0, pr = 1;
    for (int o = 0; o < 6; o++) { float q = 1 - fabsf(2 * vn(wx * f + o * 9, wz * f, o * 3.f) - 1); q *= q; r += a * q * pr; pr = cl(q * 1.6f, 0, 1); n += a; a *= .52f; f *= 2.05f; } r /= n;
    float dx = (x - 668) / 185, dz = (z - 168) / 98, m = exp2f(-2.3f * (dx * dx + dz * dz)), m2 = exp2f(-3 * ((x - 846) * (x - 846) / 12000 + (z - 215) * (z - 215) / 5000)), m3 = exp2f(-3 * ((x - 540) * (x - 540) / 9000 + (z - 225) * (z - 225) / 4000));
    float tepe = exp2f(-5.5f * ((x - 672) * (x - 672) / 7000 + (z - 160) * (z - 160) / 3600));
    float kiyi = 452 + 34 * (fbm(z * .035f, 4, 1, 4) - .5f) * 2 - 26 * ss(60, 0, z) + z * .12f, kara = ss(-26, 22, x - kiyi);
    float h = mix(-7, 1.6f + 6 * fbm(x * .022f, z * .022f, 2, 4), kara) + kara * (m * (14 + 62 * r) + tepe * 30 + m2 * (6 + 44 * r) + m3 * (4 + 30 * r));
    H[k][i] = h;
  }
  /* damla aşındırması */
  int D = ac > 2 ? atoi(av[2]) : 900000;
  for (int n = 0; n < D; n++) {
    float x = (1640 + fsr(&s) * (NX - 1660)), z = fsr(&s) * (NZ - 8) + 2, dx = 0, dz = 0, v = 1, w = 1, t = 0;
    for (int a = 0; a < 90; a++) {
      int xi = x, zi = z; if (xi < 3 || zi < 3 || xi > NX - 5 || zi > NZ - 5) break; float u = x - xi, q = z - zi, a0 = H[zi][xi], b0 = H[zi][xi + 1], c0 = H[zi + 1][xi], d0 = H[zi + 1][xi + 1];
      float gx = (b0 - a0) * (1 - q) + (d0 - c0) * q, gz = (c0 - a0) * (1 - u) + (d0 - b0) * u, h = mix(mix(a0, b0, u), mix(c0, d0, u), q);
      dx = dx * .08f - gx * .92f; dz = dz * .08f - gz * .92f; float L = sqrtf(dx * dx + dz * dz); if (L < 1e-6f) break; dx /= L; dz /= L; x += dx; z += dz;
      if (x < 3 || z < 3 || x > NX - 5 || z > NZ - 5) break; float hn = hs2(&H[0][0], x, z), dh = hn - h, kap = fmaxf(-dh, .01f) * v * w * 5; if (hn < -.3f) break;
      if (t > kap || dh > 0) { float b = dh > 0 ? fminf(dh, t) : (t - kap) * .28f; t -= b; H[zi][xi] += b * (1 - u) * (1 - q); H[zi][xi + 1] += b * u * (1 - q); H[zi + 1][xi] += b * (1 - u) * q; H[zi + 1][xi + 1] += b * u * q; }
      else { float e = fminf((kap - t) * .3f, -dh), T = 0, W[25]; int c = 0; for (int kk = -2; kk <= 2; kk++) for (int ii = -2; ii <= 2; ii++) { float g = fmaxf(0, 2.6f - sqrtf((ii - u) * (ii - u) + (kk - q) * (kk - q))); W[c++] = g; T += g; }
        c = 0; for (int kk = -2; kk <= 2; kk++) for (int ii = -2; ii <= 2; ii++) H[zi + kk][xi + ii] -= e * W[c++] / T; t += e; }
      v = sqrtf(fmaxf(0, v * v - dh * 4)); w *= .985f;
    }
  }
  { static float T[NZ][NX]; for (int it = 0; it < 26; it++) { memcpy(T, H, sizeof T); 
      #pragma omp parallel for
      for (int kk = 1; kk < NZ - 1; kk++) for (int ii = 1; ii < NX - 1; ii++) { float h = T[kk][ii], d = 0; static const int ox[8] = {1,-1,0,0,1,1,-1,-1}, oz[8] = {0,0,1,-1,1,-1,1,-1};
        for (int q = 0; q < 8; q++) { float L = (q < 4 ? 1.f : 1.414f) * .235f, e = T[kk + oz[q]][ii + ox[q]] - h; if (e > L) d += (e - L) * .1f; else if (e < -L) d += (e + L) * .1f; } H[kk][ii] = h + d; } } }
  float mx = 0; int mi = 0, mk = 0; for (k = 0; k < NZ; k++) for (i = 0; i < NX; i++) if (H[k][i] > mx) mx = H[k][i], mi = i, mk = k;
  float hed = 72, kt = hed / mx; for (k = 0; k < NZ; k++) for (i = 0; i < NX; i++) if (H[k][i] > 3) H[k][i] = 3 + (H[k][i] - 3) * (hed - 3) / (mx - 3);
  fprintf(stderr, "tepe %.1f -> %.1f  x=%.1f z=%.1f\n", mx, hed, mi * HC, mk * HC);
  /* çizim: her sütunda önden arkaya; 3x3 örnek */
  int SS = 3, W = 904 * OL, HH = 112 * OL; float st = sinf(12.f * M_PI / 180), ct = cosf(12.f * M_PI / 180); V L = nrm(v3(.66f, .5f, -.56f));
  float *R = calloc((size_t)W * HH * 4, sizeof *R);
  #pragma omp parallel for schedule(dynamic, 16)
  for (int px = 0; px < W; px++) for (int sx = 0; sx < SS; sx++) {
    float X = (px + (sx + .5f) / SS) / OL, eg = (X - 452) * (X - 452) / (2 * 5200.f); int NV = HH * SS, ust = 0;
    for (float Z = 0; Z < NZ * HC - 1; Z += .11f) {
      float h = yuk(X, Z), y = fmaxf(h, 0), v = y * ct + Z * st - 8 - eg; int a = ust, b = (int)floorf(v * OL * SS); if (b < a || b < 0) { continue; } 
      V c, n; float e = .16f, uz = ss(20, 300, Z);
      if (h > 0) {
        n = nrm(v3(yuk(X - e, Z) - yuk(X + e, Z), 2 * e, yuk(X, Z - e) - yuk(X, Z + e)));
        float gl = 1; for (float t = .5f; t < 130; t *= 1.13f) { float yy = y + .12f + L.y * t, hh = hs2(&H[0][0], (X + L.x * t) / HC, (Z + L.z * t) / HC); if (hh > yy) { gl = fmaxf(0, 1 - (hh - yy) * 2.2f); if (gl <= 0) break; } }
        float ao = cl(.55f + .45f * n.y + (h - (hs2(&H[0][0], (X - 5) / HC, Z / HC) + hs2(&H[0][0], (X + 5) / HC, Z / HC) + hs2(&H[0][0], X / HC, (Z - 5) / HC) + hs2(&H[0][0], X / HC, (Z + 5) / HC)) / 4) * .07f, .28f, 1.15f);
        float g1 = fbm(X * .22f, Z * .22f, 5, 4), g2 = fbm(X * 1.3f, h * 1.8f, Z * 1.3f, 3);
        V kaya = vmix(v3(.115f, .1f, .092f), v3(.225f, .2f, .18f), g2), ot = vmix(v3(.055f, .1f, .028f), v3(.13f, .155f, .055f), g1), orman = vmix(v3(.018f, .042f, .016f), v3(.04f, .07f, .022f), g2), kum = v3(.46f, .39f, .27f), kar = v3(.88f, .92f, .98f);
        c = vmix(ot, orman, ss(.40f, .60f, g1 * .7f + .3f * g2) * ss(1.2f, 3.f, h) * (.65f + .5f * g2)); c = vmix(c, kaya, ss(.86f, .68f, n.y + .1f * (g2 - .5f)) * .9f); c = vmix(c, kaya, ss(20, 31, h + 11 * (g1 - .5f)));
        float ks = ss(33, 42, h + 15 * (g1 - .5f) + 5 * (g2 - .5f)) * ss(.42f, .64f, n.y + .12f * (g2 - .5f) + .002f * h); c = vmix(c, kar, ks); c = vmix(kum, c, ss(.25f, .9f, h + .7f * (g1 - .5f)));
        float nd = fmaxf(0, dot(n, L)) * gl; V is = add(mul(v3(1.f, .95f, .86f), 2.15f * nd), mul(v3(.38f, .56f, .9f), .42f * ao)); is = add(is, mul(v3(.5f, .45f, .35f), .1f * ao)); c = v3(c.x * is.x, c.y * is.y, c.z * is.z);
      } else {
        float sc = .5f + Z * .004f, nx = (fbm(X * .9f / sc, Z * .22f / sc, 1, 4) - .5f), nz = (fbm(X * .9f / sc + 40, Z * .22f / sc, 6, 4) - .5f); n = nrm(v3(nx * .16f, 1, nz * .3f));
        V d = v3(0, -st, ct), r = add(d, mul(n, -2 * dot(d, n))); float fr = .02f + .98f * powf(1 - cl(-dot(d, n), 0, 1), 5), sp = powf(fmaxf(0, dot(r, L)), 60); r.y = fmaxf(r.y, 0.02f);
        V gk = vmix(v3(.55f, .74f, .95f), v3(.1f, .27f, .62f), powf(cl(r.y, 0, 1), .45f)), de = vmix(v3(.004f, .045f, .11f), v3(.03f, .26f, .3f), ss(-3.6f, -.2f, h)); fr *= .62f;
        c = add(add(mul(de, 1.35f * (1 - fr)), mul(gk, .9f * fr)), mul(v3(1, .95f, .85f), sp * .25f)); float ky = ss(-.5f, -.05f, h + .25f * (fbm(X * 1.7f, Z * 1.2f, 2, 3) - .5f)); c = vmix(c, v3(.85f, .92f, .95f), ky * .75f);
      }
      V pus = v3(.50f, .69f, .90f); c = vmix(c, pus, .05f * ss(0, 80, Z) + .50f * powf(uz, 1.6f) * (1 - .55f * ss(5, 60, y)));
      float A = 1 - .75f * ss(270, 309, Z) * (h > 6 ? 0 : 1);
      for (int j = a; j <= b && j < NV; j++) { float yy = (HH * SS - 1 - j); int q = (int)(yy / SS); if (q < 0 || q >= HH) continue; float *o = R + ((size_t)q * W + px) * 4; float w = 1.f / (SS * SS); 
        #pragma omp atomic
        o[0] += c.x * w * A;
        #pragma omp atomic
        o[1] += c.y * w * A;
        #pragma omp atomic
        o[2] += c.z * w * A;
        #pragma omp atomic
        o[3] += w * A; }
      ust = b + 1;
    }
  }
  uint8_t *o = malloc((size_t)W * HH * 4); for (size_t p = 0; p < (size_t)W * HH; p++) { float a = R[p * 4 + 3]; for (int c = 0; c < 3; c++) o[p * 4 + c] = 255 * ton(a > 1e-4f ? R[p * 4 + c] / a * .92f : 0) + .5f; o[p * 4 + 3] = 255 * cl(a, 0, 1) + .5f; }
  FILE *f = fopen(av[1], "wb"); fwrite(o, 4, (size_t)W * HH, f); fclose(f); fprintf(stderr, "%d %d\n", W, HH); return 0;
}
