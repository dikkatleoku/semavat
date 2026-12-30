/* 0: Büyük Patlama, 1: ilk çekirdekler, 2: ilk ışık. Işıyan sis içinde ışın yürütme; desen genişleyen uzayla birlikte açılır. */
#include "ortak.h"
#define w2 (W / 2)
#define h2 (H / 2)
#define ODAK (.98f)
static float *G, *Tg;                                /* yarı boy renk, geçirgenlik */
static float bas_;                                    /* ilk örneğin uzaklığı */
static float damar;                                   /* 0: bulut gibi, 1: damarlı */
static float fi;                                     /* log2(genişleme) */
static float DN[32][9]; static void donme_kur(void) { uint32_t s = 31; for (int i = 0; i < 32; i++) { V a = nrm(v3(nor(&s), nor(&s), nor(&s))), b = nrm(cross(a, v3(nor(&s), nor(&s), nor(&s)))), c = cross(a, b); float m[9] = {a.x,a.y,a.z,b.x,b.y,b.z,c.x,c.y,c.z}; memcpy(DN[i], m, sizeof m); } }
static float desen(V p, int okt) {                   /* Shepard yakınlaştırması: genişledikçe yeni ince ayrıntı belirir */
  float f0 = floorf(fi), fr = fi - f0, s = 0, n = 0; for (int k = 0; k < okt; k++) { float f = exp2f(k - fr) * .21f, a = (k + 1 - fr) / (okt + .0f), wg = sinf(PI * cl(a, 0, 1)); wg *= wg * exp2f(-.35f * k); int id = k + (int)f0; uint32_t o = hs(id + 101); float *m = DN[id & 31]; s += wg * tx((p.x*m[0] + p.y*m[1] + p.z*m[2]) * f + (o & 255) / 255.f, (p.x*m[3] + p.y*m[4] + p.z*m[5]) * f + (o >> 8 & 255) / 255.f, (p.x*m[6] + p.y*m[7] + p.z*m[8]) * f + (o >> 16 & 255) / 255.f); n += wg; } return s / n; }
static void sis(V o, float az, float yog, float taban, V c0, V c1, V c2, float adim, int N, float esk0, float esk1, int kare) {
  float ca = cosf(az), sa = sinf(az);
  #pragma omp parallel for schedule(dynamic, 8)
  for (int y = 0; y < h2; y++) for (int x = 0; x < w2; x++) {
    V d = nrm(v3((x + .5f - w2 * .5f) / w2, -(y + .5f - h2 * .5f) / w2, ODAK)); d = v3(d.x * ca + d.z * sa, d.y, d.z * ca - d.x * sa); float T = 1; V c = v3(0, 0, 0); float jt = fmodf(52.9829189f * fmodf(.06711056f * x + .00583715f * y, 1), 1);
    for (int i = 0; i < N && T > .01f; i++) { float s = bas_ + (i + jt) * adim * (1 + i * .05f), ds = adim * (1 + i * .1f); V p = add(o, mul(d, s)); float n = desen(p, 5), m = ss(esk0, esk1, n); if (damar > 0) { float q = cl(1 - fabsf(n - .5f) * 11, 0, 1); m = mix(m * .8f, q * q * (3 - 2 * q), damar); } float ro = yog * (taban + (1 - taban) * m * m * 1.8f), a = 1 - expf(-ro * ds); V e = m < .5f ? vmix(c0, c1, m * 2) : vmix(c1, c2, m * 2 - 1); c = add(c, mul(e, T * a)); T *= 1 - a; }
    float *q = G + (y * w2 + x) * 3; q[0] = c.x; q[1] = c.y; q[2] = c.z; Tg[y * w2 + x] = T; }
  (void)kare; bulan(G, w2, h2, 1.f);
}
static inline void oku2(float X, float Y, float *c, float *T) { X = cl(X * .5f - .5f, 0, w2 - 1.001f); Y = cl(Y * .5f - .5f, 0, h2 - 1.001f); int i = X, j = Y; float u = X - i, v = Y - j; float *a = G + (j * w2 + i) * 3, *b = a + 3 * w2; for (int k = 0; k < 3; k++) c[k] = mix(mix(a[k], a[k+3], u), mix(b[k], b[k+3], u), v); float *p = Tg + j * w2 + i; *T = mix(mix(p[0], p[1], u), mix(p[w2], p[w2+1], u), v); }

static void isilti(float x, float y, float r, V c) { int x0 = fmaxf(0, x - 4*r), x1 = fminf(W-1, x + 4*r), y0 = fmaxf(0, y - 4*r), y1 = fminf(H-1, y + 4*r); for (int j = y0; j <= y1; j++) for (int i = x0; i <= x1; i++) { float q = ((i+.5f-x)*(i+.5f-x) + (j+.5f-y)*(j+.5f-y)) / (r*r), w = expf(-.8f*q) * ss(16, 9, q); float *f = F + ((long)j*W+i)*3; f[0] += c.x*w; f[1] += c.y*w; f[2] += c.z*w; } }
/* ---- parçacıklar (1. sahne) */
typedef struct { V p; float r; int tur; float parlak; } K;       /* tur 0 proton, 1 nötron */
static int siraK(const void *a, const void *b) { float x = ((K*)a)->p.z, y = ((K*)b)->p.z; return x < y ? 1 : x > y ? -1 : 0; }
static void kure(K k, V sisr, float sisk) {
  if (k.p.z < .5f) return; float s = ODAK * W / k.p.z, X = W * .5f + s * k.p.x, Y = H * .5f - s * k.p.y, R = k.r * s, bul = fabsf(1 / k.p.z - 1 / 4.4f) * 34 + .7f; if (R > 330) return; float RR = R + 2.2f * bul; int x0 = fmaxf(0, X - RR), x1 = fminf(W - 1, X + RR + 1), y0 = fmaxf(0, Y - RR), y1 = fminf(H - 1, Y + RR + 1); float T = expf(-sisk * k.p.z), yak = ss(1.1f, 2.2f, k.p.z);
  V b = k.tur ? v3(.10f, .24f, .62f) : v3(.80f, .085f, .030f), b2 = k.tur ? v3(.42f, .72f, 1.35f) : v3(2.2f, .62f, .14f);
  for (int y = y0; y <= y1; y++) for (int x = x0; x <= x1; x++) { float dx = (x + .5f - X) / R, dy = -(y + .5f - Y) / R, r = sqrtf(dx*dx + dy*dy), al = ss(R + 1.6f * bul, R - 1.6f * bul, r * R) * yak; if (al <= 0) continue; float rr = fminf(r, .995f), nz = sqrtf(1 - rr*rr); V n = v3(dx / fmaxf(r, 1e-3f) * rr, dy / fmaxf(r, 1e-3f) * rr, -nz);
    float dok = tx(n.x * .35f + k.p.x * .02f + k.tur * .3f, n.y * .35f, n.z * .35f + k.r), ust = .5f + .5f * dot(n, nrm(v3(.45f, .75f, -.5f))), ke = powf(1 - nz, 2.6f), sp = powf(fmaxf(0, dot(n, nrm(v3(.38f, .62f, -.72f)))), 34);
    V c = mul(b, (.16f + 1.10f * ust * ust) * (.45f + 1.1f * dok)); c = add(c, mul(b2, ke * 1.7f + k.parlak * 1.2f + .10f)); c = add(c, mul(v3(1.6f, 1.45f, 1.2f), sp * .9f)); c = vmix(sisr, c, T); float *f = F + ((long)y * W + x) * 3; f[0] = mix(f[0], c.x, al); f[1] = mix(f[1], c.y, al); f[2] = mix(f[2], c.z, al); }
}
static V dolas(int i, float t, float g) { uint32_t s = hs(i * 77 + 5); V p = v3(0,0,0); for (int k = 0; k < 3; k++) { float f = .35f + .5f * fsr(&s), a = fsr(&s) * 6.28f, b = fsr(&s) * 6.28f, c = fsr(&s) * 6.28f; p = add(p, v3(sinf(f*t + a), sinf(f*1.13f*t + b), sinf(f*.91f*t + c))); } return mul(p, g / 3); }
static V don(V p, float a, float b) { float c = cosf(a), s = sinf(a); p = v3(p.x*c + p.z*s, p.y, p.z*c - p.x*s); c = cosf(b); s = sinf(b); return v3(p.x, p.y*c - p.z*s, p.y*s + p.z*c); }
static int olay(float t, V m, float tb, float boy, uint32_t s0, K *L, int n, float *cak) {     /* 2 proton + 2 nötron -> helyum çekirdeği */
  static const float dk[4][3] = {{1,1,1},{-1,-1,1},{1,-1,-1},{-1,1,-1}}; uint32_t s = s0; for (int i = 0; i < 4; i++) { V d = nrm(v3(nor(&s), nor(&s) * .8f, nor(&s) * .7f)); float gec = i < 2 ? 0 : .85f, u = ss(tb + gec - 3.6f, tb + gec, t), r = 2.7f * powf(1 - u, 1.6f); V a = don(mul(v3(dk[i][0], dk[i][1], dk[i][2]), .60f * boy), t * .8f, t * .53f + 1), q = add(mul(don(d, 2.2f * (1 - u) * (i & 1 ? 1 : -1), 0), r), mul(a, u)); if (u < .97f) q = add(q, mul(dolas(i + s0, t, .16f), 1 - u)); float f = t - tb - gec; L[n++] = (K){add(m, q), boy, i & 1, f > -.05f ? 1.5f * expf(-2.2f * fmaxf(f, 0)) : 0}; }
  float f1 = t - tb, f2 = t - tb - .85f; *cak = (f1 > 0 ? .5f * expf(-3.5f * f1) : 0) + (f2 > 0 ? 1.3f * expf(-2.4f * f2) : 0); return n; }

int main(int ac, char **av) {
  int k0 = atoi(av[1]), k1 = atoi(av[2]), ad = atoi(av[3]), S = ac > 4 ? atoi(av[4]) : 0; if (strstr(av[0], "sis1")) S = 1; if (strstr(av[0], "sis2")) S = 2; int iz = ac > 4 && !strcmp(av[4], "iz");
  if (!iz) { doku_kur(4, 8); donme_kur(); } F = malloc(sizeof(float) * 3 * W * H); G = malloc(sizeof(float) * 3 * w2 * h2); Tg = malloc(sizeof(float) * w2 * h2);
  for (int kare = k0; kare < k1; kare += ad) {
    float t = kare / (float)FPS; V o = v3(.13f, .07f, 0);
    if (S == 0) {
      float g = ss(.35f, 1.3f, t); fi = 3.4f * powf(cl(t - .3f, 0, 99), .62f); float so = powf(cl((t - .85f) / 3.6f, 0, 1), .8f); damar = .78f; bas_ = 2.1f; V c0 = so < .5f ? vmix(v3(.12f, .18f, .50f), v3(.22f, .11f, .03f), so * 2) : vmix(v3(.22f, .11f, .03f), v3(.09f, .012f, .002f), so * 2 - 1), c1 = so < .5f ? vmix(v3(1.6f, 1.75f, 2.3f), v3(2.4f, .98f, .12f), so * 2) : vmix(v3(2.4f, .98f, .12f), v3(1.0f, .15f, .012f), so * 2 - 1), c2 = so < .5f ? vmix(v3(6, 6.3f, 6.9f), v3(8.2f, 4.9f, 1.0f), so * 2) : vmix(v3(8.2f, 4.9f, 1.0f), v3(6.6f, 2.5f, .42f), so * 2 - 1);
      sis(o, .05f * t, 6.5f, .30f, c0, c1, c2, .06f, 16, .37f, .67f, kare); float re = mix(.004f, 2.6f, powf(ss(.30f, 1.75f, t), 2.2f)), par = 7.f * expf(-2.6f * fmaxf(t - .95f, 0)) * g + .0f, ana = ss(.28f, .8f, t);
      #pragma omp parallel for
      for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { float c[3], T; oku2(x + .5f, y + .5f, c, &T); float dx = (x + .5f - W * .5f) / W, dy = (y + .5f - H * .5f) / W, r = sqrtf(dx*dx + dy*dy), m = expf(-1.6f * r * r / (re * re)), pk = ana * (1 - ss(1.2f, 2.4f, t)) * (.0011f / (r*r + .00006f) + .012f / (r + .03f)) * .5f, vin = 1 - .55f * ss(.25f, .75f, r); float *f = F + ((long)y*W + x)*3; f[0] = c[0] * m * vin + (par * m + pk) * .95f; f[1] = c[1] * m * vin + (par * m + pk) * .97f; f[2] = c[2] * m * vin + (par * m + pk) * 1.12f; }
      parla(2.2f, .16f, .14f, .12f); yaz(kare, mix(.52f, .175f, ss(1.0f, 3.6f, t)));
    } else if (S == 1) {
      K L[260]; int n = 0; float c1 = 0, c2 = 0, c3 = 0; V m1 = v3(.55f, .02f, 4.4f), m2 = v3(2.7f, 1.15f, 7.2f), m3 = v3(-.9f, -1.35f, 7.6f); m1 = add(m1, mul(dolas(900, t, 1), .10f));
      n = olay(t, m1, 4.2f, .36f, 23, L, n, &c1); n = olay(t, m2, 6.0f, .36f, 41, L, n, &c2); n = olay(t, m3, 2.4f, .36f, 77, L, n, &c3);
      if (iz) { V p = L[0].p, q = L[1].p; float s0 = ODAK * 904 / p.z, s1 = ODAK * 904 / q.z, s2 = ODAK * 904 / m1.z; printf("[%.1f,%.1f,%.1f,%.1f,%.1f,%.1f]%s", 452 + s0*p.x, 248 - s0*p.y, 452 + s1*q.x, 248 - s1*q.y, 452 + s2*m1.x, 248 - s2*m1.y, kare + ad < k1 ? "," : ""); continue; }
      uint32_t s = 4242; for (int i = 0; i < 95; i++) { float z = 2.6f + 11.5f * fsr(&s), X = (fsr(&s) - .5f) * 1.25f * z, Y = (fsr(&s) - .5f) * .72f * z; int tr = fsr(&s) < .14f; V p = add(mul(v3(X, Y, z), 1 + .022f * t), dolas(i, t * 1.5f, .75f)); V e = sub(p, m1); if (p.z < 5.6f && e.x*e.x + e.y*e.y < 1.9f) continue; if (z < 4.f && X < .3f) continue; L[n++] = (K){p, .36f, tr, 0}; }
      damar = .35f; fi = .4f + .11f * t; sis(o, .012f * t, .40f, .10f, v3(.012f, .002f, .001f), v3(.10f, .020f, .004f), v3(.95f, .30f, .055f), .30f, 26, .38f, .66f, kare); V sr = v3(.10f, .020f, .004f);
      #pragma omp parallel for
      for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { float c[3], T; oku2(x + .5f, y + .5f, c, &T); float *f = F + ((long)y*W + x)*3; f[0] = c[0] + sr.x * T; f[1] = c[1] + sr.y * T; f[2] = c[2] + sr.z * T; }
      qsort(L, n, sizeof(K), siraK); float is[3] = {c1, c2, c3}; V mm[3] = {m1, m2, m3}; int y; (void)y;
      for (int i = 0; i < n; i++) kure(L[i], sr, .17f);
      for (int i = 0; i < 3; i++) if (is[i] > .01f) { float s0 = ODAK * W / mm[i].z, X = W*.5f + s0*mm[i].x, Y = H*.5f - s0*mm[i].y; isilti(X, Y, s0 * .30f, mul(v3(6.5f, 5.2f, 3.4f), is[i])); isilti(X, Y, s0 * 1.3f, mul(v3(.62f, .30f, .10f), is[i])); }
      parla(1.1f, .30f, .26f, .16f); yaz(kare, .95f);
    } else {
      damar = .30f; bas_ = 1.1f * (1 - ss(1.f, 4.f, t)); float ac_ = ss(1.6f, 6.2f, t), yog = 3.4f * powf(1 - ac_, 2.4f) + .010f; fi = 1.2f + .16f * t; float so = ss(0, 7, t);
      sis(add(o, v3(0, 0, .12f * t)), .02f * t, yog, .16f, v3(.13f, .022f, .003f), v3(1.0f, .27f, .036f), v3(4.2f, 1.9f, .42f), .17f, 32, .37f, .67f, kare);
      float uzak = mix(1.f, .10f, ss(2.2f, 9.5f, t)); V kz = vmix(v3(1.7f, .75f, .18f), v3(.62f, .10f, .035f), so); float ca = cosf(.02f * t), sa = sinf(.02f * t);
      #pragma omp parallel for
      for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { float c[3], T; oku2(x + .5f, y + .5f, c, &T); V d = nrm(v3((x + .5f - W*.5f) / W, -(y + .5f - H*.5f) / W, ODAK)); d = v3(d.x*ca + d.z*sa, d.y, d.z*ca - d.x*sa); float *m = DN[3], *g = DN[7], q = .55f*tx((d.x*m[0]+d.y*m[1]+d.z*m[2])*.62f + .2f, (d.x*m[3]+d.y*m[4]+d.z*m[5])*.62f, (d.x*m[6]+d.y*m[7]+d.z*m[8])*.62f) + .45f*tx((d.x*g[0]+d.y*g[1]+d.z*g[2])*1.5f, (d.x*g[3]+d.y*g[4]+d.z*g[5])*1.5f + .4f, (d.x*g[6]+d.y*g[7]+d.z*g[8])*1.5f), l = ss(.36f, .66f, q); float *f = F + ((long)y*W + x)*3; float b = T * uzak * (.04f + 1.25f * l * l * l); f[0] = c[0] + kz.x * b; f[1] = c[1] + kz.y * b; f[2] = c[2] + kz.z * b; }
      float isk = ss(2.6f, 4.6f, t); uint32_t s = 909; for (int i = 0; i < 300; i++) {              /* serbest kalan ışık: her yöne düz yol alan parıltılar */
        V p = v3((fsr(&s) - .5f) * 15, (fsr(&s) - .5f) * 9, fsr(&s) * 13), d = nrm(v3(nor(&s), nor(&s) * .7f, nor(&s) - .5f)); float hz = 2.6f, bas = fsr(&s); p = add(p, mul(d, hz * (t - 5.5f))); p.x -= 15 * floorf(p.x / 15 + .5f); p.y -= 9 * floorf(p.y / 9 + .5f); p.z -= 13 * floorf(p.z / 13); if (p.z < .7f) continue; float gor = isk * ss(bas * .8f, bas * .8f + .2f, isk) * ss(1.6f, 4, p.z) * ss(13, 9, p.z); if (gor < .01f) continue;
        V q1 = sub(p, mul(d, .62f)); if (q1.z < .6f) continue; float s0 = ODAK * W / p.z, s1 = ODAK * W / q1.z, X = W*.5f + s0*p.x, Y = H*.5f - s0*p.y, X1 = W*.5f + s1*q1.x, Y1 = H*.5f - s1*q1.y, L = hypotf(X1 - X, Y1 - Y), r = fmaxf(.62f, .0042f * s0); int m = (int)(L / (r * .8f)) + 1; if (m > 400) continue;
        for (int k = 0; k <= m; k++) { float e = k / (float)m; nokta(F, mix(X, X1, e), mix(Y, Y1, e), r, mul(v3(2.6f, 1.75f, .80f), gor * powf(fmaxf(1 - e, 1e-4f), 2.2f) * (k ? .30f : .9f))); } }
      parla(1.6f, .25f, .18f, .10f); yaz(kare, .50f);
    }
    fprintf(stderr, "\r%d ", kare);
  }
}
