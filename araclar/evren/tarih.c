/* Big Bang'den bugüne evren, tek görselde. Solda sıcak ve küçük, sağa doğru genişleyen bir hacim: her dik kesiti evrenin bir anıdır.
   Işın yürütme ile çizilir; kozmik ağ kütle çekimi hesabından (agg.bin), galaksiler doku.py'den gelir. Bakış hafifçe salınır, döngü kesintisizdir. */
#define W 1920
#define H 1054
#include "ortak.h"
#ifndef BOL
#define BOL 1                                        /* hacim 1/BOL çözünürlükte yürütülür */
#endif
#define w2 (W / BOL)
#define h2 (H / BOL)
#define SURE 12.f
#define N 288
static const float S0 = 50, S1 = 838, YO = 254;      /* başlangıç, bugün, eksenin yüksekliği (904 x 496 birim) */
static float RT[1024], SG[1024];                     /* yarıçap; birlikte genişleyen eksen uzunluğu */
static float yari(float s) { float u = cl((s - S0) / (S1 - S0), 0, 1.04f); return 1.5f + 44 * (1 - expf(-u * 24)) + 50 * powf(u, .8f) + 64 * powf(u, 3.0f); }
static inline float tb(const float *T, float s) { s = cl(s, 0, 1022.9f); int i = s; return mix(T[i], T[i+1], s - i); }
static float DN[8][9];
static inline float fb(V p, float f, int k, float kay) { float *m = DN[k & 7]; return tx((p.x*m[0]+p.y*m[1]+p.z*m[2])*f + .13f*k, (p.x*m[3]+p.y*m[4]+p.z*m[5])*f + .37f*k, (p.x*m[6]+p.y*m[7]+p.z*m[8])*f + kay); }
static float *A[4];                                  /* log10 yoğunluk, dört ayrı an */
static inline float ag1(const float *g, V p) { int i = floorf(p.x), j = floorf(p.y), k = floorf(p.z); float u = p.x-i, v = p.y-j, w = p.z-k; i = ((i%N)+N)%N; j = ((j%N)+N)%N; k = ((k%N)+N)%N; int I = i+1==N?0:i+1, J = j+1==N?0:j+1, K = k+1==N?0:k+1;
  #define G(a,b,c) g[((long)(a)*N+(b))*N+(c)]
  return mix(mix(mix(G(i,j,k),G(I,j,k),u),mix(G(i,J,k),G(I,J,k),u),v),mix(mix(G(i,j,K),G(I,j,K),u),mix(G(i,J,K),G(I,J,K),u),v),w); }
#define NY 34
static V Y_[NY]; static float YP[NY];
/* ---- galaksiler */
#define TNR 10
#define NG 260
static float *D[6];
typedef struct { V p, a, b; float r, par; int t; } Gx; static Gx L[NG]; static int ng;
static float PS; static float kX(V p) { return p.x + (p.z) * PS; }     /* eğik bakış: uzaktakiler sağa kayar */
static void bas(const float *T, int n, int m, float X, float Y, float ax, float ay, float bx, float by, V rk, float ort) { float det = ax*by - ay*bx; if (fabsf(det) < 1e-3f) return; float hx = sqrtf(ax*ax + bx*bx), hy = sqrtf(ay*ay + by*by), ia = by/det, ib = -bx/det, ic = -ay/det, id = ax/det; int x0 = fmaxf(0, X-hx), x1 = fminf(W-1, X+hx), y0 = fmaxf(0, Y-hy), y1 = fminf(H-1, Y+hy);
  #pragma omp parallel for if (y1 - y0 > 60)
  for (int y = y0; y <= y1; y++) for (int x = x0; x <= x1; x++) { float dx = x+.5f-X, dy = y+.5f-Y, u = (ia*dx+ib*dy)*.5f+.5f, v = (ic*dx+id*dy)*.5f+.5f; if (u <= 0 || v <= 0 || u >= 1 || v >= 1) continue; u = cl(u*n-.5f, 0, n-1.001f); v = cl(v*m-.5f, 0, m-1.001f); int I = u, J = v; float fu = u-I, fv = v-J; const float *q0 = T + (J*n+I)*3, *q1 = q0 + 3*n; float *h = F + ((long)y*W+x)*3, c[3]; for (int k = 0; k < 3; k++) c[k] = mix(mix(q0[k], q0[k+3], fu), mix(q1[k], q1[k+3], fu), fv); float ru = (u/n - .5f)*2, rv = (v/m - .5f)*2, l = 1 - ort * ss(.92f, .60f, sqrtf(ru*ru + rv*rv)) * cl(.25f + fmaxf(c[0], c[2]) * 4, 0, 1); h[0] = h[0]*l + rk.x*c[0]; h[1] = h[1]*l + rk.y*c[1]; h[2] = h[2]*l + rk.z*c[2]; } }
int main(int ac, char **av) {
  int k0 = atoi(av[1]), k1 = atoi(av[2]), ad = atoi(av[3]); doku_kur(5, 8); F = malloc(sizeof(float)*3*W*H); float *Q = malloc(sizeof(float)*3*w2*h2);
  { uint32_t s = 31; for (int i = 0; i < 8; i++) { V a = nrm(v3(nor(&s),nor(&s),nor(&s))), b = nrm(cross(a, v3(nor(&s),nor(&s),nor(&s)))), c = cross(a, b); float m[9] = {a.x,a.y,a.z,b.x,b.y,b.z,c.x,c.y,c.z}; memcpy(DN[i], m, sizeof m); } }
  for (int i = 0; i < 1024; i++) { RT[i] = i < S0 ? 0 : yari(i); SG[i] = i ? SG[i-1] + 1 / fmaxf(yari(i), 6) : 0; }
  FILE *f = fopen("agg.bin", "rb"); for (int q = 0; q < 4; q++) { A[q] = malloc(4L*N*N*N); if (fread(A[q], 4, (long)N*N*N, f) != (size_t)N*N*N) return 1; } fclose(f);
  int n = 512; D[0] = malloc(4L*TNR*n*n*3); f = fopen("gal.bin", "rb"); if (fread(D[0], 4, (long)TNR*n*n*3, f) != (size_t)TNR*n*n*3) return 1; fclose(f);
  for (int l = 1; l < 6; l++) { int a = n >> (l-1), b = n >> l; D[l] = malloc(4L*TNR*b*b*3); for (int g = 0; g < TNR; g++) for (int y = 0; y < b; y++) for (int x = 0; x < b; x++) for (int k = 0; k < 3; k++) { float *p = D[l-1] + ((long)g*a*a)*3; D[l][((long)g*b*b+y*b+x)*3+k] = .25f*(p[((2*y)*a+2*x)*3+k]+p[((2*y)*a+2*x+1)*3+k]+p[((2*y+1)*a+2*x)*3+k]+p[((2*y+1)*a+2*x+1)*3+k]); } }
  float *DK = malloc(4L*512*282*3); f = fopen("diskk.bin", "rb"); if (fread(DK, 4, 512*282*3, f) != 512*282*3) return 1; fclose(f);
  uint32_t s = 1923; PS = tanf(15 * PI / 180);
  for (int i = 0; i < NY; i++) { float x = 398 + 104 * powf(fsr(&s), .8f), R = yari(x) * .86f, a = fsr(&s) * 2 * PI, r = R * sqrtf(fsr(&s)); Y_[i] = v3(x, r * cosf(a), r * sinf(a)); YP[i] = (.35f + .9f * powf(fsr(&s), 2)) * ss(392, 440, x); }
  int dene = 0; while (ng < NG && dene++ < 200000) { float u = powf(fsr(&s), .72f), x = mix(520, 826, u), R = yari(x) * .93f, a = fsr(&s) * 2 * PI, r = R * sqrtf(fsr(&s)); V p = v3(x, r * cosf(a), r * sinf(a)); float X = kX(p), Yy = YO - p.y, boy = mix(2.2f, 7.f, powf(u, 1.2f)) * (.65f + 1.1f * powf(fsr(&s), 2.2f)); if (ng < 9) { boy = mix(7, 15, u) * (.9f + .4f * fsr(&s)); if (u < .35f) continue; }
    float d1 = hypotf((X - 700) / 68, (Yy - 262) / 40), d2 = hypotf((X - 822) / 66, (Yy - 250) / 70); if (d1 < 1.f + boy / 40 || d2 < 1.f + boy / 60) continue; int ok = 1; for (int i = 0; i < ng; i++) { float e = hypotf(X - kX(L[i].p), Yy - (YO - L[i].p.y)); if (e < (boy + L[i].r) * mix(.75f, 1.25f, u)) ok = 0; } if (!ok) continue;
    V nn = nrm(v3(nor(&s), nor(&s), nor(&s))); if (fabsf(nn.z) < .3f) nn.z = nn.z < 0 ? -.35f : .35f; nn = nrm(nn); V aa = nrm(cross(nn, v3(nor(&s), nor(&s), nor(&s)))), bb = cross(nn, aa); float e = fsr(&s); int t = e < .2f ? 8 + (fsr(&s) < .5f) : 1 + (int)(fsr(&s) * 6.99f); if (boy > 7 && (t == 6 || t == 2 || t > 7)) t = 3; L[ng++] = (Gx){p, aa, bb, boy * (t > 7 ? 1.3f : 1), .75f + .5f * fsr(&s), t}; }
  float olc = W / 904.f;
  for (int kare = k0; kare < k1; kare += ad) {
    float t = kare / (float)FPS, fz = 2 * PI * t / SURE, psi = (15 + 3.2f * sinf(fz)) * PI / 180, kay = t / SURE; PS = tanf(psi); float YK = 0;
    float yp[NY]; for (int i = 0; i < NY; i++) yp[i] = YP[i] * (1 + .10f * sinf(fz * (2 + i % 3) + i * 1.7f));
    #pragma omp parallel for schedule(dynamic, 4)
    for (int y = 0; y < h2; y++) for (int x = 0; x < w2; x++) { float X = (x + .5f) * 904 / w2, Yy = YO - (y + .5f) * 904 / w2 + YK; float *o = Q + ((long)y*w2+x)*3; o[0] = o[1] = o[2] = 0; if (fabsf(Yy) > 166) continue; float jt = fmodf(52.9829189f * fmodf(.06711056f*x + .00583715f*y, 1), 1);
      V c = v3(0,0,0); float T = 1; int NA = X < 372 ? 190 : 104; float zm = 166, dz = 2 * zm / NA;
      /* öndeki yüzeyden arkaya: z -zm..zm */
      for (int i = 0; i < NA && T > .015f; i++) { float z = -zm + (i + jt) * dz, sx = X - z * PS; if (sx < S0 - 2 || sx > S1) continue; float R = tb(RT, sx), r = sqrtf(Yy*Yy + z*z), q = r / R; if (q > 1.02f) continue; float ic = ss(1.0f, .86f, q), sg = tb(SG, sx); V cp = v3(sg, Yy / R, z / R); V e = v3(0,0,0); float ro = 0;
        if (sx < 345) { float f1 = fb(cp, .30f, 0, kay), f2 = fb(cp, .74f, 1, -kay), f3 = fb(cp, 1.7f, 2, kay), nn = .5f*f1 + .3f*f2 + .2f*f3, dm = cl(1 - fabsf(nn - .5f) * 10, 0, 1); dm = dm*dm*(3 - 2*dm); float m = .30f * ss(.40f, .62f, nn) + .70f * dm; float sin_ = 306 + 190 * (nn - .5f), ic1 = ss(1.0f, .93f, q);
          float yg = ss(sin_ + 7, sin_ - 9, sx) * ic1; float a = ss(64, 128, sx), b = ss(118, 214, sx), g = ss(196, 306, sx); V k0_ = vmix(vmix(v3(3.f, 3.3f, 4.f), v3(1.1f, .42f, .06f), a), vmix(v3(.26f, .045f, .006f), v3(.085f, .010f, .002f), g), b), k1_ = vmix(vmix(v3(9.f, 9.f, 9.5f), v3(4.9f, 2.7f, .60f), a), vmix(v3(2.6f, .86f, .10f), v3(1.05f, .19f, .022f), g), b); e = vmix(k0_, k1_, m); e = mul(e, .55f + .45f * ss(1.f, .55f, q) + .5f * ss(.8f, 1.f, q)); ro = yg * .16f; }
        if (sx > 318) { float n1 = fb(cp, .22f, 3, kay * 0), n2 = fb(cp, .62f, 4, 0); float gz = ss(318, 345, sx) * ss(560, 470, sx), dg = gz * ss(.40f, .66f, n1) * (.3f + 1.2f * ss(.36f, .66f, n2)) * ic; V eg = v3(.024f, .020f, .034f); if (sx > 350 && sx < 545) { float l = 0; for (int k = 0; k < NY; k++) { V d = v3(sx - Y_[k].x, Yy - Y_[k].y, z - Y_[k].z); float r2 = dot(d, d); if (r2 < 3000) l += yp[k] * expf(-r2 / 700) / (r2 + 26); } eg = add(eg, mul(vmix(v3(.95f, .34f, .42f), v3(.40f, .72f, 1.55f), ss(.004f, .035f, l)), 74 * l / (1 + 10 * l))); }
          float r1 = dg * .055f; V top = mul(eg, r1); float rt = r1;
          float gw = ss(440, 560, sx) * ss(S1, S1 - 26, sx); if (gw > 0) { V g_ = v3(40 + sg * 74, 144 + cp.y * 66, 60 + cp.z * 66); float ev = cl((sx - 470) / 118.f, 0, 2.999f); int iv = ev; float fv = ev - iv, l = mix(ag1(A[iv], g_), ag1(A[iv+1], g_), fv); float sn = mix(1.f, .55f, ss(620, 840, sx));
            V w = vmix(v3(.0012f, .0022f, .0080f), v3(.020f, .022f, .085f), ss(-.35f, .40f, l)); w = vmix(w, v3(.30f, .17f, .46f), ss(.30f, 1.05f, l)); w = vmix(w, v3(2.2f, 1.0f, .50f), ss(.90f, 1.8f, l)); w = vmix(w, v3(9.f, 6.6f, 3.9f), ss(1.6f, 2.7f, l)); top = add(top, mul(w, gw * ic * sn * .036f)); rt += gw * ic * .0012f; }
          float kb = ss(.90f, .975f, q) * ss(1.02f, .985f, q) * ss(318, 350, sx); top = add(top, mul(v3(.07f, .12f, .30f), kb * .0055f)); 
          float sn2 = ss(S1 - 7, S1 - 1, sx); top = add(top, mul(v3(.05f, .08f, .19f), sn2 * ic * .010f));
          float al = 1 - expf(-rt * dz); c = add(c, mul(top, T * dz)); T *= 1 - al * .8f; }
        if (ro > 0) { float al = 1 - expf(-ro * dz); c = add(c, mul(e, T * al)); T *= 1 - al; } }
      o[0] = c.x; o[1] = c.y; o[2] = c.z; }
    if (BOL > 1) bulan(Q, w2, h2, .6f);
    #pragma omp parallel for
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { float X = cl((x+.5f)/BOL-.5f, 0, w2-1.001f), Y = cl((y+.5f)/BOL-.5f, 0, h2-1.001f); int i = X, j = Y; float u = X-i, v = Y-j, *a = Q + ((long)j*w2+i)*3, *b = a + 3*w2, *p = F + ((long)y*W+x)*3, ux = (x+.5f)/W, uy = (y+.5f)/H - .51f; for (int k = 0; k < 3; k++) p[k] = mix(mix(a[k], a[k+3], u), mix(b[k], b[k+3], u), v); float vn = expf(-uy*uy*5) * (.5f + .5f*ux); p[0] += .0026f*vn; p[1] += .0042f*vn; p[2] += .0115f*vn; }
    /* ilk yıldızlar */
    for (int i = 0; i < NY; i++) if (yp[i] > .02f) { float X = kX(Y_[i])*olc, Y = (YO - Y_[i].y)*olc, b = yp[i]; nokta(F, X, Y, 1.3f + .8f*b, mul(v3(13, 16, 23), b)); nokta(F, X, Y, 5 + 5*b, mul(v3(.42f, .66f, 1.3f), b*.7f)); }
    /* galaksiler: hafifçe döner */
    for (int i = 0; i < ng; i++) { Gx *g = L + i; float X = kX(g->p)*olc, Y = (YO - g->p.y)*olc, d = .10f * sinf(fz + i), R = g->r*olc; V a = add(mul(g->a, cosf(d)), mul(g->b, sinf(d))), b = add(mul(g->b, cosf(d)), mul(g->a, -sinf(d))); int l = 0; float hd = 256 / R; while (hd > 1.6f && l < 5) { hd *= .5f; l++; } int m = 512 >> l; float gor = ss(520, 570, g->p.x) * g->par * mix(1.7f, 1.05f, ss(3, 12, g->r)); if (g->t > 7) { a = v3(cosf(i), sinf(i), 0); b = v3(-sinf(i), cosf(i), 0); } bas(D[l] + (long)g->t*m*m*3, m, m, X, Y, a.x*R, -a.y*R, b.x*R, -b.y*R, mul(v3(1, .95f, .92f), gor), .75f * ss(.0f, .8f, gor)); }
    /* Güneş ve Dünya; bugünkü Samanyolu */
    { float X = (700 + (PS - .268f) * 10)*olc, Y = 262*olc, R = 66*olc; bas(DK, 512, 282, X, Y, R, 0, 0, R*.55f, v3(.42f, .40f, .38f), .9f); }
    { float X = (822 + (PS - .268f) * -14)*olc, Y = 250*olc, R = 66*olc, d = .12f*sinf(fz); V a0 = nrm(v3(.80f, .22f, .1f)), b0 = nrm(v3(-.14f, .95f, .4f)); V a = add(mul(a0, cosf(d)), mul(b0, sinf(d))), b = add(mul(b0, cosf(d)), mul(a0, -sinf(d))); int l = 1, m = 256; for (int hh = 0; hh < 1; hh++) nokta(F, X, Y, 16, v3(.30f, .24f, .16f)); bas(D[l], m, m, X, Y, a.x*R*.86f, -a.y*R*.86f, b.x*R, -b.y*R, v3(1.55f, 1.55f, 1.65f), .92f); }
    /* ilk ışık: yola çıkıp bugüne ulaşan parıltılar */
    uint32_t q = 77; for (int i = 0; i < 64; i++) { float u = fmodf(fsr(&q) + kay * (1 + (i & 1)), 1), x = mix(300, 836, u), ro = sqrtf(fsr(&q)) * .82f, a = fsr(&q) * 2 * PI, by = mix(9, 22, fsr(&q)); float gr = ss(0, .08f, u) * ss(1, .90f, u) * (.35f + .65f * fsr(&q)); V kr = vmix(v3(1.6f, .95f, .38f), v3(1.0f, .30f, .13f), u); for (int k = 0; k < 26; k++) { float e = k / 25.f, xx = x - by * e; V p = v3(xx, ro * yari(xx) * cosf(a), ro * yari(xx) * sinf(a)); if (xx < 300) break; nokta(F, kX(p)*olc, (YO - p.y)*olc, .85f, mul(kr, gr * powf(1 - e + 1e-4f, 1.7f) * .32f)); } }
    /* başlangıç: göz alan nokta */
    { float X = (S0 + 3)*olc, Y = YO*olc, nb = 1 + .06f*sinf(fz*3); 
      #pragma omp parallel for
      for (int y = 0; y < H; y++) for (int x = 0; x < 900; x++) { float dx = (x+.5f-X)/olc, dy = (y+.5f-Y)/olc, r2 = dx*dx + dy*dy, g = nb*(95/(r2+7) + 1.1f*expf(-r2/520) + .05f*expf(-r2/4200)) + nb*9*expf(-fabsf(dy)*1.5f)*expf(-fabsf(dx)/15) + nb*9*expf(-fabsf(dx)*1.5f)*expf(-fabsf(dy)/24); float *p = F + ((long)y*W+x)*3; p[0] += g*.98f; p[1] += g*.97f; p[2] += g*1.08f; } }
    parla(1.2f, .14f, .15f, .10f); yaz(kare, .62f); fprintf(stderr, "\r%d ", kare);
  }
}
