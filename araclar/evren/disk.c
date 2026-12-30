/* 5: genç Güneş ve çevresinde gezegenlerin oluştuğu disk. İç bölge daha hızlı döner (Kepler). */
#include "ortak.h"
#define ODAK 1.15f
static const float GR[4] = {1.05f, 1.85f, 2.95f, 4.3f}, GG[4] = {.10f, .15f, .24f, .30f}, GB[4] = {.0f, .066f, .0f, .0f}, GA[4] = {5.55f, 4.35f, .7f, 2.4f};
static inline float om(float r) { return .62f * powf(r, -1.5f); }
int main(int ac, char **av) {
  int k0 = atoi(av[1]), k1 = atoi(av[2]), ad = atoi(av[3]), iz = ac > 4; if (!iz) doku_kur(5, 8); F = malloc(sizeof(float)*3*W*H);
  for (int kare = k0; kare < k1; kare += ad) {
    float t = kare / (float)FPS, el = .46f - .010f * t, az = .25f + .012f * t; V ge = nrm(v3(-cosf(el)*sinf(az), -sinf(el), -cosf(el)*cosf(az))), sag = nrm(cross(ge, v3(0,1,0))), yk = cross(sag, ge); V goz = add(mul(ge, -(10.4f - .16f * t)), mul(sag, -1.15f)); goz = add(goz, mul(yk, .10f));
    V gz[4]; for (int i = 0; i < 4; i++) { float a = GA[i] + om(GR[i]) * t; gz[i] = v3(GR[i]*cosf(a), 0, GR[i]*sinf(a)); }
    #define EK(p, X, Y, Z) { V e_ = sub(p, goz); Z = dot(e_, ge); X = W*.5f + ODAK*W*dot(e_, sag)/Z; Y = H*.5f - ODAK*W*dot(e_, yk)/Z; }
    if (iz) { float X, Y, Z, X2, Y2, Z2; EK(v3(0,0,0), X, Y, Z); EK(gz[1], X2, Y2, Z2); printf("[%.1f,%.1f,%.1f,%.1f]%s", X*904/W, Y*904/W, X2*904/W, Y2*904/W, kare + ad < k1 ? "," : ""); continue; }
    #pragma omp parallel for schedule(dynamic, 4)
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { V d = nrm(add(add(mul(sag, (x + .5f - W*.5f) / W), mul(yk, -(y + .5f - H*.5f) / W)), mul(ge, ODAK))); float *o = F + ((long)y*W+x)*3;
      float ne = ss(.42f, .72f, tx(d.x*.5f + .1f, d.y*.5f, d.z*.5f + .4f)), ni = ss(.4f, .7f, tx(d.x*1.3f + .6f, d.y*1.3f, d.z*1.3f)); V bg = add(mul(v3(.030f, .022f, .040f), ne * (.4f + ni)), mul(v3(.012f, .020f, .045f), ni * .6f));
      V c = v3(0,0,0); float T = 1, hm = .62f, s0 = (goz.y - hm) / -d.y, s1 = (goz.y + hm) / -d.y; if (d.y < -1e-3f && s0 < 40) { if (s1 > 40) s1 = 40; int N = 34; float ds = (s1 - s0) / N, jt = fmodf(52.9829189f * fmodf(.06711056f * x + .00583715f * y, 1), 1);
        for (int i = 0; i < N && T > .02f; i++) { V p = add(goz, mul(d, s0 + (i + jt) * ds)); float r = sqrtf(p.x*p.x + p.z*p.z); if (r > 7.2f || r < .22f) continue; float h = .055f * powf(r, 1.18f), zz = p.y / h; if (fabsf(zz) > 3.6f) continue; float a = om(r) * (t + 9), ca = cosf(a), sa = sinf(a), X = p.x*ca + p.z*sa, Z = p.z*ca - p.x*sa;
          float n1 = tx(X*.105f, p.y*.12f, Z*.105f), n2 = tx(X*.34f + .3f, p.y*.3f, Z*.34f), sig = powf(r, -.55f) * ss(.22f, .5f, r) * ss(7.2f, 4.2f, r) * (.22f + 1.9f * ss(.36f, .66f, n1)) * (.45f + 1.15f * ss(.36f, .66f, n2)); for (int g = 0; g < 4; g++) { float q = (r - GR[g]) / GG[g]; sig *= 1 - .95f * expf(-q*q*.8f); }
          sig *= .84f + .16f * sinf(r * 17 + 2 * n1); float ro = sig * expf(-.5f*zz*zz), al = 1 - expf(-ro * ds / h * .75f), ust = ss(-.6f, 1.6f, zz); V hot = vmix(v3(3.4f, 2.5f, 1.5f), v3(2.2f, .92f, .28f), ss(.3f, 1.2f, r)); hot = vmix(hot, v3(.95f, .30f, .09f), ss(1.0f, 2.8f, r)); hot = vmix(hot, v3(.34f, .13f, .085f), ss(2.4f, 5.0f, r)); V e = mul(hot, 1.75f * powf(r + .45f, -1.0f) * (.30f + .95f * ust)); e = add(e, mul(v3(.95f, .82f, .70f), .42f * ust / (r*r + .5f)));
          for (int g = 0; g < 4; g++) { V q = sub(p, gz[g]); float r2 = dot(q, q); e = add(e, mul(v3(1.f, .55f, .25f), (g == 1 ? .010f : .017f) / (r2 + .004f))); }
          c = add(c, mul(e, T * al)); T *= 1 - al; } }
      o[0] = c.x + bg.x*T; o[1] = c.y + bg.y*T; o[2] = c.z + bg.z*T; }
    uint32_t s = 77; for (int i = 0; i < 520; i++) { V d = nrm(v3(nor(&s), nor(&s)*.8f, nor(&s))); float b = powf(fsr(&s), 7) * 5 + .12f, rn = fsr(&s); float z = dot(d, ge); if (z < .3f) continue; float X = W*.5f + ODAK*W*dot(d, sag)/z, Y = H*.5f - ODAK*W*dot(d, yk)/z; if (X < 0 || Y < 0 || X >= W || Y >= H) continue; float *f = F + ((long)Y*W+(int)X)*3, L = f[0] + f[1] + f[2]; if (L > .16f) continue; nokta(F, X, Y, .85f, mul(rn < .3f ? v3(1, .78f, .55f) : v3(.72f, .85f, 1.1f), b)); }
    float X, Y, Z; for (int i = 1; i < 2; i++) { EK(gz[i], X, Y, Z); float q = ODAK*W/Z, R = GB[i]*q; V L = nrm(mul(gz[i], -1)); for (int yy = Y-R-1; yy <= Y+R+1; yy++) for (int xx = X-R-1; xx <= X+R+1; xx++) { if (xx < 0 || yy < 0 || xx >= W || yy >= H) continue; float dx = (xx+.5f-X)/R, dy = -(yy+.5f-Y)/R, r = sqrtf(dx*dx+dy*dy), al = ss(R+.7f, R-.7f, r*R); if (al <= 0) continue; float rr = fminf(r, .99f), nz = sqrtf(1-rr*rr); V n = add(add(mul(sag, dx), mul(yk, dy)), mul(ge, -nz)); float l = fmaxf(0, dot(n, L)); V c = i == 1 ? v3(.9f, .42f, .24f) : i == 0 ? v3(.85f, .62f, .42f) : i == 2 ? v3(.95f, .66f, .42f) : v3(.55f, .62f, .75f); c = mul(c, .16f + 1.7f*l); if (i == 1) { float m = tx(n.x*.5f+.2f, n.y*.5f, n.z*.5f+t*.01f); c = add(c, mul(v3(3.4f, .95f, .14f), .16f + ss(.49f, .60f, m)*.95f)); } float *f = F + ((long)yy*W+xx)*3; f[0] = mix(f[0], c.x, al); f[1] = mix(f[1], c.y, al); f[2] = mix(f[2], c.z, al); } }
    EK(v3(0,0,0), X, Y, Z); float q = ODAK*W/Z; nokta(F, X, Y, .105f*q, v3(34, 27, 17)); nokta(F, X, Y, .30f*q, v3(2.6f, 1.6f, .7f)); parla(1.0f, .22f, .22f, .20f); yaz(kare, .56f); fprintf(stderr, "\r%d ", kare);
  }
}
