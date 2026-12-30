/* 6: bugün. Galaksilerin boyu değişmez, aralarındaki uzay açılır: hepsi birbirinden uzaklaşır. */
#include "ortak.h"
#define TNR 10
#define ODAK 1.1f
#define NG 430
static float *D[5];
int main(int ac, char **av) {
  int k0 = atoi(av[1]), k1 = atoi(av[2]), ad = atoi(av[3]), iz = ac > 4; F = malloc(sizeof(float)*3*W*H);
  int n = 512; D[0] = malloc(4L*TNR*n*n*3); FILE *f = fopen("gal.bin", "rb"); if (fread(D[0], 4, (long)TNR*n*n*3, f) != (size_t)TNR*n*n*3) return 1; fclose(f);
  for (int l = 1; l < 5; l++) { int a = n >> (l-1), b = n >> l; D[l] = malloc(4L*TNR*b*b*3); for (int g = 0; g < TNR; g++) for (int y = 0; y < b; y++) for (int x = 0; x < b; x++) for (int k = 0; k < 3; k++) { float *p = D[l-1] + ((long)g*a*a)*3; D[l][((long)g*b*b + y*b + x)*3+k] = .25f * (p[((2*y)*a+2*x)*3+k] + p[((2*y)*a+2*x+1)*3+k] + p[((2*y+1)*a+2*x)*3+k] + p[((2*y+1)*a+2*x+1)*3+k]); } }
  typedef struct { V p, a, b; float r, par; int t; } Gx; static Gx L[NG]; uint32_t s = 2026; V C = v3(.30f, -.05f, 9.5f); int m = 0;
  L[m++] = (Gx){C, nrm(v3(1, .18f, .10f)), nrm(v3(-.12f, .62f, .72f)), 1.45f, 1.0f, 0};
  while (m < NG) { float z = 3.5f + 62 * powf(fsr(&s), .62f); V p = v3((fsr(&s) - .5f) * 2.3f * z, (fsr(&s) - .5f) * 1.35f * z, z); if (m % 3 && m > 24) { V q = L[(int)(fsr(&s) * m)].p; if (q.z > 16) p = add(q, mul(v3(nor(&s), nor(&s), nor(&s)), 1.5f)); }
    int ok = 1; for (int i = 0; i < m && i < 40; i++) { V e = sub(p, L[i].p); if (dot(e, e) < 7.5f) ok = 0; } if (p.z < 14) { float X = p.x / p.z, Y = p.y / p.z; if (X < -.12f && Y > -.02f) ok = 0; } for (int q_ = 0; q_ < 5; q_++) { V w_ = add(C, mul(sub(p, C), .86f + .24f * q_)); if (w_.z > 1 && w_.z > C.z - 1) { float dx = w_.x / w_.z - C.x / C.z, dy = w_.y / w_.z - C.y / C.z; if (dx*dx / .031f + dy*dy / .013f < 1) ok = 0; } } if (!ok || p.z < 3.5f) continue;
    V nn = nrm(v3(nor(&s), nor(&s), nor(&s))); if (fabsf(nn.z) < .30f) nn.z = nn.z < 0 ? -.33f : .33f; nn = nrm(nn); V a = nrm(cross(nn, v3(nor(&s), nor(&s), nor(&s)))), b = cross(nn, a); float e = fsr(&s); int t = e < .22f ? 8 + (fsr(&s) < .5f) : 1 + (int)(fsr(&s) * 6.99f); if (p.z < 17 && (t == 6 || t == 2 || t == 5)) t = t == 6 ? 4 : t == 2 ? 7 : 3; L[m++] = (Gx){p, a, b, (.45f + .85f * powf(fsr(&s), 1.6f)) * (t > 7 ? 1.15f : 1), .55f + .7f * fsr(&s), t}; }
  for (int kare = k0; kare < k1; kare += ad) {
    float t = kare / (float)FPS, e = exp2f(.092f * t) * .86f; if (iz) { float z = C.z; printf("[%.1f,%.1f]%s", 452 + ODAK*904*C.x/z, 248 - ODAK*904*C.y/z, kare + ad < k1 ? "," : ""); continue; }
    for (long i = 0; i < W*H; i++) { F[3*i] = .0016f; F[3*i+1] = .0022f; F[3*i+2] = .0050f; }
    uint32_t q = 555; for (int i = 0; i < 1500; i++) { float X = fsr(&q)*1.3f - .65f, Y = fsr(&q)*.74f - .37f, b = powf(fsr(&q), 4), c = fsr(&q); X *= .72f + .28f*e; Y *= .72f + .28f*e; nokta(F, W*(.5f + X), H*.5f + W*Y, .72f + .5f*b, mul(c < .55f ? v3(1, .55f, .34f) : v3(.55f, .72f, 1), .035f + .28f*b)); }     /* çok uzaktaki galaksiler */
    #pragma omp parallel for schedule(dynamic, 1)
    for (int bant = 0; bant < 24; bant++) { int by0 = bant * H / 24, by1 = (bant + 1) * H / 24;
      for (int i = 0; i < NG; i++) { Gx *g = L + i; V p = add(C, mul(sub(g->p, C), e)); float gor = ss(1.6f, 4.2f, p.z); if (gor <= 0) continue; float o = ODAK*W/p.z, X = W*.5f + o*p.x, Y = H*.5f - o*p.y, d = .05f * t * (i & 1 ? 1 : -1); V a = add(mul(g->a, cosf(d)), mul(g->b, sinf(d))), b = add(mul(g->b, cosf(d)), mul(g->a, -sinf(d))); if (g->t > 7) { a = v3(cosf(i), sinf(i), 0); b = v3(-sinf(i), cosf(i), 0); }
        float ax = a.x*o*g->r, ay = -a.y*o*g->r, bx = b.x*o*g->r, by = -b.y*o*g->r, det = ax*by - ay*bx, R = o*g->r, en = .03f*R*R; if (fabsf(det) < en) { float k = sqrtf(ax*ax + ay*ay) > sqrtf(bx*bx + by*by) ? 0 : 1; if (k) { float l = sqrtf(bx*bx + by*by) + 1e-6f, sg = det < 0 ? -1 : 1, w = en / l; ax = sg * by / l * w + bx * .0f; ay = -sg * bx / l * w; } else { float l = sqrtf(ax*ax + ay*ay) + 1e-6f, sg = det < 0 ? -1 : 1, w = en / l; bx = -sg * ay / l * w; by = sg * ax / l * w; } det = ax*by - ay*bx; }
        if (X < -R || X > W + R || Y < by0 - R || Y > by1 + R) continue; float ks = sqrtf(fabsf(det)), lf = log2f(fmaxf(1, 256.f / fmaxf(ks, 4))); int l = (int)(lf + .3f); if (l > 4) l = 4; int N = 512 >> l; float *T = D[l] + (long)g->t*N*N*3, hx = sqrtf(ax*ax + bx*bx), hy = sqrtf(ay*ay + by*by); int x0 = fmaxf(0, X - hx), x1 = fminf(W-1, X + hx), y0 = fmaxf(by0, Y - hy), y1 = fminf(by1 - 1, Y + hy); float ia = by/det, ib = -bx/det, ic = -ay/det, id = ax/det, uz = ss(8, 60, p.z); V rk = mul(v3(1, mix(1, .72f, uz), mix(1, .46f, uz)), g->par * gor * mix(.95f, .55f, uz));
        for (int y = y0; y <= y1; y++) for (int x = x0; x <= x1; x++) { float dx = x + .5f - X, dy = y + .5f - Y, u = (ia*dx + ib*dy)*.5f + .5f, v = (ic*dx + id*dy)*.5f + .5f; if (u <= 0 || v <= 0 || u >= 1 || v >= 1) continue; u = cl(u*N - .5f, 0, N - 1.001f); v = cl(v*N - .5f, 0, N - 1.001f); int I = u, J = v; float fu = u - I, fv = v - J; float *q0 = T + (J*N + I)*3, *q1 = q0 + 3*N, *h = F + ((long)y*W + x)*3; h[0] += rk.x * mix(mix(q0[0], q0[3], fu), mix(q1[0], q1[3], fu), fv); h[1] += rk.y * mix(mix(q0[1], q0[4], fu), mix(q1[1], q1[4], fu), fv); h[2] += rk.z * mix(mix(q0[2], q0[5], fu), mix(q1[2], q1[5], fu), fv); } } }
    parla(.7f, .16f, .16f, .10f); yaz(kare, .95f); fprintf(stderr, "\r%d ", kare);
  }
}
