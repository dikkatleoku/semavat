/* bulut: hacimli kümülüs. Işın yürütme, güneşe doğru ikinci yürütme. kullanım: bulut çıktı en boy tohum tür */
#include "ortak.h"
static float C[64][4]; static int nc; static float TX; static int tur;
static float yog(V p) {
  float d = -1; for (int i = 0; i < nc; i++) { float dx = p.x - C[i][0], dy = (p.y - C[i][1]) * (p.y < C[i][1] ? 1.9f : 1), dz = p.z - C[i][2]; float q = 1 - sqrtf(dx * dx + dy * dy + dz * dz) / C[i][3]; d = d < -.9f ? q : (d > q ? d : q) + .06f * expf(-fabsf(d - q) * 9); }
  if (d < -.45f) return 0;
  float n = fbm(p.x * 3.1f + TX, p.y * 3.1f, p.z * 3.1f, 3), m = fbm(p.x * 9 + TX, p.y * 9 + 4, p.z * 9, 4); n = 1 - fabsf(2 * n - 1); m = 1 - fabsf(2 * m - 1);
  d += (n - .72f) * .8f + (m - .7f) * .46f; float tb = ss(-.02f, .07f, p.y - .035f * n); return cl(d * 3.2f, 0, 1) * tb; }
int main(int ac, char **av) {
  int W = atoi(av[2]), H = atoi(av[3]); uint32_t s = atoi(av[4]); tur = atoi(av[5]); TX = s * 7.3f; float as = (float)W / H;
  for (int k = 0; k < 14; k++) fsr(&s);
  int n = tur ? 46 : 26; for (nc = 0; nc < n; nc++) { float u = fsr(&s) * 2 - 1, r = mix(.15f, .27f, fsr(&s)) * (1 - .45f * u * u), y = fsr(&s) * (1 - u * u * .9f) * (tur ? .62f : .42f); C[nc][0] = u * (as * .5f - .24f); C[nc][1] = .1f + y; C[nc][2] = (fsr(&s) - .5f) * .55f; C[nc][3] = r * (1 - .35f * y); }
  V L = nrm(v3(.62f, .66f, -.42f)); float *R = calloc(W * H * 4, 4); float sg = tur ? 26 : 20;
  #pragma omp parallel for schedule(dynamic, 4)
  for (int j = 0; j < H; j++) for (int i = 0; i < W; i++) {
    float x = ((i + .5f) / W - .5f) * as, y = 1 - (j + .5f) / H - .04f; float T = 1; V c = v3(0, 0, 0); float st = .0125f; float z = -.62f + st * h3(i, j, 3);
    for (; z < .62f && T > .01f; z += st) { V p = v3(x, y, z); float d = yog(p); if (d < .004f) continue; float od = 0, t = .012f; for (int k = 0; k < 9; k++) { float dt = t * .62f; t += dt; od += yog(add(p, mul(L, t))) * dt; } od *= sg;
      float is = .62f * expf(-od) + .30f * expf(-od * .26f) + .10f * expf(-od * .07f), pow_ = 1 - .55f * expf(-d * sg * .16f);
      float yk = ss(0, .75f, y); V gk = vmix(v3(.20f, .27f, .36f), v3(.50f, .66f, .90f), yk); if (tur) gk = mul(gk, mix(.22f, .95f, yk)); V e = add(mul(v3(1, .965f, .9f), 1.95f * is * pow_), mul(gk, .5f)); float a = 1 - expf(-d * sg * st); c = add(c, mul(e, T * a)); T *= 1 - a; }
    float *o = R + (j * W + i) * 4; o[0] = c.x; o[1] = c.y; o[2] = c.z; o[3] = 1 - T; }
  uint8_t *o = malloc(W * H * 4); for (int p = 0; p < W * H; p++) { float a = R[p * 4 + 3]; for (int k = 0; k < 3; k++) o[p * 4 + k] = 255 * ton(a > 1e-3f ? R[p * 4 + k] / a * .66f : .6f) + .5f; o[p * 4 + 3] = 255 * a + .5f; }
  FILE *f = fopen(av[1], "wb"); fwrite(o, 4, W * H, f); fclose(f); }
