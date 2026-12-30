#include <math.h>
#include <string.h>
#include <stdlib.h>
/* parçacık-ağ (PM) yardımcıları: CIC ile yoğunluk ve kuvvet; N ağ kenarı, x hücre birimi (sarılmamış) */
static inline int md(int i, int N) { i %= N; return i < 0 ? i + N : i; }
void yogunluk(const float *x, long n, int N, float *g, float w) {
  long NN = (long)N * N * N; memset(g, 0, NN * 4);
  float *h = calloc(NN, 4);
  #pragma omp parallel sections num_threads(2)
  {
    #pragma omp section
    for (long p = 0; p < n / 2; p++) { float a = floorf(x[3*p]), b = floorf(x[3*p+1]), c = floorf(x[3*p+2]), u = x[3*p]-a, v = x[3*p+1]-b, t = x[3*p+2]-c; int i = md(a,N), j = md(b,N), k = md(c,N), I = i+1==N?0:i+1, J = j+1==N?0:j+1, K = k+1==N?0:k+1;
      #define G(q,i,j,k) q[((long)(i)*N+(j))*N+(k)]
      #define KOY(q) G(q,i,j,k)+=w*(1-u)*(1-v)*(1-t); G(q,I,j,k)+=w*u*(1-v)*(1-t); G(q,i,J,k)+=w*(1-u)*v*(1-t); G(q,I,J,k)+=w*u*v*(1-t); G(q,i,j,K)+=w*(1-u)*(1-v)*t; G(q,I,j,K)+=w*u*(1-v)*t; G(q,i,J,K)+=w*(1-u)*v*t; G(q,I,J,K)+=w*u*v*t;
      KOY(g) }
    #pragma omp section
    for (long p = n / 2; p < n; p++) { float a = floorf(x[3*p]), b = floorf(x[3*p+1]), c = floorf(x[3*p+2]), u = x[3*p]-a, v = x[3*p+1]-b, t = x[3*p+2]-c; int i = md(a,N), j = md(b,N), k = md(c,N), I = i+1==N?0:i+1, J = j+1==N?0:j+1, K = k+1==N?0:k+1;
      KOY(h) }
  }
  #pragma omp parallel for
  for (long q = 0; q < NN; q++) g[q] += h[q];
  free(h);
}
void oku(const float *x, long n, int N, const float *g, float *o) {
  #pragma omp parallel for
  for (long p = 0; p < n; p++) { float a = floorf(x[3*p]), b = floorf(x[3*p+1]), c = floorf(x[3*p+2]), u = x[3*p]-a, v = x[3*p+1]-b, t = x[3*p+2]-c; int i = md(a,N), j = md(b,N), k = md(c,N), I = i+1==N?0:i+1, J = j+1==N?0:j+1, K = k+1==N?0:k+1;
    o[p] = (1-t)*((1-v)*((1-u)*G(g,i,j,k)+u*G(g,I,j,k))+v*((1-u)*G(g,i,J,k)+u*G(g,I,J,k)))+t*((1-v)*((1-u)*G(g,i,j,K)+u*G(g,I,j,K))+v*((1-u)*G(g,i,J,K)+u*G(g,I,J,K))); }
}
/* p -= f * grad(phi) */
void it(const float *x, float *pm, long n, int N, const float *g, float f) {
  #pragma omp parallel for
  for (long p = 0; p < n; p++) { float a = floorf(x[3*p]), b = floorf(x[3*p+1]), c = floorf(x[3*p+2]), u = x[3*p]-a, v = x[3*p+1]-b, t = x[3*p+2]-c; int i0 = md(a,N), j0 = md(b,N), k0 = md(c,N); float fx = 0, fy = 0, fz = 0;
    for (int q = 0; q < 8; q++) { int i = i0 + (q & 1), j = j0 + (q >> 1 & 1), k = k0 + (q >> 2); float w = (q & 1 ? u : 1-u) * (q >> 1 & 1 ? v : 1-v) * (q >> 2 ? t : 1-t); i = i == N ? 0 : i; j = j == N ? 0 : j; k = k == N ? 0 : k;
      fx += w * (G(g, i+1==N?0:i+1, j, k) - G(g, i?i-1:N-1, j, k)); fy += w * (G(g, i, j+1==N?0:j+1, k) - G(g, i, j?j-1:N-1, k)); fz += w * (G(g, i, j, k+1==N?0:k+1) - G(g, i, j, k?k-1:N-1)); }
    pm[3*p] -= f * .5f * fx; pm[3*p+1] -= f * .5f * fy; pm[3*p+2] -= f * .5f * fz; }
}
void kay(float *x, const float *pm, long n, float f) {
  #pragma omp parallel for
  for (long p = 0; p < 3 * n; p++) x[p] += f * pm[p];
}
