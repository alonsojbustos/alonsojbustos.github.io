// D2Q9 two-relaxation-time lattice Boltzmann for Navier-Stokes-Brinkman.
// clang --target=wasm32 -O3 -ffast-math -msimd128 -nostdlib -Wl,--no-entry -Wl,--import-memory -o lbm.wasm lbm.c
#define EXPORT(n) __attribute__((export_name(n)))
typedef float F;
static const F W[9] = {4.f/9, 1.f/9, 1.f/9, 1.f/9, 1.f/9, 1.f/36, 1.f/36, 1.f/36, 1.f/36};
static const int X[9] = {0, 1, 0, -1, 0, 1, -1, -1, 1}, Y[9] = {0, 0, 1, 0, -1, 1, 1, -1, -1}, O[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};

static void collide(F *restrict f, F *restrict g, F *restrict u, F *restrict v, const F *restrict fx, const F *restrict fy, int s, int n, F nu, F drag, F U) {
  const F tp = 3*nu + .5f, wp = 1/tp, wm = 1/(.5f + .1875f/(tp - .5f)), hp = 1 - wp/2, hm = 3*(1 - wm/2), den = 1/(1 + drag/2);
#pragma clang loop vectorize(assume_safety) interleave(disable)
  for (int k = 0; k < n; k++) {
    F a0 = f[k], a1 = f[s+k], a2 = f[2*s+k], a3 = f[3*s+k], a4 = f[4*s+k], a5 = f[5*s+k], a6 = f[6*s+k], a7 = f[7*s+k], a8 = f[8*s+k];
    F r = a0+a1+a2+a3+a4+a5+a6+a7+a8, i = 1/r, px = fx[k] + drag*U, py = fy[k];
    F ux = ((a1+a5+a8-a3-a6-a7)*i + px/2)*den, uy = ((a2+a5+a6-a4-a7-a8)*i + py/2)*den;
    F Fx = r*(px - drag*ux), Fy = r*(py - drag*uy), q = 1 - 1.5f*(ux*ux + uy*uy), uF = ux*Fx + uy*Fy;
    u[k] = ux; v[k] = uy;
    g[k] = a0 - wp*(a0 - r*q*W[0]) - hp*uF*(4.f/3);
#define PAIR(I, J, A, B, C, G, w) { F c = C, h = G, e = w*r*(q + 4.5f*c*c), o = 3*w*r*c; \
    F S = wp*((A+B)/2 - e) - hp*w*(9*c*h - 3*uF), D = wm*((A-B)/2 - o) - hm*w*h; g[I*s+k] = A - S - D; g[J*s+k] = B - S + D; }
    PAIR(1, 3, a1, a3, ux, Fx, W[1]) PAIR(2, 4, a2, a4, uy, Fy, W[1])
    PAIR(5, 7, a5, a7, ux+uy, Fx+Fy, W[5]) PAIR(6, 8, a6, a8, uy-ux, Fy-Fx, W[5])
  }
}

static F eq(int i, F u, F v) { F c = 3*(X[i]*u + Y[i]*v); return W[i]*(1 + c + c*c/2 - 1.5f*(u*u + v*v)); }

// links: pairs (cell, direction) whose upstream neighbour is solid; periodic in y
EXPORT("step") void step(F *f, F *g, F *u, F *v, F *fx, F *fy, int *links, int nl, int *solid, int ns, int nx, int ny, F nu, F drag, F U, int steps) {
  const int n = nx*ny;
  while (steps--) {
    collide(f, g, u, v, fx, fy, n, n, nu, drag, U);
    for (int i = 0; i < 9; i++) for (int y = 0; y < ny; y++) {
      int z = y - Y[i]; z = z < 0 ? ny - 1 : z == ny ? 0 : z;
      __builtin_memcpy(f + i*n + y*nx + 1, g + i*n + z*nx + 1 - X[i], (nx - 2)*sizeof(F));
    }
    for (int l = 0; l < nl; l++) { int k = links[2*l], i = links[2*l+1]; f[i*n + k] = g[O[i]*n + k]; }
    for (int l = 0; l < ns; l++) { int k = solid[l]; u[k] = v[k] = 0; for (int i = 0; i < 9; i++) f[i*n + k] = W[i]; }
    for (int y = 0; y < ny; y++) {
      int a = y*nx, b = a + nx - 1;
      for (int i = 0; i < 9; i++) { f[i*n + a] = eq(i, U, 0); f[i*n + b] = .5f*(f[i*n + b - 1] + eq(i, u[b-1], v[b-1])); }
    }
  }
}
void *memcpy(void *d, const void *s, unsigned long n) { __builtin_memcpy_inline(d, s, 0); float *a = d; const float *b = s; n /= 4;
#pragma clang loop vectorize(enable)
  for (unsigned long i = 0; i < n; i++) a[i] = b[i]; return d; }
