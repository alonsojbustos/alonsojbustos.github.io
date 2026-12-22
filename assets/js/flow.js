// Navier-Stokes-Brinkman flow past a disk; units: diameter = inflow speed = 1.
// The kernel is assets/flow/lbm.wasm, compiled from lbm.c.
class Flow {
  constructor(kernel, nx, ny, cx, cy, D) {
    Object.assign(this, { nx, ny, D, U: 0.1 });
    const n = nx * ny, X = [0, 1, 0, -1, 0, 1, -1, -1, 1], Y = [0, 0, 1, 0, -1, 1, 1, -1, -1];
    const mem = new WebAssembly.Memory({ initial: Math.ceil((n * 100 + 400000) / 65536) + 2 });
    let at = 65536 * 2;
    const take = (T, m) => { const a = new T(mem.buffer, at, m); at += Math.ceil(m / 4) * 16; return a; };
    const f = take(Float32Array, 9 * n), g = take(Float32Array, 9 * n);
    [this.u, this.v, this.fx, this.fy] = [0, 0, 0, 0].map(() => take(Float32Array, n));
    this.solid = new Uint8Array(n);
    const cells = [], links = [];
    for (let y = 0; y < ny; y++) for (let x = 0; x < nx; x++) {
      const k = y * nx + x, dx = (x - cx) / D, dy = (y - cy) / D, s = dx * dx + dy * dy < 0.25;
      if (s) { this.solid[k] = 1; cells.push(k); }
      const wake = dx > 0 && Math.abs(dy) < 0.5;
      const u = s ? 0 : wake ? 0.4 * this.U : this.U, v = s || dx < 0 ? 0 : 0.4 * this.U * Math.sin(1.6 * dx) * Math.exp(-dy * dy);
      this.u[k] = u; this.v[k] = v;
      for (let i = 0; i < 9; i++) { const c = 3 * (X[i] * u + Y[i] * v); f[i * n + k] = (i ? i < 5 ? 1 / 9 : 1 / 36 : 4 / 9) * (1 + c + c * c / 2 - 1.5 * (u * u + v * v)); }
    }
    for (let y = 1; y < ny - 1; y++) for (let x = 1; x < nx - 1; x++) {
      const k = y * nx + x; if (this.solid[k]) continue;
      for (let i = 1; i < 9; i++) if (this.solid[k - Y[i] * nx - X[i]]) links.push(k, i);
    }
    const L = take(Int32Array, links.length), S = take(Int32Array, cells.length); L.set(links); S.set(cells);
    this.args = [f, g, this.u, this.v, this.fx, this.fy, L].map((a) => a.byteOffset).concat(links.length / 2, S.byteOffset, cells.length, nx, ny);
    this.run = new WebAssembly.Instance(kernel, { env: { memory: mem } }).exports.step;
    this.set(0.006, 1);
  }
  set(nu, kappa) {
    this.nu = nu * this.U * this.D; this.drag = this.nu / (kappa * this.D * this.D);
  }
  step(m = 1) { this.run(...this.args, this.nu, this.drag, this.U, m); }
}

class View {
  constructor(root, kernel) {
    this.kernel = kernel;
    this.cv = root.querySelector('canvas'); this.im = root.querySelector('img');
    this.nu = root.querySelector('#nu'); this.kappa = root.querySelector('#kappa');
    root.querySelector('.controls').hidden = false;
    this.nu.addEventListener('input', () => this.tune()); this.kappa.addEventListener('input', () => this.tune());
    root.addEventListener('pointermove', (e) => this.stir(e));
    for (const t of ['pointerleave', 'pointercancel', 'pointerdown']) root.addEventListener(t, () => { this.ptr = null; });
    this.mq = matchMedia('(prefers-reduced-motion: reduce)');
    const hint = () => root.querySelectorAll('.stir').forEach((e) => { e.hidden = this.mq.matches; });
    this.mq.addEventListener('change', hint); hint();
    this.seen = true;
    new IntersectionObserver((e) => { this.seen = e[e.length - 1].isIntersecting; }).observe(this.cv);
    this.show();
    const ro = new ResizeObserver(() => this.build()); ro.observe(this.cv); ro.observe(this.im);
    const loop = (now) => {
      const dt = Math.min(0.05, (now - (this.last || now)) / 1000); this.last = now;
      if (this.sim && this.seen && !this.mq.matches) this.frame(dt);
      requestAnimationFrame(loop);
    };
    requestAnimationFrame(loop);
  }
  show() {
    const nu = 10 ** this.nu.value, k = 10 ** this.kappa.value, put = (id, t) => { document.getElementById(id).textContent = t; };
    put('nu-value', nu.toFixed(3)); put('kappa-value', k.toFixed(k < 0.01 ? 4 : k < 1 ? 2 : 1)); put('reynolds', Math.round(1 / nu));
    return [nu, k];
  }
  tune() {
    const q = this.show();
    if (this.sim) this.sim.set(...q);
    if (this.sim && this.mq.matches) this.still();
  }
  stir(e) {
    if (!this.h) return;
    const r = this.cv.getBoundingClientRect(), x = (e.clientX - r.left) / this.h, y = (e.clientY - r.top) / this.h, p = this.ptr;
    this.ptr = { x, y, dx: p ? x - p.x : 0, dy: p ? y - p.y : 0, t: performance.now() };
  }
  build() {
    const c = this.cv, w = c.clientWidth, h = c.clientHeight, d = Math.min(2, devicePixelRatio || 1), P = this.im.offsetWidth;
    if (!w || !h || P < 20) return;
    const size = [w, h, P].join(); if (size === this.size) return; this.size = size;
    c.width = w * d; c.height = h * d; this.d = d;
    let D = 48; while (D > 20 && (w * D / P + 1.3 * D) * (h * D / P) > 42000) D -= 2;
    this.h = P / D; this.vx = Math.ceil(w / this.h) + 1;
    this.sim = new Flow(this.kernel, this.vx + Math.round(1.3 * D), Math.ceil(h / this.h) + 1, this.im.offsetLeft / this.h, this.im.offsetTop / this.h, D);
    this.sim.set(10 ** this.nu.value, 10 ** this.kappa.value);
    this.off = document.createElement('canvas'); this.off.width = this.vx; this.off.height = this.sim.ny;
    this.img = this.off.getContext('2d').createImageData(this.vx, this.sim.ny);
    this.pts = Array.from({ length: Math.round(Math.min(900, w * h / 1000)) }, () => this.seed({ n: Math.floor(Math.random() * 160) }));
    // solid cells next to the boundary copy the vorticity of the nearest fluid cell
    this.rim = [];
    const cx = this.im.offsetLeft / this.h, cy = this.im.offsetTop / this.h, R = D / 2;
    for (let y = 1; y < this.sim.ny - 1; y++) for (let x = 1; x < this.vx - 1; x++) {
      const r = Math.hypot(x - cx, y - cy); if (!this.sim.solid[y * this.sim.nx + x] || r < R - 4) continue;
      const q = (R + 1.6) / r; this.rim.push((y * this.vx + x) * 4, (Math.round(cy + (y - cy) * q) * this.vx + Math.round(cx + (x - cx) * q)) * 4);
    }
    if (this.mq.matches) this.still();
  }
  still() {
    clearTimeout(this.to); let left = 2500;
    const work = () => {
      const t = performance.now(); while (left > 0 && performance.now() - t < 25) { this.sim.step(20); left -= 20; }
      if (left > 0) { this.to = setTimeout(work, 0); return; }
      for (let i = 0; i < 16; i++) this.advect(7);
      this.draw();
    };
    work();
  }
  seed(p) {
    const s = this.sim;
    do { p.x = Math.random() * this.vx; p.y = Math.random() * (s.ny - 1); } while (s.solid[Math.floor(p.y) * s.nx + Math.floor(p.x)]);
    p.n = p.n || 0; p.life = 90 + Math.random() * 120; p.tr = []; p.s = 1;
    return p;
  }
  // 430 steps per second: the flow crosses one diameter in about 1.1 s at any frame rate
  frame(dt) {
    const s = this.sim, now = performance.now();
    this.due = Math.min(22, (this.due || 0) + dt * 430);
    const n = Math.floor(this.due); if (!n) return; this.due -= n;
    s.fx.fill(0); s.fy.fill(0);
    const p = this.ptr;
    if (p && now - p.t < 120) {
      const lim = (a) => Math.max(-0.16, Math.min(0.16, a / 5)), a = lim(p.dx), b = lim(p.dy);
      for (let y = Math.max(0, Math.floor(p.y) - 9); y < Math.min(s.ny, p.y + 9); y++) for (let x = Math.max(2, Math.floor(p.x) - 9); x < Math.min(s.nx - 2, p.x + 9); x++) {
        const k = y * s.nx + x, g = 0.06 * Math.exp(-((x - p.x) ** 2 + (y - p.y) ** 2) / 14);
        s.fx[k] = g * (a - s.u[k] + s.U); s.fy[k] = g * (b - s.v[k]);
      }
    }
    if (Number.isNaN(s.u[s.nx * (s.ny >> 1) + this.vx - 2])) { this.size = ''; this.build(); return; }
    s.step(n);
    this.advect(n); this.draw();
  }
  advect(n) {
    const { nx, ny, u, v, U, solid } = this.sim;
    this.acc = (this.acc || 0) + n; const mark = this.acc >= 7; if (mark) this.acc = 0;
    for (const p of this.pts) {
      const i = Math.floor(p.x), j = Math.floor(p.y), a = p.x - i, b = p.y - j, k = j * nx + i, q = k + (j < ny - 1 ? nx : 0);
      const px = (u[k] * (1 - a) + u[k + 1] * a) * (1 - b) + (u[q] * (1 - a) + u[q + 1] * a) * b;
      const py = (v[k] * (1 - a) + v[k + 1] * a) * (1 - b) + (v[q] * (1 - a) + v[q + 1] * a) * b;
      if (mark) { p.n++; p.tr.push(p.x, p.y); if (p.tr.length > 16) p.tr.splice(0, 2); }
      p.x += px * n; p.y += py * n; p.s = Math.hypot(px, py) / U;
      if (p.n > p.life || p.x < 0 || p.x >= this.vx || p.y < 0 || p.y >= ny - 1 || solid[Math.floor(p.y) * nx + Math.floor(p.x)]) { p.n = 0; this.seed(p); }
    }
  }
  draw() {
    const { nx, ny, u, v, U, D, solid } = this.sim, g = this.cv.getContext('2d'), h = this.h, A = this.img.data;
    // vorticity
    for (let y = 0; y < ny; y++) for (let x = 0; x < this.vx; x++) {
      const k = y * nx + x, o = (y * this.vx + x) * 4;
      if (solid[k] || x < 1 || y < 1 || y > ny - 2) { A[o + 3] = 0; continue; }
      const w = (v[k + 1] - v[k - 1] - u[k + nx] + u[k - nx]) * D / (2 * U), a = Math.min(1, Math.max(0, Math.abs(w) - 0.5) / 8);
      if (w > 0) { A[o] = 217 + 25 * (1 - a); A[o + 1] = 84 + 95 * (1 - a); A[o + 2] = 43 + 51 * (1 - a); } else { A[o] = 29 + 50 * (1 - a); A[o + 1] = 90 + 73 * (1 - a); A[o + 2] = 134 + 47 * (1 - a); }
      A[o + 3] = 215 * a ** 0.8;
    }
    for (let i = 0; i < this.rim.length; i += 2) for (let j = 0; j < 4; j++) A[this.rim[i] + j] = A[this.rim[i + 1] + j];
    this.off.getContext('2d').putImageData(this.img, 0, 0);
    g.setTransform(this.d, 0, 0, this.d, 0, 0); g.clearRect(0, 0, this.cv.width, this.cv.height);
    g.imageSmoothingEnabled = true; g.imageSmoothingQuality = 'high';
    g.drawImage(this.off, -h / 2, -h / 2, this.vx * h, ny * h);
    // pathlines, in four bands of opacity
    g.lineCap = g.lineJoin = 'round'; g.strokeStyle = '#10243f';
    for (let b = 0; b < 4; b++) {
      g.globalAlpha = 0.16 + 0.17 * b; g.lineWidth = 0.9 + 0.22 * b; g.beginPath();
      for (const p of this.pts) {
        const f = Math.min(1, p.n / 15, (p.life - p.n) / 25) * Math.min(1, 0.35 + 0.5 * p.s);
        if (Math.min(3, Math.floor(f * 4)) !== b || p.tr.length < 4) continue;
        g.moveTo(p.tr[0] * h, p.tr[1] * h);
        for (let i = 2; i < p.tr.length; i += 2) g.lineTo(p.tr[i] * h, p.tr[i + 1] * h);
        g.lineTo(p.x * h, p.y * h);
      }
      g.stroke();
    }
    g.globalAlpha = 1;
  }
}

// Without WebAssembly SIMD the photo is shown alone
const root = document.getElementById('flow');
fetch(root.dataset.kernel).then((r) => r.arrayBuffer()).then((b) => WebAssembly.compile(b)).then((k) => new View(root, k)).catch((e) => console.warn('Flow not available:', e));
