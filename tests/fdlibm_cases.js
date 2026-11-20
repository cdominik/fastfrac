// FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
// Arguments and V8 results for Math.sin/cos/pow, as raw 64-bit patterns (hex),
// for tests/fdlibm_check.f90.   node tests/fdlibm_cases.js OUTFILE [COUNT]
//
// Do NOT regenerate tests/data/fdlibm_cases.txt wholesale with a modern node:
// V8 switched away from fdlibm (node 26 differs in the last bit on ~1000 of the
// stored sin/cos/pow/acos cases, and on 7/12000 atan2 cases). The stored file is
// the canon. Its atan2 ('t') lines were produced by ff_fdlibm itself (arguments
// from the r2 stream below), after validating the port against the FreeBSD msun
// source (s_atan.c, e_atan2.c: identical reduction, bit-identical constants) and
// against node 26's correctly-rounded atan2 (max distance 1 ulp on 12000 cases,
// fdlibm's documented error bound). atan2 is used by the exact projected area (src/ff_proj.f90).
const fs = require('fs');
const out = process.argv[2], N = +(process.argv[3] || 300000);
const f = new Float64Array(1), u = new BigUint64Array(f.buffer);
const hex = (x) => { f[0] = x; return u[0].toString(16); };
let s = 987654321;
const r = () => { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648; };
// separate stream for cases added later, so earlier lines stay byte-identical
let s2 = 192837465;
const r2 = () => { s2 = (s2 * 1103515245 + 12345) % 2147483648; return s2 / 2147483648; };
const L = [];
const add = (t, a, b, v) => L.push(t === 'p' ? `p ${hex(a)} ${hex(b)} ${hex(v)}` : `${t} ${hex(a)} ${hex(v)}`);
const addh = (a, b, c, v) => L.push(`h ${hex(a)} ${hex(b)} ${hex(c)} ${hex(v)}`);
for (let i = 0; i < N; i++) {
  // trig: engine range [0, 4 pi), wider range, tiny, near multiples of pi/2
  const pick = i % 4;
  const a = pick === 0 ? r() * 4 * Math.PI : pick === 1 ? (r() - 0.5) * 2e5 : pick === 2 ? (r() - 0.5) * 1e-6 : Math.round((r() - 0.5) * 200) * Math.PI / 2 * (1 + (r() - 0.5) * 1e-15);
  add('c', a, 0, Math.cos(a)); add('s', a, 0, Math.sin(a));
  // pow: engine use (x > 0, y in [2/3, 2]) plus wide and special ranges
  const q = i % 5;
  let x, y;
  if (q === 0) { x = 1 + r() * 1e6; y = 2 / (1 + 2 * r()); }
  else if (q === 1) { x = Math.exp((r() - 0.5) * 1400); y = (r() - 0.5) * 8; }
  else if (q === 2) { x = 1 + (r() - 0.5) * 1e-9; y = (r() - 0.5) * 1e10; }
  else if (q === 3) { x = -(r() * 100); y = Math.round((r() - 0.5) * 40); }
  else { x = r() * 3; y = [0, 1, -1, 2, 0.5, -0.5, 3, 1 / 3][i % 8]; }
  add('p', x, y, Math.pow(x, y));
  // acos over [-1, 1] (engine: angle between unit vectors) plus the edges
  const ac = i % 7 === 0 ? 1 - r() * 1e-8 : i % 7 === 1 ? -1 + r() * 1e-8 : 2 * r() - 1;
  add('a', ac, 0, Math.acos(ac));
  // hypot of three components (engine: distances, vector lengths)
  const sc = Math.exp((r() - 0.5) * 30), hx = (r() - 0.5) * sc, hy = (r() - 0.5) * sc, hz = i % 11 === 0 ? 0 : (r() - 0.5) * sc;
  addh(hx, hy, hz, Math.hypot(hx, hy, hz));
  // atan2 (engine: arc angles of circle intersections): all quadrants, wide ratio
  // range, x = 1 (the pure-atan path), extreme ratios, zeros and axes
  const q2 = i % 6;
  let ay, ax;
  if (q2 === 0) { ay = (r2() - 0.5) * 4; ax = (r2() - 0.5) * 4; }
  else if (q2 === 1) { ay = (r2() - 0.5) * Math.exp((r2() - 0.5) * 600); ax = (r2() - 0.5) * Math.exp((r2() - 0.5) * 600); }
  else if (q2 === 2) { ay = (r2() - 0.5) * 6; ax = 1; }
  else if (q2 === 3) { ay = (r2() - 0.5) * 1e-30; ax = (r2() - 0.5) * 2; }
  else if (q2 === 4) { ay = (r2() - 0.5) * 1e30; ax = (r2() - 0.5) * 1e-30; }
  else { ay = [0, -0, 1, -1, 0.5][i % 5] * (i % 2 ? 1 : r2()); ax = [1, -1, 0, -0, 2][i % 7 % 5]; }
  L.push(`t ${hex(ay)} ${hex(ax)} ${hex(Math.atan2(ay, ax))}`);
}
fs.writeFileSync(out, L.join('\n') + '\n');
