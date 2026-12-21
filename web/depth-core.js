// 깊이 고르기 페이지의 계산 (float, 4D, 구 모델). grip i 의 깊이 = d·k_i, k_i = 면까지의 거리 비 (첫 grip 이 1, 거리를 안 주면 모두 1). DOM 없음: 화면, worker, node 가 같이 쓴다.
//
// 1) critical d: 초평면 m̂·x = d 들의 교집합 flat 이 S³ 에 접하는 d 에서만 배열의 조합 구조가 바뀐다.
//    m̂_i·x = k_i (i ∈ I) 의 최소 norm 점의 길이가 δ 이면 flat 까지의 거리가 dδ 이므로 critical d = 1/δ, 1/δ² = 1/(kᵀ G⁻¹ k) (G = Gram).
// 2) 면 하나 = grip g 의 색 영역 (Voronoi) 을 cut 으로 자른 스티커들. cube.py 의 Piece.split, sphere.py 의 has_sticker 를 float 로 옮긴 것.
// 3) 조각 크기 = inradius: 조각 안에 들어가는 가장 큰 구면 cap 의 각반지름. 조건 ŵ·x <= cos β 를 ρ 만큼 안으로 옮기면
//    cos(β + ρ) 이고 여전히 초평면이라, 옮긴 영역이 비지 않는 가장 큰 ρ 를 bisection 으로 찾는다.
const D = 4, EPS = 1e-9;
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];

/** A x = b (정사각, partial pivoting). singular 면 null */
function solve(A, b) {
  const n = b.length, M = A.map((r, i) => [...r, b[i]]);
  for (let c = 0; c < n; c++) {
    let p = c;
    for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    if (Math.abs(M[p][c]) < 1e-10) return null;
    if (p !== c) [M[p], M[c]] = [M[c], M[p]];
    for (let r = 0; r < n; r++) if (r !== c) {
      const f = M[r][c] / M[c][c];
      if (f) for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k];
    }
  }
  return M.map((r, i) => r[n] / r[i]);
}
function rank(vs) {
  const B = [];
  for (const v of vs) {
    let w = v;
    for (const b of B) { const c = dot(w, b); w = w.map((t, k) => t - c * b[k]); }
    const l = Math.sqrt(dot(w, w));
    if (l > 1e-7) B.push(w.map((t) => t / l));
    if (B.length === D) break;
  }
  return B.length;
}

// ---------------------------------------------------------------- convex polytope (꼭짓점 + incidence bitset)
const word = (k) => k >> 5, bit = (k) => 1 << (k & 31);
function boxPolytope(words) {
  const V = [], I = [];
  for (let s = 0; s < 16; s++) {
    const x = [0, 1, 2, 3].map((a) => (s >> a & 1 ? 1 : -1)), inc = new Int32Array(words);
    x.forEach((t, a) => { const k = 2 * a + (t > 0 ? 0 : 1); inc[word(k)] |= bit(k); });
    V.push(x); I.push(inc);
  }
  return { V, I };
}
const popcount = (v) => { v -= v >>> 1 & 0x55555555; v = (v & 0x33333333) + (v >>> 2 & 0x33333333); return Math.imul(v + (v >>> 4) & 0x0f0f0f0f, 0x01010101) >>> 24; };
/** 초평면 w·x = c (index k) 로 자른다. {lo, hi} (안 갈리면 한쪽만, 꼭짓점이 모두 평면 위면 둘 다 null). want: 1 = lo 만, 2 = hi 만, 3 = 둘 다 */
function split(P, w, c, k, want = 3) {
  const n = P.V.length, val = new Float64Array(n);
  let pos = false, neg = false;
  for (let i = 0; i < n; i++) {
    const t = dot(w, P.V[i]) - c;
    val[i] = Math.abs(t) < EPS ? 0 : t;
    if (val[i] > 0) pos = true; else if (val[i] < 0) neg = true;
  }
  const mark = (inc) => { const r = inc.slice(); r[word(k)] |= bit(k); return r; };
  const all = () => ({ V: P.V, I: P.I.map((inc, i) => (val[i] === 0 ? mark(inc) : inc)) });
  if (!pos) return { lo: neg ? all() : null, hi: null };
  if (!neg) return { lo: null, hi: all() };
  const lo = want & 1 ? { V: [], I: [] } : null, hi = want & 2 ? { V: [], I: [] } : null;
  for (let i = 0; i < n; i++) {
    const inc = val[i] === 0 ? mark(P.I[i]) : P.I[i];
    if (lo && val[i] <= 0) { lo.V.push(P.V[i]); lo.I.push(inc); }
    if (hi && val[i] >= 0) { hi.V.push(P.V[i]); hi.I.push(inc); }
  }
  const W = P.I[0].length;
  for (let a = 0; a < n; a++) if (val[a] > 0) for (let b = 0; b < n; b++) if (val[b] < 0) {
    const A = P.I[a], B = P.I[b], F = new Int32Array(W);
    let cnt = 0;
    for (let q = 0; q < W; q++) { F[q] = A[q] & B[q]; if (F[q]) cnt += popcount(F[q]); }
    if (cnt < D - 1) continue;
    let edge = true;                     // 공통 facet 을 다 가진 다른 꼭짓점이 없으면 모서리
    for (let r = 0; r < n && edge; r++) if (r !== a && r !== b) {
      const R = P.I[r];
      let sub = true;
      for (let q = 0; q < W; q++) if (F[q] & ~R[q]) { sub = false; break; }
      if (sub) edge = false;
    }
    if (!edge) continue;
    const l = val[a] / (val[a] - val[b]), x = P.V[a].map((t, i) => t + l * (P.V[b][i] - t));
    F[word(k)] |= bit(k);
    if (lo) { lo.V.push(x); lo.I.push(F); }
    if (hi) { hi.V.push(x); hi.I.push(F); }
  }
  return { lo, hi };
}
/** conv(V) 가 열린 단위 구와 만나는가 (Wolfe min-norm-point, |x|² < 1 이 되면 멈춤) */
function meetsBall(V) {
  let x = V[0], best = dot(x, x);
  for (const p of V) { const t = dot(p, p); if (t < best) { best = t; x = p; } }
  let S = [x], lam = [1];
  for (let it = 0; it < 200; it++) {
    const xx = dot(x, x);
    if (xx < 1 - EPS) return true;
    let p = V[0], m = Infinity;
    for (const q of V) { const t = dot(x, q); if (t < m) { m = t; p = q; } }
    if (m > 0 && m * m >= xx * (1 - EPS)) return false;   // 모든 y 에서 x·y >= m 이므로 |y| >= m/|x| >= 1
    if (xx - m <= 1e-12 || S.includes(p)) return false;
    S = [...S, p]; lam = [...lam, 0];
    for (;;) {
      const k = S.length, A = S.map((s) => [...S.map((t) => dot(s, t)), -1]);
      A.push([...S.map(() => 1), 0]);
      const mu = solve(A, [...S.map(() => 0), 1]);
      if (!mu) return false;
      if (mu.slice(0, k).every((t) => t > 1e-13)) { lam = mu.slice(0, k); break; }
      let th = 1;
      for (let i = 0; i < k; i++) if (mu[i] <= 1e-13 && lam[i] - mu[i] > 1e-300) th = Math.min(th, lam[i] / (lam[i] - mu[i]));
      const nl = lam.map((l, i) => (1 - th) * l + th * mu[i]), keep = nl.map((l) => l > 1e-13);
      if (keep.every((t) => t)) keep[nl.indexOf(Math.min(...nl))] = false;
      S = S.filter((_, i) => keep[i]); lam = nl.filter((_, i) => keep[i]);
      if (!S.length) return false;
    }
    x = [0, 1, 2, 3].map((a) => S.reduce((t, s, i) => t + lam[i] * s[a], 0));
  }
  return false;
}
/** 다면체가 S³ 와 3차원으로 만나는가 <=> min|x|² < 1 < max|x|² */
const hasSticker = (P) => !!P && P.V.some((x) => dot(x, x) > 1 + EPS) && meetsBall(P.V);
function facets(P, count) {
  const out = [];
  for (let k = 0; k < count; k++) {
    const vs = P.V.filter((_, i) => P.I[i][word(k)] & bit(k));
    if (vs.length >= D && rank(vs.slice(1).map((v) => v.map((t, a) => t - vs[0][a]))) === D - 1) out.push(k);
  }
  return out;
}

// ---------------------------------------------------------------- 퍼즐
/** 법선 목록 (+ 면까지의 거리 dist) → 준비된 퍼즐: 단위 법선 N, 깊이 비 k, 색 영역의 벽 walls[g], 대칭으로 겹치는 grip 의 묶음 orbits [[대표, ...]] */
export function preparePuzzle(normals, dist = null) {
  const N = normals.map((m) => { const l = Math.hypot(...m); return m.map((t) => t / l); });
  const k = N.map((_, i) => (dist ? dist[i] / dist[0] : 1));
  const walls = N.map((m, g) => {         // 색 = (m̂·x)/k 가 가장 큰 grip
    const list = [];
    N.forEach((u, i) => { if (i !== g) list.push(u.map((t, a) => t / k[i] - m[a] / k[g])); });
    let P = boxPolytope(word(8 + list.length) + 1);
    list.forEach((w, i) => { P = P && split(P, w, 0, 8 + i, 1).lo; });
    if (!P) return [];
    return facets(P, 8 + list.length).filter((k) => k >= 8).map((k) => list[k - 8]);
  });
  return { N, k, walls, orbits: gripOrbits(N, k) };
}
/** orthogonal symmetry 로 겹치는 grip 끼리 묶는다 (독립인 법선 4개가 갈 자리를 Gram 이 맞는 것만 따라간다) */
function gripOrbits(N, k) {
  const n = N.length, G = N.map((a) => N.map((b) => dot(a, b)));
  const near = (a, b) => Math.abs(a - b) < 1e-7;
  const profile = G.map((r, i) => `${k[i].toFixed(6)};` + r.map((t) => Math.round(t * 1e5)).sort((a, b) => a - b).join());
  const isImage = (u, v) => {             // u 를 v 로 보내는 symmetry 가 있는가
    const base = [u];
    for (let i = 0; i < n && base.length < D; i++) if (rank([...base, i].map((k) => N[k])) === base.length + 1) base.push(i);
    const stack = [[v]];
    while (stack.length) {
      const im = stack.pop(), q0 = im.length;
      if (q0 === D) {
        // N[i] = Σ c_j N[base_j]  →  상 = Σ c_j N[im_j]
        const ok = N.every((x, i) => {
          const c = solve([0, 1, 2, 3].map((a) => base.map((j) => N[j][a])), x);
          const y = [0, 1, 2, 3].map((a) => c.reduce((t, q, j) => t + q * N[im[j]][a], 0));
          return N.some((z, j) => dot(z, y) > 1 - 1e-9 && near(k[j], k[i]));
        });
        if (ok) return true;
        continue;
      }
      for (let i = 0; i < n; i++) if (profile[i] === profile[base[q0]] && im.every((j, q) => near(G[i][j], G[base[q0]][base[q]]))) stack.push([...im, i]);
    }
    return false;
  };
  const orbits = [];
  for (let g = 0; g < n; g++) {
    const o = orbits.find((t) => profile[t[0]] === profile[g] && isImage(t[0], g));
    if (o) o.push(g); else orbits.push([g]);
  }
  return orbits;
}

/** critical d (큰 것부터) [{d, d2, dim: flat 차원들}]. dmin 보다 작은 것은 안 찾는다. dim 0 = 네 cut 이상이 한 점에서 만남 */
export function criticalDepths(pz, dmin) {
  const { N, k: K, orbits } = pz, n = N.length, reps = new Map(orbits.map((o, i) => [o[0], i]));
  const found = new Map(), rankOf = new Int32Array(n);
  orbits.forEach((o, i) => o.forEach((g) => { rankOf[g] = i; }));
  for (const [r, ri] of reps) {
    // r 이 든 부분집합만 (대칭). 앞 묶음의 grip 이 든 것은 그 묶음에서 이미 봤다
    const pool = [];
    for (let i = 0; i < n; i++) if (i !== r && rankOf[i] >= ri) pool.push(i);
    const go = (I, from) => {
      if (I.length > 1) {
        const s = solve(I.map((a) => I.map((b) => dot(N[a], N[b]))), I.map((a) => K[a]));
        if (!s) return;                                   // 종속: flat 이 없거나 더 작은 I 와 같다
        const d2 = 1 / s.reduce((t, x, i) => t + x * K[I[i]], 0);
        if (!(d2 > dmin * dmin - 1e-12)) return;          // cut 을 더하면 flat 이 멀어져 d 가 더 작아진다
        const k = d2.toFixed(10), e = found.get(k) || { d2, dim: new Set() };
        e.dim.add(D - I.length); found.set(k, e);
      }
      if (I.length === D) return;
      for (let q = from; q < pool.length; q++) go([...I, pool[q]], q + 1);
    };
    go([r], 0);
  }
  const out = [];
  for (const e of [...found.values()].sort((a, b) => b.d2 - a.d2)) {
    const l = out[out.length - 1];
    if (l && Math.abs(l.d2 - e.d2) < 1e-9) e.dim.forEach((t) => l.dim.add(t)); else out.push(e);
  }
  return out.map((e) => ({ d2: e.d2, d: Math.sqrt(e.d2), dim: [...e.dim].sort() }));
}

/** 깊이 d 에서 grip g 의 면을 자른 스티커들: {cons: [[w0..w3, e, 색 경계?]], side: grip 마다 안(1)/밖(0), depth: 든 grip 수} */
export function faceStickers(pz, g, d, limit = Infinity) {
  const { N, k: K } = pz, W = pz.walls[g], n = N.length, total = 8 + W.length + n;
  let P = boxPolytope(word(total) + 1);
  W.forEach((w, i) => { P = split(P, w, 0, 8 + i, 1).lo; });
  let parts = [{ P, side: new Uint8Array(n) }];
  for (let u = 0; u < n; u++) {
    const next = [];
    for (const q of parts) {
      const { lo, hi } = split(q.P, N[u], d * K[u], 8 + W.length + u);
      if (lo && hi) {
        if (hasSticker(lo)) next.push({ P: lo, side: q.side });
        if (hasSticker(hi)) { const s = q.side.slice(); s[u] = 1; next.push({ P: hi, side: s }); }
      } else if (hi) { const s = q.side.slice(); s[u] = 1; next.push({ P: hi, side: s }); }
      else if (lo) next.push({ P: lo, side: q.side });
    }
    parts = next;
    if (parts.length > limit) return null;
  }
  return parts.map(({ P: Q, side }) => ({
    side, depth: side.reduce((t, x) => t + x, 0),
    cons: facets(Q, total).filter((k) => k >= 8).map((k) => {
      if (k < 8 + W.length) return [...W[k - 8], 0, 1];
      const u = k - 8 - W.length;
      return side[u] ? [...N[u].map((t) => -t), -d * K[u], 0] : [...N[u], d * K[u], 0];
    }),
  }));
}
/** 대칭으로 겹치는 스티커를 (거의) 한 종류로 묶는 key: 경계 법선들의 Gram. 같은 key 의 조각은 크기가 같다 */
function kindKey(cons) {
  const u = cons.map((c) => { const l = Math.hypot(c[0], c[1], c[2], c[3]); return { v: c.slice(0, 4).map((t) => t / l), e: c[4] / l }; });
  return u.map((a) => a.e.toFixed(4) + ':' + u.map((b) => (dot(a.v, b.v) + 0).toFixed(4)).sort().join()).sort().join('|').replace(/-0\.0000/g, '0.0000');
}
/** 조각 전체 (색으로 나누기 전) 의 경계 조건 */
function pieceCons(pz, side, d) {
  const { N, k: K } = pz, n = N.length;
  let P = boxPolytope(word(8 + n) + 1);
  for (let u = 0; u < n; u++) { P = split(P, N[u], d * K[u], 8 + u, side[u] ? 2 : 1)[side[u] ? 'hi' : 'lo']; if (!P) return null; }
  return { P, cons: facets(P, 8 + n).filter((k) => k >= 8).map((k) => (side[k - 8] ? [N[k - 8].map((t) => -t), -d * K[k - 8]] : [N[k - 8], d * K[k - 8]])) };
}
/** 조각 안에 들어가는 가장 큰 cap 의 각반지름 [도] */
function inradius(cons) {
  const beta = cons.map(([, e]) => Math.acos(Math.max(-1, Math.min(1, e))));
  const fits = (r) => {
    let P = boxPolytope(1 + word(8 + cons.length));
    for (let i = 0; i < cons.length && P; i++) P = beta[i] + r >= Math.PI ? null : split(P, cons[i][0], Math.cos(beta[i] + r), 8 + i, 1).lo;
    return hasSticker(P);
  };
  let a = 0, b = Math.PI / 2;
  for (let i = 0; i < 18; i++) { const m = (a + b) / 2; if (fits(m)) a = m; else b = m; }
  return a * 180 / Math.PI;
}
const s0 = (side) => side.every((t) => !t);
/** 깊이 d 의 요약: 조각 수, 가장 작은 조각의 크기 [도], 면 하나의 스티커 수. 스티커가 limit 보다 많으면 null */
export function depthStats(pz, d, { limit = 400, count = true } = {}) {
  let pieces = 0, core = 0, size = Infinity, most = 0;
  for (const o of pz.orbits) {
    const st = faceStickers(pz, o[0], d, limit);
    if (!st) return null;
    most = Math.max(most, st.length);
    const kinds = new Map();
    for (const s of st) {
      const k = kindKey(s.cons) + '#' + s.depth;
      if (kinds.has(k)) kinds.get(k).n++; else kinds.set(k, { n: 1, side: s.side });
    }
    for (const { n, side } of kinds.values()) {
      const p = pieceCons(pz, side, d);
      size = Math.min(size, inradius(p.cons));
      if (!count) continue;
      if (s0(side)) { core = 1; continue; }          // 어느 grip 에도 안 든 조각은 하나뿐 (꼭짓점이 많아 아래처럼 세면 느리다)
      // 이 조각이 나타나는 면의 수 (조각은 면마다 스티커가 하나씩 있으므로 그 수로 나눠 센다)
      let faces = 0;
      for (const W of pz.walls) {
        let Q = p.P;
        const idx = 8 + pz.N.length;
        Q = { V: Q.V, I: Q.I.map((i) => { const r = new Int32Array(word(idx + W.length) + 1); r.set(i); return r; }) };
        for (let i = 0; i < W.length && Q; i++) Q = split(Q, W[i], 0, idx + i, 1).lo;
        if (hasSticker(Q)) faces++;
      }
      pieces += o.length * n / faces;
    }
  }
  return { d, pieces: count ? Math.round(pieces) + core : null, size, stickers: most };
}

/** float → 분수 (분모 <= max, 오차 tol). 없으면 null */
export function toFraction(x, max = 20000, tol = 1e-11) {
  let [p0, q0, p1, q1] = [0, 1, 1, 0], r = x;
  for (let i = 0; i < 30; i++) {
    const a = Math.floor(r + 1e-9);
    [p0, q0, p1, q1] = [p1, q1, a * p1 + p0, a * q1 + q0];
    if (q1 > max) return null;
    if (Math.abs(p1 / q1 - x) < tol) return [p1, q1];
    r = 1 / (r - a);
  }
  return null;
}
/** d² = p/q 인 d 를 "√3/6" 처럼 */
export function showRoot([p, q]) {
  let a = 1, b = p * q;                       // √(p/q) = √(pq)/q
  for (let f = 2; f * f <= b; f++) while (b % (f * f) === 0) { b /= f * f; a *= f; }
  const g = ((x, y) => { while (y) [x, y] = [y, x % y]; return x; })(a, q);
  a /= g; const c = q / g;
  const top = b === 1 ? `${a}` : (a === 1 ? '' : a) + `√${b}`;
  return c === 1 ? top : `${top}/${c}`;
}
