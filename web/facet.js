// sphere_fast.facet_region 의 JS 판 (틈 offset 을 화면에서 바로 다시 계산하려고 옮겼다).
// 초평면 v·x = d 위에서 조건 cons = [(w, e): w·x <= e] 를 만족하는 S^3 의 부분 = 2-sphere 위의 cap 들의 교집합.
// 반환 null (영역 없음) 또는 { area, o, U1, U2, N0, loops, full }:
//   loops = 영역 밖의 극에서 본 stereographic chart 좌표 loop, x4 = o + (2x U1 + 2y U2 + (x²+y²-1) N0) / (x²+y²+1).
// Python 판과 같은 순서, 같은 허용오차로 옮겼다 (대조: exp 없이 node 로 sphere_1_2 전체 비교).

const TAU = 2 * Math.PI;
const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
const norm = (a) => Math.sqrt(dot(a, a));
const cross3 = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

function perpBasis(n, dim) {
  const vecs = [n], out = [];
  for (let i = 0; i < dim; i++) {
    let w = Array.from({ length: dim }, (_, k) => (k === i ? 1 : 0));
    for (const b of vecs) { const pr = dot(w, b); w = w.map((x, k) => x - pr * b[k]); }
    const l = norm(w);
    if (l > 1e-6) { w = w.map((t) => t / l); vecs.push(w); out.push(w); }
    if (out.length === dim - 1) break;
  }
  return out;
}

// 12점 Gauss-Legendre (numpy leggauss(12) 와 같은 값)
const GLX = [0.1252334085114689, 0.3678314989981802, 0.5873179542866175, 0.7699026741943047, 0.9041172563704749, 0.9815606342467192];
const GLW = [0.2491470458134028, 0.2334925365383548, 0.2031674267230659, 0.1600783285433462, 0.1069393259953184, 0.0471753363865118];
const GL = [];
for (let i = 0; i < 6; i++) { GL.push([GLX[i], GLW[i]]); GL.push([-GLX[i], GLW[i]]); }

function chartInfo(o, B, rho, frame) {
  const [n0, u1, u2] = frame || [[0, 0, 1], [1, 0, 0], [0, 1, 0]];
  const lift = (w) => o.map((_, k) => rho * (w[0] * B[0][k] + w[1] * B[1][k] + w[2] * B[2][k]));
  return { o, U1: lift(u1), U2: lift(u2), N0: lift(n0) };
}

function chain(arcs, rho, n0, u1, u2, step) {
  const chart = (y) => {
    const p = y.map((t) => t / rho), den = 1 - dot(p, n0);
    return [dot(p, u1) / den, dot(p, u2) / den];
  };
  const pieces = arcs.map(([q, s, e1, e2, t0, t1]) => {
    const k = Math.max(2, Math.ceil(Math.abs(t1 - t0) / step) + 1), pts = [];
    for (let i = 0; i < k; i++) {
      const t = t0 + (t1 - t0) * i / (k - 1), c = Math.cos(t), sn = Math.sin(t);
      pts.push([0, 1, 2].map((a) => q[a] + s * (c * e1[a] + sn * e2[a])));
    }
    return pts;
  });
  const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
  const loops = [], used = new Array(pieces.length).fill(false);
  const tol = 1e-6 * Math.max(rho, 1e-3);
  for (let i = 0; i < pieces.length; i++) {
    if (used[i]) continue;
    used[i] = true;
    const loop = pieces[i].slice();
    for (let it = 0; it < pieces.length; it++) {
      const end = loop[loop.length - 1];
      if (dist(end, loop[0]) < tol) break;
      let nxt = -1, bd = Infinity;
      for (let j = 0; j < pieces.length; j++) if (!used[j]) { const dd = dist(pieces[j][0], end); if (dd < bd) { bd = dd; nxt = j; } }
      if (nxt < 0) break;
      used[nxt] = true;
      for (let m = 1; m < pieces[nxt].length; m++) loop.push(pieces[nxt][m]);
    }
    if (dist(loop[loop.length - 1], loop[0]) < tol) loop.pop();
    loops.push(loop.map(chart));
  }
  return loops;
}

export function facetRegion(v, d, cons, step = Math.PI / 20) {
  const nv = norm(v), n = v.map((t) => t / nv), c = d / nv;
  if (Math.abs(c) >= 1 - 1e-12) return null;
  const rho = Math.sqrt(1 - c * c);
  const o = n.map((t) => c * t);
  const B = perpBasis(n, v.length);
  const A = [];
  for (const [w, e] of cons) {
    let a = B.map((b) => dot(b, w));
    const b = e - dot(w, o), na = norm(a);
    if (na < 1e-12) { if (b < -1e-12) return null; continue; }
    const h = b / na;
    if (h >= rho * (1 - 1e-12)) continue;
    if (h <= -rho * (1 - 1e-12)) return null;
    a = a.map((t) => t / na);
    if (A.some(([a2, h2]) => Math.abs(h - h2) < 1e-9 && Math.max(...a.map((x, k) => Math.abs(x - a2[k]))) < 1e-9)) continue;
    A.push([a, h]);
  }
  const inside = (y, skip = -1, tol = 1e-10) => A.every(([a, h], k) => k === skip || dot(a, y) <= h + tol * rho);

  const arcs = [];
  for (let j = 0; j < A.length; j++) {
    const [aj, hj] = A[j];
    const q = aj.map((t) => hj * t);
    const s = Math.sqrt(Math.max(rho * rho - hj * hj, 0));
    const [e1, e2] = perpBasis(aj, 3);
    const bps = [];
    let dead = false;
    for (let k = 0; k < A.length; k++) {
      if (k === j) continue;
      const [ak, hk] = A[k];
      const al = s * dot(ak, e1), be = s * dot(ak, e2), ga = hk - dot(ak, q);
      const amp = Math.hypot(al, be);
      if (amp < 1e-14) { if (ga < -1e-12) { dead = true; break; } continue; }
      if (ga >= amp) continue;
      if (ga <= -amp) { dead = true; break; }
      const base = Math.atan2(be, al), dl = Math.acos(ga / amp);
      const md = (x) => ((x % TAU) + TAU) % TAU;
      bps.push(md(base + dl), md(base - dl));
    }
    if (dead) continue;
    const pt = (t) => [0, 1, 2].map((a) => q[a] + s * (Math.cos(t) * e1[a] + Math.sin(t) * e2[a]));
    let ivs = [];
    if (!bps.length) { if (inside(pt(0), j)) ivs = [[0, TAU]]; }
    else {
      bps.sort((x, y) => x - y);
      for (let i = 0; i < bps.length; i++) {
        const t0 = bps[i], t1 = i + 1 < bps.length ? bps[i + 1] : bps[0] + TAU;
        if (t1 - t0 < 1e-12) continue;
        if (inside(pt((t0 + t1) / 2), j)) {
          if (ivs.length && Math.abs(ivs[ivs.length - 1][1] - t0) < 1e-12) ivs[ivs.length - 1] = [ivs[ivs.length - 1][0], t1];
          else ivs.push([t0, t1]);
        }
      }
      if (ivs.length > 1 && Math.abs(ivs[ivs.length - 1][1] - TAU - ivs[0][0]) < 1e-12) {
        ivs[0] = [ivs[ivs.length - 1][0] - TAU, ivs[0][1]];
        ivs.pop();
      }
    }
    for (let [t0, t1] of ivs) {
      const tm = (t0 + t1) / 2, y = pt(tm);
      const T = [0, 1, 2].map((a) => s * (-Math.sin(tm) * e1[a] + Math.cos(tm) * e2[a]));
      const left = cross3(y.map((t) => t / rho), T);
      if (dot(left, aj) > 0) [t0, t1] = [t1, t0];        // 영역(a·y <= h 쪽)이 왼쪽이 되도록
      arcs.push([q, s, e1, e2, t0, t1]);
    }
  }

  if (!arcs.length) {
    // 경계 없음: 구 전체 또는 넓이 0인 공집합. 구를 가르는 조건이 하나라도 남아 있으면 공집합.
    if (A.length) return null;
    if (!inside([rho, 0, 0])) return null;
    return { area: 4 * Math.PI * rho * rho, ...chartInfo(o, B, rho, null), loops: [], full: true };
  }

  // 영역 밖의 극 S: 어떤 조건을 가장 크게 어기는 점 y = ρ a
  let aS = A[0][0], worst = -Infinity;
  for (const [a, h] of A) if (rho - h > worst) { worst = rho - h; aS = a; }
  const N = aS.map((t) => -t);
  const u1 = perpBasis(N, 3)[0], u2 = cross3(N, u1);
  let total = 0;
  for (const [q, s, e1, e2, t0, t1] of arcs) {
    const span = t1 - t0, nseg = Math.max(1, Math.ceil(Math.abs(span) / 0.4)), h = span / nseg;
    for (let g = 0; g < nseg; g++) {
      const a0 = t0 + g * h;
      for (const [xg, wg] of GL) {
        const t = a0 + h * (xg + 1) / 2, ct = Math.cos(t), st = Math.sin(t);
        const y = [0, 1, 2].map((a) => q[a] + s * (ct * e1[a] + st * e2[a]));
        const dy = [0, 1, 2].map((a) => s * (-st * e1[a] + ct * e2[a]));
        const X = dot(y, u1), Y = dot(y, u2), Z = dot(y, N);   // N 은 unit (Python 의 N = -Sp/ρ)
        const Xp = dot(dy, u1), Yp = dot(dy, u2);
        total += wg * h / 2 * (X * Yp - Y * Xp) / (rho * (rho + Z));
      }
    }
  }
  const n0 = N.map((t) => -t);
  return { area: rho * rho * total, ...chartInfo(o, B, rho, [n0, u1, u2]), loops: chain(arcs, rho, n0, u1, u2, step) };
}

// S^3 위에서 안쪽으로 측지 거리 ε 만큼 offset (sim._offset 과 같음).
// v·x <= e 는 v̂ 에서 각 β (cos β = e/|v|) 밖이라는 조건이고 offset 하면 cos(β + ε) 가 된다.
// 교집합의 offset = 각 offset 의 교집합이라 조건마다 따로 옮기면 정확하다. 색 경계(orthant 벽)는 epsColor, 나머지는 epsPiece.
export function offsetCons(cons, epsPiece, epsColor) {
  return cons.map(([w0, w1, w2, w3, e, isColor]) => {
    const w = [w0, w1, w2, w3], nw = norm(w);
    const beta = Math.acos(Math.max(-1, Math.min(1, e / nw)));
    return [w, nw * Math.cos(Math.min(Math.PI, beta + (isColor ? epsColor : epsPiece)))];
  });
}

// 스티커 하나의 경계 면들 (offset 한 조건마다, 나머지 조건 안의 영역)
// cons 의 7번째 값 = facet 이 아니라 모서리/꼭짓점으로만 닿는 조건 (sim.py `_sticker_cons`).
// 이런 조건은 자기 offset 이 facet 들의 offset 중 최솟값 이하이면 군더더기다: 남은 영역의 점은 스티커 밖까지
// 측지 거리가 그 최솟값 이상이고 (밖 = 각 facet 조건 밖의 합집합), 이 조건 밖은 스티커 밖에 들어 있으므로.
// 그래서 색 틈 > 조각 틈 일 때만 색 벽 조건이 (반대면 cut 조건이) 실제로 들어온다. 빼 두면 계산이 이전과 같다.
export function activeCons(cons, epsPiece, epsColor) {
  const ep = (c) => (c[5] ? epsColor : epsPiece);
  let mn = Infinity;
  for (const c of cons) if (!c[6]) mn = Math.min(mn, ep(c));
  return cons.filter((c) => !c[6] || ep(c) > mn);
}

export function stickerFaces(cons0, epsPiece, epsColor, step = Math.PI / 20) {
  const cons = activeCons(cons0, epsPiece, epsColor);
  const oc = offsetCons(cons, epsPiece, epsColor), faces = [];
  for (let k = 0; k < oc.length; k++) {
    const reg = facetRegion(oc[k][0], oc[k][1], oc.slice(0, k).concat(oc.slice(k + 1)), step);
    if (reg && reg.area >= 1e-10) faces.push(reg);
  }
  return faces;
}

// S³ ∩ {w·x <= e (oc 의 모든 조건)} 위에서 p·x 의 최댓값 (p 는 단위 벡터). 영역이 비면 -Infinity.
// 최대점에서 등호인 조건들의 집합 A 를 고르면, 그 점은 작은 구 S³ ∩ {W_A x = e_A} 위에서 p·x 의 stationary point
// (= 중심 o 에서 p 를 그 평면으로 projection 한 방향의 ±). |A| = 0..3 의 후보를 모두 만들고 나머지 조건을 만족하는 것 중 최대.
// 확인: node 로 균일 샘플 40만 개와 대조 (아래 CLAUDE.md).
// 무한점 숨김 판정에 쓴다 (스티커의 어느 부분이라도 무한점에서 n° 안인지 = 최댓값 >= cos n).
export function maxDotOnRegion(oc0, p, tol = 1e-9, shrink = 1e-6) {
  // 모든 조건을 측지 거리 shrink 만큼 안쪽으로 옮긴다 (offsetCons 와 같은 식). d = 1/2 에서는 cut 4개가 S³ 위 한 점에서
  // 만나서 (0차원 flat 이 접함) 영역이 그 점 하나로만 닿거나 cusp 가 생기는데, 조금 옮기면 d 를 critical 값에서 비킨 것과
  // 같아서 이런 특수한 점이 사라진다 (한 점으로만 닿던 곳은 떨어지고, 진짜 모서리는 일반 모서리로 남는다). 각도 오차는 shrink.
  const oc = oc0.map(([w, e]) => {
    const nw = norm(w), beta = Math.acos(Math.max(-1, Math.min(1, e / nw)));
    return [w, nw * Math.cos(Math.min(Math.PI, beta + shrink))];
  });
  const n = oc.length, D = p.length;
  let best = -Infinity;
  const feasible = (x) => oc.every(([w, e]) => dot(w, x) <= e + tol);
  const tryPoint = (x) => { if (feasible(x)) { const v = dot(p, x); if (v > best) { best = v; maxDotOnRegion.at = x; }   /* .at = 최대점 (확인용) */ } };
  tryPoint(p);
  const subsets = [];
  for (let i = 0; i < n; i++) {
    subsets.push([i]);
    for (let j = i + 1; j < n; j++) {
      subsets.push([i, j]);
      for (let k = j + 1; k < n; k++) subsets.push([i, j, k]);
    }
  }
  for (const A of subsets) {
    // 행 W_A 를 orthonormal 하게 (e 도 같이 변환): Q 행, f 값
    const Q = [], f = [];
    let ok = true;
    for (const i of A) {
      let w = oc[i][0].slice(), e = oc[i][1];
      for (let r = 0; r < Q.length; r++) { const c = dot(w, Q[r]); w = w.map((t, a) => t - c * Q[r][a]); e -= c * f[r]; }
      const l = norm(w);
      if (l < 1e-12) { ok = false; break; }   // 평행한 조건: 건너뜀 (더 작은 A 가 맡는다)
      Q.push(w.map((t) => t / l)); f.push(e / l);
    }
    if (!ok) continue;
    const o = new Array(D).fill(0);
    for (let r = 0; r < Q.length; r++) for (let a = 0; a < D; a++) o[a] += f[r] * Q[r][a];
    const r2 = 1 - dot(o, o);
    if (r2 < -tol) continue;
    const rad = Math.sqrt(Math.max(0, r2));
    let u = p.slice();
    for (const q of Q) { const c = dot(u, q); u = u.map((t, a) => t - c * q[a]); }
    let lu = norm(u);
    if (lu < 1e-12) {                           // p 가 평면에 수직: 구 위 어디나 같은 값. 아무 방향이나
      for (let a = 0; a < D && lu < 1e-6; a++) {
        u = new Array(D).fill(0); u[a] = 1;
        for (const q of Q) { const c = dot(u, q); u = u.map((t, b) => t - c * q[b]); }
        lu = norm(u);
      }
    }
    u = u.map((t) => t / lu);
    tryPoint(o.map((t, a) => t + rad * u[a]));
    tryPoint(o.map((t, a) => t - rad * u[a]));
  }
  return best;
}
