// 스티커 경계 면의 메시: chart loop 를 삼각분할하고, 긴 모서리를 쪼개며 구면 위로 올린다. app.js 와 depth.js 가 같이 쓴다.
import * as THREE from 'three';

const dot4 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
function det4(M) {
  const A = M.map((r) => r.slice());
  let d = 1;
  for (let c = 0; c < 4; c++) {
    let p = c;
    for (let r = c + 1; r < 4; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
    if (Math.abs(A[p][c]) < 1e-12) return 0;
    if (p !== c) { [A[p], A[c]] = [A[c], A[p]]; d = -d; }
    d *= A[c][c];
    for (let r = c + 1; r < 4; r++) {
      const f = A[r][c] / A[c][c];
      for (let k = c; k < 4; k++) A[r][k] -= f * A[c][k];
    }
  }
  return d;
}

function icoUnit(level) {
  const t = (1 + Math.sqrt(5)) / 2;
  let V = [[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t],
    [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]].map((v) => { const l = Math.hypot(...v); return v.map((x) => x / l); });
  let F = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
    [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]];
  for (let l = 0; l < level; l++) {
    const memo = new Map(), F2 = [];
    const mid = (a, b) => {
      const k = a < b ? a + ',' + b : b + ',' + a;
      if (!memo.has(k)) {
        const m = V[a].map((x, i) => x + V[b][i]); const n = Math.hypot(...m);
        V.push(m.map((x) => x / n)); memo.set(k, V.length - 1);
      }
      return memo.get(k);
    };
    for (const [a, b, c] of F) { const ab = mid(a, b), bc = mid(b, c), ca = mid(c, a); F2.push([a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]); }
    F = F2;
  }
  return { V, F };
}

/** 면 하나 (facet.js 의 facetRegion 결과) 를 삼각형으로 나눠 out.pts, out.tris 에 더한다. lmax = 4D 모서리 길이 상한 */
export function faceMesh(f, out, lmax) {
  const lift = (x, y) => {
    const r2 = x * x + y * y, k = 1 / (r2 + 1);
    return [0, 1, 2, 3].map((a) => f.o[a] + (2 * x * f.U1[a] + 2 * y * f.U2[a] + (r2 - 1) * f.N0[a]) * k);
  };
  if (f.full) {
    const { V, F } = icoUnit(3);
    const base = out.pts.length;
    for (const [x, y, z] of V) out.pts.push([0, 1, 2, 3].map((a) => f.o[a] + x * f.U1[a] + y * f.U2[a] + z * f.N0[a]));
    for (const [a, b, c] of F) out.tris.push([base + a, base + b, base + c]);
    return;
  }
  const area = (L) => { let s = 0; for (let i = 0; i < L.length; i++) { const p = L[i], q = L[(i + 1) % L.length]; s += p[0] * q[1] - q[0] * p[1]; } return s / 2; };
  const inPoly = (pt, L) => {
    let c = false;
    for (let i = 0, j = L.length - 1; i < L.length; j = i++) {
      const [xi, yi] = L[i], [xj, yj] = L[j];
      if ((yi > pt[1]) !== (yj > pt[1]) && pt[0] < (xj - xi) * (pt[1] - yi) / (yj - yi) + xi) c = !c;
    }
    return c;
  };
  const loops = f.loops.filter((L) => L.length >= 3);
  if (!loops.length) return;
  const areas = loops.map(area);
  const big = areas.reduce((b, a, i) => (Math.abs(a) > Math.abs(areas[b]) ? i : b), 0);
  const outerSign = Math.sign(areas[big]);
  const outers = loops.filter((_, i) => Math.sign(areas[i]) === outerSign);
  const holes = loops.filter((_, i) => Math.sign(areas[i]) !== outerSign);
  for (const O of outers) {
    const hs = holes.filter((H) => inPoly(H[0], O));
    const contour = O.map(([x, y]) => new THREE.Vector2(x, y));
    const hv = hs.map((H) => H.map(([x, y]) => new THREE.Vector2(x, y)));
    const faces = THREE.ShapeUtils.triangulateShape(contour, hv);
    const chart = [...O, ...hs.flat()];
    // 공유 모서리를 같은 점에서 쪼개도록 (index 쌍 -> 중점) 기억한다: 이웃 삼각형 사이에 틈이 안 생긴다
    const C = chart.map((p) => p.slice()), P = chart.map(([x, y]) => lift(x, y));
    const memo = new Map();
    const mid = (a, b) => {
      const k = a < b ? a + ',' + b : b + ',' + a;
      if (!memo.has(k)) {
        const m = [(C[a][0] + C[b][0]) / 2, (C[a][1] + C[b][1]) / 2];
        C.push(m); P.push(lift(m[0], m[1])); memo.set(k, C.length - 1);
      }
      return memo.get(k);
    };
    const len = (a, b) => Math.hypot(P[a][0] - P[b][0], P[a][1] - P[b][1], P[a][2] - P[b][2], P[a][3] - P[b][3]);
    const T = [];
    const split = (a, b, c, depth) => {
      const l = [len(a, b), len(b, c), len(c, a)];
      const i = l.indexOf(Math.max(...l));
      if (l[i] < lmax || depth > 14) { T.push([a, b, c]); return; }
      if (i === 0) { const m = mid(a, b); split(a, m, c, depth + 1); split(m, b, c, depth + 1); }
      else if (i === 1) { const m = mid(b, c); split(a, b, m, depth + 1); split(a, m, c, depth + 1); }
      else { const m = mid(c, a); split(a, b, m, depth + 1); split(m, b, c, depth + 1); }
    };
    for (const [a, b, c] of faces) split(a, b, c, 0);
    const base = out.pts.length;
    for (const p of P) out.pts.push(p);
    for (const [a, b, c] of T) out.tris.push([base + a, base + b, base + c]);
  }
}

// 면의 4D normal: 면은 초평면 n̂·x = d 위에 있으므로, 점 x 에서 S³ 안의 normal 은 n̂ 을 S³ 의 접공간으로 projection 한 n̂ − (n̂·x) x.
// stereographic projection 이 등각이라, 이 벡터를 미분으로 옮기면 화면에서도 면에 수직이다 (vertex shader).
// 부호는 삼각형의 감긴 방향에 맞춘다 (DoubleSide 조명이 gl_FrontFacing 으로 normal 을 뒤집으므로):
// view 의 원점 x = e₄ 에서 R³ 의 (e1 × e2)·n > 0 은 det[x, e1, e2, n] < 0 과 같고, 회전 (det +1) 과 위치에 따라 바뀌지 않는다.
// 가는 조각 삼각형은 구면 위로 올리면서 접혀 반대로 감기기도 한다 → 꼭짓점 순서를 바꿔 맞춘다.
export function faceNormals(f, out, p0, t0) {
  const [a, b, c] = [f.U1, f.U2, f.N0];
  const d3 = (i, j, k) => a[i] * (b[j] * c[k] - b[k] * c[j]) - a[j] * (b[i] * c[k] - b[k] * c[i]) + a[k] * (b[i] * c[j] - b[j] * c[i]);
  let n = [d3(1, 2, 3), -d3(0, 2, 3), d3(0, 1, 3), -d3(0, 1, 2)];
  const l = Math.hypot(...n);
  n = n.map((t) => t / l);
  for (let i = p0; i < out.pts.length; i++) {
    const x = out.pts[i], c0 = dot4(n, x), v = n.map((t, k) => t - c0 * x[k]), lv = Math.hypot(...v) || 1;
    out.nrm.push(v.map((t) => t / lv));
  }
  const ds = [];
  let sum = 0;
  for (let q = t0; q < out.tris.length; q++) {
    const [i, j, k] = out.tris[q], x = out.pts[i];
    const d = det4([x, out.pts[j].map((t, r) => t - x[r]), out.pts[k].map((t, r) => t - x[r]), out.nrm[i]]);
    ds.push(d); sum += d;
  }
  if (sum > 0) for (let i = p0; i < out.nrm.length; i++) out.nrm[i] = out.nrm[i].map((t) => -t);
  ds.forEach((d, q) => { if (d * sum < 0) { const [i, j, k] = out.tris[t0 + q]; out.tris[t0 + q] = [i, k, j]; } });
}
