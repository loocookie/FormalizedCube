// Face turning 16-cell (구 모델) — 화면 쪽 (float만 다룬다).
// 퍼즐 = S^3를 grip 초평면으로 자른 것. 열림/멈춤 판정과 회전 적용은 Python(sim.py, sphere_fast.py)이 한다.
// 화면 = S^3의 stereographic projection. 어떤 회전 뒤에도 겉면이 S^3 그대로라 겹침이 생기지 않는다.
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { stickerFaces, offsetCons, activeCons, maxDotOnRegion } from './facet.js';

const $ = (id) => document.getElementById(id);
const frac = (s) => { const [a, b] = String(s).split('/'); return b ? +a / +b : +a; };   // Python Fraction 문자열
const nextFrame = () => new Promise((r) => setTimeout(r, 30));   // Python이 막기 전에 화면을 한 번 그리게
const reduceMotion = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
const signName = (name) => name.split('').map((c) => (c === '+' ? '+' : '−')).join('');
const DATA_FILE = 'sphere_1_2.json';   // 틈은 화면에서 S³ 위 offset 으로 만든다 (facet.js, 스티커별 경계 조건 cons)

// ---------------------------------------------------------------------------
// 4D 보조
// ---------------------------------------------------------------------------
const mat4mul = (A, B) => A.map((r) => B[0].map((_, j) => r.reduce((s, a, k) => s + a * B[k][j], 0)));
const mv = (A, x) => A.map((r) => r[0] * x[0] + r[1] * x[1] + r[2] * x[2] + r[3] * x[3]);
const dot4 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
const ident4 = () => [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];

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

// 처음 시점: cell ++++ 의 중심 (1,1,1,1)/2 을 view w = +1 로. stereographic의 극(w = -1)은 cell −−−− 쪽이고 그 cap은 숨긴다.
function frontView() {
  const s2 = Math.SQRT2, s6 = Math.sqrt(6), s12 = Math.sqrt(12);
  const V = [[1 / s2, -1 / s2, 0, 0], [1 / s6, 1 / s6, -2 / s6, 0], [1 / s12, 1 / s12, 1 / s12, -3 / s12], [0.5, 0.5, 0.5, 0.5]];
  if (det4(V) < 0) V[0] = V[0].map((t) => -t);
  return V;
}
let V4 = frontView();   // object -> view

function planeRot(i, j, a) {
  const R = ident4();
  const c = Math.cos(a), s = Math.sin(a);
  R[i][i] = c; R[j][j] = c; R[i][j] = -s; R[j][i] = s;
  return R;
}

// ---------------------------------------------------------------------------
// 상태
// ---------------------------------------------------------------------------
let py;
const call = (expr) => JSON.parse(py.runPython(expr));
let G;                 // 그리기 데이터 (스티커 경계, grip)
let S;                 // 현재 상태 (orient, 열린 grip)
let sel = null;        // 잡은 grip (select 결과)
let preview = null;    // 드래그 중의 float 4D 회전 (돌아가는 조각에 적용)
let movingSet = new Set();
let busy = false;
let animating = false;

// ---------------------------------------------------------------------------
// 스티커 메시: 경계 면마다 chart loop를 삼각분할하고, 긴 모서리를 쪼개며 구면 위로 올린다
// ---------------------------------------------------------------------------
// 세밀함 단계 (스티커마다 고른다). LM = 4D 모서리 길이 상한, STEP = 경계 원 샘플 간격 (LM 에 비례, 0.16 ↔ π/20).
// stereographic 은 점 x 를 1/(1 − p·x) 배로 늘리므로 (p = 무한점, 등각), 스티커의 대표 배율 f 를 곱한 LM·f 가 화면에서의
// 모서리 길이다. 삼각형 예산 TRI_BUDGET 안에서, 모두 단계 0 에서 시작해 LM·f 가 가장 큰 스티커부터 한 단계씩 올린다
// (`chooseLevels`, 멈춰 있을 때만). 삼각형 수는 캐시가 있으면 실제 수, 없으면 단계 0 × 4.6^단계 로 어림 (4^단계 로는 30% 넘침).
// f = 단계 0 메시 꼭짓점 배율의 LV_PCT 백분위. 처음엔 가장 가까운 점 하나로 목표 길이를 맞췄는데, 한쪽 끝만 무한점에 가까운
// 큰 스티커가 통째로 세밀해져서 삼각형이 138만 개 (균일 0.16 의 약 9배) 가 됐다. 메시를 만드는 시간이 삼각형 수에 비례해서 예산을 둔다.
// 단계별 메시는 스티커의 처음 좌표로 만들어 캐시한다 (회전과 무관). 틈을 바꾸면 캐시를 비운다.
// 틈 슬라이더를 끄는 동안은 모든 스티커를 거친 단계 (COARSE) 하나로.
const LM = [0.32, 0.16, 0.08, 0.04], LV_PCT = 0.8, TRI_BUDGET = 145000;   // 균일 0.16 일 때의 삼각형 수 (145384) 와 같게
const STEP = LM.map((l) => Math.PI / 20 * l / 0.16);
const COARSE = -1, LM_COARSE = 0.45, STEP_COARSE = Math.PI / 8;
const lmOf = (lv) => (lv === COARSE ? LM_COARSE : LM[lv]), stepOf = (lv) => (lv === COARSE ? STEP_COARSE : STEP[lv]);
let LMAX = 0.16;       // faceMesh 가 쓰는 지금 단계의 상한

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

function faceMesh(f, out) {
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
      if (l[i] < LMAX || depth > 14) { T.push([a, b, c]); return; }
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

// 전체 메시: 꼭짓점의 처음 4D 좌표 X0, 꼭짓점별 스티커, 스티커별 (조각, 색, 꼭짓점 범위)
let X0, N0, vSticker, TRI, stickers;   // N0 = 꼭짓점의 4D normal (faceNormals)
const meshBad = [];          // 넓이가 안 맞는 면 (삼각분할 확인용)
window.__meshBad = meshBad;
let gapEps = [0, 0];          // 지금 틈 (라디안): [조각, 색]
// 면의 4D normal: 면은 초평면 n̂·x = d 위에 있으므로, 점 x 에서 S³ 안의 normal 은 n̂ 을 S³ 의 접공간으로 projection 한 n̂ − (n̂·x) x.
// stereographic projection 이 등각이라, 이 벡터를 미분으로 옮기면 화면에서도 면에 수직이다 (vertex shader).
// 부호는 삼각형의 감긴 방향에 맞춘다 (DoubleSide 조명이 gl_FrontFacing 으로 normal 을 뒤집으므로):
// view 의 원점 x = e₄ 에서 R³ 의 (e1 × e2)·n > 0 은 det[x, e1, e2, n] < 0 과 같고, 회전 (det +1) 과 위치에 따라 바뀌지 않는다.
// 가는 조각 삼각형은 구면 위로 올리면서 접혀 반대로 감기기도 한다 → 꼭짓점 순서를 바꿔 맞춘다.
function faceNormals(f, out, p0, t0) {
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
function stickerMesh(st, si, lv) {  // 캐시된 단계별 메시 (처음 좌표)
  if (st.lv[lv]) return st.lv[lv];
  const faces = stickerFaces(st.cons, gapEps[0], gapEps[1], stepOf(lv));
  const out = { pts: [], nrm: [], tris: [] };
  LMAX = lmOf(lv);
  for (const f of faces) {
    const t0 = out.tris.length, p0 = out.pts.length;
    faceMesh(f, out);
    faceNormals(f, out, p0, t0);
    // 확인: 메시 넓이 (평평한 삼각형이라 조금 작게 나옴) vs 계산한 넓이
    if (lv === COARSE || f.area === undefined) continue;
    let A = 0;
    for (let q = t0; q < out.tris.length; q++) {
      const [a, b, c] = out.tris[q].map((i) => out.pts[i]);
      const u = a.map((x, k) => b[k] - x), v = a.map((x, k) => c[k] - x);
      const uu = dot4(u, u), vv = dot4(v, v), uv = dot4(u, v);
      A += Math.sqrt(Math.max(uu * vv - uv * uv, 0)) / 2;
    }
    if (Math.abs(A / f.area - 1) > 0.05) meshBad.push({ sticker: si, level: lv, area: f.area, mesh: A, loops: f.loops.length });
  }
  out.cen = [0, 1, 2, 3].map((a) => out.pts.reduce((t, p) => t + p[a], 0) / Math.max(1, out.pts.length));
  st.lv[lv] = out;
  return out;
}
function buildMeshes() {
  const outs = G.stickers.map((s, si) => stickerMesh(s, si, s.level));
  const nv = outs.reduce((t, o) => t + o.pts.length, 0), nt = outs.reduce((t, o) => t + o.tris.length, 0);
  X0 = new Float64Array(nv * 4); N0 = new Float32Array(nv * 4);
  vSticker = new Int32Array(nv); TRI = new Uint32Array(nt * 3);
  let v = 0, t = 0;
  stickers = G.stickers.map((s, si) => {
    const out = outs[si], v0 = v, t0 = t;
    for (let i = 0; i < out.pts.length; i++, v++) { X0.set(out.pts[i], v * 4); N0.set(out.nrm[i], v * 4); vSticker[v] = si; }
    for (const [a, b, c] of out.tris) { TRI[t++] = v0 + a; TRI[t++] = v0 + b; TRI[t++] = v0 + c; }
    return { piece: s.piece, color: s.color, src: s, v0, v1: v, t0, t1: t, cen: out.cen };   // t0, t1 = TRI 안의 범위
  });
}
// 스티커마다 단계를 다시 고른다 (지금 시점·상태 기준). 바뀐 게 있으면 메시와 버퍼를 다시 만들고 true.
// 숨긴 스티커는 가장 거친 단계로 (안 그려지므로).
// 숨김 판정: 스티커 영역 (틈 준 조건 ocons) 위 p·x 의 최댓값 >= cos(hideDeg) 인가 (p = 무한점의 object 좌표).
// 정확한 계산은 스티커당 약 60µs 라 320개를 매 프레임 하면 15ms 이상이다. 그래서 먼저 영역을 품는 cap (중심 q, 각반지름 ρ) 으로 거른다:
// ∠(p, q) − ρ > hideDeg 이면 영역 전체가 멀다. ρ 는 −maxDotOnRegion(−q) = 영역 위 q·x 의 최솟값에서 나온다.
// 걸러지지 않은 것만 정확히 계산하고, p 가 그대로면 지난 값을 쓴다. 결과는 매번 정확히 계산한 것과 같다.
function nearInfinity(st, p) {
  if (!st.cap) {
    const c = stickerMesh(st, -1, st.lv[0] ? 0 : st.level === COARSE ? COARSE : 0).cen, l = Math.hypot(...c), q = c.map((t) => t / l);
    const mn = -maxDotOnRegion(st.ocons, q.map((t) => -t));
    st.cap = { q, rho: Number.isFinite(mn) && l > 1e-9 ? Math.acos(Math.max(-1, Math.min(1, mn))) + 1e-5 : Infinity };
  }
  if (Math.acos(Math.max(-1, Math.min(1, dot4(p, st.cap.q)))) - st.cap.rho > hideDeg * Math.PI / 180 + 1e-5) return false;
  const k = st.near;
  if (!k || k.p[0] !== p[0] || k.p[1] !== p[1] || k.p[2] !== p[2] || k.p[3] !== p[3]) st.near = { p, v: maxDotOnRegion(st.ocons, p) };
  return st.near.v >= HIDE_COS - 1e-9;       // 여유: 판정용 shrink (1e-6 rad) 로 무한점을 품어도 1 보다 조금 작다
}
function chooseLevels() {
  if (!S) return false;
  const pole = [0, 1, 2, 3].map((a) => -V4[3][a]);
  const n = G.stickers.length, f = new Float64Array(n), base = new Float64Array(n), lv = new Int8Array(n);
  let total = 0;
  G.stickers.forEach((st, si) => {
    const o = S.orients[st.piece];
    const pr = [0, 1, 2, 3].map((b) => pole[0] * o[b] + pole[1] * o[4 + b] + pole[2] * o[8 + b] + pole[3] * o[12 + b]);
    const m0 = stickerMesh(st, si, 0);
    base[si] = m0.tris.length;
    total += base[si];
    if (nearInfinity(st, pr)) { f[si] = 0; return; }   // 숨김: 단계 0 그대로
    const fs = m0.pts.map((x) => 1 / Math.max(1e-9, 1 - (pr[0] * x[0] + pr[1] * x[1] + pr[2] * x[2] + pr[3] * x[3])));
    fs.sort((a, b) => a - b);
    f[si] = fs.length ? fs[Math.min(fs.length - 1, Math.floor(LV_PCT * fs.length))] : 0;
  });
  for (;;) {
    let best = -1, bv = 0;
    for (let si = 0; si < n; si++) {
      if (lv[si] >= LM.length - 1 || !f[si]) continue;
      const v = LM[lv[si]] * f[si];
      if (v > bv) { bv = v; best = si; }
    }
    if (best < 0) break;
    const st = G.stickers[best], est = (l) => (st.lv[l] ? st.lv[l].tris.length : base[best] * Math.pow(4.6, l));  // 캐시가 있으면 실제 수
    const add = est(lv[best] + 1) - est(lv[best]);
    if (total + add > TRI_BUDGET) { f[best] = 0; continue; }   // 이 스티커는 더 못 올림, 다음 후보로
    total += add; lv[best]++;
  }
  let changed = false;
  G.stickers.forEach((st, si) => { if (st.level !== lv[si]) { st.level = lv[si]; changed = true; } });
  return changed;
}
function relevel() {
  if (animating || busy || !geo) return;
  const t0 = performance.now();
  if (!chooseLevels()) return;
  remesh();
  window.__relevelMs = performance.now() - t0;
  window.__levels = { count: LM.map((_, l) => G.stickers.filter((st) => st.level === l).length), tris: TRI.length / 3,
    trisBy: LM.map((_, l) => G.stickers.reduce((t, st) => t + (st.level === l && st.lv[l] ? st.lv[l].tris.length : 0), 0)) };   // 확인용
}
function remesh() {
  buildMeshes();
  buildBuffers();
  if (hoverGrip !== null) hoverSet = blockOf(hoverGrip);
  rebuild();
  if (sel && sel.open) { buildBall(); renderDial(); }
}

// ---------------------------------------------------------------------------
// 무대 (본체)
// ---------------------------------------------------------------------------
const stage = $('stage');
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(window.devicePixelRatio);
stage.appendChild(renderer.domElement);
const scene = new THREE.Scene();
scene.background = new THREE.Color(0x1d2436);
const camera = new THREE.PerspectiveCamera(38, 1, 0.1, 200);
camera.position.set(0, 0, 6.5);
const controls = new OrbitControls(camera, renderer.domElement);
controls.addEventListener('end', () => saveSoon());
controls.enableDamping = true;
scene.add(new THREE.HemisphereLight(0xf2f4ff, 0x2a3044, 1.6));
const sun = new THREE.DirectionalLight(0xffffff, 1.4);
sun.position.set(3, 5, 4);
camera.add(sun);
scene.add(camera);

// 회전과 투영은 vertex shader 가 한다 (전에는 매 프레임 JS 가 모든 꼭짓점의 위치, normal, 색을 다시 썼다: 45~85ms).
// 꼭짓점마다 고정: 처음 4D 좌표 x4, 4D normal n4, (조각, 스티커) 번호 → 메시가 바뀔 때만 올린다.
// 프레임마다: 조각별 행렬 V4·preview·orient (pieceTex, 조각당 texel 4개 = 행 4개). 바뀔 때만: 스티커별 색 + 불투명도 (stickerTex),
// 그리는 순서와 숨김 (index, 스티커 단위).
let geo, mesh, pieceTex, stickerTex, drawn = null;   // drawn = 스티커별 지금 그리는 그룹 (3 = 숨김)
let colorOn = null, savedColors = null;    // 색별 보이기 (본체 오른쪽 위 견본). 다이얼 공에는 적용하지 않는다
// 숨김 = 스티커의 어느 부분이라도 무한점에서 hideDeg 안 (색과 상관없음) + 색 체크리스트에서 끈 색. 반투명 흐리기는 없음 (사용자 결정).
// 무한점 근처는 투영하면 무한대로 뻗거나 너무 커지기 때문. 판정은 메시 꼭짓점이 아니라 그려지는 영역 (틈 준 조건 st.ocons) 전체로:
// maxDotOnRegion (facet.js) = 영역 위 p·x 의 최댓값. 무한점을 품은 스티커는 1 이라 각도와 상관없이 숨는다.
let hideDeg = 10, HIDE_COS = Math.cos(hideDeg * Math.PI / 180);   // View 패널 슬라이더 (Hide near infinity)
let GHOST = 0.025;     // 잡은 grip 밖 조각의 불투명도 (4.5% 는 겹쳐서 가운데가 뿌옇게 보여 낮춤, 사용자 결정)
window.__setGhost = (g) => { GHOST = g; rebuild(); };   // 비교용
const HOVER_GHOST = 0.3; // hover 미리보기에서 블록 밖 조각의 불투명도
const FAINT = 0.12;      // 이보다 흐린 면은 깊이 먼저 쓰기에서 뺀다 (앞에서 막처럼 뒤의 반투명을 가리지 않게)
const BRIGHT = 0.35;     // 잡은 블록과 hover 블록에 다 속한 조각을 흰색 쪽으로 섞는 비율
let hoverGrip = null, hoverSet = null;   // 잡기 전 미리보기 (스티커나 grip 버튼에 올렸을 때)
const cellColors = [];
let paletteHex = null;
const PALETTE = ["#f2f2ee", "#15ffea", "#00aa6a", "#ffbf15", "#559595", "#aabfff", "#d46abf", "#5580ea", "#bf95ff", "#d4556a", "#00bfff", "#eaaad4", "#95aa00", "#ffbf95", "#d46a00", "#aaeaaa"];

let depthMesh = null;
const texUniforms = { pieceTex: { value: null }, stickerTex: { value: null } };
// y = x'/(1 + w) (view 좌표 (x', w)), normal 은 그 미분: n'/(1 + w) − x' n_w/(1 + w)² ∥ n' − y n_w.
const VERT_HEAD = `#include <common>
attribute vec4 x4;
attribute vec4 n4;
attribute vec2 ids;
uniform highp sampler2D pieceTex;
uniform highp sampler2D stickerTex;
varying vec4 vPaint;
invariant gl_Position;
vec4 toView(vec4 u) {
  int p = int(ids.x + 0.5);
  return vec4(dot(texelFetch(pieceTex, ivec2(0, p), 0), u), dot(texelFetch(pieceTex, ivec2(1, p), 0), u),
              dot(texelFetch(pieceTex, ivec2(2, p), 0), u), dot(texelFetch(pieceTex, ivec2(3, p), 0), u));
}
vec3 project4(vec4 u) { vec4 x = toView(u); return x.xyz / (1.0 + x.w); }
`;
function onGPU(mat, key) {
  mat.onBeforeCompile = (sh) => {
    Object.assign(sh.uniforms, texUniforms);
    sh.vertexShader = sh.vertexShader.replace('#include <common>', VERT_HEAD)
      .replace('#include <beginnormal_vertex>', 'vec4 nv4 = toView(n4);\nvec3 objectNormal = normalize(nv4.xyz - project4(x4) * nv4.w);')
      .replace('#include <begin_vertex>', 'vec3 transformed = project4(x4);\nvPaint = texelFetch(stickerTex, ivec2(int(ids.y + 0.5), 0), 0);');
    sh.fragmentShader = sh.fragmentShader.replace('#include <common>', '#include <common>\nvarying vec4 vPaint;')
      .replace('#include <color_fragment>', 'diffuseColor *= vPaint;');
  };
  mat.customProgramCacheKey = () => key;
  return mat;
}
// 재질 0 = 보통, 1 = 블록 밖의 조각 (반투명).
// 반투명 면끼리는 순서대로 섞어야 맞는데 깊이 버퍼는 그 순서를 못 준다. 그래서 반투명 부분의 깊이만 먼저 쓰고 (depthMesh),
// 같은 깊이인 곳에만 색을 섞는다: 픽셀마다 가장 앞의 반투명 껍질 하나만 보이고, 그 뒤의 불투명 블록은 비쳐 보인다.
// (두 재질이 같은 깊이를 내야 하므로 shader 에 invariant gl_Position.)
// 그리는 순서: 불투명 블록 (mesh 그룹 0) → 반투명 깊이 (depthMesh 그룹 1, renderOrder 1) → 반투명 색 (투명 목록).
// 그룹 2 = 아주 흐린 면 (FAINT 미만): 깊이 먼저 쓰기 없이 그냥 섞는다 (막이 되어 뒤를 가리지 않게).
// 반투명은 잡기/hover 강조에서만 생긴다 (뒤 cell·무한점 흐리기는 없앰, 사용자 결정).
const faded = () => onGPU(new THREE.MeshLambertMaterial({ side: THREE.DoubleSide, transparent: true, depthWrite: false }), 's3-lambert');
const mainMats = [onGPU(new THREE.MeshLambertMaterial({ side: THREE.DoubleSide }), 's3-lambert'), faded(), faded()];
const depthMats = [new THREE.MeshBasicMaterial({ visible: false }),
  onGPU(new THREE.MeshBasicMaterial({ colorWrite: false, side: THREE.DoubleSide }), 's3-depth'), new THREE.MeshBasicMaterial({ visible: false })];
function floatTex(w, h) {
  const t = new THREE.DataTexture(new Float32Array(w * h * 4), w, h, THREE.RGBAFormat, THREE.FloatType);
  t.needsUpdate = true;                          // 기본 필터가 Nearest, colorSpace 변환 없음
  return t;
}
function buildBuffers() {
  // 틈이나 세밀함을 바꾸면 메시가 통째로 바뀌므로 다시 만든다
  if (mesh) { scene.remove(mesh); scene.remove(depthMesh); geo.dispose(); }
  if (!pieceTex) {
    texUniforms.pieceTex.value = pieceTex = floatTex(4, G.pieces);
    texUniforms.stickerTex.value = stickerTex = floatTex(stickers.length, 1);
  }
  const ids = new Float32Array(vSticker.length * 2);
  for (let v = 0; v < vSticker.length; v++) { ids[v * 2] = stickers[vSticker[v]].piece; ids[v * 2 + 1] = vSticker[v]; }
  geo = new THREE.BufferGeometry();
  geo.setAttribute('x4', new THREE.BufferAttribute(Float32Array.from(X0), 4));
  geo.setAttribute('n4', new THREE.BufferAttribute(N0, 4));
  geo.setAttribute('ids', new THREE.BufferAttribute(ids, 2));
  geo.setIndex(new THREE.BufferAttribute(new Uint32Array(TRI.length), 1).setUsage(THREE.DynamicDrawUsage));
  geo.boundingSphere = new THREE.Sphere(new THREE.Vector3(), 1);   // 위치를 CPU 가 모르므로 화면 밖 거르기는 끈다 (frustumCulled)
  drawn = null;
  mesh = new THREE.Mesh(geo, mainMats);
  depthMesh = new THREE.Mesh(geo, depthMats);
  depthMesh.renderOrder = 1;
  for (const o of [mesh, depthMesh]) { o.frustumCulled = false; o.raycast = () => {}; scene.add(o); }
  // 16칸 색 (cell = grip 순서). exp_colors.py 후보 2: OKLab 에서 음영을 감안해 고른 16색 (흰색 하나 고정, chroma <= 0.17),
  // 가장 비슷한 색 짝들은 같은 조각에 안 나오는 cell (부호 3개 다름) 에. 흰색이 ++++ 에 오도록 마지막 부호를 뒤집는 대칭을 적용
  // (거리 관계는 그대로). 후보 비교용 ?pal=1|2|3 (palettes.json) 은 남겨 둔다.
  if (!cellColors.length) for (let i = 0; i < G.grips.length; i++) {
    cellColors.push(new THREE.Color((paletteHex || PALETTE)[i]));
  }
}

function pieceMatrix(i) {
  const o = S.orients[i];
  let M = [o.slice(0, 4), o.slice(4, 8), o.slice(8, 12), o.slice(12, 16)];
  if (preview && movingSet.has(i)) M = mat4mul(preview, M);
  return M;
}

// ---------------------------------------------------------------------------
// grip 중심 표시 (사용자 결정): m̂ 을 본체와 같은 stereographic projection 으로 보낸 자리에 중립색 점 + 이름.
// 고정된 조각이 없어서 cell 의 목표 색이 정해져 있지 않으므로 색으로 구분하지 않는다. 열린 grip = 채운 점, 막힌 grip = 빈 고리.
// 강조는 grip 버튼과 같은 규칙 (사용자 결정): 열린 점에 올리면 황동색 테두리, 잡으면 황동색 점 + 연한 금색 이름. 둘 다 가려져도 흐려지지 않는다.
// 크기는 그대로. 화면 크기는 일정하다. 조각에 가려진 부분은 흐리게 비친다 (깊이 검사 없이 흐리게 + 있게 진하게, 두 번).
// 무한점에서 20° 안의 중심은 화면 밖으로 멀리 나가므로 그리지 않는다.
// ---------------------------------------------------------------------------
const MARK_SAME = 3, MARK_W = 112, MARK_H = 24, MARK_BEHIND = 0.65, MARK_MIN_W = -Math.cos(20 * Math.PI / 180);
let marks = [];                  // grip 마다 {back, front, tex: {blocked, open, hover, held}}
function markTexture(name, state) {
  const open = state !== 'blocked', edge = state === 'hover' ? '#c9a75e' : '#1d2436';
  const k = 3, cv = document.createElement('canvas');
  cv.width = MARK_W * k; cv.height = MARK_H * k;
  const c = cv.getContext('2d');
  c.scale(k, k);
  const x = MARK_W / 2, y = MARK_H / 2;
  c.beginPath(); c.arc(x, y, 4, 0, 2 * Math.PI);
  c.lineWidth = open ? 3 : 5; c.strokeStyle = edge; c.stroke();
  if (open) { c.fillStyle = state === 'held' ? '#c9a75e' : '#ffffff'; c.fill(); } else { c.lineWidth = 2; c.strokeStyle = '#ffffff'; c.stroke(); }
  c.font = '600 13px "IBM Plex Sans", sans-serif';
  c.letterSpacing = '1px'; c.textBaseline = 'middle';
  c.fillStyle = 'rgba(29, 36, 54, 0.8)';          // 이름 바탕: 색 위에서 + 와 − 가 구분되게
  c.beginPath(); c.roundRect(x + 8, y - 8, c.measureText(signName(name)).width + 6, 16, 4); c.fill();
  if (state === 'hover') { c.lineWidth = 1.5; c.strokeStyle = edge; c.stroke(); }
  c.fillStyle = state === 'held' ? '#f3e6c8' : '#ffffff'; c.fillText(signName(name), x + 11.5, y + 0.5);
  const t = new THREE.CanvasTexture(cv);
  t.colorSpace = THREE.SRGBColorSpace;
  return t;
}
function buildMarks() {
  marks = G.grips.map((g) => {
    const tex = Object.fromEntries(['blocked', 'open', 'hover', 'held'].map((t) => [t, markTexture(g.name, t)]));
    const make = (depthTest, opacity, order) => {
      const sp = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex.open, transparent: true, depthTest, depthWrite: false,
        opacity, sizeAttenuation: false, toneMapped: false }));
      sp.renderOrder = order;
      scene.add(sp);
      return sp;
    };
    return { tex, back: make(false, MARK_BEHIND, 10), front: make(true, 1, 11) };
  });
}
function updateMarks() {
  if (!marks.length || !S) return;
  const on = $('centers').checked, opened = new Set(S.open);
  marks.forEach((k, g) => {
    const m = G.grips[g].m, v = mv(V4, m.map((t) => t / Math.hypot(...m)));
    k.on = on && v[3] > MARK_MIN_W;
    k.held = !!(sel && sel.open && sel.grip === g);
    const state = k.held ? 'held' : !opened.has(g) ? 'blocked' : markHover === g ? 'hover' : 'open';
    const strong = state === 'held' || state === 'hover';
    k.back.material.opacity = strong ? 1 : MARK_BEHIND;
    k.back.renderOrder = strong ? 12 : 10;
    k.front.renderOrder = strong ? 13 : 11;
    for (const sp of [k.back, k.front]) {
      sp.visible = k.on;
      if (!k.on) continue;
      sp.position.set(v[0], v[1], v[2]).divideScalar(1 + v[3]);
      sp.material.map = k.tex[state];
    }
  });
}
function sizeMarks() {            // sizeAttenuation 이 없을 때 scale 1 = 화면 높이의 projection[1][1] / 2 배
  const W = stage.clientWidth, H = stage.clientHeight, u = 2 / (H * camera.projectionMatrix.elements[5]);
  camera.updateMatrixWorld();
  // 화면에서 MARK_SAME px 안에 겹치는 점은 하나만 그린다: 잡은 grip, 없으면 앞쪽 (정면에서 세 개가 한 줄). 이름이 포개지지 않고, 보이는 것이 잡힌다.
  const shown = [];
  for (const k of marks) {
    if (!k.on) continue;
    const p = k.front.position.clone().project(camera);
    k.sx = (p.x + 1) / 2 * W; k.sy = (1 - p.y) / 2 * H; k.sz = p.z;      // 화면 px (캔버스 왼쪽 위 기준), 깊이
    for (const sp of [k.back, k.front]) sp.scale.set(MARK_W * u, MARK_H * u, 1);
    shown.push(k);
  }
  shown.sort((a, b) => b.held - a.held || a.sz - b.sz);       // 잡은 grip 이 먼저, 그다음 앞쪽
  shown.forEach((k, i) => {
    const vis = k.sz < 1 && !shown.slice(0, i).some((q) => q.front.visible && Math.hypot(q.sx - k.sx, q.sy - k.sy) < MARK_SAME);
    k.back.visible = k.front.visible = vis;
  });
}

function rebuild() {
  const _t0 = performance.now();
  if (!G || !S) return;
  updateMarks();
  const pole = [0, 1, 2, 3].map((a) => -V4[3][a]);   // 무한점 (view (0,0,0,-1)) 의 object 좌표
  // 1) 조각별 행렬
  const Mobj = new Array(G.pieces), pm = pieceTex.image.data;
  for (let i = 0; i < G.pieces; i++) {
    const A = Mobj[i] = pieceMatrix(i);
    for (let r = 0; r < 4; r++) for (let c = 0; c < 4; c++) {
      pm[i * 16 + r * 4 + c] = V4[r][0] * A[0][c] + V4[r][1] * A[1][c] + V4[r][2] * A[2][c] + V4[r][3] * A[3][c];
    }
  }
  pieceTex.needsUpdate = true;
  // 2) 스티커별 색, 불투명도, 그룹 (0 불투명 / 1 반투명 / 2 아주 흐림 / 3 숨김)
  const held = !!(sel && sel.open), paint = stickerTex.image.data, next = new Uint8Array(stickers.length);
  let nHidden = 0;
  for (let si = 0; si < stickers.length; si++) {
    const st = stickers[si], Mo = Mobj[st.piece], p = st.piece;
    // 숨김 판정: 무한점을 object 좌표로 (Moᵀ pole) 옮겨서. 색 체크리스트에서 끈 색도 숨긴다 (색 = 원래 cell, 섞여도 따라감)
    const pr = [0, 1, 2, 3].map((b) => pole[0] * Mo[0][b] + pole[1] * Mo[1][b] + pole[2] * Mo[2][b] + pole[3] * Mo[3][b]);
    if ((colorOn && !colorOn[st.color]) || nearInfinity(st.src, pr)) { next[si] = 3; nHidden++; continue; }
    // 잡기/hover 강조, 두 블록에 다 속하면 밝게
    let al = 1, br = 0;
    if (held) {
      const inH = movingSet.has(p), inV = hoverSet ? hoverSet.has(p) : false;
      al = inH ? 1 : inV ? HOVER_GHOST : GHOST;
      br = inH && inV ? BRIGHT : 0;
    } else if (hoverSet) al = hoverSet.has(p) ? 1 : HOVER_GHOST;
    const col = cellColors[st.color];
    paint[si * 4] = col.r + (1 - col.r) * br; paint[si * 4 + 1] = col.g + (1 - col.g) * br;
    paint[si * 4 + 2] = col.b + (1 - col.b) * br; paint[si * 4 + 3] = al;
    next[si] = al > 0.999 ? 0 : al >= FAINT ? 1 : 2;
  }
  stickerTex.needsUpdate = true;
  window.__hidden = nHidden;                     // 확인용: 숨긴 스티커 수
  // 3) index: 그룹이 바뀐 스티커가 있을 때만. 불투명 → 반투명 → 아주 흐림 순서로 쓰고 group 으로 나눈다.
  if (!drawn || next.some((g, i) => g !== drawn[i])) {
    const idx = geo.index.array;
    let t = 0;
    geo.clearGroups();
    for (let g = 0; g < 3; g++) {
      const from = t;
      stickers.forEach((st, si) => { if (next[si] === g) { idx.set(TRI.subarray(st.t0, st.t1), t); t += st.t1 - st.t0; } });
      geo.addGroup(from, t - from, g);
    }
    geo.setDrawRange(0, t);
    geo.index.needsUpdate = true;
    drawn = next;
  }
  window.__rebuildMs = performance.now() - _t0;   // 확인용
  saveSoon();
}
// 그려진 그림의 반지름 (카메라를 처음 맞출 때만 쓴다): bounding box 중심에서 가장 먼 꼭짓점까지. shader 와 같은 식을 JS 로.
function drawnRadius() {
  const box = new THREE.Box3(), pts = [], pm = pieceTex.image.data;
  stickers.forEach((st, si) => {
    if (drawn[si] === 3) return;
    const o = st.piece * 16;
    for (let v = st.v0; v < st.v1; v++) {
      const y = [0, 1, 2, 3].map((r) => pm[o + r * 4] * X0[v * 4] + pm[o + r * 4 + 1] * X0[v * 4 + 1] + pm[o + r * 4 + 2] * X0[v * 4 + 2] + pm[o + r * 4 + 3] * X0[v * 4 + 3]);
      const q = new THREE.Vector3(y[0], y[1], y[2]).divideScalar(1 + y[3]);
      box.expandByPoint(q); pts.push(q);
    }
  });
  if (!pts.length) return 1;
  const c = box.getCenter(new THREE.Vector3());
  return Math.sqrt(pts.reduce((m, q) => Math.max(m, c.distanceToSquared(q)), 0));
}

// 반지름 r 인 구가 화면에 들어오는 카메라 거리 (세로·가로 시야 중 좁은 쪽 기준)
function fitDist(r, aspect) {
  const v = camera.fov / 2 * Math.PI / 180, h = Math.atan(Math.tan(v) * aspect);
  return 1.08 * r / Math.sin(Math.min(v, h));
}
let camR0 = null;      // 처음 맞출 때의 그림 반지름 (창 크기 보정용)
function resize() {
  const w = stage.clientWidth, h = stage.clientHeight;
  if (!w || !h) return;
  const oldAspect = camera.aspect;
  renderer.setSize(w, h, false);
  camera.aspect = w / h;
  camera.updateProjectionMatrix();
  // 창 크기가 바뀌면 (사용자 조작이 아니라 화면 틀이 바뀐 것) 처음 맞춘 거리의 비율만큼 카메라 거리를 보정한다.
  // 휠로 확대한 정도는 그대로 남는다. 그 밖의 자동 크기 조정은 없다.
  if (camR0 !== null && Math.abs(oldAspect - camera.aspect) > 1e-6) {
    const k = fitDist(camR0, camera.aspect) / fitDist(camR0, oldAspect);
    camDist0 *= k;
    camera.position.sub(controls.target).multiplyScalar(k).add(controls.target);
  }
}
window.addEventListener('resize', resize);

// 색 체크리스트: 견본을 누르면 그 색을 숨기거나 보이고, Alt+클릭은 그 색만 보인다. "All" 은 전부 켜고 "None" 은 전부 끈다.
function buildColorChips() {
  colorOn = new Uint8Array(G.grips.length).fill(1);
  if (Array.isArray(savedColors) && savedColors.length === colorOn.length) colorOn.set(savedColors.map((t) => (t ? 1 : 0)));
  const box = $('colors');
  const chips = G.grips.map((g, i) => {
    const b = document.createElement('button');
    b.className = 'chip';
    b.style.setProperty('--c', '#' + cellColors[i].getHexString());
    b.title = signName(g.name);
    b.setAttribute('aria-label', `Show color ${g.name}`);
    b.setAttribute('aria-pressed', 'true');
    b.onclick = (e) => {
      if (e.altKey) { colorOn.fill(0); colorOn[i] = 1; }
      else colorOn[i] ^= 1;
      sync();
    };
    box.appendChild(b);
    return b;
  });
  const all = document.createElement('button');
  all.className = 'all';
  all.textContent = 'All';
  all.setAttribute('aria-label', 'Show all colors');
  all.onclick = () => { colorOn.fill(1); sync(); };
  box.appendChild(all);
  const none = document.createElement('button');
  none.className = 'all';
  none.textContent = 'None';
  none.setAttribute('aria-label', 'Hide all colors');
  none.onclick = () => { colorOn.fill(0); sync(); };
  box.appendChild(none);
  function sync() {
    chips.forEach((b, i) => b.setAttribute('aria-pressed', colorOn[i] ? 'true' : 'false'));
    all.disabled = colorOn.every((t) => t);
    none.disabled = colorOn.every((t) => !t);
    rebuild();
  }
  sync();
}

// 본체에서 grip 고르기 (사용자 결정): 화면의 grip 중심 점에서 MARK_PICK px 안일 때만. 스티커에는 반응하지 않는다
// (전에는 어디에 있든 가장 가까운 grip 이 잡혀서 마우스를 움직일 때 거슬렸다). 점 표시를 끄면 이것도 꺼진다.
// 올리면 HOVER_WAIT 뒤에 미리보기 (지나갈 때 번쩍이지 않게), 누르면 잡고 잡은 점을 다시 누르면 놓는다.
const MARK_PICK = 12, HOVER_WAIT = 100, CLICK_SLOP = 4;
let markHover = null, markTimer = 0;
function markAt(e) {              // 그려진 점 중 가장 가까운 것
  if (!S || busy || animating || wheel || !$('centers').checked) return null;
  const r = renderer.domElement.getBoundingClientRect();
  let best = null, bd = MARK_PICK;
  marks.forEach((k, g) => {
    if (!k.front.visible) return;
    const d = Math.hypot(r.left + k.sx - e.clientX, r.top + k.sy - e.clientY);
    if (d <= bd) { bd = d; best = g; }
  });
  return best;
}
function hoverMark(g) {
  const held = !!(sel && sel.open), open = g !== null && S.open.includes(g);
  renderer.domElement.style.cursor = open ? 'pointer' : '';
  if (g !== null && !open && !held) g = null;
  if (g === markHover) return;
  clearTimeout(markTimer);
  if (markHover !== null && hoverGrip === markHover && !busy && !animating) previewGrip(null);
  markHover = g;
  updateMarks();
  if (g !== null) markTimer = setTimeout(() => { if (markHover === g && !busy && !animating) previewGrip(g); }, HOVER_WAIT);
}
function clickMark(g) {
  if (g === null || !S.open.includes(g)) return;
  clearTimeout(markTimer);
  markHover = null;
  renderer.domElement.style.cursor = '';
  if (sel && sel.grip === g) releaseGrip(); else selectGrip(g);
}
renderer.domElement.addEventListener('pointermove', (e) => {
  if (down) {
    if (Math.hypot(e.clientX - down.x, e.clientY - down.y) > CLICK_SLOP) down.moved = true;
    if (down.moved) hoverMark(null);
  } else if (e.pointerType !== 'touch') hoverMark(markAt(e));
});
renderer.domElement.addEventListener('pointerleave', () => hoverMark(null));
window.addEventListener('pointercancel', () => { down = null; controls.enabled = true; });

// Shift+드래그 = 4D 시점
let down = null;
renderer.domElement.addEventListener('pointerdown', (e) => {
  down = { x: e.clientX, y: e.clientY, button: e.button, moved: false, shift: e.shiftKey, lx: e.clientX, ly: e.clientY };
  if (e.shiftKey) controls.enabled = false;
});
renderer.domElement.addEventListener('pointermove', (e) => {
  if (!down || !down.shift) return;
  const dx = e.clientX - down.lx, dy = e.clientY - down.ly;
  down.lx = e.clientX; down.ly = e.clientY;
  V4 = mat4mul(mat4mul(planeRot(0, 3, dx * 0.006), planeRot(1, 3, -dy * 0.006)), V4);
  rebuild();
  realignDial();
  markBack();
});
window.addEventListener('pointerup', (e) => {
  if (!down) return;
  const wasShift = down.shift, click = !down.moved && !wasShift && down.button === 0
    && Math.hypot(e.clientX - down.x, e.clientY - down.y) <= CLICK_SLOP;
  down = null;
  controls.enabled = true;
  if (click) clickMark(markAt(e));
  if (wasShift) relevel();
});

// grip g 의 블록 = 스티커 중심이 cap 안에 있는 조각 (열린 grip이면 조각이 cap 한쪽에만 있으므로 정확)
function blockOf(g) {
  const m = G.grips[g].m, c = G.grips[g].c, out = new Set();
  for (const st of stickers) if (dot4(mv(pieceMatrix(st.piece), st.cen), m) > c) out.add(st.piece);
  return out;
}
function previewGrip(g) {
  const held = !!(sel && sel.open);
  if (held && g === sel.grip) g = null;                // 잡은 grip 자신은 미리보기 없음
  // 잡기 전에는 막힌 grip 은 잡을 수 없으니 미리보기도 없다. 잡은 동안은 관계를 보려고 막힌 grip 도 보여준다
  // (그때 블록 = 스티커 중심이 cap 안인 조각, 걸친 조각은 근사)
  if (g !== null && !held && !S.open.includes(g)) g = null;
  if (g === hoverGrip) return;
  hoverGrip = g;
  hoverSet = g === null ? null : blockOf(g);
  rebuild();
  if (held) { buildBall(); renderDial(); }
}

// ---------------------------------------------------------------------------
// Turn 다이얼: 잡은 grip의 블록을 구로 그린다.
// cap {m̂·x ≥ d} ∩ S^3 를 -m̂ 에서 stereographic projection 하면 원점 중심의 공이 되고,
// Stab(m) 의 회전이 이 공의 3D 회전 R3 = B R Bᵀ 그대로가 된다 (m̂·x 가 회전에 불변이라).
// 공 겉면 = grip의 cut 구면 위에 있는 스티커 면. 축 끝점(점)도 공에 붙어 같이 돈다.
// ---------------------------------------------------------------------------
const poleCanvas = $('pole');
const pr = new THREE.WebGLRenderer({ canvas: poleCanvas, antialias: true });
pr.setPixelRatio(window.devicePixelRatio);
pr.setSize(280, 280, false);
const ps = new THREE.Scene();
ps.background = new THREE.Color(0x1d2436);
const pcam = new THREE.PerspectiveCamera(34, 1, 0.1, 100);
pcam.position.set(0, 0, 12);
ps.add(new THREE.HemisphereLight(0xffffff, 0x303040, 1.2));
const dsun = new THREE.DirectionalLight(0xffffff, 1.5);
dsun.position.set(3, 4, 0);          // 카메라 기준 (카메라를 돌려도 빛이 같은 쪽에서 온다)
pcam.add(dsun);
ps.add(pcam);
const renderDial = () => pr.render(ps, pcam);

// ---------------------------------------------------------------------------
// 다이얼 방향을 본체에 맞추기.
// 본체 화면 중심 = object 방향 c = V4[3]. grip 중심 m̂ 을 c 로 보내는 가장 짧은 4D 회전 Q (span(m̂, c) 평면 안)로
// 본체 시점을 돌렸다고 보고, 그 시점 V' = V4 Q 의 처음 세 행을 다이얼의 3D 기저로 쓴다 (V'[3] = Qᵀc = m̂).
// 그러면 grip이 이미 화면 중심이면 본체와 똑같고, 아니면 차이는 boost(늘이고 당기기)뿐이라고 본다.
// m̂ = −c (grip이 무한점 쪽)이면 평면이 정해지지 않으므로 Python이 준 기저를 쓴다.
// 3D 카메라도 본체 카메라와 같은 방향에서 보게 한다.
// ---------------------------------------------------------------------------
function alignedBasis() {
  const nm = Math.hypot(...sel.m), a = sel.m.map((t) => t / nm);
  // cap이 무한점(−c)을 품으면 (c·m̂ < −d) 본체에서 그 블록은 구면의 바깥이다. 그때는 m̂ 을 무한점 −c 로 보내는
  // 최소 회전을 쓴다: 그러면 V'[3] = −m̂ 이고, 다이얼 공과 본체가 반전(y → y/|y|² 꼴)으로만 다르므로
  // 원점에서 본 방향이 정확히 같다 = 다이얼 공 겉면(cut 구면, S²)의 색이 본체에서 같은 방향의 색과 같다.
  // (m̂ = −c 정확히일 때 c 쪽 규칙은 회전 평면이 안 정해지고, 근처에서는 방향이 크게 튄다. 이 규칙이면 그 근처가 Q ≈ I 라 안정.)
  const d = frac(sel.c) / nm;
  const pole = dot4(V4[3], a) < -d - 1e-9;
  const b = pole ? V4[3].map((t) => -t) : V4[3];
  const ab = dot4(a, b);
  if (1 + ab < 1e-6) return sel.basis0;
  // Q = I − (a+b)(a+b)ᵀ/(1+a·b) + 2 b aᵀ  (a → b, 평면 밖은 고정)
  const sab = a.map((t, i) => t + b[i]);
  const Q = [0, 1, 2, 3].map((i) => [0, 1, 2, 3].map((j) => (i === j) - sab[i] * sab[j] / (1 + ab) + 2 * b[i] * a[j]));
  const Vp = mat4mul(V4, Q);
  return [Vp[0], Vp[1], Vp[2]];
}
// 본체에서 cap 경계 구면의 상: view 좌표 n = V4 m̂ 일 때 (d + n₄)|y|² − 2 n'·y + (d − n₄) = 0 → 중심 n'/(d + n₄).
// d + n₄ ≈ 0 이면 cap이 무한점에 닿아 상이 평면/바깥이 되므로 null.
function mainBallCenter() {
  if (!sel || !sel.open) return null;
  const nm = Math.hypot(...sel.m), n = mv(V4, sel.m.map((t) => t / nm)), d = frac(sel.c) / nm;
  const den = d + n[3];
  if (den < 1e-3) return null;
  return new THREE.Vector3(n[0] / den, n[1] / den, n[2] / den);
}
function syncDialCamera() {
  // 다이얼 카메라 = 본체 카메라에서 그 공의 중심을 보는 방향 (본체에서 공을 비스듬히 보는 것까지 맞춘다)
  const c = mainBallCenter();
  const d = camera.position.clone().sub(c || controls.target).normalize();
  if (pcam.userData.d && pcam.userData.d.equals(d) && pcam.up.equals(camera.up)) return false;
  pcam.userData.d = d;
  pcam.up.copy(camera.up);
  pcam.position.copy(d).multiplyScalar(12);
  pcam.lookAt(0, 0, 0);
  pcam.updateMatrixWorld();
  return true;
}

const BALL_R = 2.4;            // 화면에서 공 반지름
const dialR = BALL_R * 1.12;   // 축 끝점 반지름
const ballGroup = new THREE.Group();   // 공과 축 끝점: 미리보기 회전을 통째로 받는다
ps.add(ballGroup);
let ballMesh = null;
const axisGroup = new THREE.Group();
ballGroup.add(axisGroup);

function buildBall() {
  if (ballMesh) { ballGroup.remove(ballMesh); ballMesh.geometry.dispose(); ballMesh = null; }
  if (!sel || !sel.open) return;
  const B = sel.basis, nm = Math.hypot(...sel.m), mh = sel.m.map((t) => t / nm);
  const d = frac(sel.c) / nm;
  const k = BALL_R * (1 + d) / Math.sqrt(1 - d * d);   // cap 경계 (반지름 ρ/(1+d)) 를 BALL_R 로
  const P3 = new Float32Array(X0.length / 4 * 3);
  const used = new Uint8Array(stickers.length);
  stickers.forEach((st, si) => {
    if (!movingSet.has(st.piece)) return;
    used[si] = 1;
    const M = pieceMatrix(st.piece);
    let cx = 0, cy = 0, cz = 0;
    for (let v = st.v0; v < st.v1; v++) {
      const x0 = [X0[v * 4], X0[v * 4 + 1], X0[v * 4 + 2], X0[v * 4 + 3]];
      const x = mv(M, x0);
      const w = 1 + dot4(mh, x);
      for (let a = 0; a < 3; a++) P3[v * 3 + a] = k * dot4(B[a], x) / w;
      cx += P3[v * 3]; cy += P3[v * 3 + 1]; cz += P3[v * 3 + 2];
    }
    const n = st.v1 - st.v0, sh = 0.94;             // 스티커(색)끼리 살짝 띄운다
    cx /= n; cy /= n; cz /= n;
    for (let v = st.v0; v < st.v1; v++) {
      P3[v * 3] = cx + sh * (P3[v * 3] - cx);
      P3[v * 3 + 1] = cy + sh * (P3[v * 3 + 1] - cy);
      P3[v * 3 + 2] = cz + sh * (P3[v * 3 + 2] - cz);
    }
  });
  const pos = [], col = [];
  const nt = TRI.length / 3;
  for (let q = 0; q < nt; q++) {
    const a = TRI[q * 3], b = TRI[q * 3 + 1], c = TRI[q * 3 + 2];
    const si = vSticker[a];
    if (!used[si]) continue;
    const cc = cellColors[stickers[si].color];
    // hover 한 grip 블록에도 속하는 조각은 밝게 (본체와 같은 표시)
    const br = hoverSet && hoverSet.has(stickers[si].piece) ? BRIGHT : 0;
    const r = cc.r + (1 - cc.r) * br, g = cc.g + (1 - cc.g) * br, bl = cc.b + (1 - cc.b) * br;
    for (const v of [a, b, c]) { pos.push(P3[v * 3], P3[v * 3 + 1], P3[v * 3 + 2]); col.push(r, g, bl); }
  }
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  geo.setAttribute('color', new THREE.Float32BufferAttribute(col, 3));
  geo.computeVertexNormals();
  ballMesh = new THREE.Mesh(geo, new THREE.MeshLambertMaterial({ vertexColors: true, side: THREE.DoubleSide }));
  ballMesh.userData.basis = B.map((r) => r.slice());
  ballGroup.add(ballMesh);
}

function realignDial() {
  if (!sel || !sel.open || wheel || tween || preview) return;
  sel.basis = alignedBasis();
  buildDial(true);
}
// 기저만 B₀ → B 로 바뀌면 (시점 이동) 공의 점 k·Bx/(1 + m̂·x) 는 3D 회전 B B₀ᵀ 만큼 돌 뿐이라 메시를 다시 만들지 않는다.
// 방향이 뒤집히면 (cap 이 무한점을 품기 시작하거나 벗어날 때 det = −1) 새로 만든다.
function turnBall() {
  const B = sel.basis, B0 = ballMesh && ballMesh.userData.basis;
  if (!B0) return false;
  const M = B.map((r) => B0.map((q) => dot4(r, q)));
  const R = new THREE.Matrix4().set(...M[0], 0, ...M[1], 0, ...M[2], 0, 0, 0, 0, 1);
  if (R.determinant() < 0) return false;
  ballMesh.quaternion.setFromRotationMatrix(R);
  return true;
}
function buildDial(sameBlock = false) {
  $('dialbox').hidden = !(sel && sel.open);   // 다이얼은 grip 을 잡았을 때만 (본체 오른쪽 아래)
  axisGroup.clear(); axes = [];
  ballGroup.quaternion.identity();
  shown = { ax: null, deg: 0 };
  if (!sameBlock || !turnBall()) buildBall();
  if (sel && sel.open) buildAxes();
  renderDial();
}

const turnDeg = (T) => Math.acos(Math.max(-1, Math.min(1, frac(T.cos)))) * 180 / Math.PI;

// ---------------------------------------------------------------------------
// 축 + 각도: stop R 을 m^⊥ (다이얼의 3D) 에서 축 a, 각 θ 로 나누고 같은 축끼리 묶는다.
// 축 끝점 a, -a 를 점으로 표시하고, 끝점을 누르면 그 축의 stop들이 휠에 놓인다.
// 휠 위치 = 바깥에서 그 끝점을 봤을 때의 반시계 각도 (휠 모양이 곧 회전).
// ---------------------------------------------------------------------------
let axes = [];                 // [{a: Vector3, stops: [{k, deg}]}]  deg: a 기준 반시계 (0, 360)

function r3Of(R) {             // R3 = B R Bᵀ
  const B = sel.basis;
  return [0, 1, 2].map((i) => [0, 1, 2].map((j) => {
    let s = 0;
    for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) s += B[i][a] * R[a][b] * B[j][b];
    return s;
  }));
}
// 축 a (3D, 단위), 각 φ (라디안) 의 회전 -> 4D: R4 = Bᵀ R3 B + m mᵀ/|m|²
function r4Of(a, phi) {
  const R3 = new THREE.Matrix4().makeRotationAxis(a, phi).elements;   // column-major
  const B = sel.basis, m = sel.m, mm = dot4(m, m);
  return [0, 1, 2, 3].map((p) => [0, 1, 2, 3].map((q) => {
    let s = m[p] * m[q] / mm;
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) s += B[i][p] * R3[j * 4 + i] * B[j][q];
    return s;
  }));
}
function axisAngle(R3) {
  const c = Math.max(-1, Math.min(1, (R3[0][0] + R3[1][1] + R3[2][2] - 1) / 2));
  const th = Math.acos(c);
  let a;
  if (Math.sin(th) > 1e-6) {
    a = new THREE.Vector3(R3[2][1] - R3[1][2], R3[0][2] - R3[2][0], R3[1][0] - R3[0][1]).normalize();
  } else {                     // 180°: (R + I)/2 = a aᵀ 의 가장 긴 열
    const cols = [0, 1, 2].map((j) => new THREE.Vector3(R3[0][j] + (j === 0), R3[1][j] + (j === 1), R3[2][j] + (j === 2)));
    a = cols.reduce((x, y) => (y.length() > x.length() ? y : x)).normalize();
  }
  return { a, deg: th * 180 / Math.PI };
}
const dotGeo = new THREE.SphereGeometry(0.16, 16, 10);
function buildAxes() {
  axes = [];
  axisGroup.clear();
  if (!sel || !sel.open) return;
  for (let k = 0; k < sel.turns.length; k++) {
    let { a, deg } = axisAngle(r3Of(sel.turns[k].R));
    const lead = [a.x, a.y, a.z].find((t) => Math.abs(t) > 1e-6);
    if (lead < 0) { a = a.clone().negate(); deg = (360 - deg) % 360; }   // 축 방향을 하나로 정하고 각도를 맞춘다
    let ax = axes.find((x) => x.a.distanceTo(a) < 1e-6);
    if (!ax) { ax = { a, stops: [] }; axes.push(ax); }
    ax.stops.push({ k, deg });
  }
  axes.forEach((ax, i) => {
    for (const sgn of [1, -1]) {
      const dot = new THREE.Mesh(dotGeo, new THREE.MeshBasicMaterial({ color: 0xd4a84a, transparent: true, opacity: 1 }));
      dot.position.copy(ax.a).multiplyScalar(sgn * dialR);
      dot.userData = { axis: i, sgn };
      axisGroup.add(dot);
    }
  });
  refreshAxisDepth();
}
const _wp = new THREE.Vector3();
function refreshAxisDepth() {   // 뒤쪽 끝점은 흐리게, 누를 수 없게 (공과 같이 돌므로 world 좌표로)
  for (const g of axisGroup.children) {
    g.getWorldPosition(_wp);
    const front = _wp.dot(pcam.position) / pcam.position.length() > -0.05 * dialR;
    g.material.opacity = front ? 1 : 0.25;
    g.userData.front = front;
  }
}

const dialRay = new THREE.Raycaster();
function axisAt(e) {
  const r = poleCanvas.getBoundingClientRect();
  const ndc = new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1);
  dialRay.setFromCamera(ndc, pcam);
  const hit = dialRay.intersectObjects(axisGroup.children.filter((g) => g.userData.front))[0];
  return hit ? hit.object : null;
}
let hovered = null;
function setHover(g) {
  if (hovered === g) return;
  if (hovered) hovered.scale.setScalar(1);
  hovered = g;
  if (g) g.scale.setScalar(1.6);
  renderDial();
}

// ---------------------------------------------------------------------------
// 회전 애니메이션: 축 하나 위의 각도만 움직인다 (같은 축 안에서 stop을 바꾸면 각도만 바뀐다).
// 각도는 처음엔 (-180, 180] 로 짧은 쪽, 그다음부터는 지금 각도에서 가까운 쪽 (nearDeg). 공과 본체에 같은 회전을 준다.
// ---------------------------------------------------------------------------
let shown = { ax: null, deg: 0 };      // 지금 그려진 회전
let tween = null;
function showRotation(ax, deg) {
  shown = { ax, deg };
  if (!ax || Math.abs(deg) < 1e-9) {
    ballGroup.quaternion.identity();
    preview = null;
  } else {
    const phi = deg * Math.PI / 180;
    ballGroup.quaternion.setFromAxisAngle(ax.a, phi);
    preview = r4Of(ax.a, phi);
  }
  refreshAxisDepth();
  renderDial();
  rebuild();
}
function rotateTo(ax, deg, done) {
  if (tween) cancelAnimationFrame(tween.raf);
  const from = shown.ax === ax ? shown.deg : 0;
  if (shown.ax && shown.ax !== ax) showRotation(null, 0);
  if (reduceMotion) { showRotation(ax, deg); tween = null; if (done) done(); return; }
  const t0 = performance.now(), dur = 160 + 1.6 * Math.abs(deg - from);   // 90°에 약 300ms
  animating = true;
  tween = { raf: 0 };
  const step = (now) => {
    const u = Math.min(1, (now - t0) / dur), e = u < 0.5 ? 2 * u * u : 1 - Math.pow(-2 * u + 2, 2) / 2;
    showRotation(ax, from + (deg - from) * e);
    if (u < 1) tween.raf = requestAnimationFrame(step);
    else { tween = null; animating = false; if (done) done(); }
  };
  tween.raf = requestAnimationFrame(step);
}
const shortDeg = (deg) => (deg > 180 + 1e-9 ? deg - 360 : deg);
// 같은 축에서 휠 항목을 옮겨 가면 지금 보이는 각도에서 가장 가까운 같은 각도 (mod 360) 로 간다:
// 90 → 180 → 270 이 순서대로 돈다 (전에는 270 = −90 이라 180 에서 거꾸로 270° 돌아 제자리로 갔다, 사용자 지적).
// 처음 (각도 0 에서) 은 짧은 쪽. 어느 쪽으로 돌든 놓으면 같은 exact R 이 적용된다.
function nearDeg(ax, deg) {
  if (shown.ax !== ax) return shortDeg(deg);
  return shown.deg + (((deg - shown.deg) % 360 + 540) % 360 - 180);
}

// 휠
let wheel = null;              // {ax, sgn, cx, cy, opts: [{k, deg}], on}
const WR = 62;
function wheelOpts(ax, sgn) {
  return ax.stops.map(({ k, deg }) => ({ k, deg: sgn > 0 ? deg : (360 - deg) % 360, adeg: deg }));
}
const wheelPos = (cx, cy, deg, r) => {      // 화면에서 위쪽부터 반시계
  const t = deg * Math.PI / 180;
  return [cx - r * Math.sin(t), cy - r * Math.cos(t)];
};
function drawWheel() {
  const el = $('wheel');
  if (!wheel) { el.setAttribute('hidden', ''); el.innerHTML = ''; return; }
  const { cx, cy } = wheel;
  let s = `<circle class="disc" cx="${cx}" cy="${cy}" r="${WR + 22}"/>`;
  if (wheel.on !== null) {
    const o = wheel.opts[wheel.on];
    const [x, y] = wheelPos(cx, cy, o.deg, WR - 16);
    s += `<line class="hand" x1="${cx}" y1="${cy}" x2="${x}" y2="${y}"/>`;
  }
  s += `<circle cx="${cx}" cy="${cy}" r="4" fill="#e9edf1"/>`;
  wheel.opts.forEach((o, i) => {
    const [x, y] = wheelPos(cx, cy, o.deg, WR);
    const T = sel.turns[o.k];
    const cls = ['opt', T.jumble ? 'jumble' : '', wheel.on === i ? 'on' : ''].join(' ');
    s += `<g class="${cls}"><circle cx="${x}" cy="${y}" r="17"/><text x="${x}" y="${y + 4}" text-anchor="middle">${Math.round(o.deg)}°</text></g>`;
  });
  el.innerHTML = s;
  el.removeAttribute('hidden');   // SVG 요소에는 .hidden property가 없다
}
function wheelHover(e) {
  const r = $('dial').getBoundingClientRect();
  const x = e.clientX - r.left - wheel.cx, y = e.clientY - r.top - wheel.cy;
  let on = null;
  if (Math.hypot(x, y) > 20) {
    const deg = ((Math.atan2(-x, -y) * 180 / Math.PI) + 360) % 360;
    let best = Infinity;
    wheel.opts.forEach((o, i) => {
      const d = Math.abs(((o.deg - deg + 540) % 360) - 180);
      if (d < best) { best = d; on = i; }
    });
  }
  if (on === wheel.on) return;
  wheel.on = on;
  drawWheel();
  if (on === null) {
    rotateTo(wheel.ax, nearDeg(wheel.ax, 0));
  } else {
    const o = wheel.opts[on];
    rotateTo(wheel.ax, nearDeg(wheel.ax, o.adeg));
  }
}

poleCanvas.addEventListener('pointerdown', (e) => {
  if (!sel || !sel.open || busy || wheel) return;
  if (tween) return;
  const g = axisAt(e);
  if (!g) return;
  setHover(null);
  const ax = axes[g.userData.axis];
  const dr = $('dial').getBoundingClientRect();
  const p = g.getWorldPosition(new THREE.Vector3()).project(pcam);   // 끝점의 화면 위치를 휠 중심으로
  const cr = poleCanvas.getBoundingClientRect();
  wheel = { ax, sgn: g.userData.sgn, cx: cr.left - dr.left + (p.x + 1) / 2 * cr.width,
    cy: cr.top - dr.top + (1 - p.y) / 2 * cr.height, opts: wheelOpts(ax, g.userData.sgn), on: null };
  const lo = WR + 22, hi = dr.width - WR - 22;       // 휠이 다이얼 밖으로 잘리지 않게
  wheel.cx = Math.min(hi, Math.max(lo, wheel.cx));
  wheel.cy = Math.min(hi, Math.max(lo, wheel.cy));
  poleCanvas.setPointerCapture(e.pointerId);
  poleCanvas.classList.add('drag');
  drawWheel();
});
poleCanvas.addEventListener('pointermove', (e) => {
  if (wheel) { wheelHover(e); return; }
  if (!sel || !sel.open || tween) return;
  const g = axisAt(e);
  setHover(g);
  poleCanvas.classList.toggle('axis', !!g);
});
poleCanvas.addEventListener('pointerleave', () => { if (!wheel) setHover(null); });
poleCanvas.addEventListener('pointerup', () => {
  if (!wheel) return;
  const w = wheel, on = w.on;
  wheel = null;
  drawWheel();
  poleCanvas.classList.remove('drag');
  if (on === null) { rotateTo(w.ax, nearDeg(w.ax, 0), () => showRotation(null, 0)); return; }
  const o = w.opts[on];
  rotateTo(w.ax, nearDeg(w.ax, o.adeg), () => applyTurn(o.k));   // 다 돌고 나서 exact 적용
});

// ---------------------------------------------------------------------------
// 패널
// ---------------------------------------------------------------------------
async function run(label, fn) {
  busy = true;
  document.body.style.cursor = 'progress';
  await nextFrame();
  try { return fn(); } finally { busy = false; document.body.style.cursor = ''; }
}

// ---------------------------------------------------------------------------
// 껐다 켜도 이어지게 (localStorage, 사용자 요청): 퍼즐 = undo history (Sim.save_json, exact R 문자열, 불러올 때 다시 돌림),
// 시점 = V4, 카메라 (방향, 중심, up, 처음 거리에 대한 비), 슬라이더 셋, 색 체크리스트. 데이터 파일마다 key 하나.
// 저장은 바뀐 뒤 0.4초 (rebuild, setState, 카메라 조작 끝) 와 페이지를 떠날 때. 불러오다 실패하면 버리고 처음 상태로 시작.
// ---------------------------------------------------------------------------
const SAVE_KEY = `fc16-state-v1:${DATA_FILE}`;
let saveTimer = 0;
function saveNow() {
  if (!booted) return;
  clearTimeout(saveTimer);
  try {
    const off = camera.position.clone().sub(controls.target);
    localStorage.setItem(SAVE_KEY, JSON.stringify({
      puzzle: py.runPython('S_.save_json()'),
      timer: { phase: timer.phase, elapsed: timerMs() },   // 껐다 켜면 멈춘 시간부터 다시 (꺼져 있던 동안은 안 셈)
      V4, s1: $('s1').value, s2: $('s2').value, s3: $('s3').value, centers: $('centers').checked,
      colors: colorOn ? Array.from(colorOn) : null,
      cam: { dir: off.clone().normalize().toArray(), ratio: off.length() / camDist0,
             target: controls.target.toArray() },
    }));
  } catch (e) { console.warn('couldn’t save the state', e); }
}
function saveSoon() { if (booted) { clearTimeout(saveTimer); saveTimer = setTimeout(saveNow, 400); } }
window.addEventListener('pagehide', saveNow);
document.addEventListener('visibilitychange', () => { if (document.visibilityState === 'hidden') saveNow(); });
function loadSaved() {
  try { return JSON.parse(localStorage.getItem(SAVE_KEY) || 'null'); } catch (e) { return null; }
}

function setState(st) {
  S = st;
  saveSoon();
  const opened = new Set(S.open);
  $('grips').querySelectorAll('button').forEach((b, g) => {
    b.disabled = !opened.has(g);
    b.setAttribute('aria-pressed', sel && sel.grip === g ? 'true' : 'false');
  });
  if (timer.phase === 'running' && S.solved) { timer.elapsed = performance.now() - timer.t0; timer.phase = 'done'; }
  scrambleButtons();
  updateMarks();
  relevel();                                  // 상태가 바뀌었으면 스티커별 세밀함 단계를 다시 고른다 (멈춰 있을 때만)
  showReadout();
}

// ---------------------------------------------------------------------------
// 왼쪽 위 표시와 타이머 (사용자 결정). 열린 grip 수는 뺐다 (막힌 grip 버튼이 같은 정보).
// 자유롭게 돌릴 때 (timer off): 회전 수만 크게. scramble 뒤: 큰 글씨 = 시간, 작은 글씨 = 회전 수.
// 타이머: scramble 이 끝나면 ready (0:00.0 흐리게), 첫 회전에서 시작, 맞추면 멈춤 (황동색). Undo 해도 시간은 계속 간다.
// Reset puzzle 은 끈다. 회전 수 = Sim._turn_count (scramble 제외, 같은 grip 연속은 한 회전).
// ---------------------------------------------------------------------------
const timer = { phase: 'off', t0: 0, elapsed: 0 };
const fmtTime = (ms) => {
  const t = Math.floor(ms / 100), ds = t % 10, sec = Math.floor(t / 10) % 60, min = Math.floor(t / 600);
  return `${min}:${String(sec).padStart(2, '0')}.${ds}`;
};
function timerMs() { return timer.phase === 'running' ? performance.now() - timer.t0 : timer.elapsed; }
let lastBig = '';
function showBig() {
  const big = $('bigread');
  const text = timer.phase === 'off' ? `${S.moves} ${S.moves === 1 ? 'turn' : 'turns'}` : fmtTime(timerMs());
  if (text !== lastBig) { big.textContent = text; lastBig = text; }
}
function showReadout() {
  if (!S) return;
  const big = $('bigread');
  big.classList.toggle('time', timer.phase !== 'off');
  big.classList.toggle('ready', timer.phase === 'ready');
  big.classList.toggle('done', timer.phase === 'done');
  lastBig = '';
  showBig();
  const turns = `${S.moves} ${S.moves === 1 ? 'turn' : 'turns'}`;
  $('smallread').innerHTML = timer.phase === 'off'
    ? (S.solved ? '<span id="solvedmark">Solved</span>' : '')
    : timer.phase === 'done' ? `${turns}, <span id="solvedmark">solved</span>` : turns;
}
function startTimerOnTurn() {
  if (timer.phase === 'ready') { timer.phase = 'running'; timer.t0 = performance.now(); timer.elapsed = 0; }
}


// 잡은 grip 놓기: 버튼을 다시 누르거나 Esc
function releaseGrip() {
  if (!sel || busy || animating || wheel) return;
  sel = null; movingSet = new Set(); preview = null; hoverGrip = null; hoverSet = null;
  buildDial(); setState(S); rebuild();
}
window.addEventListener('keydown', (e) => { if (e.key === 'Escape' && !$('confirm').open) releaseGrip(); });

async function selectGrip(g) {
  if (busy || animating) return;
  hoverGrip = null; hoverSet = null;
  sel = await run(`Finding stops for grip ${signName(G.grips[g].name)}`, () => call(`S_.select(${g})`));
  sel.basis0 = sel.basis;
  sel.basis = alignedBasis();
  movingSet = new Set(sel.open ? sel.moving : []);
  preview = null;
  buildDial();
 
 
  setState(S);
  rebuild();
}

async function applyTurn(k) {
  if (busy || !sel) return;
  const g = sel.grip;
  rebuild();
  const st = await run('Turning', () => call(`S_.apply(${k})`));
  startTimerOnTurn();
  preview = null;
  setState(st);
  if (st.open.includes(g)) await selectGrip(g);
  else { sel = null; movingSet = new Set(); buildDial(); setState(S); rebuild(); }
}

async function simple(expr, label) {
  if (busy || animating) return;
  const st = await run(label, () => call(expr));
  const g = sel ? sel.grip : null;
  sel = null; movingSet = new Set(); preview = null; hoverGrip = null; hoverSet = null;
  setState(st);
  if (g !== null && st.open.includes(g)) await selectGrip(g);
  else { buildDial(); rebuild(); }
}

$('undo').onclick = () => simple('S_.undo()', 'Undoing');

// ---------------------------------------------------------------------------
// Scramble (사용자 결정): 맞춘 상태에서 시작해 모양 보존 회전 SCRAMBLE_N 수, Scramble 이면 이어서 아무 stop SCRAMBLE_M 수.
// 애니메이션 없이 마지막 상태만 그린다. 계산하는 동안 누른 버튼에 진행 막대 (--p), 다시 누르면 멈춤 (거기까지 섞인 상태).
// scramble 묶음은 Undo 로 되돌리지 않는다 (Sim.scr). 끝나면 타이머 ready.
// ---------------------------------------------------------------------------
const SCRAMBLE_N = 200, SCRAMBLE_M = 20, PLAIN_BATCH = 50;
let scrambling = null;           // {btn, label, stop}
function scrambleButtons() {
  for (const id of ['scr-plain', 'scr-jumble']) $(id).disabled = !!scrambling && scrambling.btn !== $(id);
  $('undo').disabled = !!scrambling || !(S && S.can_undo);
  $('reset').disabled = !!scrambling;
}
const pause = () => new Promise((r) => setTimeout(r, 16));   // 진행 막대가 그려지게 (rAF 는 숨은 창에서 느려서 안 씀)
async function scramble(btn, jumble) {
  if (scrambling) { scrambling.stop = true; return; }
  if (busy || animating) return;
  if (sel) { sel = null; movingSet = new Set(); preview = null; hoverGrip = null; hoverSet = null; buildDial(); }
  scrambling = { btn, label: btn.textContent, stop: false };
  btn.textContent = 'Stop scrambling';
  btn.classList.add('stop');
  btn.style.setProperty('--p', 0);
  busy = true;
  scrambleButtons();
  document.body.style.cursor = 'progress';
  const total = SCRAMBLE_N + (jumble ? SCRAMBLE_M : 0);
  let done = 0, prev = -1;
  try {
    call('S_.scramble_start() or "null"');
    while (done < SCRAMBLE_N && !scrambling.stop) {
      const k = Math.min(PLAIN_BATCH, SCRAMBLE_N - done);
      prev = call(`S_.scramble_plain(${k}, ${prev})`);
      done += k;
      btn.style.setProperty('--p', done / total);
      await pause();
    }
    for (let j = 0; jumble && j < SCRAMBLE_M && !scrambling.stop; j++) {
      prev = call(`S_.scramble_any(${prev})`);
      if (prev < 0) break;
      done++;
      btn.style.setProperty('--p', done / total);
      await pause();
    }
  } finally {
    const st = call('S_.scramble_end()');
    btn.textContent = scrambling.label;
    btn.classList.remove('stop');
    scrambling = null; busy = false;
    document.body.style.cursor = '';
    Object.assign(timer, st.scrambled ? { phase: 'ready', t0: 0, elapsed: 0 } : { phase: 'off', t0: 0, elapsed: 0 });
    setState(st); rebuild();
  }
}
// 되돌릴 수 없는 초기화 (scramble 둘, Reset puzzle) 전에 확인 (사용자 결정). 잃을 것이 있을 때만: 돌린 수가 있거나 타이머가 가는 중이고
// 아직 맞추지 않았을 때. 기본 포커스는 취소 쪽, Esc 도 취소.
function confirmLoss(title, ok) {
  if (!S || S.solved || !(S.can_undo || timer.phase === 'running')) return Promise.resolve(true);
  const d = $('confirm');
  $('confirm-title').textContent = title;
  $('confirm-text').textContent = timer.phase === 'off'
    ? 'Your turns will be lost. You can’t undo this.' : 'Your turns and time will be lost. You can’t undo this.';
  $('confirm-ok').textContent = ok;
  d.returnValue = '';
  d.showModal();
  return new Promise((r) => d.addEventListener('close', () => r(d.returnValue === 'ok'), { once: true }));
}
for (const [id, jumble] of [['scr-plain', false], ['scr-jumble', true]]) {
  $(id).onclick = async () => {
    if (scrambling || await confirmLoss('Scramble again?', 'Scramble')) scramble($(id), jumble);
  };
}
$('reset').onclick = async () => {
  if (busy || animating || !await confirmLoss('Reset the puzzle?', 'Reset')) return;
  Object.assign(timer, { phase: 'off', t0: 0, elapsed: 0 }); simple('S_.reset()', 'Resetting the puzzle');
};
// 카메라 거리: 처음 한 번만 그림 전체가 들어오게 맞추고 (camDist0), 그 뒤로는 자동으로 바꾸지 않는다 (사용자 결정:
// 시점 바꾸기, 숨김 각도 등에서 크기가 저절로 바뀌지 않게). Reset view 는 정면 + 처음 거리로 되돌린다.
// keep = true: 마우스로 돌린 3D 방향은 그대로 두고 거리만 (부드럽게). false: 정면으로 되돌린다.
let camTween = 0, booted = false, camDist0 = null;
function fitCamera(keep = false) {
  if (camDist0 === null) {
    camR0 = drawnRadius();
    camDist0 = fitDist(camR0, camera.aspect);
  }
  const dist = camDist0;
  cancelAnimationFrame(camTween);
  if (reduceMotion || !booted) {
    if (!keep) { camera.position.set(0, 0, dist); controls.target.set(0, 0, 0); }
    else camera.position.copy(controls.target).addScaledVector(camera.position.clone().sub(controls.target).normalize(), dist);
    return;
  }
  const from = camera.position.distanceTo(controls.target);
  const q0 = new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 0, 1),
    camera.position.clone().sub(controls.target).normalize());
  const t0 = performance.now(), dur = keep ? 260 : 420;
  const tgt0 = controls.target.clone();
  const step = (now) => {
    const u = Math.min(1, (now - t0) / dur), e = 1 - Math.pow(1 - u, 3);
    let d;
    if (keep) d = camera.position.clone().sub(controls.target).normalize();   // 도중에 사용자가 돌려도 그 방향을 따른다
    else {
      controls.target.copy(tgt0).multiplyScalar(1 - e);                     // 정면으로 돌아가며 중심도 원점으로
      d = new THREE.Vector3(0, 0, 1).applyQuaternion(new THREE.Quaternion().slerpQuaternions(q0, new THREE.Quaternion(), e));
    }
    camera.position.copy(controls.target).addScaledVector(d, from + (dist - from) * e);
    if (u < 1) camTween = requestAnimationFrame(step);
  };
  camTween = requestAnimationFrame(step);
}
$('front').onclick = () => moveViewTo(frontView(), true);

function viewWithBack(m) {
  const n = Math.hypot(...m);
  const w = m.map((t) => -t / n);            // V4[3] = -m̂  →  V4ᵀ(0,0,0,-1) = m̂ (극)
  const rows = [];
  const cands = [V4[0], V4[1], V4[2], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  for (const c of cands) {
    if (rows.length === 3) break;
    let v = c.slice();
    for (const b of [w, ...rows]) { const d = dot4(v, b); v = v.map((t, i) => t - d * b[i]); }
    const l = Math.hypot(...v);
    if (l > 1e-6) rows.push(v.map((t) => t / l));
  }
  const V = [...rows, w];
  if (det4(V) < 0) V[0] = V[0].map((t) => -t);
  return V;
}
function backIndex() {                       // 지금 극에 가장 가까운 cell
  const pole = [0, 1, 2, 3].map((a) => -V4[3][a]);
  let best = 0, bv = -Infinity;
  G.grips.forEach((g, gi) => { const v = dot4(g.m, pole) / Math.hypot(...g.m); if (v > bv) { bv = v; best = gi; } });
  return best;
}
function markBack() {
  const b = backIndex();
  $('backs').querySelectorAll('button').forEach((el, i) => el.setAttribute('aria-pressed', i === b ? 'true' : 'false'));
}
// 시점을 부드럽게 옮긴다. 두 회전의 합성으로 간다:
// (1) 극 방향 a = V4[3] 을 b = target[3] 으로 보내는 span(a, b) 평면 안의 회전 (각 θ 를 나눠서).
//     정반대 (a = −b) 이면 평면이 안 정해지므로 화면 세로 행 V4[1] 쪽으로 넘긴다 (전에는 행을 섞다가 0 이 되어 순간 이동했다).
// (2) 남은 차이 C = target Fᵀ 는 마지막 축을 고정하는 3D 회전이라 quaternion slerp.  끝에서 정확히 target.
function moveViewTo(target, resetCam = false) {
  const from = V4.map((r) => r.slice());
  const done = () => { V4 = target; rebuild(); if (resetCam) fitCamera(false); markBack(); realignDial(); relevel(); };
  if (reduceMotion) return done();
  const A = from[3], B = target[3], c = dot4(A, B);
  let P = B.map((t, i) => t - c * A[i]);
  const sn = Math.hypot(...P);
  P = sn > 1e-6 ? P.map((t) => t / sn) : from[1].slice();
  const theta = Math.atan2(sn, c);
  const rot = (r, phi) => {                    // span(A, P) 평면에서 A → P 쪽으로 phi
    const x = dot4(r, A), y = dot4(r, P), co = Math.cos(phi) - 1, si = Math.sin(phi);
    return r.map((t, i) => t + co * (x * A[i] + y * P[i]) + si * (x * P[i] - y * A[i]));
  };
  const F = from.map((r) => rot(r, theta));
  const m = new THREE.Matrix4().set(
    dot4(target[0], F[0]), dot4(target[0], F[1]), dot4(target[0], F[2]), 0,
    dot4(target[1], F[0]), dot4(target[1], F[1]), dot4(target[1], F[2]), 0,
    dot4(target[2], F[0]), dot4(target[2], F[1]), dot4(target[2], F[2]), 0,
    0, 0, 0, 1);
  const qC = new THREE.Quaternion().setFromRotationMatrix(m), q = new THREE.Quaternion(), M = new THREE.Matrix4();
  const t0 = performance.now(), dur = 380 + 220 * theta / Math.PI;   // 멀리 갈수록 조금 길게
  const step = (now) => {
    const u = Math.min(1, (now - t0) / dur), e = u < 0.5 ? 4 * u * u * u : 1 - Math.pow(-2 * u + 2, 3) / 2;
    if (u >= 1) return done();
    const Ft = from.map((r) => rot(r, theta * e));
    q.slerpQuaternions(new THREE.Quaternion(), qC, e);
    const el = M.makeRotationFromQuaternion(q).elements;          // column-major
    const row = (i) => Ft[0].map((_, k) => el[i] * Ft[0][k] + el[i + 4] * Ft[1][k] + el[i + 8] * Ft[2][k]);
    V4 = [row(0), row(1), row(2), Ft[3]];
    rebuild();
    requestAnimationFrame(step);
  };
  requestAnimationFrame(step);
}
// 틈 슬라이더: 스티커 면을 S³ offset 으로 다시 계산 (JS, 약 80ms) → 메시와 버퍼를 다시 만든다
// 끄는 동안 (input) 은 경계 샘플과 삼각형을 거칠게, 놓으면 (change) 정밀하게 다시 만든다.
function makeFaces(coarse = false) {
  const ep = +$('s1').value * Math.PI / 180, ec = +$('s2').value * Math.PI / 180;
  const same = gapEps[0] === ep && gapEps[1] === ec;
  gapEps = [ep, ec];
  for (const st of G.stickers) {
    if (!same || !st.lv) st.lv = {};                // 틈이 바뀌면 단계별 메시 캐시를 비운다
    // 숨김 판정용: 실제 facet 조건만 offset (모서리로만 닿는 조건은 뺀다). 그 조건들은 영역을 경계 근처에서 틈만큼 더 깎을 뿐이라
    // 판정이 아주 조금 보수적 (더 숨김) 이 되는 정도인데, 넣으면 조건 수가 늘어 maxDotOnRegion 이 3~8배 느려져
    // 회전 미리보기 프레임이 몇 장 안 나왔다 (프레임마다 숨김 판정을 다시 함).
    st.ocons = offsetCons(st.cons.filter((c) => !c[6]), ep, ec);
    st.cap = st.near = null;
    if (coarse) st.level = COARSE;
    else if (st.level === undefined || st.level === COARSE) st.level = 1;
  }
  if (!coarse) chooseLevels();
}
let gapQueued = null;
function regap(coarse) {
  const first = gapQueued === null;
  gapQueued = gapQueued === null ? coarse : gapQueued && coarse;   // 정밀 요청이 하나라도 있으면 정밀
  if (!first) return;
  requestAnimationFrame(() => {
    const c = gapQueued;
    gapQueued = null;
    makeFaces(c);
    meshBad.length = 0;
    remesh();
  });
}
// Hide near infinity 는 log 비슷한 눈금: 슬라이더 u ∈ [0, 1] → θ = 2°(91^u − 1). 0° 와 180° 에 닿고, 작은 각도 쪽이 촘촘하다
// (작은 각도에서는 1° 만 바꿔도 그림이 크게 바뀌고, 큰 각도에서는 덜 바뀜). 기본 10° ↔ u = ln 6 / ln 91.
const hideOf = (v) => 2 * (Math.pow(91, v / 1000) - 1);
const fmtDeg = (x) => (x < 9.95 ? x.toFixed(1) : Math.round(x).toString()) + '°';
$('centers').addEventListener('change', () => { updateMarks(); hoverMark(null); saveSoon(); });
function showSliderValues() {
  $('v3').value = fmtDeg(hideDeg);
  $('v1').value = (+$('s1').value).toFixed(1) + '°';
  $('v2').value = String(+(+$('s2').value).toFixed(2)) + '°';
}
hideDeg = hideOf(+$('s3').value); HIDE_COS = Math.cos(hideDeg * Math.PI / 180);
showSliderValues();
$('s3').addEventListener('input', () => {
  hideDeg = hideOf(+$('s3').value); HIDE_COS = Math.cos(hideDeg * Math.PI / 180);
  showSliderValues();
  rebuild();
});
$('s3').addEventListener('change', () => relevel());
for (const id of ['s1', 's2']) {
  $(id).addEventListener('input', () => { showSliderValues(); regap(true); });
  $(id).addEventListener('change', () => regap(false));
}

function animate() {
  requestAnimationFrame(animate);
  if (timer.phase === 'running' && S) showBig();
  controls.update();
  sizeMarks();
  renderer.render(scene, camera);
  if (syncDialCamera()) { refreshAxisDepth(); renderDial(); }
}

async function boot() {
  resize();
  animate();
  py = await loadPyodide();
  $('loading').textContent = 'Loading numpy';
  await py.loadPackage('numpy');
  for (const f of ['cube.py', 'sphere.py', 'sphere_fast.py', 'sim.py']) {
    const res = await fetch(`../${f}`, { cache: 'no-store' });
    if (!res.ok) throw new Error(`couldn’t fetch ${f} (HTTP ${res.status})`);
    py.FS.writeFile(f, await res.text());
  }
  $('loading').textContent = 'Loading the puzzle';
  const res = await fetch(DATA_FILE, { cache: 'no-store' });
  if (!res.ok) throw new Error(`couldn’t fetch ${DATA_FILE} (HTTP ${res.status})`);
  const text = await res.text();
  const data = JSON.parse(text);
  G = { stickers: data.render.stickers, grips: data.render.grips, pieces: data.render.pieces, gap: data.gap };
  try { await document.fonts.load('600 13px "IBM Plex Sans"', '+−'); } catch (e) { /* 글꼴이 없으면 기본 글꼴로 */ }
  buildMarks();

  py.globals.set('DATA_TEXT', text);
  py.runPython('import sys\nsys.path.insert(0, ".")\nimport sim\nS_ = sim.Sim.from_json(DATA_TEXT)\ndel DATA_TEXT');
  const palKey = new URLSearchParams(location.search).get('pal');
  if (palKey) {
    try { paletteHex = (await (await fetch('palettes.json', { cache: 'no-store' })).json())[palKey] || null; }
    catch (e) { console.warn('palette not loaded', e); }
  }
  const saved = loadSaved();
  if (saved) {                                   // 슬라이더와 시점은 면을 만들기 전에
    for (const id of ['s1', 's2', 's3']) if (saved[id] != null) $(id).value = saved[id];
    hideDeg = hideOf(+$('s3').value); HIDE_COS = Math.cos(hideDeg * Math.PI / 180);
    showSliderValues();
    if (typeof saved.centers === 'boolean') $('centers').checked = saved.centers;
    if (Array.isArray(saved.V4) && saved.V4.length === 4) V4 = saved.V4;
    savedColors = saved.colors;
  }
  $('loading').textContent = 'Building the stickers';
  await nextFrame();
  makeFaces();
  buildMeshes();
  G.grips.forEach((g, i) => {
    const b = document.createElement('button');
    b.textContent = signName(g.name);
    b.setAttribute('aria-label', `grip ${g.name}`);
    b.onclick = () => (sel && sel.grip === i ? releaseGrip() : selectGrip(i));
    b.addEventListener('pointerenter', () => { if (!busy && !animating) previewGrip(i); });
    b.addEventListener('pointerleave', () => { if (hoverGrip === i) previewGrip(null); });
    b.addEventListener('focus', () => { if (!busy && !animating) previewGrip(i); });
    b.addEventListener('blur', () => { if (hoverGrip === i) previewGrip(null); });
    $('grips').appendChild(b);
  });
  buildBuffers();
  buildColorChips();
  G.grips.forEach((g, i) => {
    const b = document.createElement('button');
    b.textContent = signName(g.name);
    b.setAttribute('aria-label', `Put cell ${g.name} at the back`);
    b.onclick = () => moveViewTo(viewWithBack(g.m));
    $('backs').appendChild(b);
  });
  markBack();
  let st0 = null;
  if (saved && saved.puzzle) {
    $('loading').textContent = 'Restoring your last position';
    await nextFrame();
    py.globals.set('SAVED_TEXT', saved.puzzle);
    try { st0 = call('S_.load_json(SAVED_TEXT)'); }
    catch (e) { console.warn('saved puzzle state ignored', e); py.runPython('S_.reset()'); }
    py.runPython('del SAVED_TEXT');
  }
  if (st0 && saved.timer && st0.scrambled) {
    timer.phase = saved.timer.phase; timer.elapsed = saved.timer.elapsed || 0;
    if (timer.phase === 'running') timer.t0 = performance.now() - timer.elapsed;   // 로딩 끝에서 다시 맞춘다 (아래)
  }
  setState(st0 || call('S_.state_json()'));
  console.log(`stickers ${stickers.length}, vertices ${X0.length / 4}, triangles ${TRI.length / 3}`);
  buildDial();
 
 
  rebuild();
  fitCamera();
  if (saved && saved.cam) {                      // 카메라: 처음 거리에 대한 비로 (창 크기가 달라도 같은 확대 정도)
    const c = saved.cam;
    controls.target.fromArray(c.target);
    camera.position.copy(controls.target).addScaledVector(new THREE.Vector3().fromArray(c.dir), c.ratio * camDist0);
    camera.lookAt(controls.target);
    controls.update();
  }
  $('loading').hidden = true;
  if (timer.phase === 'running') timer.t0 = performance.now() - timer.elapsed;   // 로딩하는 동안은 세지 않는다
  booted = true;
}
// 좁은 화면 안내 (사용자 결정). 휴대폰 (터치, 화면의 짧은 변 < 600px) 은 Pyodide 를 받기 전에 전체 화면으로 묻는다.
// 태블릿 세로와 좁은 창의 띠는 index.html 의 media query. 둘 다 한 번 닫으면 그 브라우저에서는 다시 안 뜬다.
const SMALL_OK = 'fc16-small-screen-ok';
function askSmallScreen() {
  let ok = false;
  try { ok = !!localStorage.getItem(SMALL_OK); } catch (e) { /* 저장을 못 쓰면 매번 묻는다 */ }
  const accept = () => {
    $('narrow').hidden = true;
    try { localStorage.setItem(SMALL_OK, '1'); } catch (e) { /* 위와 같음 */ }
  };
  if (ok) { $('narrow').hidden = true; return Promise.resolve(); }
  $('narrow-ok').onclick = accept;
  if (!(navigator.maxTouchPoints > 0 && Math.min(screen.width, screen.height) < 600)) return Promise.resolve();
  $('gate').hidden = false;
  $('app').inert = $('narrow').inert = true;
  $('gate-go').focus();
  return new Promise((done) => {
    $('gate-go').onclick = () => {
      accept();
      $('gate').hidden = true;
      $('app').inert = $('narrow').inert = false;
      done();
    };
  });
}
askSmallScreen().then(boot).catch((e) => {
  $('loading').hidden = false;
  $('loading').textContent = `The puzzle didn’t load: ${e.message}. Reload the page to try again.`;
  console.error(e);
});
