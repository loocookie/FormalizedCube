// 깊이 고르기: 축 (법선) 이 주어지면 sweet spot 을 찾고 (depth-worker.js), d 를 움직이며 면 하나의 모양을 바로 그린다.
// 계산은 float (depth-core.js). 고른 d 는 build_puzzle.py 가 읽는 정의 (d2 = d², exact) 로 복사해서 퍼즐을 만든다.
// 그림: 면 = 색 영역을 stereographic projection 으로 (grip 중심 m̂ 이 원점, y = Bx/(1 + m̂·x)) 옮긴 입체. 시뮬레이터의 다이얼 공과 같다.
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { stickerFaces } from './facet.js';
import { faceMesh, faceNormals } from './mesh.js';
import { preparePuzzle, faceStickers, depthStats, dot, toFraction, showRoot } from './depth-core.js';

const $ = (id) => document.getElementById(id);
// 조각이 들어 있는 grip 수별 색 (시뮬레이터 팔레트에서)
const COLORS = ['#8c94a6', '#f2f2ee', '#ffbf15', '#00bfff', '#d46abf', '#00aa6a', '#d46a00', '#bf95ff', '#aaeaaa', '#d4556a', '#5580ea', '#ffbf95', '#15ffea'];
const colorOf = (k) => COLORS[k < COLORS.length ? k : 1 + (k - 1) % (COLORS.length - 1)];

let pz = null, face = 0, d = 0.5, exactD2 = null;   // exactD2 = [p, q]: critical d 를 골랐을 때의 d²
let rows = [], dist = null, source = null;                        // rows = 입력한 법선 (문자열 4개씩), source = 고른 퍼즐의 정의 파일
let crit = [], spots = [], curves = [], points = [], range = [0.2, 0.99], job = 0, done = false;
const off = new Set();                               // 숨긴 조각 종류 (든 grip 수)

// ---------------------------------------------------------------- 3D
const stage = $('stage'), renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
renderer.setClearColor(0x1d2436);
stage.prepend(renderer.domElement);
const scene = new THREE.Scene(), camera = new THREE.PerspectiveCamera(36, 1, 0.01, 100);
scene.add(new THREE.HemisphereLight(0xffffff, 0x8a93a8, 1.5));
const sun = new THREE.DirectionalLight(0xffffff, 1.6);
sun.position.set(2, 3, 4); camera.add(sun); scene.add(camera);
camera.position.set(1.1, 0.8, 2.2);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enablePan = false;
const mesh = new THREE.Mesh(new THREE.BufferGeometry(), new THREE.MeshLambertMaterial({ vertexColors: true, side: THREE.DoubleSide }));
scene.add(mesh);
const paint = () => renderer.render(scene, camera);
controls.addEventListener('change', paint);
new ResizeObserver(() => {
  const w = stage.clientWidth, h = stage.clientHeight;
  renderer.setSize(w, h); camera.aspect = w / h; camera.updateProjectionMatrix(); paint(); drawPlot();
}).observe(stage);

/** m̂ 에 수직인 orthonormal basis 3개 (det[b1, b2, b3, m̂] > 0). 시뮬레이터의 처음 시점과 같은 규칙 */
function basisOf(m) {
  const B = [];
  for (let a = 3; a >= 0 && B.length < 3; a--) {
    let v = [0, 1, 2, 3].map((k) => (k === a ? -1 : 0));
    for (const b of [m, ...B]) { const c = dot(v, b); v = v.map((t, i) => t - c * b[i]); }
    const l = Math.hypot(...v);
    if (l > 1e-6) B.push(v.map((t) => t / l));
  }
  return B.reverse();
}
let parts = [];                                      // 지금 d 의 스티커: {depth, pos, nrm, tri, cen}
function buildParts(fine) {
  const m = pz.N[face], B = basisOf(m), step = fine ? Math.PI / 28 : Math.PI / 12, lmax = fine ? 0.1 : 0.3;
  parts = faceStickers(pz, face, d).map((st) => {
    const out = { pts: [], nrm: [], tris: [] };
    for (const f of stickerFaces(st.cons, 0, 0, step)) { const t0 = out.tris.length, p0 = out.pts.length; faceMesh(f, out, lmax); faceNormals(f, out, p0, t0); }
    const cen = [0, 0, 0];
    const pos = out.pts.map((x) => { const k = 1 + dot(m, x), y = B.map((b) => dot(b, x) / k); y.forEach((t, a) => { cen[a] += t / out.pts.length; }); return y; });
    // 등각 projection 의 미분: n' − y n_w
    const nrm = out.nrm.map((n, i) => { const w = dot(m, n), v = B.map((b, a) => dot(b, n) - pos[i][a] * w), l = Math.hypot(...v) || 1; return v.map((t) => t / l); });
    return { depth: st.depth, pos, nrm, tri: out.tris, cen };
  });
}
function upload() {
  const spread = +$('spread').value / 100, show = parts.filter((p) => !off.has(p.depth));
  const nv = show.reduce((t, p) => t + p.pos.length, 0), nt = show.reduce((t, p) => t + p.tri.length, 0);
  const P = new Float32Array(nv * 3), N = new Float32Array(nv * 3), C = new Float32Array(nv * 3), I = new Uint32Array(nt * 3);
  let v = 0, t = 0;
  for (const p of show) {
    const c = new THREE.Color(colorOf(p.depth)), v0 = v;
    p.pos.forEach((y, i) => { for (let a = 0; a < 3; a++) { P[v * 3 + a] = y[a] + spread * p.cen[a] * 1.5; N[v * 3 + a] = p.nrm[i][a]; } C.set([c.r, c.g, c.b], v * 3); v++; });
    for (const q of p.tri) { I[t++] = v0 + q[0]; I[t++] = v0 + q[1]; I[t++] = v0 + q[2]; }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setAttribute('normal', new THREE.BufferAttribute(N, 3));
  g.setAttribute('color', new THREE.BufferAttribute(C, 3)); g.setIndex(new THREE.BufferAttribute(I, 1));
  mesh.geometry.dispose(); mesh.geometry = g; mesh.frustumCulled = false;
  paint();
}
function fitCamera() {                               // 축을 바꿀 때만: 벌린 상태까지 들어오는 거리
  const r = Math.max(...parts.flatMap((p) => p.pos.map((y) => Math.hypot(...y)))) * 1.35;
  camera.position.setLength(r / Math.sin(camera.fov / 2 * Math.PI / 180)); camera.near = r / 50; camera.far = r * 40; camera.updateProjectionMatrix(); controls.update();
}
let legendKey = '';
function drawLegend() {
  const kinds = new Map();
  parts.forEach((p) => kinds.set(p.depth, (kinds.get(p.depth) || 0) + 1));
  const ks = [...kinds.keys()].sort((a, b) => a - b), key = ks.map((k) => k + ':' + kinds.get(k) + off.has(k)).join();
  if (key === legendKey) return;
  legendKey = key;
  $('legend').replaceChildren(...ks.map((k) => {
    const b = document.createElement('button');
    b.type = 'button'; b.style.setProperty('--c', colorOf(k)); b.setAttribute('aria-pressed', !off.has(k));
    b.append(document.createElement('i'), `${kinds.get(k)} in ${k} ${k === 1 ? 'grip' : 'grips'}`);
    b.title = off.has(k) ? 'Show these pieces' : 'Hide these pieces';
    b.onclick = () => { off.has(k) ? off.delete(k) : off.add(k); drawLegend(); upload(); };
    return b;
  }));
}

// ---------------------------------------------------------------- 깊이
const deg = (x) => (x < 9.95 ? x.toFixed(2) : x.toFixed(1)) + '°';
const faceName = (g) => (source && source.names ? source.names[g] : g + 1);
let settle = 0;
/** d 를 바꾼다. d2 = [p, q] 이면 critical d (exact). 움직이는 동안은 거칠게, 멈추면 곱게 */
function setDepth(x, d2 = null) {
  d = x; exactD2 = d2;
  $('d').value = d;
  const root = d2 ? showRoot(d2) : null;
  $('r-d').textContent = root && root.includes('√') ? `${root} ≈ ${d.toFixed(4)}` : root || (+d.toFixed(4)).toString();
  $('r-k').textContent = dist ? pz.orbits.map((o) => `Face ${faceName(o[0])} at ${(d * pz.k[o[0]]).toFixed(4)}`).join(', ') : '';
  $('d').setAttribute('aria-valuetext', $('r-d').textContent);
  buildParts(false); upload(); drawLegend(); drawNow(); markSpots(); showMake();
  $('r-info').textContent = `${parts.length} pieces on this face`;
  $('r-all').textContent = '';
  clearTimeout(settle);
  settle = setTimeout(() => {
    buildParts(true); upload();
    const s = depthStats(pz, d, { limit: 3000 });
    if (s) $('r-all').textContent = `${s.pieces.toLocaleString('en')} in the puzzle, smallest ${deg(s.size)}`;
  }, 140);
}
/** 끄는 동안 critical d 근처에서는 거기에 붙는다 (화면 6px) */
function dragTo(x) {
  const near = (range[1] - range[0]) * 6 / Math.max(200, plotW), c = crit.reduce((q, t) => (!q || Math.abs(t.d - x) < Math.abs(q.d - x) ? t : q), null);
  if (c && Math.abs(c.d - x) < near) setDepth(c.d, toFraction(c.d2)); else setDepth(+x.toFixed(4));
}
$('d').addEventListener('input', () => { if (keyed) setDepth(+$('d').value); else dragTo(+$('d').value); });
let keyed = false;                                   // 화살표 키로는 붙지 않고 한 칸씩
$('d').addEventListener('keydown', () => { keyed = true; });
$('d').addEventListener('pointerdown', () => { keyed = false; });

// ---------------------------------------------------------------- 크기 곡선. 세로 눈금은 √ (작은 값이 잘 보이게)
let plotW = 600;
const PH = 132, PL = 36, PR = 8, PT = 8, PB = 20;
const X = (t) => PL + (t - range[0]) / (range[1] - range[0]) * (plotW - PL - PR);
let top = 10;
const Y = (s) => PT + (1 - Math.sqrt(Math.min(s, top) / top)) * (PH - PT - PB);
function drawPlot() {
  const svg = $('plot');
  plotW = svg.clientWidth || 600;
  svg.setAttribute('viewBox', `0 0 ${plotW} ${PH}`);
  // cut 끼리 만나는 범위의 값에 맞춘다 (그 위는 조각이 아주 커서 잘라서 그린다)
  const first = crit.length ? crit[0].d : 1, vals = [...points, ...curves.flat()].filter((s) => s.d < first - 1e-6).map((s) => s.size).sort((a, b) => a - b);
  top = Math.max(2, (vals.length ? Math.max(...spots.map((s) => s.size), vals[Math.floor(vals.length * 0.9)]) : 10) * 1.12);
  const out = [], ticks = [1, 2, 5, 10, 20, 40].filter((t) => t < top);
  for (const t of ticks.length > 4 ? ticks.filter((_, i) => i !== 1) : ticks) out.push(`<line class="grid" x1="${PL}" x2="${plotW - PR}" y1="${Y(t)}" y2="${Y(t)}"/><text x="${PL - 6}" y="${Y(t) + 4}" text-anchor="end">${t}°</text>`);
  const gap = [0.1, 0.05, 0.02, 0.01].find((g) => (range[1] - range[0]) / g > 4) || 0.01;
  for (let k = Math.ceil(range[0] / gap); k * gap <= range[1]; k++) out.push(`<text x="${X(k * gap)}" y="${PH - 5}" text-anchor="middle">${(k * gap).toFixed(gap === 0.1 ? 1 : 2)}</text>`);
  for (const c of crit) out.push(`<line class="crit" x1="${X(c.d)}" x2="${X(c.d)}" y1="${PH - PB}" y2="${PH - PB + 4}"/>`);
  for (const c of curves) out.push(`<path class="curve" d="${c.map((s, i) => (i ? 'L' : 'M') + X(s.d).toFixed(1) + ' ' + Y(s.size).toFixed(1)).join('')}"/>`);
  for (const s of spots) {
    if (s.alone) out.push(`<line class="stem" x1="${X(s.d)}" x2="${X(s.d)}" y1="${PH - PB}" y2="${Y(s.size)}"/>`);
    out.push(`<circle class="spot" cx="${X(s.d)}" cy="${Y(s.size)}" r="4"/>`);
  }
  out.push('<line id="now" class="now"/>');
  svg.innerHTML = out.join('');
  drawNow();
}
function drawNow() {
  const l = $('now');
  if (l) { l.setAttribute('x1', X(d)); l.setAttribute('x2', X(d)); l.setAttribute('y1', PT); l.setAttribute('y2', PH - PB); }
}
{
  const at = (e) => { const r = $('plot').getBoundingClientRect(); dragTo(Math.max(range[0], Math.min(range[1], range[0] + (e.clientX - r.left - PL) / (r.width - PL - PR) * (range[1] - range[0])))); };
  $('plot').addEventListener('pointerdown', (e) => { $('plot').setPointerCapture(e.pointerId); at(e); });
  $('plot').addEventListener('pointermove', (e) => { if ($('plot').hasPointerCapture(e.pointerId)) at(e); });
}

// ---------------------------------------------------------------- sweet spot 목록
const pickSpot = (s) => setDepth(s.d, s.exact ? toFraction(s.d2) : null);
function listSpots() {
  const best = [...spots].sort((a, b) => b.size - a.size).slice(0, 14).sort((a, b) => b.d - a.d);
  $('spots').replaceChildren(...best.map((s) => {
    const tr = document.createElement('tr'), fr = s.exact ? toFraction(s.d2) : null, root = fr && showRoot(fr);
    tr.dataset.d = s.d;
    tr.innerHTML = '<td><button type="button"></button></td><td></td><td></td>';
    const b = tr.querySelector('button');
    b.textContent = root || s.d.toFixed(s.exact ? 6 : 3);
    if (root && root.includes('√')) { const a = document.createElement('span'); a.className = 'approx'; a.textContent = s.d.toFixed(4); b.append(a); }
    if (s.alone) tr.title = 'Only this exact depth: a slightly different depth makes tiny pieces';
    tr.children[1].textContent = s.pieces.toLocaleString('en');
    tr.children[2].textContent = deg(s.size);
    tr.onclick = () => pickSpot(s);
    return tr;
  }));
  if (!best.length) $('spots').innerHTML = `<tr><td colspan="3" style="padding:6px">${done ? 'None in this range.' : 'Searching.'}</td></tr>`;
  markSpots();
}
function markSpots() { for (const tr of $('spots').children) tr.classList.toggle('on', Math.abs(+tr.dataset.d - d) < 1e-9); }

// ---------------------------------------------------------------- 축 입력
/** "(1+√5)/2" 같은 식의 값 (+ − * / 괄호 √) */
function evaluate(text) {
  const s = text.replace(/sqrt/g, '√').replace(/−/g, '-').match(/\d+\.?\d*|\.\d+|[-+*/()√]|\S/g) || [];
  let i = 0;
  const bad = () => { throw new Error(`“${text}” isn’t a number`); };
  const sum = () => { let v = prod(); while (s[i] === '+' || s[i] === '-') v = s[i++] === '+' ? v + prod() : v - prod(); return v; };
  const prod = () => { let v = atom(); for (;;) { if (s[i] === '*') { i++; v *= atom(); } else if (s[i] === '/') { i++; v /= atom(); } else if (s[i] === '√' || s[i] === '(') v *= atom(); else return v; } };
  const atom = () => {
    if (s[i] === '-') { i++; return -atom(); }
    if (s[i] === '+') { i++; return atom(); }
    if (s[i] === '√') { i++; return Math.sqrt(atom()); }
    if (s[i] === '(') { i++; const v = sum(); if (s[i++] !== ')') bad(); return v; }
    if (s[i] === undefined || !/^[\d.]/.test(s[i])) bad();
    return +s[i++];
  };
  const v = sum();
  if (i !== s.length || !Number.isFinite(v)) bad();
  return v;
}
function readAxes() {
  const out = $('axes').value.split('\n').map((l) => l.replace(/[[\]"]/g, ' ').trim().replace(/,$/, '')).filter(Boolean)
    .map((l) => (l.includes(',') ? l.split(',') : l.split(/\s+/)).map((t) => t.trim()));
  out.forEach((r, i) => { if (r.length !== 4 && r.length !== 5) throw new Error(`Line ${i + 1} has ${r.length} numbers. Each normal needs four, or five with a distance.`); });
  const H = out.map((r) => (r[4] === undefined ? 1 : evaluate(r[4])));
  H.forEach((h, i) => { if (!(h > 0)) throw new Error(`The distance on line ${i + 1} must be more than zero.`); });
  const N = out.map((r) => r.slice(0, 4).map(evaluate));
  if (N.length > 160) throw new Error('Use at most 160 normals.');
  N.forEach((m, i) => { if (Math.hypot(...m) < 1e-9) throw new Error(`Line ${i + 1} is the zero vector.`); });
  const U = N.map((m) => { const l = Math.hypot(...m); return m.map((t) => t / l); });
  U.forEach((a, i) => U.slice(0, i).forEach((b, j) => { if (dot(a, b) > 1 - 1e-9) throw new Error(`Lines ${j + 1} and ${i + 1} point the same way.`); }));
  // span 확인 (Gram-Schmidt)
  const B = [];
  for (const u of U) { let v = u; for (const b of B) { const c = dot(v, b); v = v.map((t, k) => t - c * b[k]); } const l = Math.hypot(...v); if (l > 1e-6) B.push(v.map((t) => t / l)); }
  if (B.length < 4) throw new Error('These normals don’t span 4D space. Add one in another direction.');
  return { rows: out.map((r) => r.slice(0, 4)), N, H: H.some((h) => Math.abs(h - H[0]) > 1e-12) ? H : null };
}
const worker = new Worker('depth-worker.js', { type: 'module' });
worker.onerror = (e) => { $('progress').textContent = 'The search for sweet spots stopped. Reload the page to try again.'; console.error(e.message); };
worker.onmessage = ({ data: m }) => {
  if (m.job !== job) return;
  if (m.type === 'range') {
    range = [m.lo, m.hi]; crit = m.crit;
    $('d').min = m.lo; $('d').max = m.hi;
    $('face').replaceChildren(...m.orbits.map((o) => new Option(faceName(o[0]), o[0])));
    $('facewrap').hidden = m.orbits.length < 2;
    curves = [m.samples];                            // 처음에는 성긴 곡선, 구간별 곡선이 오면 바꾼다
    setDepth(Math.max(m.lo, Math.min(m.hi, d)), exactD2);
  } else if (m.type === 'points') points.push(...m.points);
  else if (m.type === 'curve') { if (!curves.fine) { curves = []; curves.fine = true; } curves.push(m.points); }
  else if (m.type === 'spots') { spots = m.spots; done = m.done; listSpots(); if (done) $('progress').textContent = ''; }
  else if (m.type === 'error') $('progress').textContent = `The search stopped: ${m.message}`;
  drawPlot();
};
function useAxes(d0 = null) {
  let got;
  try { got = readAxes(); } catch (e) { $('axes-error').textContent = e.message; $('axes-error').hidden = false; return; }
  $('axes-error').hidden = true;
  const next = preparePuzzle(got.N, got.H), gone = next.walls.findIndex((w) => !w.length);
  if (gone >= 0) { $('axes-error').textContent = `Line ${gone + 1} has no face: its distance is too large.`; $('axes-error').hidden = false; return; }
  rows = got.rows; dist = got.H; pz = next; face = 0; off.clear();
  crit = []; spots = []; curves = []; points = []; done = false; range = [0.12, 0.999 / Math.max(...pz.k)];
  $('d').min = range[0]; $('d').max = range[1];
  $('progress').textContent = 'Looking for sweet spots';
  listSpots(); drawPlot();
  if (d0) setDepth(d0.d, d0.d2); else setDepth(d, null);
  fitCamera(); paint();
  worker.postMessage({ job: ++job, normals: got.N, dist });
}
$('use').onclick = () => { source = null; $('pick').value = ''; useAxes(); };
$('face').onchange = () => { face = +$('face').value; setDepth(d, exactD2); fitCamera(); paint(); };
$('spread').oninput = () => { $('v-spread').textContent = `${$('spread').value}%`; upload(); };
$('v-spread').textContent = `${$('spread').value}%`;

// ---------------------------------------------------------------- 정의 복사 (build_puzzle.py)
const buildable = () => rows.every((r) => r.every((t) => !/(√|sqrt)\s*[^\d\s]/.test(t)));   // field.py 는 √ 뒤에 정수만 읽는다
function showMake() {
  const ok = buildable() && (!exactD2 || exactD2[1] < 1e9);
  $('copy').disabled = !ok;
  $('make-note').textContent = ok ? 'Save the definition as puzzles/name.json, then run: python build_puzzle.py name'
    : 'The builder only reads whole numbers after √. Rewrite the other roots to copy a definition.';
}
function definition() {
  // d² 는 exact 분수로. critical d 가 아니면 d 는 소수 넷째 자리까지의 분수
  const [p, q] = exactD2 || toFraction(+(+d.toFixed(4)).toFixed(4), 10000, 1e-12).map((t) => t * t);
  const { title, names, colors } = source || {};
  const def = { title: title || 'My puzzle', d2: dist ? pz.k.map((k) => { const [a, b] = toFraction(k * k); return `${p * a}/${q * b}`; }) : `${p}/${q}`, normals: rows.map((r) => r.map((t) => { const v = t.replace('−', '-').replace(/^\+/, ''); return /^-?\d+$/.test(v) ? +v : v; })), names, colors };
  return '{\n' + Object.entries(def).filter(([, v]) => v).map(([k, v]) => ` ${JSON.stringify(k)}: ${JSON.stringify(v)}`).join(',\n') + '\n}\n';
}
$('copy').onclick = async () => {
  const b = $('copy');
  try { await navigator.clipboard.writeText(definition()); b.textContent = 'Copied'; } catch (e) { b.textContent = 'Copying is blocked'; }
  setTimeout(() => { b.textContent = 'Copy definition'; }, 1600);
};
window.__definition = definition;                    // 확인용

// ---------------------------------------------------------------- 시작
async function loadSource(id) {
  source = await (await fetch(`../puzzles/${id}.json`, { cache: 'no-store' })).json();
  $('axes').value = source.normals.map((m, i) => [...m, ...(source.distance ? [source.distance[i]] : [])].join(', ')).join('\n');
  const v = source.d && !Array.isArray(source.d) ? evaluate(String(source.d)) : source.d2 && !Array.isArray(source.d2) ? Math.sqrt(evaluate(String(source.d2)))
    : source.c && !Array.isArray(source.c) ? evaluate(String(source.c)) / Math.hypot(...source.normals[0].map((t) => evaluate(String(t)))) : 0.5;
  useAxes({ d: v, d2: toFraction(v * v) });
}
$('pick').onchange = () => { if ($('pick').value) loadSource($('pick').value); };
(async () => {
  const list = await (await fetch('puzzles/index.json', { cache: 'no-store' })).json();
  try { list.push(...await (await fetch('../puzzles/axes.json', { cache: 'no-store' })).json()); } catch (e) { console.warn('axes list not loaded', e); }
  $('pick').append(new Option('Your own axes', ''), ...list.map((p) => new Option(p.title, p.id)));
  const id = new URLSearchParams(location.search).get('puzzle'), p = list.find((t) => t.id === id) || list[0];
  $('pick').value = p.id;
  await loadSource(p.id);
})().catch((e) => { $('axes-error').textContent = `The axes didn’t load: ${e.message}. Type your own, or reload the page.`; $('axes-error').hidden = false; console.error(e); });
