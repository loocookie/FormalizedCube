// 깊이 고르기: 오래 걸리는 계산 (critical d, 크기 곡선, sweet spot). 구한 만큼 바로 보낸다.
import { preparePuzzle, criticalDepths, depthStats } from './depth-core.js';

const LIMIT = 260;               // 면 하나의 스티커가 이보다 많아지는 깊이부터는 보지 않는다
const FLOOR = 0.12;
onmessage = ({ data: { job, normals, dist } }) => {
  const send = (t) => postMessage({ job, ...t });
  try {
    const pz = preparePuzzle(normals, dist), all = criticalDepths(pz, FLOOR);
    const top = all.length ? all[0].d : 1, hi = Math.min(0.999 / Math.max(...pz.k), top + 0.04);   // top 위에서는 cut 끼리 안 만난다
    const cache = new Map();
    const f = (d, count = false) => {
      const k = d.toFixed(9), old = cache.get(k);
      if (old !== undefined && (!count || old === null || old.pieces !== null)) return old;
      const s = depthStats(pz, d, { limit: LIMIT, count });
      cache.set(k, s);
      return s;
    };
    // 볼 범위의 아래 끝: 위에서부터 내려가며 스티커가 너무 많아지는 곳
    let lo = hi;
    const first = [];
    for (let d = hi; d >= FLOOR; d -= 0.01) { const s = f(d); if (!s) break; first.push(s); lo = d; }
    const crit = all.filter((c) => c.d >= lo);
    send({ type: 'range', lo, hi, crit, orbits: pz.orbits, samples: first });

    // critical d 자체와 바로 양옆
    const NEAR = 2e-4, spots = [], at = [];
    for (const c of crit) {
      const s = f(c.d, true), a = f(c.d - NEAR), b = f(c.d + NEAR);
      if (!s) continue;
      at.push({ ...s, d2: c.d2, dim: c.dim });
      send({ type: 'points', points: [at[at.length - 1]] });
      const side = Math.max(a ? a.size : 0, b ? b.size : 0);
      // 양옆보다 크면 봉우리. 양옆에서 뚝 떨어지면 (0차원 flat) 그 값에서만 좋은 고립된 봉우리
      if (s.size > side + 1e-3 && c !== all[0]) spots.push({ ...s, d2: c.d2, exact: true, alone: side < 0.9 * s.size });
    }
    send({ type: 'spots', spots, done: false });

    // 구간마다 곡선. 구간 안의 봉우리는 golden section 으로 다듬는다
    const edges = [hi, ...crit.map((c) => c.d), lo], per = Math.max(4, Math.min(14, Math.round(420 / edges.length)));
    for (let i = 0; i + 1 < edges.length; i++) {
      const b = edges[i], a = edges[i + 1], w = b - a;
      if (w < 1e-6) continue;
      const pts = [];
      for (let k = 0; k <= per; k++) {
        const u = (1 - Math.cos(Math.PI * k / per)) / 2, e = Math.min(1e-4, w * 0.02);
        const s = f(a + e + (w - 2 * e) * u);
        if (s) pts.push(s);
      }
      send({ type: 'curve', points: pts });
      if (i === 0) continue;                                    // cut 끼리 안 만나는 범위
      const m = pts.reduce((q, s, k) => (s.size > pts[q].size ? k : q), 0);
      if (m === 0 || m === pts.length - 1) continue;
      let x0 = pts[m - 1].d, x3 = pts[m + 1].d;
      const g = (Math.sqrt(5) - 1) / 2;
      for (let k = 0; k < 14; k++) { const p = x3 - g * (x3 - x0), q = x0 + g * (x3 - x0); if (f(p).size > f(q).size) x3 = q; else x0 = p; }
      let d = Math.round((x0 + x3) * 500) / 1000;               // 넓은 봉우리라 소수 셋째 자리면 충분하다
      if (d <= a || d >= b) d = (x0 + x3) / 2;
      const s = f(d, true);
      if (s.size > pts[0].size + 1e-3 && s.size > pts[pts.length - 1].size + 1e-3) { spots.push({ ...s, exact: false, alone: false }); send({ type: 'spots', spots, done: false }); }
    }
    send({ type: 'spots', spots, done: true });
  } catch (e) { send({ type: 'error', message: e.message }); }
};
