"""
구 모델의 빠른 판정 (넓이) 과 그리기 데이터.

열림 판정 (넓이)
  grip 구면 Σ = H ∩ S^3 (2-sphere, 반지름 ρ) 위에 놓인 조각 facet들의 넓이를 양쪽 방향으로 더한다.
  한쪽 방향 facet끼리는 겹치지 않으므로 합 <= 4πρ², 같으면 그쪽이 Σ를 다 덮는다.
  양쪽 다 덮이면(합 = 8πρ²) Σ를 가로지르는 스티커가 없다 (있다면 그 점 근처에서 facet을 댄 조각과 겹친다).
  facet 넓이는 회전으로 안 바뀌므로 처음 한 번만 계산하고, 회전 때는 facet의 pole (= v/d) 만 돌린다.
  넓이는 transcendental이라 float다. exact 판정(sphere.SpherePiece.side)과의 일치는 exp_sphere_fast.py로 확인한다.

facet 영역 (float)
  조각 P (H-rep) 의 cut 초평면 H 위 영역 = (P ∩ H) ∩ S^3. H 안의 3D 좌표 y (중심 o = c n, 반지름 ρ) 에서
  다른 cut들은 a·y <= h 꼴의 cap 조건이 된다. 각 경계 원을 다른 조건으로 잘라 남는 호들을 구하고,
  넓이 = ρ² ∮ (X Y' - Y X') / (ρ(ρ + Z)) dt   ((X,Y,Z) = 영역 밖의 점 S를 -Z 극으로 둔 좌표)
  (Stokes: (1 - cos θ) dφ 의 미분이 넓이 form이고 S에서만 singular. 1 - Z/ρ = (X²+Y²)/(ρ(ρ+Z)) 로 바꿔 쓴다.)
  그리기용 경계 loop도 같은 호에서 뽑는다 (S에서의 stereographic chart 좌표, JS가 삼각분할).
"""

import math
from fractions import Fraction

from field import Field, exact, reader
from itertools import combinations

from cube import Turn, cross, dot, identity, inverse, matmul, matvec, rank, transpose, _product_distinct
from sphere import meets_open_ball

TAU = 2 * math.pi
# pole 을 반올림해서 묶을 때 더하는 값: 1/1024 처럼 소수 10자리에서 5로 끝나는 좌표가 float 오차로 갈라지지 않게 한다.
SHIFT = 3.14159e-10


# ---------------------------------------------------------------------------
# float 3D/4D 보조
# ---------------------------------------------------------------------------

def _fd(a, b):
    return sum(x * y for x, y in zip(a, b))


def _norm(a):
    return math.sqrt(_fd(a, a))


def _cross3(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def _perp_basis(n, dim):
    """unit n 에 수직인 orthonormal basis (dim-1개)."""
    vecs, out = [n], []
    for i in range(dim):
        w = [1.0 if k == i else 0.0 for k in range(dim)]
        for b in vecs:
            pr = _fd(w, b)
            w = [x - pr * y for x, y in zip(w, b)]
        l = _norm(w)
        if l > 1e-6:
            w = [t / l for t in w]
            vecs.append(w)
            out.append(w)
        if len(out) == dim - 1:
            break
    return out


_GL = None


def _gauss_legendre():
    global _GL
    if _GL is None:
        try:
            import numpy as np
            x, w = np.polynomial.legendre.leggauss(12)
            _GL = list(zip(x.tolist(), w.tolist()))
        except ImportError:   # numpy 없으면 5점
            r = math.sqrt(5 - 2 * math.sqrt(10 / 7)) / 3
            s = math.sqrt(5 + 2 * math.sqrt(10 / 7)) / 3
            a = (322 + 13 * math.sqrt(70)) / 900
            b = (322 - 13 * math.sqrt(70)) / 900
            _GL = [(0.0, 128 / 225), (r, a), (-r, a), (s, b), (-s, b)]
    return _GL


# ---------------------------------------------------------------------------
# facet 영역: 넓이 + 경계 loop
# ---------------------------------------------------------------------------

def facet_region(v, d, cons, loops=False, step=math.pi / 20):
    """
    초평면 v·x = d (4D) 위에서, 조건 cons = [(w, e): w·x <= e] 를 만족하는 S^3 의 부분.
    반환 None (영역 없음, 또는 구와 안 만남) 또는 dict:
      area  : 넓이 (float)
      loops : (loops=True) chart 좌표 loop 리스트 [[(x, y), ...], ...] 와 chart -> 4D 복원 정보
              x4 = o + (2x U1 + 2y U2 + (x²+y²-1) N0) / (x²+y²+1)
    """
    v = [float(t) for t in v]
    nv = _norm(v)
    n = [t / nv for t in v]
    c = float(d) / nv
    if abs(c) >= 1 - 1e-12:
        return None
    rho = math.sqrt(1 - c * c)
    o = [c * t for t in n]
    B = _perp_basis(n, len(v))                      # H 방향 3개
    A = []
    for w, e in cons:
        w = [float(t) for t in w]
        a = [_fd(b, w) for b in B]
        b = float(e) - _fd(w, o)
        na = _norm(a)
        if na < 1e-12:                               # H와 평행한 조건
            if b < -1e-12:
                return None
            continue
        h = b / na
        if h >= rho * (1 - 1e-12):                   # 구 전체가 이 조건 안
            continue
        if h <= -rho * (1 - 1e-12):                  # 구 전체가 밖
            return None
        a = [t / na for t in a]
        # 다른 cut이 H 안에서 같은 조건이 되는 경우 (조각의 2-face에서 만나는 평면들): 원 하나만 남긴다
        if any(abs(h - h2) < 1e-9 and max(abs(x - y) for x, y in zip(a, a2)) < 1e-9 for a2, h2 in A):
            continue
        A.append((a, h))

    def inside(y, skip=-1, tol=1e-10):
        return all(_fd(a, y) <= h + tol * rho for k, (a, h) in enumerate(A) if k != skip)

    arcs = []                                        # (q, s, e1, e2, t0, t1)  t0 -> t1 방향이 경계 방향
    for j, (aj, hj) in enumerate(A):
        q = [hj * t for t in aj]
        s = math.sqrt(max(rho * rho - hj * hj, 0.0))
        e1, e2 = _perp_basis(aj, 3)
        bps, dead = [], False
        for k, (ak, hk) in enumerate(A):
            if k == j:
                continue
            al, be, ga = s * _fd(ak, e1), s * _fd(ak, e2), hk - _fd(ak, q)
            amp = math.hypot(al, be)
            if amp < 1e-14:
                if ga < -1e-12:
                    dead = True
                    break
                continue
            if ga >= amp:
                continue
            if ga <= -amp:
                dead = True
                break
            base, dl = math.atan2(be, al), math.acos(ga / amp)
            bps += [(base + dl) % TAU, (base - dl) % TAU]
        if dead:
            continue
        pt = lambda t: [qq + s * (math.cos(t) * x + math.sin(t) * yv) for qq, x, yv in zip(q, e1, e2)]
        if not bps:
            ivs = [(0.0, TAU)] if inside(pt(0.0), j) else []
        else:
            bps.sort()
            ivs = []
            for i in range(len(bps)):
                t0 = bps[i]
                t1 = bps[i + 1] if i + 1 < len(bps) else bps[0] + TAU
                if t1 - t0 < 1e-12:
                    continue
                if inside(pt((t0 + t1) / 2), j):
                    if ivs and abs(ivs[-1][1] - t0) < 1e-12:
                        ivs[-1] = (ivs[-1][0], t1)
                    else:
                        ivs.append((t0, t1))
            if len(ivs) > 1 and abs(ivs[-1][1] - TAU - ivs[0][0]) < 1e-12:
                ivs[0] = (ivs[-1][0] - TAU, ivs[0][1])
                ivs.pop()
        for t0, t1 in ivs:
            tm = (t0 + t1) / 2
            y = pt(tm)
            T = [s * (-math.sin(tm) * x + math.cos(tm) * yv) for x, yv in zip(e1, e2)]
            left = _cross3([t / rho for t in y], T)
            if _fd(left, aj) > 0:                    # 영역(a·y <= h 쪽)이 왼쪽이 되도록
                t0, t1 = t1, t0
            arcs.append((q, s, e1, e2, t0, t1))

    if not arcs:
        # 경계가 없음: 구 전체 또는 (넓이 0인) 공집합.
        # A에 남은 조건은 모두 구를 실제로 가르므로, 하나라도 있으면 영역은 전체일 수 없다.
        # (d = 1/2처럼 facet이 구면과 점에서만 닿을 때: 원들이 서로 접해서 호가 하나도 안 남는다.
        #  전에는 점 하나만 검사해서 허용오차 안에 걸리면 구 전체로 셌다.)
        if A:
            return None
        y0 = [rho, 0.0, 0.0]
        if not inside(y0):
            return None
        out = {"area": 4 * math.pi * rho * rho}
        if loops:
            out.update(_chart_info(o, B, rho, None))
            out["loops"] = []
            out["full"] = True
        return out

    # 영역 밖의 극 S: 어떤 조건을 가장 크게 어기는 점 y = ρ a
    aS = max(A, key=lambda ah: rho - ah[1])[0]
    Sp = [rho * t for t in aS]
    N = [-t / rho for t in Sp]
    u1 = _perp_basis(N, 3)[0]
    u2 = _cross3(N, u1)                              # (u1, u2, N) 오른손 좌표계여야 φ가 맞는 방향
    GL = _gauss_legendre()
    total = 0.0
    for q, s, e1, e2, t0, t1 in arcs:
        span = t1 - t0
        nseg = max(1, int(math.ceil(abs(span) / 0.4)))
        h = span / nseg
        for g in range(nseg):
            a0 = t0 + g * h
            for xg, wg in GL:
                t = a0 + h * (xg + 1) / 2
                ct, st = math.cos(t), math.sin(t)
                y = [qq + s * (ct * x + st * yv) for qq, x, yv in zip(q, e1, e2)]
                dy = [s * (-st * x + ct * yv) for x, yv in zip(e1, e2)]
                X, Y, Z = _fd(y, u1), _fd(y, u2), _fd(y, N)
                Xp, Yp = _fd(dy, u1), _fd(dy, u2)
                total += wg * h / 2 * (X * Yp - Y * Xp) / (rho * (rho + Z))
    out = {"area": rho * rho * total}
    if loops:
        n0 = [-t for t in N]
        out.update(_chart_info(o, B, rho, (n0, u1, u2)))
        out["loops"] = _chain(arcs, rho, n0, u1, u2, step)
    return out


def _chart_info(o, B, rho, frame):
    if frame is None:
        n0 = [0.0, 0.0, 1.0]
        u1, u2 = [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]
    else:
        n0, u1, u2 = frame
    lift = lambda w: [rho * sum(w[i] * B[i][k] for i in range(3)) for k in range(len(o))]
    return {"o": o, "U1": lift(u1), "U2": lift(u2), "N0": lift(n0)}


def _chain(arcs, rho, n0, u1, u2, step):
    """호들을 이어 닫힌 loop로 만들고, 극 n0 에서의 stereographic chart 좌표로 샘플링한다."""
    def chart(y):
        p = [t / rho for t in y]
        den = 1 - _fd(p, n0)
        return (_fd(p, u1) / den, _fd(p, u2) / den)

    pieces = []
    for q, s, e1, e2, t0, t1 in arcs:
        k = max(2, int(math.ceil(abs(t1 - t0) / step)) + 1)
        pts = [[qq + s * (math.cos(t) * x + math.sin(t) * yv) for qq, x, yv in zip(q, e1, e2)]
               for t in (t0 + (t1 - t0) * i / (k - 1) for i in range(k))]
        pieces.append(pts)
    loops, used = [], [False] * len(pieces)
    tol = 1e-6 * max(rho, 1e-3)
    for i in range(len(pieces)):
        if used[i]:
            continue
        used[i] = True
        loop = list(pieces[i])
        for _ in range(len(pieces)):
            end = loop[-1]
            if _norm([a - b for a, b in zip(end, loop[0])]) < tol:
                break
            nxt = min((j for j in range(len(pieces)) if not used[j]),
                      key=lambda j: _norm([a - b for a, b in zip(pieces[j][0], end)]), default=None)
            if nxt is None:
                break
            used[nxt] = True
            loop += pieces[nxt][1:]
        if _norm([a - b for a, b in zip(loop[-1], loop[0])]) < tol:
            loop.pop()
        loops.append([chart(y) for y in loop])
    return loops


def true_facets(p):
    """조각의 cut 중 실제 facet (조각과 D-1차원으로 닿는 것) 만: [(index, (v, d))].
    split은 cut을 계속 덧붙이므로 꼭짓점/모서리/2-face에서만 닿는 중복 초평면이 섞여 있다.
    그런 평면 위의 '영역'은 두께 0인 띠라서 facet_region이 엉뚱한 호를 만든다 (넓이가 음수가 되기도 함)."""
    from cube import facet_list
    return [(k, p.cut[k]) for k, _ in facet_list(p)]


# ---------------------------------------------------------------------------
# 스티커 안의 점 (조각이 어느 grip 쪽인지 고를 때)
# ---------------------------------------------------------------------------

def _min_norm_point(points):
    """conv(points) 위에서 |x| 최소인 점 (exact, Wolfe). sphere.meets_open_ball 과 같은 알고리즘."""
    from sphere import _affine_min, _combo
    from cube import sign
    x = min(points, key=lambda p: dot(p, p))
    S, lam = [x], [Fraction(1)]
    for _ in range(1000):
        p = min(points, key=lambda q: dot(x, q))
        if sign(dot(x, x) - dot(x, p)) <= 0:
            return x
        S, lam = S + [p], lam + [Fraction(0)]
        while True:
            mu = _affine_min(S)
            if all(sign(t) > 0 for t in mu):
                lam = mu
                break
            theta = min(l / (l - t) for l, t in zip(lam, mu) if sign(t) <= 0 and sign(l - t) > 0)
            lam = [(1 - theta) * l + theta * t for l, t in zip(lam, mu)]
            keep = [i for i, l in enumerate(lam) if sign(l) > 0]
            S, lam = [S[i] for i in keep], [lam[i] for i in keep]
        x = _combo(S, lam)
    raise RuntimeError("Wolfe: 수렴하지 않음")


def sticker_anchor(p, r2=1.0):
    """조각 p (polytope) 의 스티커 p ∩ {|x|² = r2} 의 interior 점 하나 (float).
    interior 점 c0 와, 구 반대편의 점(가장 먼 꼭짓점 또는 최소 norm 점)을 잇는 열린 선분이 구와 만나는 점."""
    V = [[float(t) for t in x] for x in p.vertices]
    c0 = [sum(x[i] for x in V) / len(V) for i in range(len(V[0]))]
    if _fd(c0, c0) < r2:
        far = max(V, key=lambda x: _fd(x, x))
    else:
        far = [float(t) for t in _min_norm_point(p.vertices)]
    dvec = [b - a for a, b in zip(c0, far)]
    # |c0 + t d|² = r2 의 (0,1) 근
    A, Bq, C = _fd(dvec, dvec), 2 * _fd(c0, dvec), _fd(c0, c0) - r2
    disc = math.sqrt(max(Bq * Bq - 4 * A * C, 0.0))
    for t in ((-Bq + disc) / (2 * A), (-Bq - disc) / (2 * A)):
        if 0 < t < 1:
            x = [a + t * b for a, b in zip(c0, dvec)]
            return x
    raise RuntimeError("anchor를 못 찾음")


# ---------------------------------------------------------------------------
# 넓이로 판정하는 퍼즐 상태
# ---------------------------------------------------------------------------

class FastSphere:
    """
    sphere.sphere_puzzle 로 만든 exact Puzzle 에서 시작한다.
    조각마다 orient (exact) 만 들고, 기하는 처음 것을 orient로 돌려서 쓴다.
    facet = (pole p0 = v/d (exact), s, area): s = +1 이면 조각이 {p·x >= 1} 쪽.
    """
    TOL = 1e-7

    def __init__(self, grips, anchors, facets, r2=1, field=None):
        """grips: [(m, c)] exact, anchors: 조각별 스티커 안의 점 (float),
        facets: [(조각 index, pole p0 (Fraction tuple), side s, area)], r2: 구 반지름² (d 가 무리수일 때 1 이 아님).
        넓이는 늘 단위 구로 줄였을 때의 값이다. field: 좌표가 rational 이 아닐 때 field.Field."""
        import numpy as np
        self.np = np
        self.D = len(grips[0][0])
        self.r2 = exact(r2)
        self.field = field
        self.grips = [(list(m), c) for m, c in grips]
        self.gpole = [[exact(t) / c for t in m] for m, c in self.grips]
        self.gpolef = np.array([[float(t) for t in q] for q in self.gpole])
        self.garea = np.array([4 * math.pi * (1 - 1 / float(dot(q, q) * self.r2)) for q in self.gpole])
        self.N = len(anchors)
        self.orient = [identity(self.D)] * self.N
        self.O = np.repeat(np.eye(self.D)[None], self.N, axis=0)
        self.anchor0 = np.array(anchors, dtype=float)
        self.f_piece = np.array([f[0] for f in facets])
        self.f_pole0 = [tuple(f[1]) for f in facets]
        self.f_pole0f = np.array([[float(t) for t in f[1]] for f in facets])
        self.f_side = np.array([f[2] for f in facets])
        self.f_area = np.array([f[3] for f in facets])

    @classmethod
    def from_puzzle(cls, puzzle, field=None):
        facets = []
        r2 = getattr(puzzle.pieces[0], "r2", 1)
        r = math.sqrt(r2)
        for i, p in enumerate(puzzle.pieces):
            for k, (v, d) in true_facets(p):
                if d == 0:
                    continue
                reg = facet_region(v, float(d) / r, [(w, float(e) / r) for j, (w, e) in enumerate(p.cut) if j != k])
                if reg is None or reg["area"] < 1e-12:
                    continue
                # v·x <= d  <=>  p·x <= 1 (d > 0) / p·x >= 1 (d < 0)
                facets.append((i, tuple(exact(t) / d for t in v), -1 if d > 0 else 1, reg["area"]))
        return cls(puzzle.grips, [sticker_anchor(p, float(r2)) for p in puzzle.pieces], facets, r2, field)

    def to_data(self):
        return {**({"field": self.field.data()} if self.field else {}), **({} if self.r2 == 1 else {"r2": str(self.r2)}),
                "grips": [[[str(t) for t in m], str(c)] for m, c in self.grips],
                "anchors": self.anchor0.tolist(),
                "facets": [[int(i), [str(t) for t in p], int(s), float(a)]
                           for i, p, s, a in zip(self.f_piece, self.f_pole0, self.f_side, self.f_area)]}

    @classmethod
    def from_data(cls, data):
        num = reader(data.get("field"))
        grips = [([num(t) for t in m], num(c)) for m, c in data["grips"]]
        facets = [(i, tuple(num(t) for t in p), s, a) for i, p, s, a in data["facets"]]
        return cls(grips, data["anchors"], facets, num(data.get("r2", 1)), Field(**data["field"]) if "field" in data else None)

    # --- 현재 상태 -------------------------------------------------------------
    def poles(self, extra=None, mask=None):
        """facet의 현재 pole (float). extra 회전 R (float) 을 mask 조각에만 더 적용할 수 있다."""
        np = self.np
        P = np.einsum("nij,nj->ni", self.O[self.f_piece], self.f_pole0f)
        if extra is not None:
            sel = mask[self.f_piece]
            P[sel] = P[sel] @ extra.T
        return P

    def _grip_sums(self, P, area=None):
        """grip별 넓이 합. P = facet 들의 pole, area = 그 넓이 (없으면 facet 전체)."""
        hit = self.np.abs(P[:, None, :] - self.gpolef[None, :, :]).max(axis=2) < 1e-9   # (facets, grips)
        return (self.f_area if area is None else area) @ hit

    def open_grips(self, P=None):
        tot = self._grip_sums(self.poles() if P is None else P)
        return [g for g in range(len(self.grips)) if abs(tot[g] - 2 * self.garea[g]) < self.TOL * self.garea[g]]

    def is_solved(self):
        I = identity(self.D)
        return all(o == I for o in self.orient)

    def moving_mask(self, g):
        np = self.np
        A = np.einsum("nij,nj->ni", self.O, self.anchor0)
        vals = A @ self.gpolef[g] - 1
        if np.min(np.abs(vals)) < 1e-9:
            raise RuntimeError("anchor가 grip 초평면에 너무 가까움")
        return vals > 0

    # --- 가능한 움직임 -----------------------------------------------------------
    def turn_sources(self, g):
        """(moving mask, src, tgt). src = 움직이는 조각의 facet 초평면 중 양쪽에 다 움직이는 facet이 있는 것 (exact pole),
        tgt = m과 평행하지 않은 grip index. src는 후보라 넉넉해도 된다 (검사가 거른다)."""
        np = self.np
        q = self.gpole[g]
        M = self.moving_mask(g)
        P = self.poles()
        fm = M[self.f_piece]
        groups = {}
        for f in np.nonzero(fm)[0]:
            key = tuple(np.round(P[f] + SHIFT, 9))
            groups.setdefault(key, []).append(f)
        src = []
        for key, fs in groups.items():
            sides = {int(self.f_side[f]) for f in fs}
            if len(sides) < 2:
                continue
            f = fs[0]
            p = matvec(self.orient[int(self.f_piece[f])], list(self.f_pole0[f]))
            if rank([q, p]) < 2:
                continue
            src.append(p)
        tgt = [u for u in range(len(self.grips)) if rank([q, self.gpole[u]]) == 2]
        return M, src, tgt

    def available_turns(self, g):
        """grip g 의 rigid stop 전체. Turn(R exact, open grip index 리스트, aligned index 리스트).
        R p = q_u (pole 대응) 이고 R q = q. 조건: q·p = q·q_u, |p| = |q_u|."""
        np = self.np
        D = self.D
        k = D - 2
        if g not in self.open_grips():
            return []
        q = self.gpole[g]
        M, src, tgt = self.turn_sources(g)
        gw = {u: self.gpole[u] for u in tgt}
        inv = {u: (dot(q, w), dot(w, w)) for u, w in gw.items()}
        pairs = []
        for p in src:
            key = (dot(q, p), dot(p, p))
            pairs.append([(u, gw[u]) for u in tgt if inv[u] == key])
        # pairwise 내적 (exact). q 와의 내적과 길이는 pairs 에서 이미 맞으므로 Gram 일치 = 이 값들의 일치.
        ss = {(i, j): dot(src[i], src[j]) for i in range(len(src)) for j in range(len(src)) if pairs[i] and pairs[j]}
        ww = {(u, v): dot(gw[u], gw[v]) for u in tgt for v in tgt}
        srcf = np.array([[float(t) for t in p] for p in src]) if src else np.zeros((0, D))
        covered = set()

        def cover(Rf):
            match = []
            for i in range(len(src)):
                if not pairs[i]:
                    continue
                Sv = Rf @ srcf[i]
                match.extend((i, u) for u, w in pairs[i] if np.abs(Sv - self.gpolef[u]).max() < 1e-9)
            for combo in combinations(match, k):
                if len({i for i, _ in combo}) == k and len({u for _, u in combo}) == k:
                    covered.add(tuple(sorted(combo)))

        E = np.eye(D)

        def frame(vs):
            """열이 vs 와 그 cross product 인 행렬 (float, cube.cross 와 같은 정의)."""
            X = np.zeros((D, D, D))
            X[:, :-1], X[:, -1] = vs, E
            return np.vstack([vs, np.linalg.det(X)]).T

        check = self._turn_checker(M)
        cover(np.eye(D))
        out = []
        usable = [i for i in range(len(src)) if pairs[i]]
        for I in combinations(usable, k):
            # Gram 이 맞는 대응이 있을 때만 행렬을 만든다
            A = Ainv = Af_inv = None
            for choice in _product_distinct([pairs[i] for i in I]):
                if tuple((i, u) for i, (u, _) in zip(I, choice)) in covered:
                    continue
                if any(ss[I[a], I[b]] != ww[choice[a][0], choice[b][0]] for a in range(k) for b in range(a)):
                    continue
                if A is None:
                    # float 로 먼저 검사하고 살아남은 것만 exact R 을 만든다 (거의 평행한 조합이면 처음부터 exact)
                    A = [q] + [src[i] for i in I]
                    Btf = frame([self.gpolef[g]] + [srcf[i] for i in I])
                    if np.linalg.cond(Btf) < 1e4:
                        Af_inv = np.linalg.inv(Btf)
                    elif rank(A) < k + 1:
                        break
                A2 = [q] + [w for _, w in choice]

                def exact_R():
                    nonlocal Ainv
                    Ainv = Ainv or inverse(transpose(A + [cross(A)]))
                    return matmul(transpose(A2 + [cross(A2)]), Ainv)
                R = None
                if Af_inv is not None:
                    Rf = frame([self.gpolef[g]] + [self.gpolef[u] for u, _ in choice]) @ Af_inv
                else:
                    R = exact_R()
                    Rf = np.array([[float(t) for t in r] for r in R])
                cover(Rf)
                opened, crossed = check(Rf)
                aligned = [u for u in opened if u in gw and crossed[u]]
                if rank([q] + [self.grips[u][0] for u in aligned]) >= D - 1:
                    out.append(Turn(R or exact_R(), opened, aligned))
        return out

    def _turn_checker(self, M):
        """조각 M 이 R 로 돈 뒤의 (열린 grip, 움직인 facet 이 양쪽에 있는 grip) 을 주는 함수.
        안 움직이는 facet 의 grip 별 넓이 합은 R 과 무관하고, 움직이는 facet 은 같은 초평면 (pole) 끼리 같이 돈다.
        그래서 둘 다 한 번만 합쳐 두고 R 마다 초평면 몇십 개만 grip 과 비교한다 (조각 수와 무관)."""
        np = self.np
        fm = M[self.f_piece]
        P = self.poles()
        fixed = self._grip_sums(P[~fm], area=self.f_area[~fm])
        Pm, side, area = P[fm], self.f_side[fm], self.f_area[fm]
        _, first, idx = np.unique(np.round(Pm + SHIFT, 9), axis=0, return_index=True, return_inverse=True)
        idx = idx.reshape(-1)
        H = Pm[first]
        plus = np.bincount(idx, area * (side > 0), len(first))
        minus = np.bincount(idx, area * (side < 0), len(first))
        lim = self.TOL * self.garea

        def check(Rf):
            hit = np.abs((H @ Rf.T)[:, None, :] - self.gpolef[None]).max(axis=2) < 1e-9
            p, m = plus @ hit, minus @ hit
            opened = np.nonzero(np.abs(fixed + p + m - 2 * self.garea) < lim)[0].tolist()
            return opened, (p > 1e-9) & (m > 1e-9)
        return check

    def turn(self, g, R):
        np = self.np
        M = self.moving_mask(g)
        Rf = np.array([[float(t) for t in r] for r in R])
        for i in np.nonzero(M)[0]:
            self.orient[i] = matmul(R, self.orient[i])
            self.O[i] = np.array([[float(t) for t in r] for r in self.orient[i]])
        return M

    def turn_all(self, seq, batch=6):
        """turn 을 차례로 한 것과 같다 (exact). batch 수씩 묶어서, 그동안의 합성 회전을 먼저 구하고 orient 에는 한 번만 곱한다:
        묶음 안에서 같이 움직인 조각은 합성을 같이 쓰므로 exact 곱이 훨씬 적다 (field 원소의 곱이 느리다). 움직이는 조각은 float 자리로 고른다."""
        np, I = self.np, identity(self.D)
        fl = lambda A: np.array([[float(t) for t in r] for r in A])
        for k in range(0, len(seq), batch):
            acc = [I] * self.N                             # 같은 합성 = 같은 객체
            for g, R in seq[k:k + batch]:
                M, Rf, new = np.nonzero(self.moving_mask(g))[0], fl(R), {}
                for i in M:
                    o = acc[i]
                    if id(o) not in new:
                        new[id(o)] = o, (R if o is I else matmul(R, o))
                    acc[i] = new[id(o)][1]
                self.O[M] = Rf @ self.O[M]
            same, done = {}, {}
            for i, A in enumerate(acc):
                if A is I:
                    continue
                if id(A) not in same:
                    same[id(A)] = A == I
                o = self.orient[i]
                if (id(A), id(o)) not in done:
                    new = o if same[id(A)] else matmul(A, o)
                    done[id(A), id(o)] = o, new, fl(new)
                self.orient[i], self.O[i] = done[id(A), id(o)][1:]
