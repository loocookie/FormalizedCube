"""
퍼즐 정의 (법선 + 깊이) 에서 시뮬레이터용 퍼즐 파일을 만든다 (4D, 구 모델).

    python build_puzzle.py 24-cell        puzzles/24-cell.json  ->  web/puzzles/24-cell.json (+ web/puzzles/index.json 목록)

정의 파일 (JSON). 수는 정수나 "1/2", "(1+√5)/2" 같은 문자열 (exact, √ 뒤에는 정수). 필수: normals 와, d, d2, c 중 하나.
    title    화면 제목 (없으면 파일 이름)
    normals  grip normal m 의 목록 (unit 이 아니어도 됨)
    d        깊이 = cap 각반지름의 cos (0 < d < 1). 값 하나 또는 grip 별 목록
    d2       d 대신 d² (d = √3/6 이면 "1/12"). web/depth.html 의 Copy definition 이 이 꼴로 준다
    c        d 대신: grip = {m·x >= c}, d = c/|m|
    field    √ 로 쓸 수 없는 수가 필요할 때만: [{"name": "a", "poly": [1, 0, -3, 1], "near": 1.532}]. poly = 정수 계수 minimal polynomial
             (높은 차수부터), near = 어느 실근인지. 그러면 normals 등에 "a", "2a+1" 처럼 쓴다
    colors   grip 별 "#rrggbb" (없으면 서로 멀리 떨어진 색을 고른다)
    names    grip 별 이름 (없으면 1 ~ n)

퍼즐마다 달라지는 것은 모두 파일에 들어간다. sim.py 와 web/app.js 는 파일만 읽는다.
    fast      FastSphere 데이터 (grip, 스티커 안의 점, facet pole/side/넓이)
    symmetry  grip 별 모양 보존 stop: grip 배치를 보존하는 rotation 중 그 grip 을 고정하고 solved 에서 rigid stop 인 것
    blocking  solved 에서 모양을 보존하지 않는 stop 이 있는가
    render    gap = 틈의 한계 (gap_limit), 스티커별 조각, 색, 경계 조건 (화면은 이것으로 면을 만든다), 경계 초평면 (exact, solved 판정용)

색: 스티커 = 조각 ∩ (색 영역). 점 x 의 색 = (m·x)/c 가 가장 큰 grip = 다면체 {m·x <= c} 의 facet 을 S^3 로 radial projection 한 것.
깊이가 모두 같으면 가장 가까운 grip normal 의 Voronoi 와 같다. 경계는 원점을 지나는 초평면 (q_u - q_g)·x = 0, q = m/c.

무리수 깊이: 단위 구에서 c_i = d_i |m_i| 가 무리수면 구를 키운다. c_i² 은 rational 이므로 반지름² r2 = 1/c_0² 인 구에서
c_i / c_0 를 쓰면 (모두 rational 이어야 함) 전부 exact 이고, 모양은 단위 구의 1/c_0 배다. 화면용 데이터는 단위 구로 되돌려 쓴다.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction
from itertools import combinations

from cube import Piece, axis, det, dot, gram, inverse, matmul, matvec, rank, transpose
from field import Num, evaluate, exact, make_field
from sphere import has_sticker, sphere_puzzle
from sphere_fast import FastSphere, _min_norm_point, true_facets


def _strs(v):
    return [str(t) for t in v]


# ---------------------------------------------------------------------------
# 정의 읽기
# ---------------------------------------------------------------------------

def _list(x):
    return x if isinstance(x, list) else [x]


def _square(t, known):
    """식 t 의 제곱. t 에만 나오는 √ (예: "√6/6") 는 제곱이 rational 이면 된다."""
    try:
        v = evaluate(t, known)
    except KeyError:
        v = evaluate(t, make_field([t])[1])
        if isinstance(v * v, Num):
            raise ValueError(f"d = {t}: d² is not in the field of the normals")
    if v <= 0:
        raise ValueError("depth must satisfy 0 < d < 1")
    return v * v


def _sqrt(q):
    """rational q 의 rational 제곱근 (없으면 None)."""
    if isinstance(q, Num):
        return None
    q = Fraction(q)
    a, b = math.isqrt(q.numerator), math.isqrt(q.denominator)
    return Fraction(a, b) if a * a == q.numerator and b * b == q.denominator else None


def read_spec(spec):
    """정의 dict -> (grips [(m, c)], r2 = 구 반지름², names, colors 또는 None, field 또는 None)."""
    # 깊이 d 의 무리수는 d² 이 field 안이면 되므로 (아래) field 에 넣지 않는다
    K, known = make_field([t for m in spec["normals"] for t in m] + _list(spec.get("c", [])) + _list(spec.get("d2", [])), spec.get("field"))
    N = [tuple(evaluate(t, known) for t in m) for m in spec["normals"]]
    n = len(N)
    if any(len(m) != 4 for m in N):
        raise ValueError("normals must be 4D vectors")
    kind = [k for k in ("d", "d2", "c") if k in spec]
    if len(kind) != 1:
        raise ValueError("give exactly one of d, d2 and c")
    val = spec[kind[0]]
    if kind[0] == "d":                       # d² 으로 바꾼다
        val = [_square(t, known) for t in _list(val)]
    else:
        val = [evaluate(t, known) for t in _list(val)]
    val = val if isinstance(spec[kind[0]], list) else val * n
    if any(t <= 0 for t in val):
        raise ValueError("depth must satisfy 0 < d < 1")
    names = [str(t) for t in spec.get("names", range(1, n + 1))]
    colors = spec.get("colors")
    if not len(val) == len(names) == n or (colors and len(colors) != n):
        raise ValueError("depths, names and colors must have one entry per normal")
    # 단위 구에서의 c_i². 제곱근이 rational 이면 그대로, 아니면 반지름² r2 = 1/c_0² 인 구에서 c_i / c_0
    sq = [t * t if kind[0] == "c" else t * dot(m, m) for m, t in zip(N, val)]
    if any(not 0 < s < dot(m, m) for m, s in zip(N, sq)):
        raise ValueError("depth must satisfy 0 < d < 1")
    val, r2 = [_sqrt(s) for s in sq], Fraction(1)
    if None in val:
        r2 = 1 / sq[0]
        val = [_sqrt(s * r2) for s in sq]
        if None in val:
            raise ValueError("the ratios of d|m| between grips must be rational")
    if len({tuple(t / c for t in m) for m, c in zip(N, val)}) != n:
        raise ValueError("two grips are the same")
    if rank([list(m) for m in N]) < 4:
        raise ValueError("the normals must span 4D space")
    return list(zip(N, val)), r2, names, colors, K


# ---------------------------------------------------------------------------
# 색 영역과 스티커
# ---------------------------------------------------------------------------

def color_walls(grips):
    """grip g 마다 색 영역 {x : w·x <= 0} 의 실제 벽 w 들."""
    dim = len(grips[0][0])
    Q = [[t / c for t in m] for m, c in grips]
    out = []
    for g, q in enumerate(Q):
        cell = Piece(dim, [(axis(dim, i, s), 1) for i in range(dim) for s in (1, -1)])
        for u, r in enumerate(Q):
            if u == g or cell is None:
                continue
            w = [a - b for a, b in zip(r, q)]
            s = cell.side(w, 0)
            if s == 0:
                cell = cell.split(w, 0)[0]
            elif s > 0:
                cell = None                 # 색 영역이 없는 grip (깊이가 아주 다를 때)
        out.append([v for _, (v, d) in true_facets(cell) if d == 0] if cell else None)
    return out


def _projkey(v, e):
    """초평면 v·x <= e 의 양의 배수 불변 key (exact)."""
    sc = max(abs(t) for t in list(v) + [e])
    return tuple(exact(t) / sc for t in list(v) + [e])


def _touching(q, w, c, r2=1):
    """초평면 w·x = c 가 스티커 영역 q ∩ {|x|² = r2} 에 닿으면 q 쪽 조건 (v, e) (v·x <= e), 아니면 None. exact.
    q 가 한쪽에 있으므로 q ∩ H 는 q 의 face (등호인 꼭짓점들의 convex hull). 그 face 가 구에 닿는다
    <=> min |x|² <= r2 <= max |x|² (face 는 연결된 convex 집합이고 |x|² 는 연속)."""
    vals = [dot(w, x) - c for x in q.vertices]
    if any(t > 0 for t in vals) and any(t < 0 for t in vals):
        return None                       # 가로지름 (일어나지 않아야 함)
    face = [x for x, t in zip(q.vertices, vals) if t == 0]
    if not face or max(dot(x, x) for x in face) < r2:
        return None
    mn = _min_norm_point(face)
    if dot(mn, mn) > r2:
        return None
    if any(t > 0 for t in vals):          # q ⊂ {w·x >= c} → (-w)·x <= -c
        return [-t for t in w], -c
    return list(w), c


def sticker_cons(q, grips, walls, r2=1):
    """스티커 q 의 경계 조건 [(v, e, extra)]: 실제 facet (시작 상자 면 제외, extra = 0) 과, 영역에 모서리/꼭짓점으로만 닿는
    grip cut 과 색 벽 (extra = 1). 틈이 하나면 extra 는 군더더기지만, 조각 틈과 색 틈이 다르면 아니다: 색 벽에 모서리로만 닿는
    스티커는 조각 틈만큼만 물러나서 옆 스티커들보다 벽 쪽으로 삐죽 나와 보였다 (사용자 발견).
    시작 상자 [-B, B]^4 의 면은 구에 한 점으로만 닿거나 안 닿으므로 넣지 않는다."""
    out, seen, B = [], set(), 1
    while B * B < r2:                     # sphere_puzzle 의 상자
        B += 1

    def add(v, e, extra):
        k = _projkey(v, e)
        if k not in seen:
            seen.add(k)
            out.append((v, e, extra))

    for _, (v, e) in true_facets(q):
        nz = [abs(t) for t in v if t != 0]
        if not (len(nz) == 1 and e == B * nz[0]):  # 상자 면 ±x_i <= B (grip 은 d < 1 이라 겹치지 않음)
            add(v, e, 0)
    for w, c in [(w, 0) for w in walls] + list(grips):
        r = _touching(q, w, c, r2)
        if r:
            add(*r, 1)
    return out


def split_colors(p, walls, r2=1):
    """조각 p -> [(색 = grip index, 그 색 영역에 든 부분)]."""
    out = []
    for g, W in enumerate(walls):
        if W is None:
            continue
        q = Piece(p.dim, p.cut, vertices=p.vertices, inc=p.inc)
        for w in W:
            s = q.side(w, 0)
            if s < 0:
                continue
            q = q.split(w, 0)[0] if s == 0 else None
            if q is None or not has_sticker(q, r2):
                q = None
                break
        if q is not None:
            out.append((g, q))
    return out


# ---------------------------------------------------------------------------
# 틈의 한계
# ---------------------------------------------------------------------------

def _sticker_gap(cons):
    """스티커 하나가 사라지는 조각 틈 [도] (색 틈은 그 절반). 조건 v·x <= |v| cos β 를 ε 만큼 옮기면 |v| cos(β + ε) 이고,
    ε 이 커질수록 영역이 줄기만 하므로 비지 않는 가장 큰 ε 을 bisection 으로 찾는다.
    화면용 값이라 float 를 가까운 분수로 바꿔 조각 모델 (Piece.split, has_sticker) 을 그대로 쓴다."""
    def frac(t):
        return Fraction(round(t * 10**8), 10**8)
    N = []
    for v, e, color in cons:
        l = math.hypot(*v)
        N.append(([frac(t / l) for t in v], math.acos(max(-1.0, min(1.0, e / l))), 0.5 if color else 1.0))

    def fits(eps):
        q = Piece(4, [(axis(4, i, s), 1) for i in range(4) for s in (1, -1)])
        for v, beta, w in N:
            if beta + w * eps >= math.pi:
                return False
            c = frac(math.cos(beta + w * eps))
            s = Piece.side(q, v, c)
            if s > 0:
                return False
            if s == 0:
                q = q.split(v, c)[0]
        return has_sticker(q)
    lo, hi = 0.0, math.pi / 2
    while hi - lo > 1e-4:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if fits(mid) else (lo, mid)
    return math.degrees(lo)


def gap_limit(stickers):
    """조각 틈 g 와 색 틈 g/2 를 같이 줄 때 첫 스티커가 사라지는 g [도]. 화면의 틈 슬라이더 범위 (web/app.js 의 setGapRange) 가 이 값에 비례한다.
    회전으로 겹치는 스티커는 경계 법선의 Gram 이 같으므로 한 번만 계산한다."""
    kinds = {}
    for st in stickers:
        cons = [(c[:4], c[4], c[5]) for c in st["cons"] if not c[6]]
        key = tuple(sorted((c, round(e / math.hypot(*v), 5), tuple(sorted(round(dot(v, w) / math.hypot(*v) / math.hypot(*w), 5) + 0.0 for w, _, _ in cons)))
                           for v, e, c in cons))
        kinds.setdefault(key, cons)
    return min(map(_sticker_gap, kinds.values())), len(kinds)


# ---------------------------------------------------------------------------
# symmetry
# ---------------------------------------------------------------------------

def rotations(grips):
    """grip 배치 (pole m/c 의 집합) 를 보존하는 rotation 전체 (exact). D 개의 독립인 pole 이 갈 자리를 Gram 이 맞는 것만 따라간다."""
    Q = [tuple(t / c for t in m) for m, c in grips]
    D, n, Qs = len(Q[0]), len(Q), set(Q)
    G = gram([list(q) for q in Q])
    base = []
    for i in range(n):
        if len(base) < D and rank([list(Q[j]) for j in base + [i]]) == len(base) + 1:
            base.append(i)
    Binv = inverse(transpose([list(Q[i]) for i in base]))
    out, stack = [], [()]
    while stack:
        im = stack.pop()
        k = len(im)
        if k == D:
            R = matmul(transpose([list(Q[i]) for i in im]), Binv)
            if det(R) > 0 and all(tuple(matvec(R, q)) in Qs for q in Q):
                out.append(R)
            continue
        b = base[k]
        stack += [im + (i,) for i in range(n) if G[i][i] == G[b][b] and all(G[i][im[j]] == G[b][base[j]] for j in range(k))]
    return out


# ---------------------------------------------------------------------------
# 색 고르기 (입력이 없을 때)
# ---------------------------------------------------------------------------

def auto_colors(n, stickers):
    """음영을 감안한 OKLab 거리로 서로 먼 n 색 (exp_colors.py), 같은 조각에 나오는 색끼리 멀게 배치."""
    import random
    import numpy as np
    from exp_colors import candidates, pick_palette, shade_dist
    rgb, lab = candidates(Lmin=0.5, Lmax=0.92, Cmax=0.2)
    sel, _ = pick_palette(rgb, lab, n=n, seed=1)
    D = shade_dist(lab[sel], lab[sel])
    by = {}
    for st in stickers:
        by.setdefault(st["piece"], set()).add(st["color"])
    co = sorted({p for s in by.values() for p in combinations(sorted(s), 2)})
    pi = list(range(n))
    if co:
        I, J = np.array(co).T
        rng, best = random.Random(0), None

        def cost(p):
            p = np.array(p)
            return float(np.exp(-D[p[I], p[J]] / 0.01).sum())
        for _ in range(20):                        # 무작위 시작 + 맞바꾸기. 첫 grip 은 늘 흰색 (palette 0)
            p = list(range(1, n))
            rng.shuffle(p)
            p = [0] + p
            k, better = cost(p), True
            while better:
                better = False
                for i, j in combinations(range(1, n), 2):
                    p[i], p[j] = p[j], p[i]
                    k2 = cost(p)
                    if k2 < k * (1 - 1e-9):
                        k, better = k2, True
                    else:
                        p[i], p[j] = p[j], p[i]
            if best is None or k < best:
                best, pi = k, p[:]
    return ["#%02x%02x%02x" % tuple(int(round(t * 255)) for t in rgb[sel[c]]) for c in pi]


# ---------------------------------------------------------------------------
# 만들기
# ---------------------------------------------------------------------------

def build(spec, name="puzzle", log=lambda s: None):
    t0 = time.time()

    def step(s):
        log(f"{time.time() - t0:6.1f}s  {s}")
    grips, r2, names, colors, K = read_spec(spec)
    r = math.sqrt(r2)
    P = sphere_puzzle(4, grips, r2)
    step(f"pieces {len(P.pieces)}")
    F = FastSphere.from_puzzle(P, K)
    step(f"facet areas {len(F.f_piece)}")

    walls = color_walls(grips)
    planes, plane_id, stickers = [], {}, []

    def plane(v, e):
        """경계 초평면 (exact): 색 벽은 q_u - q_g 그대로, cut 은 |e| = 1 로 (둘 다 rotation 과 commute 하는 정규화)."""
        if e != 0:
            v, e = [exact(t) / abs(e) for t in v], (1 if e > 0 else -1)
        k = (tuple(v), e)
        if k not in plane_id:
            plane_id[k] = len(planes)
            planes.append([_strs(v), int(e)])
        return plane_id[k]

    for i, p in enumerate(P.pieces):
        for g, q in split_colors(p, walls, r2):
            cons = sticker_cons(q, grips, walls[g], r2)
            stickers.append({"piece": i, "color": g,
                             # 화면용 [w0..w3, e, 색 경계?, facet 아님?]
                             "cons": [[float(t) for t in v] + [float(e) / r, int(e == 0), x] for v, e, x in cons],
                             "look": [plane(v, e) for v, e, x in cons if not x]})
    step(f"stickers {len(stickers)}")
    gap, kinds = gap_limit(stickers)
    step(f"gap limit {gap:.2f} deg ({kinds} kinds of stickers)")

    rots = rotations(grips)
    step(f"rotations {len(rots)}")
    I = [[int(i == j) for j in range(4)] for i in range(4)]
    mats, ids, plain, blocking = [], {}, [], False
    for g, (m, c) in enumerate(grips):
        stops = {tuple(map(tuple, T.R)) for T in F.available_turns(g)}
        fix = {tuple(map(tuple, R)) for R in rots if R != I and matvec(R, list(m)) == list(m)}
        blocking = blocking or bool(stops - fix)
        row = []
        for R in sorted(stops & fix):
            if R not in ids:
                ids[R] = len(mats)
                mats.append([_strs(r) for r in R])
            row.append(ids[R])
        plain.append(row)
    step(f"stops: shape-preserving {min(map(len, plain))}~{max(map(len, plain))} per grip, blocking {blocking}")
    if not colors:
        colors = auto_colors(len(grips), stickers)
        step("colors")
    return {"title": spec.get("title", name), "depth": str(spec.get("d", spec.get("c"))) if "d2" not in spec else f"√({spec['d2']})",
            "fast": F.to_data(), "symmetry": {"mats": mats, "plain": plain}, "blocking": blocking,
            "render": {"stickers": stickers, "planes": planes, "pieces": len(P.pieces), "gap": round(gap, 3),
                       "grips": [{"m": [float(t) for t in m], "c": float(c) / r, "name": s, "color": h}
                                 for (m, c), s, h in zip(grips, names, colors)]}}


def main(ids):
    os.makedirs("web/puzzles", exist_ok=True)
    for pid in ids:
        with open(f"puzzles/{pid}.json", encoding="utf-8") as fh:
            spec = json.load(fh)
        data = build(spec, pid, log=lambda s: print(pid, s, flush=True))
        text = json.dumps(data, separators=(",", ":"))
        with open(f"web/puzzles/{pid}.json", "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        path = "web/puzzles/index.json"            # 화면의 퍼즐 고르기 목록
        lst = json.load(open(path, encoding="utf-8")) if os.path.exists(path) else []
        entry = {"id": pid, "title": data["title"]}
        lst = [entry if t["id"] == pid else t for t in lst] if any(t["id"] == pid for t in lst) else lst + [entry]
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(lst, fh, indent=1)
        print(f"{pid}: {len(text) // 1024} KB")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
    else:
        main(sys.argv[1:])
