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
    splits   조각을 더 쪼개기: [{"piece": ["12", "13", "14"], "normal": [...], "d": 깊이}]. piece = 이 grip 들에만 들어 있는 조각,
             normal 과 d (없으면 공통 깊이) = 그 조각만 자르는 초평면. 배치를 보존하는 rotation 으로 옮긴 것도 모두 자른다.
             grip 이 늘지는 않는다 (자른 면은 grip 의 cut 과 겹칠 때만 열린다)

퍼즐마다 달라지는 것은 모두 파일에 들어간다. sim.py 와 web/app.js 는 파일만 읽는다.
    fast      FastSphere 데이터 (grip, 스티커 안의 점, facet pole/side/넓이)
    symmetry  grip 별 모양 보존 stop: grip 배치를 보존하는 rotation 중 그 grip 을 고정하고 solved 에서 rigid stop 인 것
    loops     (splits 가 있을 때만) 모양이 처음으로 돌아오면서 쪼갠 짝을 떼어 놓는 수순 (find_loops). scramble 용
    blocking  solved 에서 모양을 보존하지 않는 stop 이 있는가
    render    sliders = 화면 슬라이더의 범위와 처음 값 (gap_slider, hide_start), 스티커별 조각, 색, 경계 조건 (화면은 이것으로 면을 만든다), 경계 초평면 (exact, solved 판정용)

색: 스티커 = 조각 ∩ (색 영역). 점 x 의 색 = (m·x)/c 가 가장 큰 grip = 다면체 {m·x <= c} 의 facet 을 S^3 로 radial projection 한 것.
깊이가 모두 같으면 가장 가까운 grip normal 의 Voronoi 와 같다. 경계는 원점을 지나는 초평면 (q_u - q_g)·x = 0, q = m/c.

무리수 깊이: 단위 구에서 c_i = d_i |m_i| 가 무리수면 구를 키운다. c_i² 은 rational 이므로 반지름² r2 = 1/c_0² 인 구에서
c_i / c_0 를 쓰면 (모두 rational 이어야 함) 전부 exact 이고, 모양은 단위 구의 1/c_0 배다. 화면용 데이터는 단위 구로 되돌려 쓴다.
"""
import copy
import json
import math
import os
import random
import sys
import time
from fractions import Fraction
from itertools import combinations

from cube import Piece, axis, det, dot, gram, inverse, matmul, matvec, rank, transpose
from field import Num, evaluate, exact, make_field
from sphere import SpherePiece, has_sticker, sphere_puzzle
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
    """정의 dict -> (grips [(m, c)], r2 = 구 반지름², names, colors 또는 None, field 또는 None, splits [(grip index 집합, m, c)])."""
    # 깊이 d 의 무리수는 d² 이 field 안이면 되므로 (아래) field 에 넣지 않는다
    cuts = spec.get("splits", [])
    K, known = make_field([t for m in spec["normals"] + [s["normal"] for s in cuts] for t in m] + _list(spec.get("c", [])) + _list(spec.get("d2", [])), spec.get("field"))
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
    splits = []
    for s in cuts:
        m = tuple(evaluate(t, known) for t in s["normal"])
        if "d" in s:
            d2 = _square(s["d"], known)
        elif len({q / dot(u, u) for u, q in zip(N, sq)}) == 1:
            d2 = sq[0] / dot(N[0], N[0])
        else:
            raise ValueError("a split needs its own d when the depths differ")
        c = _sqrt(d2 * dot(m, m) * r2)
        if c is None:
            raise ValueError("d|m| of a split must be a rational multiple of that of the grips")
        splits.append((frozenset(names.index(str(t)) for t in s["piece"]), m, c))
    return list(zip(N, val)), r2, names, colors, K, splits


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


def split_pieces(P, splits, rots):
    """정의의 splits 와 그것을 rots 로 옮긴 것으로 조각을 자른다 (제자리). 돌려주는 것 = 조각별로 (그 조각을 자른 초평면 [(m, c)], 쪼개기 전 조각의 번호)."""
    index = {tuple(t / c for t in m): i for i, (m, c) in enumerate(P.grips)}
    todo = {}                                             # grip 집합 -> 초평면들
    for inside, m, c in splits:
        for R in rots:
            key = frozenset(index[tuple(matvec(R, [t / P.grips[i][1] for t in P.grips[i][0]]))] for i in inside)
            h = (tuple(matvec(R, list(m))), c)
            if h not in todo.setdefault(key, []):
                todo[key].append(h)
    out, used, parent, hit = [], [], [], set()
    for n, p in enumerate(P.pieces):
        key = frozenset(i for i, (m, c) in enumerate(P.grips) if p.side(m, c) > 0)
        parts = [p]
        for m, c in todo.get(key, []):
            new = []
            for q in parts:
                if q.side(m, c) != 0:
                    new.append(q)
                    continue
                hit.add(key)
                for a in q.split(m, c):
                    a = SpherePiece(a.dim, a.cut, vertices=a.vertices, inc=a.inc)
                    a.r2 = p.r2
                    new.append(a)
            parts = new
        out += parts
        used += [todo.get(key, [])] * len(parts)
        parent += [n] * len(parts)
    if hit != set(todo):
        raise ValueError("a split misses its piece")
    for i, p in enumerate(out):
        p.label = i
    P.pieces = out
    return used, parent


# ---------------------------------------------------------------------------
# 모양이 돌아오는 수순 (쪼갠 짝을 섞는 scramble 용)
# ---------------------------------------------------------------------------

def find_loops(F0, parent, rots, max_expand=150, seed=0, log=lambda s: None):
    """맞춘 모양에서 시작해 맞춘 모양으로 끝나면서 쪼갠 짝의 상대 위치를 바꾸는 수순 [[(g, R), ...]].

    아무 stop 이나 고르면 원래 모양으로 거의 안 돌아와서 쪼갠 조각들이 계속 붙어 다닌다 (사용자 지적). 그래서 모양의 BFS 를 하면서
    같은 모양에 (전체 회전을 빼고) 서로 다른 두 길 a, b 로 닿으면 a 다음 b 를 거꾸로 = 원래 모양으로 돌아오는 수순을 모은다.
    가능한 stop 은 모양에만 달려 있으므로, 모양이 처음과 같은 상태라면 언제든 그대로 쓸 수 있고 전체 회전으로 옮겨도 된다.
    모양의 비교는 float (조각마다 facet 의 함숫값) 이고, 저장하기 전에 처음부터 다시 돌려 exact 로 확인한다.
    그만두는 때: 쪼갠 짝의 종류 (전체 회전으로 옮겨지는 짝은 한 종류) 가 모두 떨어지고, 쪼갠 조각과 합동인 조각들이 모두 서로
    자리를 바꿀 수 있을 때. 또는 모양 max_expand 개를 펼쳤을 때."""
    np, N, rnd = F0.np, F0.N, random.Random(seed)
    Rf = np.array([[[float(t) for t in r] for r in R] for R in rots])
    fp, side, p0 = np.array(F0.f_piece), np.array(F0.f_side), np.array(F0.f_pole0f)
    nf = np.bincount(fp, minlength=N)
    probe = np.einsum("j,gji->gi", np.array([1.027, -1.375, 0.524, 0.671]), Rf)
    fl = lambda o: np.array([[[float(t) for t in r] for r in R] for R in o])
    key = lambda poles: [tuple(sorted((tuple(poles[f]), int(side[f])) for f in np.nonzero(fp == i)[0])) for i in range(N)]
    slot0 = {k: i for i, k in enumerate(key(F0.f_pole0))}
    slot = [[slot0[k] for k in key([tuple(matvec(R, p)) for p in F0.f_pole0])] for R in rots]       # 전체 회전이 옮기는 자리
    gi = {tuple(q): u for u, q in enumerate(F0.gpole)}
    gperm = [[gi[tuple(matvec(R, q))] for q in F0.gpole] for R in rots]
    pairs = [(i, j) for i in range(N) for j in range(i) if parent[i] == parent[j]]
    kind = {(i, j): min(tuple(sorted((s[i], s[j]))) for s in slot) for i, j in pairs}
    form = []                                             # 합동인 조각끼리 같은 값 (경계 pole 의 Gram)
    for i in range(N):
        f = np.nonzero(fp == i)[0]
        gm = p0[f] @ p0[f].T
        form.append((len(f), tuple(sorted(side[f])), tuple(np.sort(np.round(gm, 6).ravel()) + 0.0)))
    split_forms = {form[i] for ij in pairs for i in ij}

    def look(O):
        """(모양의 값, 조각별 값, 회전 번호). 값이 가장 작아지는 회전으로 옮겨서 재므로 전체 회전과 무관하다."""
        v = np.cos(probe @ np.einsum("nij,nj->ni", O[fp], p0).T + 2.1 * side)
        s = np.zeros((N, len(rots)))
        np.add.at(s, fp, v.T)
        s = np.sin(3.7 * s.T + 1.3 * nf)
        h = s.sum(axis=1)
        g = int(np.argmin(np.round(h, 7)))
        return float(h[g]), s[g], g

    def state(orient):
        F = copy.copy(F0)
        F.orient, F.O = list(orient), fl(orient)
        return F

    seen, loops, group = {}, {}, list(range(N))

    def root(i):
        while group[i] != i:
            i = group[i]
        return i

    def replay(path):
        """처음부터 exact 로: 모두 rigid stop 이고, 끝 모양이 처음과 같고, 다 열려 있는가."""
        F = state(F0.orient)
        for g, R in path:
            if g not in F.open_grips() or tuple(map(tuple, R)) not in {tuple(map(tuple, T.R)) for T in F.available_turns(g)}:
                return False
            F.turn(g, R)
        return set(key([tuple(matvec(F.orient[i], p)) for i, p in zip(fp, F0.f_pole0)])) == set(slot0) and len(F.open_grips()) == len(F.grips)

    def visit(F, path):
        h, v, g = look(np.array(F.O))
        b = round(h * 1e5)
        old = next((x for k in (b, b - 1, b + 1) for x in seen.get(k, []) if abs(x[0] - h) < 1e-7), None)
        if old is None:
            seen.setdefault(b, []).append((h, v, g, list(F.orient), path))
            return True
        eq = np.abs(v[:, None] - old[1][None]) < 1e-7
        if not (eq.sum(axis=1) == 1).all():
            return False
        to = eq.argmax(axis=1)                            # 조각 i 는 자리 to[i] 에서 끝난다
        O = np.einsum("nji,jk,nkl->nil", fl(old[3])[to], Rf[old[2]].T @ Rf[g], np.array(F.O))
        apart = [ij for ij in pairs if np.abs(O[ij[0]] - O[ij[1]]).max() > 1e-7]
        name = (tuple(to), tuple(np.round(O, 5).ravel() + 0.0))
        if apart and name not in loops:
            G = matmul(transpose(rots[g]), rots[old[2]])  # 지금 모양 = G · (전에 본 모양)
            k = next(i for i, R in enumerate(rots) if [list(r) for r in R] == [list(r) for r in G])
            back = [(gperm[k][u], matmul(matmul(G, transpose(R)), transpose(G))) for u, R in reversed(old[4])]
            if replay(path + back):
                loops[name] = (path + back, {kind[ij] for ij in apart})
                for s in slot:                            # 전체 회전으로 옮긴 수순까지
                    for i in range(N):
                        group[root(s[i])] = root(s[int(to[i])])
        return False

    def enough():
        return set().union(*[k for _, k in loops.values()]) == set(kind.values()) and \
            all(len({root(i) for i in range(N) if form[i] == f}) == 1 for f in split_forms)

    visit(state(F0.orient), [])
    level, count = [([], list(F0.orient))], 0
    while level:
        nxt = []
        rnd.shuffle(level)
        for path, orient in level:
            count += 1
            if count > max_expand or (loops and enough()):
                log(f"loops {len(loops)}, shapes opened {count - 1}, all kinds of pairs come apart and mix: {bool(loops) and enough()}")
                return [p for p, _ in loops.values()]
            F = state(orient)
            for g in F.open_grips():
                if path and g == path[-1][0]:
                    continue
                for T in F.available_turns(g):
                    Q = state(orient)
                    Q.turn(g, T.R)
                    if visit(Q, path + [(g, T.R)]):
                        nxt.append((path + [(g, T.R)], list(Q.orient)))
        level = nxt
    return [p for p, _ in loops.values()]


# ---------------------------------------------------------------------------
# 화면 슬라이더의 범위와 처음 값 (render.sliders)
# ---------------------------------------------------------------------------

def _caps(cons):
    """화면용 조건 [w0..w3, e, 색 경계?, facet 아님?] 중 실제 facet → [(단위 법선, 각 β, 틈의 비율)]: v·x <= cos β.
    조각 틈 ε 을 주면 v·x <= cos(β + ε), 색 경계는 그 절반만 옮긴다."""
    out = []
    for *v, e, color, extra in cons:
        if not extra:
            l = math.hypot(*v)
            out.append(([t / l for t in v], math.acos(max(-1.0, min(1.0, e / l))), 0.5 if color else 1.0))
    return out


def _region(conds):
    """S^3 에서 조건 {v·x <= cos β} 를 모두 만족하는 영역이 비지 않는가.
    화면용 값이라 float 를 가까운 분수로 바꿔 조각 모델 (Piece.split, has_sticker) 을 그대로 쓴다."""
    def frac(t):
        return Fraction(round(t * 10**8), 10**8)
    q = Piece(4, [(axis(4, i, s), 1) for i in range(4) for s in (1, -1)])
    for v, beta in conds:
        if beta >= math.pi:
            return False
        v, c = [frac(t) for t in v], frac(math.cos(beta))
        s = Piece.side(q, v, c)
        if s > 0:
            return False
        if s == 0:
            q = q.split(v, c)[0]
    return has_sticker(q)


def _bisect(ok, lo, hi):
    """ok(lo) 쪽이 참, hi 쪽이 거짓인 단조로운 조건의 경계 [라디안]."""
    while abs(hi - lo) > 1e-4:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    return lo


def _sticker_gap(cons):
    """스티커 하나가 사라지는 조각 틈 [도] (색 틈은 그 절반): 영역이 비지 않는 가장 큰 ε."""
    N = _caps(cons)
    return math.degrees(_bisect(lambda eps: _region([(v, b + w * eps) for v, b, w in N]), 0.0, math.pi / 2))


def gap_limit(stickers):
    """조각 틈 g 와 색 틈 g/2 를 같이 줄 때 첫 스티커가 사라지는 g [도]. 화면의 틈 슬라이더 범위 (gap_slider) 가 이 값에 비례한다.
    회전으로 겹치는 스티커는 경계 법선의 Gram 이 같으므로 한 번만 계산한다."""
    kinds = {}
    for st in stickers:
        cons = [(v, round(b, 5), w) for v, b, w in _caps(st["cons"])]
        key = tuple(sorted((w, b, tuple(sorted(round(dot(v, u), 5) + 0.0 for u, _, _ in cons))) for v, b, w in cons))
        kinds.setdefault(key, st["cons"])
    return min(map(_sticker_gap, kinds.values())), len(kinds)


def gap_slider(gap):
    """조각 틈 슬라이더 {끝, 간격, 처음 값} [도]. 끝 = 한계의 4/7, 처음 값 = 그 절반: 16-cell (한계 5.26°) 에서 사용자가 정한 3° / 1.5° 가 나오는 비율."""
    want = gap * 4 / 7
    k = -math.floor(math.log10(want / 15) + 1e-9)
    n = max(2, round(want * 10**k))
    return {"max": round(n / 10**k, 6), "step": round(10.0**-k, 6), "start": round((n + 1) // 2 / 10**k, 6)}


HIDE_MIN = 10


def hide_start(stickers, grips, rots, gap):
    """처음 숨김 각도 [도]. 맞춘 상태에서 cell 하나를 원점에 두면 정반대 쪽 cell 이 무한점 둘레에서 그림을 덮으므로 치운다.
    HIDE_MIN (사용자가 정한 10°) 으로 뒤 cell 의 스티커가 반 이상 숨으면 그대로, 아니면 모두 숨는 가장 작은 각도 (1° 단위로 올림).
    스티커는 무한점에서 가장 가까운 점까지의 각이 숨김 각도보다 작으면 숨는다 (틈은 처음 값 gap). rotation 으로 겹치는 cell 은 하나만 본다."""
    out, seen = HIDE_MIN, set()
    index = {tuple(t / c for t in m): i for i, (m, c) in enumerate(grips)}      # 길이가 달라도 되게 pole 로 비교
    for g, (m, c) in enumerate(grips):
        if g in seen:
            continue
        for R in rots:
            seen.add(index[tuple(matvec(R, [t / c for t in m]))])
        l = math.hypot(*map(float, m))
        away = [float(t) / l for t in m]              # 무한점 = -away
        level = [-dot(away, [float(t) for t in u]) / float(c) for u, c in grips]
        back = level.index(max(level))
        at = []
        for st in stickers:
            if st["color"] == back:
                N = [(v, b + w * math.radians(gap)) for v, b, w in _caps(st["cons"])]
                # 무한점에서 t 안 = {away·x <= -cos t}
                at.append(math.degrees(_bisect(lambda t: _region(N + [(away, math.pi - t)]), math.pi, 0.0)))
        if 2 * sum(t < HIDE_MIN for t in at) < len(at):
            out = max(out, math.ceil(max(at) + 0.01))
    return out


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
    grips, r2, names, colors, K, splits = read_spec(spec)
    r = math.sqrt(r2)
    P = sphere_puzzle(4, grips, r2)
    step(f"pieces {len(P.pieces)}")
    rots = rotations(grips)
    step(f"rotations {len(rots)}")
    extra, parent = split_pieces(P, splits, rots) if splits else ([[]] * len(P.pieces), None)
    if splits:
        step(f"pieces after the splits {len(P.pieces)}")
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
            cons = sticker_cons(q, list(grips) + extra[i], walls[g], r2)
            stickers.append({"piece": i, "color": g,
                             # 화면용 [w0..w3, e, 색 경계?, facet 아님?]
                             "cons": [[float(t) for t in v] + [float(e) / r, int(e == 0), x] for v, e, x in cons],
                             "look": [plane(v, e) for v, e, x in cons if not x]})
    step(f"stickers {len(stickers)}")
    gap, kinds = gap_limit(stickers)
    step(f"gap limit {gap:.2f} deg ({kinds} kinds of stickers)")

    sliders = {"gap": gap_slider(gap)}
    sliders["hide"] = hide_start(stickers, grips, rots, sliders["gap"]["start"])
    step(f"sliders {sliders}")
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
    loops = None
    if splits:
        found = find_loops(F, parent, rots, log=step)
        R_id = {}                                         # 같은 회전 행렬은 한 번만 적는다
        seqs = [[[g, R_id.setdefault(tuple(map(tuple, R)), len(R_id))] for g, R in p] for p in found]
        loops = {"mats": [[_strs(r) for r in R] for R in R_id], "seqs": seqs, "rotations": [[_strs(r) for r in R] for R in rots]}
    if not colors:
        colors = auto_colors(len(grips), stickers)
        step("colors")
    return {"title": spec.get("title", name), "depth": str(spec.get("d", spec.get("c"))) if "d2" not in spec else f"√({spec['d2']})",
            "fast": F.to_data(), "symmetry": {"mats": mats, "plain": plain}, "blocking": blocking,
            **({"loops": loops} if loops and loops["seqs"] else {}),
            "render": {"stickers": stickers, "planes": planes, "pieces": len(P.pieces), "sliders": sliders,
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
