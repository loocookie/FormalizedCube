"""
n차원 twisty puzzle의 exact 모델.

- 좌표는 exact number로 다룬다: int, fractions.Fraction, 또는 sympy expression
  (예: sympy.sqrt(2)/3). float는 쓰지 않는다 — jumbling은 "정확히 맞는가"의
  문제라서 반올림 오차가 있으면 판정이 깨진다.
- 조각(Piece)은 convex polytope: half-space들의 intersection으로 정의한다.
- 회전(turn)은 grip 영역 {x : m·x >= c} 안의 조각들을 rotation matrix R로 돌리는 것.
  R은 원점을 지나는 rotation이고, m을 고정해야 한다 (R m = m).
"""

from collections import namedtuple
from fractions import Fraction
from itertools import combinations
from math import lcm


# ---------------------------------------------------------------------------
# exact arithmetic helpers
# ---------------------------------------------------------------------------

def sign(x):
    """x의 부호를 exact하게 판정한다 (-1, 0, 1)."""
    if isinstance(x, (int, Fraction)):
        return (x > 0) - (x < 0)
    if hasattr(x, "sgn"):         # field.Num
        return x.sgn()
    import sympy
    if x.is_Rational:
        return 1 if x > 0 else (-1 if x < 0 else 0)
    if not x.free_symbols:
        # 빠른 경로: 60자리 수치값이 0에서 확실히 떨어져 있으면 그 부호를 그대로 쓴다.
        # 0에 아주 가까울 때만 아래의 exact 판정으로 넘어간다.
        v = sympy.N(x, 60)
        if abs(v) > sympy.Float("1e-40", 60):
            return 1 if v > 0 else -1
    x = sympy.simplify(sympy.expand(x))
    if x == 0:
        return 0
    if x.is_positive:
        return 1
    if x.is_negative:
        return -1
    if x.equals(0):
        return 0
    if not x.free_symbols:
        # 상수인데 sympy가 부호를 못 정한 경우: 고정밀 수치로 판정
        return 1 if sympy.N(x, 60) > 0 else -1
    raise ValueError(f"부호를 정할 수 없음 (free symbol 포함): {x}")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def matvec(R, v):
    return [dot(row, v) for row in R]


def vec_eq(a, b):
    return all(sign(x - y) == 0 for x, y in zip(a, b))


def solve(A, b):
    """정사각 linear system A x = b를 exact Gaussian elimination으로 푼다.
    singular이면 None."""
    n = len(A)
    M = [list(row) + [bi] for row, bi in zip(A, b)]
    for col in range(n):
        piv = next((r for r in range(col, n) if sign(M[r][col]) != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        if isinstance(p, int):
            p = Fraction(p)  # int / int가 float가 되는 걸 막기
        M[col] = [x / p for x in M[col]]
        for r in range(n):
            if r != col and sign(M[r][col]) != 0:
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return [M[r][n] for r in range(n)]


def identity(dim):
    return [[1 if i == j else 0 for j in range(dim)] for i in range(dim)]


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]


def transpose(A):
    """rotation matrix의 inverse = transpose."""
    return [list(col) for col in zip(*A)]


def mat_eq(A, B):
    return all(vec_eq(a, b) for a, b in zip(A, B))


def _int_scaled(xs):
    """rational 리스트 xs -> (L, ints)  (xs = ints / L). sympy가 섞이면 None."""
    if not all(isinstance(x, (int, Fraction)) for x in xs):
        return None
    L = lcm(*[x.denominator if isinstance(x, Fraction) else 1 for x in xs])
    return L, [x.numerator * (L // x.denominator) if isinstance(x, Fraction) else x * L for x in xs]


_SCALE_CACHE = {}


def _int_scaled_cached(key):
    """같은 초평면을 여러 조각에 대해 판정할 때 정수화를 한 번만 하도록 캐시."""
    try:
        r = _SCALE_CACHE.get(key)
    except TypeError:           # hash가 안 되는 값 (드묾)
        return _int_scaled(list(key))
    if r is None:
        if len(_SCALE_CACHE) > 100000:
            _SCALE_CACHE.clear()
        r = _SCALE_CACHE[key] = _int_scaled(list(key))
    return r


def _exact_div(a, b):
    """int / int가 float가 되는 걸 막는 나눗셈."""
    if isinstance(a, int) and isinstance(b, int):
        return Fraction(a, b)
    return a / b


def det(A):
    """exact determinant (Gaussian elimination)."""
    n = len(A)
    M = [list(r) for r in A]
    d = 1
    for col in range(n):
        piv = next((r for r in range(col, n) if sign(M[r][col]) != 0), None)
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            d = -d
        p = M[col][col]
        d = d * p
        for r in range(col + 1, n):
            if sign(M[r][col]) != 0:
                f = _exact_div(M[r][col], p)
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return d


def rank(vecs):
    """vector 리스트의 rank (exact)."""
    M = [list(v) for v in vecs]
    r = 0
    ncol = len(M[0]) if M else 0
    for col in range(ncol):
        piv = next((i for i in range(r, len(M)) if sign(M[i][col]) != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(r + 1, len(M)):
            if sign(M[i][col]) != 0:
                f = _exact_div(M[i][col], M[r][col])
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r


def cross(vecs):
    """D차원에서 vector D-1개의 generalized cross product w.
    w_i = det(vecs..., e_i)로 정의하면 det(vecs..., w) = |w|^2 >= 0 이고 w는 vecs 모두에 수직.
    성분이 vecs 성분의 polynomial이라 sqrt가 생기지 않는다 (rational이면 rational)."""
    D = len(vecs[0])
    return [det([list(v) for v in vecs] + [axis(D, i)]) for i in range(D)]


def inverse(B):
    """exact inverse. singular이면 None."""
    n = len(B)
    cols = []
    for j in range(n):
        x = solve(B, axis(n, j))
        if x is None:
            return None
        cols.append(x)
    return transpose(cols)


def gram(vecs):
    return [[dot(a, b) for b in vecs] for a in vecs]


def _product_distinct(lists):
    """lists[i]는 (key, value) 리스트. 서로 다른 key끼리만 고르는 product."""
    def rec(i, used, acc):
        if i == len(lists):
            yield list(acc)
            return
        for key, val in lists[i]:
            if key in used:
                continue
            acc.append((key, val))
            yield from rec(i + 1, used | {key}, acc)
            acc.pop()
    yield from rec(0, frozenset(), [])


Turn = namedtuple("Turn", "R open_grips aligned")


class _FloatChecker:
    """
    available_turns의 검사(돌린 블록의 조각이 grip 초평면을 가로지르는가)를
    numpy float로 한꺼번에 하고, 0 근처 값만 exact로 다시 확인한다.

    값 t = (R^T u)·x - c 를 float로 계산해서
      |t| > EPS  : float 부호를 그대로 믿는다 (오차가 EPS보다 훨씬 작음)
      |t| <= EPS : 그 꼭짓점만 exact 정수 연산으로 부호를 다시 구한다.
    jumbling stop에서는 꼭짓점이 초평면 위에 정확히 놓이므로(t = 0) 이 확인이 꼭 필요하다.
    결과는 순수 exact 판정과 같다. 좌표가 rational이 아니거나(sympy) numpy가 없으면 make()가 None.
    """
    EPS = 1e-9

    @classmethod
    def make(cls, moving, grips):
        try:
            import numpy as np
        except ImportError:
            return None
        if any(getattr(p, "sphere", False) for p in moving):
            return None     # 구 모델의 side는 꼭짓점 부호가 아니라 스티커 기준 (sphere.py)
        ivs = [p._int_verts() for p in moving]
        if not all(ivs) or not moving:
            return None
        gi = [_int_scaled(list(u) + [cu]) for u, cu in grips]
        if not all(gi):
            return None
        return cls(np, moving, ivs, grips)

    def __init__(self, np, moving, ivs, grips):
        self.np = np
        self.moving = moving
        self.ivs = ivs
        self.grips = grips
        blocks, starts, owner, n = [], [], [], 0
        for k, (L, X) in enumerate(ivs):
            starts.append(n)
            blocks.append(np.array(X, dtype=float) / L)
            owner.extend([k] * len(X))
            n += len(X)
        self.V = np.vstack(blocks)                   # (꼭짓점 수, D)
        self.starts = np.array(starts)
        self.owner = owner
        # 0이 아닌 t의 크기 하한을 위한 분모 상한: t = 정수 / (L * r * s)
        self.maxL = max(L for L, _ in ivs)
        self.gscale = [_int_scaled(list(u) + [cu])[0] for u, cu in grips]
        self.U = np.array([[float(t) for t in u] for u, _ in grips])
        self.C = np.array([float(cu) for _, cu in grips])

    def _exact_sign(self, vi, w_int, c_int):
        """꼭짓점 vi에서 w·x - c의 exact 부호 (w = w_int / s, c = c_int / s)."""
        k = self.owner[vi]
        L, X = self.ivs[k]
        x = X[vi - self.starts[k]]
        t = sum(a * b for a, b in zip(w_int, x)) - c_int * L
        return (t > 0) - (t < 0)

    def sides(self, R, RT, active):
        """grip마다: 가로지르는 조각이 있으면 None, 아니면 움직이는 조각들의 side 리스트."""
        np = self.np
        Rf = np.array([[float(t) for t in row] for row in R])
        r = _int_scaled([t for row in R for t in row])[0]
        W = self.U @ Rf                               # 행 g = (R^T u_g)
        T = self.V @ W.T - self.C                     # (꼭짓점 수, grip 수)
        pos = T > self.EPS
        neg = T < -self.EPS
        amb = ~(pos | neg)
        P_pos = np.maximum.reduceat(pos, self.starts, axis=0)
        P_neg = np.maximum.reduceat(neg, self.starts, axis=0)
        out = []
        for g, (u, cu) in enumerate(self.grips):
            if not active[g]:
                out.append(None)
                continue
            if (P_pos[:, g] & P_neg[:, g]).any():     # float로 확실히 가로지름
                out.append(None)
                continue
            pp = P_pos[:, g].copy()
            pn = P_neg[:, g].copy()
            amb_rows = np.nonzero(amb[:, g])[0]
            # t = (정수) / (L * r * s_g) 꼴이라 0이 아니면 |t| >= 1/(maxL * r * s_g).
            # 그 하한이 EPS보다 충분히 크면 |t| <= EPS인 값은 exact로도 0이므로 다시 볼 필요가 없다.
            # (R^T u의 분모는 r * s_g를 나누고, 꼭짓점 분모는 L을 나눈다.)
            if self.maxL * r * self.gscale[g] * self.EPS * 4 < 1:
                amb_rows = ()
            if len(amb_rows):
                w_int = None
                for vi in amb_rows:
                    k = self.owner[vi]
                    if w_int is None:
                        _, sc = _int_scaled(matvec(RT, u) + [cu])
                        w_int, c_int = sc[:-1], sc[-1]
                    sg = self._exact_sign(int(vi), w_int, c_int)
                    if sg > 0:
                        pp[k] = True
                    elif sg < 0:
                        pn[k] = True
                if (pp & pn).any():
                    out.append(None)
                    continue
            out.append([1 if not pn[k] else -1 for k in range(len(self.moving))])
        return out


def canon(x):
    """hash용 canonical form. int/Fraction은 그대로 exact.
    sympy expression은 radsimp(simplify)한 뒤 문자열로 — algebraic number에 대해
    실용적으로는 충분하지만 완전한 canonical form이 보장되지는 않으므로,
    확실히 해야 할 때는 Puzzle.same_state(exact 비교)를 쓴다."""
    if isinstance(x, (int, Fraction)):
        return Fraction(x)
    if hasattr(x, "sgn"):
        return x
    import sympy
    y = sympy.radsimp(sympy.simplify(x))
    if y.is_Rational:
        return Fraction(int(y.p), int(y.q))
    return str(y)


def axis(dim, i, s=1):
    """i번째 standard basis vector (부호 s)."""
    return [s if k == i else 0 for k in range(dim)]


def plane_rotation(dim, u, w, c, s):
    """orthonormal vector u, w가 span하는 plane에서의 simple rotation.
    u -> c u + s w,  w -> c w - s u,  plane의 orthogonal complement는 고정.
    (c, s) = (cos t, sin t)이고 c^2 + s^2 = 1이어야 한다.
    예: (c, s) = (Fraction(3, 5), Fraction(4, 5))는 grid가 아닌 각도의 rational rotation."""
    if sign(c * c + s * s - 1) != 0:
        raise ValueError("c^2 + s^2 != 1")
    R = identity(dim)
    for i in range(dim):
        for j in range(dim):
            R[i][j] += (c - 1) * (u[i] * u[j] + w[i] * w[j]) + s * (w[i] * u[j] - u[i] * w[j])
    return R


# ---------------------------------------------------------------------------
# Piece / Puzzle
# ---------------------------------------------------------------------------

class Piece:
    def __init__(self, dim, cut, vertices=None, label=None, orient=None, inc=None):
        """
        cut = [(v1, d1), (v2, d2), ...]
        조각 = { x : v_i · x <= d_i  (모든 i) }  (bounded convex polytope)
        v_i는 컷 평면의 unit normal vector(바깥 방향), d_i는 컷 초평면이 원점에서 떨어진 거리.
        vertices를 안 주면 cut에서 계산한다.
        label: 조각 식별용 (예: 원래 위치). 퍼즐 안에서 서로 달라야 한다.
        orient: 지금까지 이 조각에 적용된 rotation의 누적 (처음엔 identity).
                모든 회전이 원점을 지나므로, 현재 조각 = orient · (처음 조각).
                즉 조각의 위치와 방향(스티커 포함)은 orient 하나로 완전히 정해진다.
                모양이 같은 조각이 같은 자리에 다른 방향으로 있는 경우도 이걸로 구별된다.
        inc: 꼭짓점별 incidence — inc[k] = 꼭짓점 k가 등호로 놓이는 cut의 index 집합.
             split()이 모서리를 찾는 데 쓴다. 안 주면 계산한다.
        """
        self.dim = dim
        self.cut = [(list(v), d) for v, d in cut]
        self.label = label
        self.vertices = vertices if vertices is not None else self._compute_vertices()
        self.orient = orient if orient is not None else identity(dim)
        self._iv = None   # 정수화한 꼭짓점 캐시 (side의 빠른 경로)
        # core: 판정(열림, stop)에 참여하지 않는 내부 조각. grip과 함께 돌아가지만 아무것도 막지 않는다.
        # 실물 퍼즐의 내부 구조에 해당하고, 겉면 계산에서 공간을 채우는 용도로만 남긴다.
        self.core = False
        self.inc = inc if inc is not None else [
            frozenset(i for i, (v, d) in enumerate(self.cut) if sign(dot(v, x) - d) == 0)
            for x in self.vertices]

    def copy(self):
        # 숫자들은 immutable이므로 리스트 구조만 복사하면 된다.
        return Piece(self.dim,
                     [(list(v), d) for v, d in self.cut],
                     vertices=[list(x) for x in self.vertices],
                     label=self.label,
                     orient=[list(r) for r in self.orient],
                     inc=list(self.inc))._with_iv(self._iv, self.core)

    def _with_iv(self, iv, core=False):
        self._iv = iv
        self.core = core
        return self

    def _compute_vertices(self):
        """dim개의 cut 초평면의 교점 중 나머지 부등식을 다 만족하는 점들.
        반공간 개수 k에 대해 C(k, dim)번 linear system을 푸므로 처음 한 번만 쓴다.
        이후 자르기는 split()이 incremental하게 처리한다."""
        verts = []
        for idx in combinations(range(len(self.cut)), self.dim):
            x = solve([self.cut[i][0] for i in idx], [self.cut[i][1] for i in idx])
            if x is None:
                continue
            if all(sign(dot(v, x) - d) <= 0 for v, d in self.cut):
                if not any(vec_eq(x, y) for y in verts):
                    verts.append(x)
        return verts

    def edges(self):
        """incidence로 모서리(이웃한 꼭짓점 쌍)를 찾는다.
        u, v가 모서리 <=> 공통 facet F = inc[u] ∩ inc[v]가 dim-1개 이상이고,
        F를 전부 포함하는 다른 꼭짓점이 없다 (combinatorial adjacency test)."""
        V, inc = self.vertices, self.inc
        out = []
        for a in range(len(V)):
            for b in range(a + 1, len(V)):
                F = inc[a] & inc[b]
                if len(F) < self.dim - 1:
                    continue
                if any(F <= inc[w] for w in range(len(V)) if w != a and w != b):
                    continue
                out.append((a, b))
        return out

    def split(self, m, c):
        """초평면 m·x = c가 조각을 가를 때, 두 조각 (m·x <= c 쪽, m·x >= c 쪽)을 돌려준다.
        꼭짓점을 처음부터 다시 계산하지 않고, 기존 꼭짓점 + 가로지르는 모서리의 교점만 쓴다."""
        k = len(self.cut)                       # 새 facet의 index (양쪽 조각에서 같은 번호)
        vals = [dot(m, x) - c for x in self.vertices]
        sg = [sign(t) for t in vals]
        lo_V, lo_I, hi_V, hi_I = [], [], [], []
        for x, I, s in zip(self.vertices, self.inc, sg):
            if s <= 0:
                lo_V.append(x)
                lo_I.append(I | {k} if s == 0 else I)
            if s >= 0:
                hi_V.append(x)
                hi_I.append(I | {k} if s == 0 else I)
        for a, b in self.edges():
            if sg[a] * sg[b] < 0:
                lam = vals[a] / (vals[a] - vals[b])
                if isinstance(lam, int):
                    lam = Fraction(lam)
                x = [p + lam * (q - p) for p, q in zip(self.vertices[a], self.vertices[b])]
                I = (self.inc[a] & self.inc[b]) | {k}
                lo_V.append(x); lo_I.append(I)
                hi_V.append(list(x)); hi_I.append(I)
        lo = Piece(self.dim, self.cut + [(list(m), c)], vertices=lo_V, inc=lo_I)
        hi = Piece(self.dim, self.cut + [([-a for a in m], -c)], vertices=hi_V, inc=hi_I)
        return lo, hi

    def extent(self, m):
        """조각 위에서 m·x의 (min, max)."""
        vals = [dot(m, x) for x in self.vertices]
        lo = hi = vals[0]
        for t in vals[1:]:
            if sign(t - lo) < 0:
                lo = t
            if sign(t - hi) > 0:
                hi = t
        return lo, hi

    def _int_verts(self):
        """꼭짓점 전체를 공통분모 L로 정수화: (L, [int tuple]). rational이 아니면 False."""
        if self._iv is None:
            r = _int_scaled([x for v in self.vertices for x in v])
            if r is None:
                self._iv = False
            else:
                L, flat = r
                D = self.dim
                self._iv = (L, [tuple(flat[i:i + D]) for i in range(0, len(flat), D)])
        return self._iv

    def side(self, m, c):
        """초평면 m·x = c에 대해: +1 (m·x >= c 쪽), -1 (m·x <= c 쪽), 0 (초평면이 조각을 가름)."""
        iv = self._int_verts()
        mc = _int_scaled_cached(tuple(m) + (c,)) if iv else None
        if mc is not None:
            # 빠른 경로: 모두 rational이면 정수 내적으로 같은 판정을 한다 (exact).
            L, V = iv
            _, w = mc
            wv, wc = w[:-1], w[-1] * L
            pos = neg = False
            for x in V:
                t = sum(a * b for a, b in zip(wv, x)) - wc
                if t > 0:
                    pos = True
                elif t < 0:
                    neg = True
                if pos and neg:
                    return 0
            return -1 if not pos else 1
        lo, hi = self.extent(m)
        if sign(lo - c) >= 0:
            return 1
        if sign(hi - c) <= 0:
            return -1
        return 0

    def is_turnable(self, m, c):
        """
        grip 영역 {m·x >= c}의 회전을 이 조각이 막지 않는지.
        막는다 <=> 초평면 m·x = c가 조각의 interior를 지나간다.
        """
        return self.side(m, c) != 0

    def turn(self, R):
        """
        조각을 rotation R로 돌린다. cut의 normal vector와 vertex를 모두 회전.
        (R이 원점을 지나는 rotation이므로 거리 d는 그대로.)
        """
        self.cut = [(matvec(R, v), d) for v, d in self.cut]
        self.vertices = [matvec(R, x) for x in self.vertices]
        self.orient = matmul(R, self.orient)
        self._iv = None


class Puzzle:
    def __init__(self, pieces, grips):
        """
        pieces: Piece 리스트
        grips: 설계상 허용되는 grip 리스트 [(m, c), ...]. grip (m, c)는 영역 {x : m·x >= c}.
               공간에 고정되어 있고, 조각이 움직여도 바뀌지 않는다 (3D 퍼즐의 코어가 정하는 축에 해당).
               jumbling 도중 우연히 생기는 다른 방향의 분리 초평면은 grip으로 인정하지 않는다.
        """
        self.pieces = pieces
        self.dim = pieces[0].dim
        self.grips = [(list(m), c) for m, c in grips]

    # --- state ------------------------------------------------------------
    # 코어가 고정이고 퍼즐 전체 회전은 움직임이 아니므로, state는 고정된 좌표계에서
    # "각 조각(label)의 orient"로 완전히 정해진다. 전체 회전으로 quotient하지 않는다.

    def copy(self):
        return Puzzle([p.copy() for p in self.pieces], self.grips)

    def turned(self, m, c, R):
        """원본은 그대로 두고, 회전한 새 퍼즐을 돌려준다 (탐색에서 분기할 때)."""
        Q = self.copy()
        Q.turn(m, c, R)
        return Q

    def key(self):
        """hash 가능한 state key: label 순으로 정렬한 (label, orient) 튜플.
        Fraction만 쓰는 state에서는 exact. sympy가 섞이면 canon()의 한계를 따른다."""
        return tuple(sorted(
            (p.label, tuple(canon(x) for row in p.orient for x in row))
            for p in self.pieces))

    def same_state(self, other):
        """exact 비교 (sympy에서도 확실함, 대신 느림)."""
        a = {p.label: p for p in self.pieces}
        b = {p.label: p for p in other.pieces}
        return a.keys() == b.keys() and all(mat_eq(a[k].orient, b[k].orient) for k in a)

    def is_solved(self):
        """모든 조각의 orient가 identity (스티커까지 원래대로)."""
        I = identity(self.dim)
        return all(mat_eq(p.orient, I) for p in self.pieces)

    def is_grip(self, m, c):
        return any(vec_eq(m, g) and sign(c - d) == 0 for g, d in self.grips)

    def blockers(self):
        """판정에 참여하는 조각 (core가 아닌 것)."""
        return [p for p in self.pieces if not p.core]

    def grip_pieces(self, m, c):
        """grip을 돌릴 때 같이 도는 조각. core 조각은 막지 않으므로 초평면에 걸쳐 있을 수 있는데,
        그때는 꼭짓점 평균이 grip 쪽이면 같이 돌린다 (겉면 계산용 채움이라 판정에는 영향 없음)."""
        out = []
        for p in self.pieces:
            sd = p.side(m, c)
            if sd == 1 or (sd == 0 and p.core and
                           sign(sum(dot(m, x) for x in p.vertices) - c * len(p.vertices)) > 0):
                out.append(p)
        return out

    def is_open(self, m, c):
        """grip (m, c)가 지금 열려 있는지: 허용 grip이고, core가 아닌 어떤 조각도 초평면 m·x = c에 걸치지 않음."""
        return self.is_grip(m, c) and all(p.is_turnable(m, c) for p in self.pieces if not p.core)

    def can_turn(self, m, c, R):
        """grip (m, c)를 R로 돌릴 수 있는지: grip이 열려 있고 R m = m."""
        return vec_eq(matvec(R, m), m) and self.is_open(m, c)

    def turn(self, m, c, R):
        if not self.is_grip(m, c):
            raise ValueError("허용된 grip이 아님")
        if not vec_eq(matvec(R, m), m):
            raise ValueError("R이 grip normal m을 고정하지 않음")
        if not self.is_open(m, c):
            raise ValueError("이 grip은 막혀 있음")
        for p in self.grip_pieces(m, c):
            p.turn(R)

    def open_grips(self):
        """지금 열려 있는 grip 리스트."""
        return [(m, c) for m, c in self.grips if self.is_open(m, c)]

    def hyperplanes(self):
        """조각들의 cut에 나타나는 모든 초평면 (m, c). (m, c)와 (-m, -c)는 하나로 취급,
        m의 첫 nonzero 성분이 양수가 되게 정규화."""
        out = []
        seen = set()   # rational이면 exact 값 그대로 hash해서 O(1)로 중복 확인
        for p in self.pieces:
            for v, d in p.cut:
                k = next(i for i, t in enumerate(v) if sign(t) != 0)
                if sign(v[k]) < 0:
                    v, d = [-t for t in v], -d
                key = tuple(v) + (d,)
                if all(isinstance(t, (int, Fraction)) for t in key):
                    key = tuple(Fraction(t) for t in key)
                    if key in seen:
                        continue
                    seen.add(key)
                elif any(vec_eq(v, w) and sign(d - e) == 0 for w, e in out):
                    continue
                out.append((v, d))
        return out

    def open_hyperplanes(self):
        """(진단용) grip 여부와 상관없이, 어떤 조각도 가르지 않고 양쪽에 조각이 다 있는 초평면.
        open_grips()와 비교하면 jumbling 중 '우연히 생긴' 분리 초평면을 볼 수 있다.
        (퍼즐 바깥 경계면은 한쪽이 비어 있으니 제외된다.)"""
        res = []
        for m, c in self.hyperplanes():
            sides = [p.side(m, c) for p in self.pieces]
            if 0 not in sides and 1 in sides and -1 in sides:
                res.append((m, c))
        return res

    # --- 가능한 움직임 -------------------------------------------------------

    def turn_sources(self, m, c):
        """
        available_turns의 후보 고르기 재료 (시뮬레이터의 pole view도 이걸 쓴다).
        반환: (moving, fixed, src, tgt)
          moving : grip 영역의 조각들 (같이 돌아감)
          fixed  : 나머지 조각들
          src    : 돌리기 전 블록을 가로지르되 어떤 조각도 가르지 않는 초평면 (v, d).
                   돌린 뒤 grip과 겹쳐서 그 grip을 열 수 있는 건 이것뿐이다.
          tgt    : m과 평행하지 않고, 고정된 조각이 가르지 않는 grip (u, c_u).
        """
        moving = [p for p in self.grip_pieces(m, c) if not p.core]
        fixed = [p for p in self.pieces if not p.core and p.side(m, c) != 1]
        src = []
        for v, d in Puzzle(moving, []).hyperplanes():
            if sign(d) == 0 or rank([m, v]) < 2:
                continue
            sides = [p.side(v, d) for p in moving]
            if 0 not in sides and 1 in sides and -1 in sides:
                src.append((v, d))
        tgt = [(u, cu) for u, cu in self.grips
               if sign(cu) != 0 and rank([m, u]) == 2
               and all(p.side(u, cu) != 0 for p in fixed)]
        return moving, fixed, src, tgt

    def available_turns(self, m, c):
        """
        grip (m, c)에서 지금 할 수 있는 rigid stop 움직임을 모두 찾는다 (identity 제외).
        반환: Turn(R, open_grips, aligned) 리스트.
          R          : m을 고정하는 rotation (exact)
          open_grips : 돌린 뒤 열린 grip 전체
          aligned    : 그중 '맞물려서' 열린 grip — 초평면이 움직인 블록을 가로지르는데도
                       열려 있는 것. R을 조금만 바꿔도 다시 막힌다.

        왜 이걸로 충분한가:
        움직이는 블록 M(= grip 영역의 조각들, 합집합이 convex)을 R로 돌린 뒤 grip u가
        열려 있고 M의 조각이 u 초평면 양쪽에 다 있으면, 양쪽 조각 사이의 경계 facet이
        u 초평면 위에 놓인다. 그 facet은 돌리기 전 M을 가르던 초평면 (v, d)에서 왔으므로
        R v = λ u,  d = λ c_u  (λ = d / c_u, rational) 가 성립한다.
        rigid stop은 aligned grip들의 공통 stabilizer가 Stab(m) 안에서 trivial인 위치,
        즉 rank(m, aligned...) >= D-1 이므로 aligned grip D-2개로 R이 정해진다.
        그래서 (v, u) 짝 D-2개를 고르고 R을 만들어 본 뒤, 실제로 rigid인지 확인하면
        모든 rigid stop을 빠짐없이 찾는다.

        R 구성: A = (m, v_1..v_{D-2}), A' = (m, λ_1 u_1, ..)의 Gram matrix가 같으면
        B = [A | cross(A)], B' = [A' | cross(A')]로 R = B' B^{-1}.
        cross는 polynomial이라 sqrt가 없고, det B = |cross|^2 > 0이라 det R = +1.

        모델 밖(찾지 않음): 블록 전체가 u 초평면 한쪽에 있으면서 꼭짓점 접촉만으로
        특정 각도에서만 열리는 경우. cut 일치로 정의한 rigid stop이 아니다.
        """
        D = self.dim
        if D < 3 or not self.is_open(m, c):
            return []
        k = D - 2
        moving, fixed, src, tgt = self.turn_sources(m, c)

        # 짝 하나씩의 조건: m·v = λ m·u,  |v|^2 = λ^2 |u|^2
        pairs = [[] for _ in src]
        for i, (v, d) in enumerate(src):
            for j, (u, cu) in enumerate(tgt):
                lam = _exact_div(d, cu)
                if sign(dot(m, v) - lam * dot(m, u)) == 0 and \
                        sign(dot(v, v) - lam * lam * dot(u, u)) == 0:
                    pairs[i].append((j, [lam * t for t in u]))

        # R이 만족하는 (source i -> target j) 짝 조합을 모두 covered에 넣는다.
        # 짝 D-2개가 R을 유일하게 정하므로, covered에 있는 조합은 이미 찾은 R(또는 identity)이다.
        covered = set()

        def cover(S):
            match = []
            for i, (v, _) in enumerate(src):
                Sv = matvec(S, v)
                match.extend((i, j) for j, w in pairs[i] if vec_eq(Sv, w))
            for combo in combinations(match, k):
                if len({i for i, _ in combo}) == k and len({j for _, j in combo}) == k:
                    covered.add(tuple(sorted(combo)))

        cover(identity(D))
        cands = []
        for I in combinations(range(len(src)), k):
            A = [m] + [src[i][0] for i in I]
            if rank(A) < k + 1:
                continue
            GA = gram(A)
            BA = transpose(A + [cross(A)])
            BAinv = None
            for choice in _product_distinct([pairs[i] for i in I]):
                if tuple((i, j) for i, (j, _) in zip(I, choice)) in covered:
                    continue
                ws = [w for _, w in choice]
                A2 = [m] + ws
                if not all(sign(x - y) == 0 for r1, r2 in zip(GA, gram(A2)) for x, y in zip(r1, r2)):
                    continue
                if BAinv is None:
                    BAinv = inverse(BA)
                R = matmul(transpose(A2 + [cross(A2)]), BAinv)
                cands.append(R)
                cover(R)

        checker = _FloatChecker.make(moving, self.grips)
        out = []
        fixed_side = {g: [p.side(*self.grips[g]) for p in fixed] for g in range(len(self.grips))}
        for R in cands:
            RT = transpose(R)
            opened, aligned = [], []
            fsides = checker.sides(R, RT, [0 not in fixed_side[g] for g in range(len(self.grips))]) \
                if checker else None
            for g, (u, cu) in enumerate(self.grips):
                if 0 in fixed_side[g]:
                    continue
                if fsides is not None:
                    ms = fsides[g]
                    if ms is None:              # 어떤 조각이 가로지름 -> 막힘
                        continue
                    opened.append((u, cu))
                    if 1 in ms and -1 in ms and rank([m, u]) == 2:
                        aligned.append((u, cu))
                    continue
                # u·(R x) = (R^T u)·x : 조각 대신 grip normal을 거꾸로 돌린다
                w = matvec(RT, u)
                ms = []
                for p in moving:
                    sd = p.side(w, cu)
                    if sd == 0:
                        break
                    ms.append(sd)
                if len(ms) < len(moving):   # 어떤 조각이 가로지름 -> 막힘
                    continue
                opened.append((u, cu))
                if 1 in ms and -1 in ms and rank([m, u]) == 2:
                    aligned.append((u, cu))
            if rank([m] + [u for u, _ in aligned]) >= D - 1:
                out.append(Turn(R, opened, aligned))
        return out


def facet_list(p):
    """조각의 facet (D-1차원 면) 목록: [(cut index, 꼭짓점 index 리스트)].
    회전은 꼭짓점 순서와 incidence를 바꾸지 않으므로 한 번 계산해서 조각에 캐시한다."""
    if getattr(p, "_facets", None) is None:
        out = []
        for i in range(len(p.cut)):
            vi = [k for k, I in enumerate(p.inc) if i in I]
            if len(vi) >= p.dim and rank([[a - b for a, b in zip(p.vertices[k], p.vertices[vi[0]])]
                                          for k in vi[1:]]) == p.dim - 1:
                out.append((i, vi))
        p._facets = out
    return p._facets


def _restrict(cuts, pole, k):
    """초평면 pole·x = 1 위로 제한한 H-representation (좌표 k를 없앤 D-1차원 좌표 y).
    x_k = (1 - Σ_{j≠k} pole_j y_j) / pole_k 를 대입한다. 초평면과 평행한 cut은 버린다."""
    out = []
    pk = pole[k]
    for w, e in cuts:
        a = [w[j] - _exact_div(w[k] * pole[j], pk) for j in range(len(w)) if j != k]
        if all(sign(t) == 0 for t in a):
            continue
        out.append((a, e - _exact_div(w[k], pk)))
    return out


def _lift(y, pole, k):
    """D-1차원 좌표 y -> 초평면 pole·x = 1 위의 D차원 점."""
    x = list(y[:k]) + [0] + list(y[k:])
    x[k] = _exact_div(1 - sum(pole[j] * x[j] for j in range(len(x)) if j != k), pole[k])
    return x


def _subtract(Q, G):
    """convex polytope Q에서 convex polytope G = ∩{g·y <= e}를 뺀 나머지를 convex 조각들로 (exact).
    G의 부등식을 하나씩 보면서 바깥쪽 부분을 떼어 낸다."""
    out, cur = [], Q
    for g, e in G:
        sd = cur.side(g, e)
        if sd == -1:          # 전부 이 반공간 안
            continue
        if sd == 1:           # 전부 바깥 (경계에만 닿음) -> G와 겹치는 부피 없음
            out.append(cur)
            return out
        lo, hi = cur.split(g, e)
        out.append(hi)
        cur = lo
    return out                # 마지막 cur는 G 안이라 버린다


def surface_patches(puzzle, internal):
    """
    jumbling으로 드러난 내부 면을 exact하게 계산한다.
    internal(piece, cut index): 그 facet이 원래 내부 면인지 (바깥면 = 스티커는 항상 겉면이라 따로 그린다).

    같은 초평면(pole p = v/d로 식별) 위에서, 반대쪽 조각의 facet과 꼭짓점 집합이 완전히 같으면 서로 가린다.
    짝이 없는 facet만 초평면 위 D-1차원 좌표로 옮겨서, 반대쪽의 짝 없는 facet들을 뺀다.
    반환: [(piece index, cut index, [patch 꼭짓점 (D차원, exact)], [면 = 꼭짓점 index 리스트])]
    면은 patch(D-1차원 polytope)의 (D-2)차원 면이고, 순서는 정렬하지 않는다.
    """
    D = puzzle.dim
    groups = {}
    for pi, p in enumerate(puzzle.pieces):
        for i, vi in facet_list(p):
            if not internal(p, i):
                continue
            v, d = p.cut[i]
            if sign(d) == 0:
                continue      # 원점을 지나는 cut (deep cut)은 다루지 않는다
            pole = tuple(canon(_exact_div(t, d)) for t in v)
            vkey = frozenset(tuple(canon(x) for x in p.vertices[k]) for k in vi)
            groups.setdefault(pole, []).append((pi, i, sign(d), vkey))
    out = []
    for pole, items in groups.items():
        side_keys = {1: set(), -1: set()}
        for _, _, o, vk in items:
            side_keys[o].add(vk)
        loose = [it for it in items if it[3] not in side_keys[-it[2]]]
        if not loose:
            continue
        P = list(pole)
        k = next(j for j in range(D) if P[j] != 0)
        restricted, ys, box = {}, {}, {}
        for pi, i, o, vk in loose:
            p = puzzle.pieces[pi]
            restricted[(pi, i)] = _restrict(p.cut, P, k)
            vi = dict(facet_list(p))[i]
            ys[(pi, i)] = [[x[j] for j in range(D) if j != k] for x in (p.vertices[t] for t in vi)]
            fl = [[float(t) for t in y] for y in ys[(pi, i)]]
            box[(pi, i)] = ([min(c) for c in zip(*fl)], [max(c) for c in zip(*fl)])

        def overlap(a, b):    # float bounding box 필터 (조금 넉넉하게). 판정은 아래 exact 차집합이 한다
            (lo1, hi1), (lo2, hi2) = box[a], box[b]
            return all(l1 < h2 - 1e-9 and l2 < h1 - 1e-9 for l1, h1, l2, h2 in zip(lo1, hi1, lo2, hi2))

        for pi, i, o, vk in loose:
            # 꼭짓점은 facet 꼭짓점을 그대로 쓰고 (다시 계산하지 않음), incidence만 새로 구한다
            parts = [Piece(D - 1, restricted[(pi, i)], vertices=[list(y) for y in ys[(pi, i)]])]
            for pj, j, o2, _ in loose:
                if o2 == o or not overlap((pi, i), (pj, j)):
                    continue
                G = restricted[(pj, j)]
                parts = [r for q in parts for r in _subtract(q, G)]
                if not parts:
                    break
            for q in parts:
                verts = [_lift(y, P, k) for y in q.vertices]
                faces = []
                for c in range(len(q.cut)):
                    fv = [t for t, I in enumerate(q.inc) if c in I]
                    if len(fv) >= D - 1 and rank([[a - b for a, b in zip(q.vertices[t], q.vertices[fv[0]])]
                                                  for t in fv[1:]]) == D - 2:
                        faces.append(fv)
                out.append((pi, i, verts, faces))
    return out


def hypercube_puzzle(n, dim):
    """n^dim 퍼즐. 조각은 한 변 1인 hypercube, 중심 좌표 ∈ {-(n-1)/2, ..., (n-1)/2}.
    n = 3이면 cut 초평면은 x_i = ±1/2."""
    from itertools import product
    half = Fraction(1, 2)
    centers = [Fraction(2 * k - (n - 1), 2) for k in range(n)]
    pieces = []
    for ctr in product(centers, repeat=dim):
        cut = []
        for i in range(dim):
            cut.append((axis(dim, i, 1), ctr[i] + half))    #  x_i <= ctr_i + 1/2
            cut.append((axis(dim, i, -1), -ctr[i] + half))  # -x_i <= -ctr_i + 1/2
        pieces.append(Piece(dim, cut, label=tuple(ctr)))
    # 허용 grip: 각 cell, 즉 {x_i >= (n-2)/2}와 {-x_i >= (n-2)/2}
    # (n = 3이면 x_i >= 1/2, x_i <= -1/2)
    c0 = Fraction(n - 2, 2)
    grips = []
    for i in range(dim):
        grips.append((axis(dim, i, 1), c0))
        grips.append((axis(dim, i, -1), c0))
    return Puzzle(pieces, grips)


def cut_polytope(dim, outer, planes, grips):
    """
    outer: 퍼즐 전체 모양 (half-space 리스트, Piece의 cut 형식)
    planes: 절단 초평면 리스트 [(m, c)] — 초평면 m·x = c (m은 unit일 필요 없음, rational 권장)
    grips: 허용 grip 리스트 [(m, c)] — 영역 {m·x >= c}
    outer를 planes로 차례로 잘라서 조각들을 만든다 (초평면 arrangement의 cell들).
    label은 조각 꼭짓점들의 평균(무게중심 근사)."""
    pieces = [Piece(dim, outer)]
    for m, c in planes:
        new = []
        for p in pieces:
            if p.side(m, c) != 0:
                new.append(p)
            else:
                new.extend(p.split(m, c))
        pieces = new
    for p in pieces:
        k = len(p.vertices)
        p.label = tuple(sum(x[i] for x in p.vertices) / k for i in range(dim))
    return Puzzle(pieces, grips)


def helicopter_cube():
    """한 변이 2인 정육면체 [-1,1]^3의 모서리 회전 퍼즐.
    모서리 방향 m = (±1, ±1, 0) 등 12개 (unit이 아닌 rational 표현), 컷 평면 m·x = 1
    (unit normal로 쓰면 거리 1/√2). grip = {m·x >= 1}."""
    dim = 3
    outer = []
    for i in range(dim):
        outer.append((axis(dim, i, 1), 1))
        outer.append((axis(dim, i, -1), 1))
    planes = []
    for i, j in combinations(range(dim), 2):
        for si in (1, -1):
            for sj in (1, -1):
                m = [0] * dim
                m[i], m[j] = si, sj
                planes.append((m, 1))
    return cut_polytope(dim, outer, planes, planes)


# ---------------------------------------------------------------------------
# demo: 3^4에서 continuum jumbling 예시 재현
# ---------------------------------------------------------------------------

def _fmt(grips):
    """grip (±e_i, c) -> '+x_i' / '-x_i'"""
    out = []
    for m, c in grips:
        i = next(k for k, t in enumerate(m) if t != 0)
        out.append(("+" if m[i] > 0 else "-") + "x%d" % (i + 1))
    return sorted(out)


if __name__ == "__main__":
    dim = 4
    P = hypercube_puzzle(3, dim)
    e = [axis(dim, i) for i in range(dim)]
    h = Fraction(1, 2)
    print("solved:", _fmt(P.open_grips()))

    # +x4 cell을 x2x3 plane에서 grid가 아닌 각도로 회전 (cos=3/5, sin=4/5)
    R1 = plane_rotation(dim, e[1], e[2], Fraction(3, 5), Fraction(4, 5))
    P.turn(e[3], h, R1)
    print("+x4 cell을 x2x3 plane에서 회전 후:", _fmt(P.open_grips()))

    # 열려 있는 +x1 cell을 x3x4 plane에서 90도 회전
    R2 = plane_rotation(dim, e[2], e[3], 0, 1)
    P.turn(e[0], h, R2)
    print("+x1 cell을 x3x4 plane에서 90도 회전 후:", _fmt(P.open_grips()))

    # --- state 기능 확인 ---
    S = hypercube_puzzle(3, dim)
    A = S.turned(e[3], h, R1)                          # S는 그대로
    print("turned()가 원본을 안 바꿈:", S.is_solved())
    B = A.turned(e[3], h, transpose(R1))               # 되돌리기
    print("R1 후 R1^T로 solved 복귀:", B.is_solved(), B.key() == S.key())

    # 같은 cell을 x1x2 plane에서 180도 = 두 번의 90도
    R90 = plane_rotation(dim, e[0], e[1], 0, 1)
    R180 = plane_rotation(dim, e[0], e[1], -1, 0)
    C1 = S.turned(e[3], h, R90).turned(e[3], h, R90)
    C2 = S.turned(e[3], h, R180)
    print("90+90 = 180:", C1.same_state(C2), C1.key() == C2.key())

    # 1-color 중심 조각은 자리는 그대로지만 방향이 바뀜 -> solved가 아님
    print("+x4를 90도 돌린 뒤 solved?", S.turned(e[3], h, R90).is_solved())
