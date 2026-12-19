"""
1-parameter symbolic 분석.

회전 각도 하나를 symbol로 두고, "어떤 각도에서 어떤 grip이 열리는가"를 exact하게 구한다.

- 각도 θ 대신 t = tan(θ/2)를 쓴다:  cos θ = (1 - t²)/(1 + t²),  sin θ = 2t/(1 + t²).
  그러면 모든 좌표가 t의 rational function (field QQ(t)의 element)이 되고,
  "조각이 grip 초평면에 걸치는가"는 polynomial들의 부호 문제가 된다.
- t ∈ ℝ는 θ ∈ (-180°, 180°)를 덮는다. θ = 180° (t = ∞)는 빠지므로 필요하면 cube.py로 따로 확인.
- t축을 critical point(관련 polynomial들의 real root)로 잘라 cell(점 / 열린 구간)로 나누면,
  각 cell 안에서는 모든 판정이 일정하다 (1차원 cylindrical decomposition).
  구간은 그 안의 rational sample 하나로, 점은 exact하게 판정한다.
- 움직임을 하나씩 적용하면서, 그 움직임이 합법인 cell에서만 branch를 이어 간다.
  (grip에 어떤 조각이 속하는지도 cell마다 다를 수 있어서, branch마다 state를 따로 들고 간다.)

현재는 symbolic 각도가 하나(t)인 경우만 다룬다. 다른 움직임들은 rational 각도(grid 회전 등)여야 한다.
"""

import sympy
from sympy import QQ
from fractions import Fraction

from cube import identity

K, T = sympy.field("t", QQ)      # QQ(t)
R_ring = K.ring                  # QQ[t]
t_sym = sympy.Symbol("t")


# ---------------------------------------------------------------------------
# 숫자 변환 / 평가
# ---------------------------------------------------------------------------

def to_K(x):
    if isinstance(x, (int, Fraction)):
        x = Fraction(x)
        return K(QQ(x.numerator, x.denominator))
    return K(x)


def to_QQ(x):
    x = Fraction(x)
    return QQ(x.numerator, x.denominator)


def is_const(f):
    return f.numer.is_ground and f.denom.is_ground


def ev(f, q):
    """K element를 rational q에서 evaluate -> QQ."""
    if is_const(f):
        return f.numer.LC / f.denom.LC if f.numer else QQ(0)
    return f.numer(q) / f.denom(q)


def qsign(a):
    return (a > 0) - (a < 0)


# 각도 변환용 scale: θ = 2·atan(t / ANGLE_SCALE). rot_t가 설정한다.
ANGLE_SCALE = sympy.Integer(1)


def rot_t(dim, u, w):
    """
    u, w (서로 orthogonal, rational, unit일 필요 없음) plane에서 각도 θ의 simple rotation. entry는 K.

    A = |u|², B = |w|²라 하면 회전은
        R = I + (cos θ - 1)(u uᵀ/A + w wᵀ/B) + (sin θ/√(AB)) (w uᵀ - u wᵀ).
    √(AB)가 irrational일 수 있으므로 parameter를 t = √(AB)·tan(θ/2)로 잡는다. 그러면
        cos θ = (AB - t²)/(AB + t²),   sin θ/√(AB) = 2t/(AB + t²)
    로 둘 다 t의 rational function이 된다. (A = B = 1이면 보통의 t = tan(θ/2).)
    """
    global ANGLE_SCALE
    A = sum(Fraction(a) * a for a in u)
    B = sum(Fraction(b) * b for b in w)
    if sum(Fraction(a) * b for a, b in zip(u, w)) != 0:
        raise ValueError("u, w가 orthogonal이 아님")
    AB = to_K(A * B)
    c = (AB - T**2) / (AB + T**2)
    s_ = 2 * T / (AB + T**2)
    ANGLE_SCALE = sympy.sqrt(sympy.Rational((A * B).numerator, (A * B).denominator))
    u = [to_K(a) for a in u]
    w = [to_K(a) for a in w]
    iA, iB = to_K(1 / A), to_K(1 / B)
    R = [[to_K(x) for x in row] for row in identity(dim)]
    for i in range(dim):
        for j in range(dim):
            R[i][j] += (c - 1) * (u[i] * u[j] * iA + w[i] * w[j] * iB) + s_ * (w[i] * u[j] - u[i] * w[j])
    return R


def rot_const(R):
    """rational rotation matrix (cube.py의 것) -> K entries."""
    return [[to_K(x) for x in row] for row in R]


# ---------------------------------------------------------------------------
# cell (t축 위의 점 / 열린 구간)
# ---------------------------------------------------------------------------

class Point:
    """t = r. q는 r을 root로 갖는 QQ[t]의 irreducible monic polynomial."""
    def __init__(self, r, q):
        self.r = r
        self.q = q
        self.rational = sympy.sympify(r).is_Rational
        self.a = sympy.N(r, 50)

    def pos(self):
        return self.a

    def theta(self):
        return float(2 * sympy.atan(self.a / ANGLE_SCALE) * 180 / sympy.pi)

    def __repr__(self):
        return "θ = %.4f° (t = %s)" % (self.theta(), self.r)


class Interval:
    """lo < t < hi. lo, hi는 Point 또는 None(= ∓∞)."""
    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi
        self.sample = _between(lo, hi)

    def pos(self):
        return sympy.N(self.sample, 50)

    def __repr__(self):
        a = "-180" if self.lo is None else "%.4f" % self.lo.theta()
        b = "180" if self.hi is None else "%.4f" % self.hi.theta()
        return "θ ∈ (%s°, %s°)" % (a, b)


def _between(lo, hi):
    """lo와 hi 사이의 간단한 rational (QQ)."""
    a = None if lo is None else lo.a
    b = None if hi is None else hi.a
    if a is None and b is None:
        return QQ(0)
    if a is None:
        return QQ(int(sympy.floor(b)) - 1)
    if b is None:
        return QQ(int(sympy.ceiling(a)) + 1)
    d = 1
    while True:
        for n in (int(sympy.floor((a + b) / 2 * d)), int(sympy.ceiling((a + b) / 2 * d))):
            if a < sympy.Rational(n, d) < b:
                return QQ(n, d)
        d *= 2


def critical_points(polys):
    """polys (QQ[t] element들)의 서로 다른 real root들을 Point로, 정렬해서."""
    factors = set()
    for p in polys:
        if p.is_ground:
            continue
        _, fl = p.factor_list()
        for f, _ in fl:
            if f.degree() >= 1:
                factors.add(f.monic())
    pts = []
    for f in factors:
        for r in sympy.Poly(f.as_expr(), t_sym).real_roots():
            pts.append(Point(r, f))
    pts.sort(key=lambda p: p.a)
    return pts


def refine(cell, polys):
    """cell을 polys의 root로 잘게 나눈다. Point는 그대로."""
    if isinstance(cell, Point):
        return [cell]
    pts = [p for p in critical_points(polys)
           if (cell.lo is None or p.a > cell.lo.a) and (cell.hi is None or p.a < cell.hi.a)]
    out, lo = [], cell.lo
    for p in pts:
        out.append(Interval(lo, p))
        out.append(p)
        lo = p
    out.append(Interval(lo, cell.hi))
    return out


def sign_at(f, cell):
    """K element f의 cell에서의 부호 (exact)."""
    if is_const(f):
        return qsign(ev(f, QQ(0)))
    if isinstance(cell, Interval):
        return qsign(ev(f, cell.sample))
    if cell.rational:
        r = sympy.Rational(cell.r)
        return qsign(ev(f, QQ(int(r.p), int(r.q))))
    if f.numer.rem(cell.q) == 0:
        return 0
    v = sympy.N(f.numer.as_expr().subs(t_sym, cell.r), 60) / \
        sympy.N(f.denom.as_expr().subs(t_sym, cell.r), 60)
    return 1 if v > 0 else -1


# ---------------------------------------------------------------------------
# symbolic state
# ---------------------------------------------------------------------------

class SPiece:
    """
    X: 변환 시점의 vertex들 (rational, QQ)
    M: 변환 이후 적용된 rotation의 누적 (K matrix). 현재 vertex = M · X.
    O0: 변환 시점의 orient (rational). 현재 orient = M · O0.
    """
    __slots__ = ("label", "X", "O0", "M")

    def __init__(self, label, X, O0, M):
        self.label, self.X, self.O0, self.M = label, X, O0, M

    def copy(self):
        return SPiece(self.label, self.X, self.O0, [row[:] for row in self.M])

    def wvec(self, m):
        """M^T m. 현재 vertex M x에 대해 m·(M x) = (M^T m)·x."""
        d = len(m)
        return [sum((self.M[k][i] * m[k] for k in range(d)), K(0)) for i in range(d)]

    def is_symbolic(self):
        return not all(is_const(x) for row in self.M for x in row)

    def values(self, m, c):
        """각 vertex에서 m·x - c (K element 리스트)."""
        w = self.wvec(m)
        return [sum((wi * xi for wi, xi in zip(w, x)), K(0)) - c for x in self.X]

    def side(self, m, c, cell, w=None):
        """+1 / -1 / 0 (초평면이 조각을 가름). w = M^T m을 미리 계산했으면 넘겨서 재사용."""
        if w is None:
            w = self.wvec(m)
        const = all(is_const(x) for x in w) and is_const(c)
        if isinstance(cell, Point) and not cell.rational and not const:
            signs = [sign_at(v, cell) for v in self.values(m, c)]
        else:
            if const:
                q = QQ(0)  # t에 의존하지 않으므로 아무 값이나
            elif isinstance(cell, Interval):
                q = cell.sample
            else:
                r = sympy.Rational(cell.r)
                q = QQ(int(r.p), int(r.q))
            wq = [ev(x, q) for x in w]
            cq = ev(c, q)
            signs = [qsign(sum((a * b for a, b in zip(wq, x)), QQ(0)) - cq) for x in self.X]
        if all(s >= 0 for s in signs):
            return 1
        if all(s <= 0 for s in signs):
            return -1
        return 0

    def apply(self, R):
        d = len(R)
        self.M = [[sum((R[i][k] * self.M[k][j] for k in range(d)), K(0)) for j in range(d)]
                  for i in range(d)]


class SPuzzle:
    def __init__(self, pieces, grips):
        self.pieces = pieces
        self.grips = grips          # [(m, c)] with K entries
        # state가 바뀌지 않는 동안 재사용하는 cache (copy하면 비워진다)
        self._w = {}                # (piece idx, grip idx) -> M^T m
        self._const_side = {}       # (piece idx, grip idx) -> side (t에 무관한 조각)

    def w(self, pi, gi):
        k = (pi, gi)
        if k not in self._w:
            self._w[k] = self.pieces[pi].wvec(self.grips[gi][0])
        return self._w[k]

    def side(self, pi, gi, cell):
        k = (pi, gi)
        if k in self._const_side:
            return self._const_side[k]
        m, c = self.grips[gi]
        w = self.w(pi, gi)
        s = self.pieces[pi].side(m, c, cell, w)
        if all(is_const(x) for x in w):
            self._const_side[k] = s
        return s

    @staticmethod
    def from_puzzle(P):
        """cube.Puzzle (rational state) -> SPuzzle."""
        d = P.dim
        I = [[to_K(x) for x in row] for row in identity(d)]
        pcs = [SPiece(p.label, [[to_QQ(a) for a in x] for x in p.vertices], p.orient,
                      [row[:] for row in I]) for p in P.pieces]
        grips = [([to_K(a) for a in m], to_K(c)) for m, c in P.grips]
        return SPuzzle(pcs, grips)

    def copy(self):
        return SPuzzle([p.copy() for p in self.pieces], self.grips)

    def grip_polys(self, gi):
        m, c = self.grips[gi]
        out = set()
        for pi, p in enumerate(self.pieces):
            w = self.w(pi, gi)
            if all(is_const(x) for x in w):
                continue
            for x in p.X:
                v = sum((wi * xi for wi, xi in zip(w, x)), K(0)) - c
                if not is_const(v):
                    out.add(v.numer)
        return out

    def is_open(self, gi, cell):
        return all(self.side(pi, gi, cell) != 0 for pi in range(len(self.pieces)))


# ---------------------------------------------------------------------------
# 탐색
# ---------------------------------------------------------------------------

def run(P, moves):
    """
    P: cube.Puzzle (시작 state, rational)
    moves: [(grip index, R)] — R은 rot_t(...) (symbolic, 한 번만 쓰는 걸 권장) 또는 rot_const(...).
    반환: [(cell, SPuzzle)] — 모든 움직임이 합법인 cell들과 그때의 state.
    """
    branches = [(Interval(None, None), SPuzzle.from_puzzle(P))]
    for gi, R in moves:
        new = []
        for cell, S in branches:
            m, c = S.grips[gi]
            d = len(m)
            # R이 m을 고정하는지 (exact)
            Rm = [sum((R[i][k] * m[k] for k in range(d)), K(0)) for i in range(d)]
            if any(a != b for a, b in zip(Rm, m)):
                raise ValueError("R이 grip normal을 고정하지 않음")
            for sub in refine(cell, S.grip_polys(gi)):
                sides = [S.side(pi, gi, sub) for pi in range(len(S.pieces))]
                if 0 in sides:
                    continue
                S2 = S.copy()
                for p, sd in zip(S2.pieces, sides):
                    if sd == 1:
                        p.apply(R)
                new.append((sub, S2))
        branches = new
    return branches


def open_grip_table(branches):
    """각 branch를 모든 grip의 critical point로 refine하고, cell마다 열린 grip 집합.
    반환: t 순서로 정렬된 [(cell, frozenset(open grip indices))]."""
    rows = []
    for cell, S in branches:
        polys = set()
        for gi in range(len(S.grips)):
            polys |= S.grip_polys(gi)
        for sub in refine(cell, polys):
            rows.append((sub, frozenset(gi for gi in range(len(S.grips)) if S.is_open(gi, sub))))
    rows.sort(key=lambda r: r[0].pos())
    return rows


def jumbling_points(rows, exclude_t=(0, 1, -1)):
    """양옆 cell보다 열린 grip 집합이 엄밀히 큰 점(= 그 각도에서만 새 grip이 열림).
    exclude_t: 제외할 grid 각도의 t 값 (기본: unit plane에서 θ = 0°, ±90°).
    주의: rot_t가 non-unit plane을 쓰면 t의 scale이 바뀌므로 맞게 넘겨야 한다
    (예: 180°씩 도는 모서리 회전이면 exclude_t=(0,))."""
    def touches(iv, pt):
        return any(e is not None and abs(e.a - pt.a) < sympy.Float("1e-40", 50)
                   for e in (iv.lo, iv.hi))

    out = []
    for cell, op in rows:
        if not isinstance(cell, Point):
            continue
        if cell.rational and sympy.Rational(cell.r) in [sympy.Rational(x) for x in exclude_t]:
            continue
        # t축에서 실제로 맞닿아 있는 구간만 이웃으로 본다
        nb = [s for c2, s in rows if isinstance(c2, Interval) and touches(c2, cell)]
        if not nb:
            # 이웃 구간에서는 움직임 자체가 불가능 -> 이 word가 이 각도에서만 합법
            out.append((cell, op, "isolated-legal"))
        elif all(op > s for s in nb):
            out.append((cell, op, "extra-open"))
    return out
