"""
구 모델: 퍼즐 = 단위 3-sphere S^3 (일반적으로 S^{D-1}) 를 grip 초평면으로 자른 것.

왜 구인가
- grip 영역 {m·x >= c} ∩ S^3 는 Stab(m) 전체에 대해 invariant하다. 그래서 어떤 회전 뒤에도
  조각들은 S^3를 겹침 없이 덮고 (shape-shifting 없음), 드러나는 내부 면도 없다.
  stereographic projection S^3 \\ {pt} -> R^3 가 항상 injective라 화면에서 겹침이 생기지 않는다.

겉면 모델
- 조각 = 초평면 배열의 cell P 와 S^3 의 교집합 (스티커). 스티커가 없는 cell은 처음부터 없다.
  내부 구조는 아무것도 막지 않는다는 원칙 그대로다.
- 조각의 기하는 solid cell P (상자 [-1,1]^D 로 자른 convex polytope)로 들고 다닌다.
  P를 돌리면 스티커 P ∩ S^3 도 그대로 돈다.
- 판정은 side()만 바꾼다: 초평면 H가 조각을 '가른다' <=> 스티커가 H 양쪽에 다 있다.
  cube.Puzzle 의 is_open, grip_pieces, turn_sources, available_turns 는 side()만 쓰므로 그대로 동작한다.
- 가정: 스티커 P ∩ S^3 가 connected. (끊어지면 겉면 모델에서는 두 조각이어야 하는데, 여기서는 한 조각으로 본다.)

스티커가 H의 + 쪽에 있는가 (exact, rational)
  Q = P ∩ {m·x >= c} 가 full-dimensional일 때,
  Q ∩ S^3 가 3차원 부분을 가진다 <=> min_Q |x|^2 < 1 < max_Q |x|^2.
  (=>: Q interior에 |x| = 1 인 점이 있으면 근처에 |x| < 1, > 1 인 점이 다 있다.
   <=: Q interior는 connected이고 |x| < 1, > 1 인 interior 점이 다 있으므로 |x| = 1 인 interior 점이 있다.)
  max는 꼭짓점에서, min은 Wolfe의 min-norm-point 알고리즘으로 exact하게 구한다 (Fraction이면 전부 rational).
"""

from fractions import Fraction

from field import Num, exact
from cube import Piece, Puzzle, axis, dot, sign, solve


# ---------------------------------------------------------------------------
# 볼록 다면체(꼭짓점 집합)와 열린 단위 구의 관계
# ---------------------------------------------------------------------------

def _affine_min(S):
    """aff(S) 위에서 |x|^2 를 최소로 하는 점의 계수 mu (Σ mu = 1). S가 affinely dependent면 None.
    Lagrange: G mu = t·1, Σ mu = 1  (G = Gram matrix)."""
    k = len(S)
    A = [[dot(S[i], S[j]) for j in range(k)] + [-1] for i in range(k)] + [[1] * k + [0]]
    b = [0] * k + [1]
    sol = solve(A, b)
    return None if sol is None else sol[:k]


def _combo(S, lam):
    return [sum(l * s[a] for l, s in zip(lam, S)) for a in range(len(S[0]))]


def meets_open_ball(points, r2=1):
    """conv(points) 가 열린 구 {|x|^2 < r2} 와 만나는가 (exact).
    Wolfe (1976)의 min-norm-point 알고리즘: 지금 점 x = conv(S) 위 최소점에서
    x·p < x·x 인 꼭짓점 p가 없으면 x가 전체 최소점이다. |x|^2 < r2 가 되는 순간 멈춘다."""
    for p in points:
        if sign(dot(p, p) - r2) < 0:
            return True
    x = min(points, key=lambda p: dot(p, p))
    S, lam = [x], [Fraction(1)]
    for _ in range(1000):
        xx = dot(x, x)
        if sign(xx - r2) < 0:
            return True
        p = min(points, key=lambda q: dot(x, q))
        if sign(xx - dot(x, p)) <= 0:        # x가 최소점
            return False
        S, lam = S + [p], lam + [Fraction(0)]
        while True:
            mu = _affine_min(S)
            if mu is None:                    # 수치적으로는 생기지 않아야 함 (exact라 affinely independent 유지)
                raise RuntimeError("Wolfe: affinely dependent")
            if all(sign(t) > 0 for t in mu):
                lam = mu
                break
            # x에서 y 쪽으로 conv(S) 안에 머무르는 만큼만 간다
            theta = min(l / (l - t) for l, t in zip(lam, mu) if sign(t) <= 0 and sign(l - t) > 0)
            lam = [(1 - theta) * l + theta * t for l, t in zip(lam, mu)]
            keep = [i for i, l in enumerate(lam) if sign(l) > 0]
            S, lam = [S[i] for i in keep], [lam[i] for i in keep]
        x = _combo(S, lam)
    raise RuntimeError("Wolfe: 수렴하지 않음")


def has_sticker(q, r2=1):
    """full-dimensional 다면체 q (Piece) 와 구면 |x|^2 = r2 가 3차원으로 만나는가."""
    if not any(sign(dot(x, x) - r2) > 0 for x in q.vertices):
        return False                          # 구 안쪽에 다 들어감
    return meets_open_ball(q.vertices, r2)


# ---------------------------------------------------------------------------
# 조각
# ---------------------------------------------------------------------------

class SpherePiece(Piece):
    """solid cell P 를 들고 다니되, side()는 스티커 P ∩ S^3 기준으로 판정한다."""
    sphere = True
    r2 = 1                                    # 구 반지름² (critical d처럼 d가 무리수이면 c 대신 이걸 바꾼다)

    def side(self, m, c):
        s = Piece.side(self, m, c)            # solid가 한쪽에 있으면 스티커도 그쪽
        if s != 0:
            return s
        key = (tuple(exact(t) for t in m), exact(c)) if \
            all(isinstance(t, (int, Fraction, Num)) for t in list(m) + [c]) else None
        cache = self.__dict__.setdefault("_sc", {})
        if key is not None and key in cache:
            return cache[key]
        lo, hi = self.split(m, c)
        a, b = has_sticker(hi, self.r2), has_sticker(lo, self.r2)
        out = 0 if (a and b) else (1 if a else -1)
        if key is not None:
            cache[key] = out
        return out

    def turn(self, R):
        Piece.turn(self, R)
        self._sc = {}

    def copy(self):
        q = Piece.copy(self)
        q.__class__ = SpherePiece
        q._sc = {}
        q.r2 = self.r2
        return q


def sphere_puzzle(dim, grips, r2=1):
    """단위 구 S^{dim-1} 을 grip 초평면들로 자른 퍼즐 (겉면 모델).
    상자 [-1,1]^dim 에서 시작해 초평면마다 자르고, 스티커가 없는 cell은 버린다
    (스티커 없는 cell을 더 잘라도 스티커는 생기지 않으므로 중간에 버려도 된다)."""
    B = 1
    while B * B < r2:
        B += 1
    box = [(axis(dim, i, s), B) for i in range(dim) for s in (1, -1)]
    pieces = [Piece(dim, box)]
    for m, c in grips:
        new = []
        for p in pieces:
            if Piece.side(p, m, c) != 0:
                new.append(p)
                continue
            for q in p.split(m, c):
                if has_sticker(q, r2):
                    new.append(q)
        pieces = new
    out = []
    for i, p in enumerate(pieces):
        sp = SpherePiece(dim, p.cut, vertices=p.vertices, label=i, inc=p.inc)
        if r2 != 1:
            sp.r2 = exact(r2)
        out.append(sp)
    return Puzzle(out, grips)


def sixteen_cell_sphere(d):
    """16-cell cell-turning (= tesseract vertex-turning) 의 구 버전.
    grip normal m = (±1,±1,±1,±1), |m| = 2. d = cap의 각반지름 α의 cos = c/|m|, 즉 c = 2d."""
    d = Fraction(d)
    grips = []
    for k in range(16):
        m = [1 if (k >> (3 - i)) & 1 == 0 else -1 for i in range(4)]
        grips.append((m, 2 * d))
    return sphere_puzzle(4, grips)


def sixteen_cell_sphere_sq(d2):
    """d² (rational) 로 만드는 16-cell 구 퍼즐: c = 2 로 두고 구 반지름² = 1/d².
    critical d (√3/2, √2/2, √3/3, √10/10, √3/6, √7/14) 처럼 d가 무리수여도 d²는 rational이라 exact하게 다룰 수 있다.
    모양은 sixteen_cell_sphere(d) 를 1/d 배 한 것과 같다 (scale은 판정에 영향 없음)."""
    d2 = Fraction(d2)
    grips = [([1 if (k >> (3 - i)) & 1 == 0 else -1 for i in range(4)], 2) for k in range(16)]
    return sphere_puzzle(4, grips, r2=1 / d2)
