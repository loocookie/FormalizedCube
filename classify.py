"""법선 벡터만으로 doctrinaire / bandaged / jumbling 을 판정한다 (구 모델, 차원 무관, exact).

grip = 법선 v (모두 같은 길이), 깊이 d 는 모든 grip 에서 같고 0 < d < 1. 조각은 만들지 않는다.

- cut u 가 grip v 의 cap 안을 지난다 (켜짐)  <=>  cos(u, v) > 2d^2 - 1.  그래서 d 구간마다 한 번만 판정한다.
- v 를 R 로 돌린 뒤 grip u 가 열림  <=>  R^-1 u 도 cut.
- rigid stop = v 와 열린 grip 들의 rank 가 D-1 이상인 R.  G_v = v 의 stop 들이 만드는 group.
- doctrinaire 가 되려면 cap v 안의 cut 집합이 G_v-invariant 여야 하므로 G_v 의 원소로 옮긴 cut 을 모두 추가한다.
  추가한 것은 cut 일 뿐 grip 이 아니다 (돌리지 않는다).

판정 (d 를 줄이면 trivial -> doctrinaire -> bandaged -> jumbling 쪽으로만 간다: 켜진 cut 이 늘어도 있던 stop 은 남는다)
- jumbling:    한 cap 안에서 이미 G_v 가 무한. 켜진 cut 들이 rank D-1 을 이루므로 G_v 는 cut 집합에 faithful 하게 작용하고,
               따라서 invariant 한 유한 집합이 없다.
- doctrinaire: 모든 G_v 가 켜진 cut 집합을 보존.
- bandaged:    초평면 전체를 추가하는 closure 가 유한.
- undecided:   그 closure 가 무한하거나 한도를 넘음. 실제로 필요한 것은 초평면의 일부 (cap 안) 뿐이라 jumbling 이라고 할 수 없다.

수는 Q(sqrt k) (k 는 전역에 하나).  위수 판정: R 은 K 위의 orthogonal matrix 이고 conjugate 도 orthogonal 이라
eigenvalue 의 모든 conjugate 가 절댓값 1. 그래서 (Kronecker) 위수가 유한 <=> characteristic polynomial 의 계수가 algebraic integer.

사용: python classify.py [이름 일부 ...]      목록은 python classify.py list
"""
import sys
import time
from fractions import Fraction
from itertools import combinations, product
from math import gcd, sqrt

import numpy as np


# ---------------------------------------------------------------- Q(sqrt k)
class Q:
    """(a + b sqrt k) / n, 정수 a, b, n > 0, 기약."""
    __slots__ = ('a', 'b', 'n')
    k = 5

    def __init__(self, a, b=0, n=1):
        g = gcd(a, b, n)
        if n < 0:
            g = -g
        if g != 1:
            a //= g; b //= g; n //= g
        self.a, self.b, self.n = a, b, n

    def __add__(s, o): return Q(s.a * o.n + o.a * s.n, s.b * o.n + o.b * s.n, s.n * o.n)
    def __sub__(s, o): return Q(s.a * o.n - o.a * s.n, s.b * o.n - o.b * s.n, s.n * o.n)
    def __neg__(s): return Q(-s.a, -s.b, s.n)
    def __mul__(s, o): return Q(s.a * o.a + Q.k * s.b * o.b, s.a * o.b + s.b * o.a, s.n * o.n)
    def __truediv__(s, o):
        return Q(s.n and s.a * o.n * o.a - Q.k * s.b * o.n * o.b, (s.b * o.a - s.a * o.b) * o.n,
                 s.n * (o.a * o.a - Q.k * o.b * o.b))
    def __eq__(s, o): return s.a == o.a and s.b == o.b and s.n == o.n
    def __hash__(s): return hash((s.a, s.b, s.n))
    def __bool__(s): return bool(s.a or s.b)
    def __float__(s): return (s.a + s.b * sqrt(Q.k)) / s.n
    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0:
            return int(a > 0 or b > 0)
        if a <= 0 and b <= 0:
            return -1
        t = a * a - Q.k * b * b          # a, b 의 부호가 다르다
        return (1 if t > 0 else -1) if a > 0 else (-1 if t > 0 else 1)
    def __lt__(s, o): return (s - o).sign() < 0
    def integral(s):
        """algebraic integer 인가: trace 와 norm 이 정수."""
        return 2 * s.a % s.n == 0 and (s.a * s.a - Q.k * s.b * s.b) % (s.n * s.n) == 0
    def __repr__(s):
        t = str(s.a) if not s.b else (f'{s.b}r{Q.k}' if not s.a else f'({s.a}{s.b:+}r{Q.k})')
        return t if s.n == 1 else f'{t}/{s.n}'


def q(x):
    if isinstance(x, Q):
        return x
    x = Fraction(x)
    return Q(x.numerator, 0, x.denominator)


ZERO, ONE = Q(0), Q(1)


def dot(u, v):
    a = b = 0
    n = 1
    for x, y in zip(u, v):
        m = x.n * y.n
        p, r = x.a * y.a + Q.k * x.b * y.b, x.a * y.b + x.b * y.a
        a, b, n = a * m + p * n, b * m + r * n, n * m
    return Q(a, b, n)


def matvec(R, v): return tuple(dot(r, v) for r in R)
def transpose(R): return tuple(zip(*R))
def matmul(A, B):
    Bt = transpose(B)
    return tuple(tuple(dot(r, c) for c in Bt) for r in A)
def identity(D): return tuple(tuple(ONE if i == j else ZERO for j in range(D)) for i in range(D))


def det(M):
    M = [list(r) for r in M]
    out = ONE
    for i in range(len(M)):
        p = next((r for r in range(i, len(M)) if M[r][i]), None)
        if p is None:
            return ZERO
        if p != i:
            M[i], M[p] = M[p], M[i]
            out = -out
        out = out * M[i][i]
        for r in range(i + 1, len(M)):
            if M[r][i]:
                f = M[r][i] / M[i][i]
                M[r] = [x - f * y for x, y in zip(M[r], M[i])]
    return out


def cross(vs):
    D = len(vs) + 1
    out = []
    for j in range(D):
        m = det([[v[i] for i in range(D) if i != j] for v in vs])
        out.append(m if j % 2 == 0 else -m)
    return tuple(out)


def inverse(M):
    n = len(M)
    A = [list(r) + list(e) for r, e in zip(M, identity(n))]
    for i in range(n):
        p = next(r for r in range(i, n) if A[r][i])
        A[i], A[p] = A[p], A[i]
        d = A[i][i]
        A[i] = [x / d for x in A[i]]
        for r in range(n):
            if r != i and A[r][i]:
                f = A[r][i]
                A[r] = [x - f * y for x, y in zip(A[r], A[i])]
    return tuple(tuple(r[n:]) for r in A)


def finite_order(R):
    """characteristic polynomial (Faddeev-LeVerrier) 의 계수가 모두 algebraic integer 인가."""
    n = len(R)
    M = R
    for k in range(1, n):
        c = -sum((M[i][i] for i in range(n)), ZERO) / Q(k)
        if not c.integral():
            return False
        M = matmul(R, tuple(tuple(M[i][j] + c if i == j else M[i][j] for j in range(n)) for i in range(n)))
    return True         # 마지막 계수는 ±det = ±1


# ---------------------------------------------------------------- 한 grip
class Budget(Exception):
    pass


def extend_group(G, gens, R):
    """<G, R>. 위수가 무한한 원소가 나오면 (None, 그 원소).
    무한한 finitely generated linear group 에는 위수가 무한한 원소가 있으므로 (Burnside-Schur) 항상 끝난다."""
    gens = gens + [R]
    seen = dict.fromkeys(G)
    todo = list(G)
    while todo:
        A = todo.pop(0)
        for g in gens:
            B = matmul(g, A)
            if B not in seen:
                if not finite_order(B):
                    return None, B
                seen[B] = None
                todo.append(B)
    return list(seen), gens


def local_closure(v, S, grips, deadline):
    """grip v 의 cap 에 켜진 cut S. 돌려주는 값: ('inf', R) 또는 ('fin', G, L), L = G-invariant 하게 채운 cut 목록."""
    D = len(v)
    L = list(S)
    G, gens = [identity(D)], []
    val_id = {}
    gid = lambda x: val_id.setdefault(x, len(val_id))
    while True:
        index = {w: i for i, w in enumerate(L)}
        n = len(L)
        lev = [gid(dot(v, w)) for w in L]
        gr = np.zeros((n, n), int)
        for i in range(n):
            if time.time() > deadline:
                raise Budget
            for j in range(i, n):
                gr[i, j] = gr[j, i] = gid(dot(L[i], L[j]))
        vals = list(val_id)
        vv = dot(v, v)
        P = np.array([[index[matvec(g, w)] for w in L] for g in G]).reshape(len(G), n)
        by_level = {}
        for i in range(n):
            by_level.setdefault(lev[i], []).append(i)
        targets = [i for i in range(n) if L[i] in grips]
        done = set()
        grew = False
        for T in combinations(targets, D - 2):
            if T in done:
                continue
            if time.time() > deadline:
                raise Budget
            done.update(tuple(sorted(r)) for r in P[:, T].tolist())     # G 로 옮긴 T 는 같은 결과
            idx = list(T)
            gm = [[vv] + [vals[lev[i]] for i in idx]] + \
                 [[vals[lev[i]]] + [vals[gr[i, j]] for j in idx] for i in idx]
            if not det(gm):
                continue
            Bt = None
            stack = [()]
            while stack:                    # T 와 Gram 이 같은 source 를 모두 찾는다
                src = stack.pop()
                k = len(src)
                if k < D - 2:
                    for i in by_level[lev[T[k]]]:
                        if i not in src and all(gr[i, src[m]] == gr[T[k], T[m]] for m in range(k)):
                            stack.append(src + (i,))
                    continue
                if (P[:, src] == T).all(axis=1).any():
                    continue                # 이미 G 에 있다 (rank D-1 이라 R 은 하나로 정해진다)
                if Bt is None:
                    a = [v] + [L[i] for i in T]
                    Bt = transpose(a + [cross(a)])
                a = [v] + [L[i] for i in src]
                R = matmul(Bt, inverse(transpose(a + [cross(a)])))
                if not finite_order(R):
                    return 'inf', R
                G, gens = extend_group(G, gens, R)
                if G is None:
                    return 'inf', gens
                new = dict.fromkeys(L)
                for g in G:
                    for w in L:
                        new.setdefault(matvec(g, w))
                if len(new) > n:
                    L = list(new)
                    grew = True
                    break
                P = np.array([[index[matvec(g, w)] for w in L] for g in G])
            if grew:
                break
        if not grew:
            return 'fin', G, L


# ---------------------------------------------------------------- 퍼즐 전체
def spread(vectors, sym):
    """sym (orthogonal matrix 들) 이 만드는 group 의 orbit."""
    seen = dict.fromkeys(vectors)
    todo = list(seen)
    while todo:
        w = todo.pop()
        for g in sym:
            x = matvec(g, w)
            if x not in seen:
                seen[x] = None
                todo.append(x)
    return seen


def find_symmetry(N):
    """N 을 보존하는 orthogonal matrix 들: 가능한 모든 grip 짝을 잇는 것만 (orbit 을 줄이는 용도)."""
    D = len(N[0])
    ids = {}
    n = len(N)
    gr = [[ids.setdefault(dot(a, b), len(ids)) for b in N] for a in N]
    Nset = set(N)
    base = [0]
    for i in range(1, n):
        if len(base) < D:
            t = [N[j] for j in base + [i]]
            if det([[dot(a, b) for b in t] for a in t]):
                base.append(i)
    if len(base) < D:
        raise ValueError('법선이 공간 전체를 span 하지 않는다')
    Binv = inverse(transpose([N[i] for i in base]))
    sym = []
    rest = set(range(n)) - {N.index(w) for w in spread([N[0]], sym)}
    tried = set()
    while rest - tried:
        t = min(rest - tried)
        tried.add(t)
        stack = [(t,)]
        while stack:
            im = stack.pop()
            k = len(im)
            if k == D:
                g = matmul(transpose([N[i] for i in im]), Binv)
                if all(matvec(g, w) in Nset for w in N):
                    sym.append(g)
                    rest = set(range(n)) - {N.index(w) for w in spread([N[0]], sym)}
                    break
                continue
            stack += [im + (i,) for i in range(n) if all(gr[i][im[m]] == gr[base[k]][base[m]] for m in range(k))]
    return sym


def classify(N, sym=None, max_cuts=2000, seconds=20):
    """d 구간별 판정. 돌려주는 값: [(verdict, cos_lo, cos_hi, info)], 구간은 cos_lo <= 2d^2-1 < cos_hi (cos_lo None = -1)."""
    N = [tuple(q(x) for x in v) for v in N]
    nn = dot(N[0], N[0])
    if any(dot(v, v) != nn for v in N):
        raise ValueError('법선의 길이가 모두 같아야 한다')
    if sym is None:
        sym = find_symmetry(N)
    grips = set(N)
    reps, left = [], dict.fromkeys(N)
    while left:
        v = next(iter(left))
        reps.append(v)
        for w in spread([v], sym):
            del left[w]
    cosines = lambda M: {dot(v, w) / nn for v in reps for w in M if w != v}
    levN = sorted(cosines(N), reverse=True)
    active = lambda v, M, s: [w for w in M if w != v and not dot(v, w) / nn < s]
    out = [('trivial', levN[0], ONE, {})]
    s, undecided = levN[0], False
    minus1 = Q(-1)
    while minus1 < s:
        t0 = time.time()
        info = {}
        levels = levN
        try:
            loc = []
            for v in reps:
                r = local_closure(v, active(v, N, s), grips, t0 + seconds)
                loc.append(r)
                if r[0] == 'inf':
                    break
            if loc[-1][0] == 'inf':
                out.append(('jumbling', None, s, {'R': loc[-1][1]}))
                break
            info['stops'] = [len(r[1]) - 1 for r in loc]
            if all(len(r[2]) == len(active(v, N, s)) for r, v in zip(loc, reps)):
                verdict = 'doctrinaire' if any(info['stops']) else 'trivial'
            elif undecided:
                verdict = 'undecided'
            else:
                M = dict.fromkeys(N)
                verdict = None
                while verdict is None:
                    new = {}
                    for v in reps:
                        r = local_closure(v, active(v, M, s), grips, t0 + seconds)
                        if r[0] == 'inf':
                            verdict, info['why'] = 'undecided', f'infinite G_v with {len(M)} full cuts'
                            break
                        new.update((w, None) for w in r[2] if w not in M)
                    if verdict:
                        break
                    if not new:
                        verdict, info['cuts'] = 'bandaged', len(M)
                        info['stops'] = None
                        levels = sorted(cosines(M), reverse=True)
                        break
                    M.update(spread(new, sym))
                    if len(M) > max_cuts:
                        verdict, info['why'] = 'undecided', f'more than {max_cuts} cuts'
        except Budget:
            verdict, info['why'] = 'undecided', f'over {seconds}s'
        undecided = undecided or verdict == 'undecided'
        lo = next((c for c in levels if c < s and minus1 < c), None)
        out.append((verdict, lo, s, info))
        if lo is None:
            break
        s = lo
    return out


# ---------------------------------------------------------------- 퍼즐 목록
def reflections(family):
    """simple root 들 (Coxeter diagram 순서)."""
    r5, r5i = Q(0, 1), Q(0, 1, 5)           # k = 5 일 때만 쓴다
    phi, psi = Q(1, 1, 2), Q(-1, 1, 2)      # φ, 1/φ
    raw = {
        'A3': [(1, -1, 0), (0, 1, -1), (0, 1, 1)],          # 사슬 순서로 아래에서 다시 놓는다
        'B3': [(0, 0, 1), (0, 1, -1), (1, -1, 0)],
        'H3': [(2, 0, 0), (-phi, psi, 1), (0, 0, -2)],
        'A4': [(0, 2, 2, 0), (0, 0, -2, 2), None, None],
        'B4': [(0, 0, 0, 1), (0, 0, 1, -1), (0, 1, -1, 0), (1, -1, 0, 0)],
        'F4': [(0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1),
               (Fraction(1, 2),) + (Fraction(-1, 2),) * 3],
        'H4': [(2, 0, 0, 0), (-phi, psi, 1, 0), (0, 0, -2, 0), (0, -phi, 1, psi)],
    }
    if family == 'A3':
        rows = [raw['A3'][1], raw['A3'][0], raw['A3'][2]]
    elif family == 'A4':
        V = [(1, 1, 1, -r5i), (1, -1, -1, -r5i), (-1, 1, -1, -r5i), (-1, -1, 1, -r5i), (0, 0, 0, Q(0, 4, 5))]
        V = [[q(x) for x in v] for v in V]
        rows = [[a - b for a, b in zip(V[i], V[i + 1])] for i in range(4)]
    else:
        rows = raw[family]
    return [tuple(q(x) for x in r) for r in rows]


FIELD = {'A3': 5, 'B3': 2, 'H3': 5, 'A4': 5, 'B4': 2, 'F4': 2, 'H4': 5}


def wythoff(family, ring):
    """uniform polytope 의 꼭짓점 = 그 dual (Catalan) 의 facet normal. ring 은 Coxeter diagram 의 표시."""
    Q.k = FIELD[family]
    roots = reflections(family)
    W = transpose(inverse(roots))
    short = min((dot(r, r) for r in roots), key=float)
    D = len(roots)
    p = (ZERO,) * D
    for r, w, on in zip(roots, W, ring):
        if on:                              # 모서리 길이가 같도록 |root| 를 곱한다
            ratio = dot(r, r) / short
            f = ONE if ratio == ONE else Q(0, 1)
            assert f * f == ratio
            p = tuple(x + f * y for x, y in zip(p, w))
    sym = [tuple(tuple((ONE if i == j else ZERO) - Q(2) * r[i] * r[j] / dot(r, r) for j in range(D)) for i in range(D))
           for r in roots]
    return p, sym


def catalogue():
    """이름 -> (family, ring). 이름은 dual 을 취하기 전 uniform polytope."""
    ops3 = {(1, 0, 0): '{0}', (0, 1, 0): 'rectified {0}', (0, 0, 1): '{1}', (1, 1, 0): 'truncated {0}',
            (0, 1, 1): 'truncated {1}', (1, 0, 1): 'cantellated {0}', (1, 1, 1): 'omnitruncated {0}'}
    ops4 = {(1, 0, 0, 0): '{0}', (0, 0, 0, 1): '{1}', (0, 1, 0, 0): 'rectified {0}', (0, 0, 1, 0): 'rectified {1}',
            (1, 1, 0, 0): 'truncated {0}', (0, 0, 1, 1): 'truncated {1}', (1, 0, 0, 1): 'runcinated {0}',
            (0, 1, 1, 0): 'bitruncated {0}', (1, 0, 1, 0): 'cantellated {0}', (0, 1, 0, 1): 'cantellated {1}',
            (1, 1, 1, 0): 'cantitruncated {0}', (0, 1, 1, 1): 'cantitruncated {1}',
            (1, 1, 0, 1): 'runcitruncated {0}', (1, 0, 1, 1): 'runcitruncated {1}', (1, 1, 1, 1): 'omnitruncated {0}'}
    names = {'A3': ('tetrahedron',) * 2, 'B3': ('cube', 'octahedron'), 'H3': ('dodecahedron', 'icosahedron'),
             'A4': ('5-cell',) * 2, 'B4': ('tesseract', '16-cell'), 'F4': ('24-cell',) * 2, 'H4': ('120-cell', '600-cell')}
    out = {}
    for fam, nm in names.items():
        for ring, op in (ops3 if fam[1] == '3' else ops4).items():
            out.setdefault(op.format(*nm), (fam, ring))
    return out


def run(name, **kw):
    fam, ring = catalogue()[name]
    p, sym = wythoff(fam, ring)
    N = list(spread([p], sym))
    return len(N), classify(N, sym, **kw)


def show(name, n, rows):
    print(f'dual of {name}: {n} grips')
    d = lambda c: 0.0 if c is None else sqrt((1 + float(c)) / 2)
    for verdict, lo, hi, info in rows:
        extra = []
        if info.get('stops'):
            extra.append('stops ' + '/'.join(map(str, info['stops'])))
        if 'cuts' in info:
            extra.append(f'{n} -> {info["cuts"]} cuts')
        if 'why' in info:
            extra.append(info['why'])
        if 'R' in info:
            D = len(info['R'])
            tr = sum((info['R'][i][i] for i in range(D)), ZERO)
            extra.append(f'infinite order R, trace {tr}' + (f', cos {(tr - ONE) / Q(2)}' if D <= 4 and D == 3 else
                                                          f', cos {(tr - Q(2)) / Q(2)}' if D == 4 else ''))
        print(f'  {d(lo):.4f} <= d < {d(hi):.4f}  {verdict:12s} {", ".join(extra)}')
    sys.stdout.flush()


if __name__ == '__main__':
    args = sys.argv[1:]
    cat = catalogue()
    if args == ['list']:
        print('\n'.join(cat))
        sys.exit()
    for nm in ([a for a in args if a in cat] if args and all(a in cat for a in args) else
               [c for c in cat if not args or any(a in c for a in args)]):
        t = time.time()
        n, rows = run(nm)
        show(nm, n, rows)
        print(f'  ({time.time() - t:.1f}s)')
