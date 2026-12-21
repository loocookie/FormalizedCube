"""Sim.solved 검증: 전체 회전, 같은 겉모습 조각 교환, 반례, 그리고 전체 회전이 실제 회전으로 도달되는지 (randomized Schreier-Sims)."""
import random, time
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from cube import matmul, transpose, det
import sim

S = sim.Sim.from_json(open("web/puzzles/16-cell.json", encoding="utf-8").read())
F, N = S.F, S.F.N
I = [[int(i == j) for j in range(4)] for i in range(4)]
ROT = [M for P in permutations(range(4)) for s in product((1, -1), repeat=4)
       for M in [[[s[i] if P[i] == j else 0 for j in range(4)] for i in range(4)]] if det(M) == 1]
h = Fraction(1, 2)
F4 = [[h, h, h, h], [h, h, -h, -h], [h, -h, h, -h], [h, -h, -h, h]]      # 24-cell 회전, 16-cell symmetry 아님
if det(F4) != 1:
    F4[3] = [-t for t in F4[3]]

def put(os):
    F.orient = [[list(r) for r in o] for o in os]

print("색 수별 조각", Counter(len(L) for L in S._looks), "겉모습 종류", len(S._look_at), "rotation", len(ROT))
print("4색 조각의 색 조합 종류", len({frozenset(c for c, _ in L) for L in S._looks if len(L) == 4}),
      "/ 16-cell rotation 중 겉모습을 보존하는 수", {sum(S._look(i, R) == S._look(i) for R in ROT) for i, L in enumerate(S._looks) if len(L) == 4})
assert S.solved()
for G in ROT + [F4]:
    put([G] * N); assert S.solved()
print("전체 회전 %d개 + F4 하나: solved" % len(ROT))
swaps = [(i, j, R) for i in range(N) for R in ROT for j in [S._look_at.get(S._look(i, R))] if j is not None and j != i]
pairs = {(min(i, j), max(i, j)) for i, j, _ in swaps}
print("겉모습이 같은 (바꿔도 되는) 조각 쌍", len(pairs))
for i, j, R in random.sample(swaps, min(50, len(swaps))):
    G = random.choice(ROT); o = [G] * N; o[i] = matmul(G, R); o[j] = matmul(G, transpose(R)); put(o); assert S.solved()
bad = 0
for _ in range(300):                       # 조각 하나만 겉모습이 바뀌게
    i = random.randrange(N); R = random.choice(ROT)
    if S._look(i, R) == S._look(i): continue
    G = random.choice(ROT); o = [G] * N; o[i] = matmul(G, R); put(o); assert not S.solved(); bad += 1
print("반례", bad, "개 모두 not solved")
S.reset(); n = 0
for g in range(16):
    for T in F.__class__.available_turns(S.F, g):
        S.reset(); S.F.turn(g, T.R); assert not S.solved(); n += 1
F = S.F; S.reset(); F = S.F
print("solved 에서 한 수", n, "개 모두 not solved")

# 도달 가능성: 모양 보존 회전이 만드는 스티커 자리의 permutation group 에 전체 회전이 들어 있는가
import numpy as np
st = [(i, frozenset(pl)) for i, L in enumerate(S._looks) for _, pl in L]
idx = {k: n for n, (_, k) in enumerate(st)}
rot = lambda k, R: frozenset((tuple(sum(a * b for a, b in zip(r, v)) for r in R), e) for v, e in k)
gens = []
for g, (m, c) in enumerate(F.grips):
    M = F.moving_mask(g)
    Rs = [R for R in ROT if R != I and all(sum(a * b for a, b in zip(r, m)) == t for r, t in zip(R, m))]
    assert len(Rs) == 11
    for R in Rs:
        gens.append(np.array([idx[rot(k, R)] if M[i] else n for n, (i, k) in enumerate(st)]))

# 위수는 무작위라 하한이지만, identity 까지 sift 되면 generator 들의 곱이라 group 에 들어 있는 것이 확실하다.
n = len(st); E = np.arange(n); rng = np.random.default_rng(1)
mul = lambda a, b: b[a]                    # a 먼저, b 나중
base, sgens, trans = [], [], []            # level 마다 점, generator, {점: base 를 그 점으로 보내는 원소}

def grow(l):
    T = {base[l]: E}; queue = [base[l]]
    for x in queue:
        for g in sgens[l]:
            y = int(g[x])
            if y not in T:
                T[y] = mul(T[x], g); queue.append(y)
    trans[l] = T

def sift(p):
    for l, b in enumerate(base):
        u = trans[l].get(int(p[b]))
        if u is None:
            return p, l
        p = mul(p, np.argsort(u))
    return p, len(base)

def add(p):
    r, l = sift(p)
    if (r == E).all():
        return False
    if l == len(base):
        base.append(int(np.nonzero(r != E)[0][0])); sgens.append([]); trans.append({})
    for k in range(l + 1):                 # r 은 base[:l] 을 고정하므로 0..l 의 stabilizer 에 모두 든다
        sgens[k].append(r)
    grow(l)
    return True

t = time.time()
pool = [g.copy() for g in gens]
def rand():                                # product replacement
    i, j = rng.choice(len(pool), 2, replace=False)
    pool[i] = mul(pool[i], pool[j]) if rng.random() < .5 else mul(pool[j], pool[i])
    return pool[i]
for _ in range(5000):
    rand()
quiet = 0
while quiet < 60 and time.time() - t < 400:
    quiet = 0 if add(rand()) else quiet + 1
order = 1
for T in trans:
    order *= len(T)
ok = sum(bool((sift(np.array([idx[rot(k, R)] for _, k in st]))[0] == E).all()) for R in ROT)
print("group 위수 >= %.3e (연속 trivial sift %d), 전체 회전 %d개 중 %d개 포함 (%.0fs)" % (order, quiet, len(ROT), ok, time.time() - t))

# 겉모습이 같은 1색 조각 둘을 바꾼 것까지 같은 상태로 보면 (solved 판정과 같은 기준)
at = {}
for k, (i, _) in enumerate(st):
    at.setdefault(i, []).append(k)
single = [(at[i][0], at[j][0]) for i, j in sorted(pairs) if len(at[i]) == len(at[j]) == 1]
def reach(R):
    p = np.array([idx[rot(k, R)] for _, k in st])
    for a, b in [(0, 0)] + single:
        q = E.copy(); q[a], q[b] = b, a
        if (sift(mul(q, p))[0] == E).all():
            return True
    return False
print("같은 겉모습 교환 허용: 전체 회전 %d개 중 %d개 도달" % (len(ROT), sum(map(reach, ROT))))
