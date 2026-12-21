"""구 16-cell (d = 1/2) 은 bandaged 24-cell 퍼즐이다 (exact 확인).

질문: 모양이 바뀌는 stop (O \\ A4, 예: 90°) 이 만드는 cut 을 모두 split 하면 유한한 단계에서 doctrinaire 해지는가?
유한한 unbandaging 으로 끝나면 jumbling 이 아니라 bandage 다.
1) grip normal 을 solved 의 모든 stop 으로 돌려 닫힐 때까지 모은다 → 24개 = (±1)^4 과 ±2e_i (24-cell 의 꼭짓점).
2) 그 24개 초평면으로 자른 퍼즐에서 모든 grip 의 모든 stop 이 24개 cut 을 보존한다 → cell 배열이 그대로라 막히는 grip 이 없다.
   (stop 은 대표 grip 하나에서 찾고, 1) 의 회전들이 24개 normal 위에 transitive 하므로 나머지는 conjugation 으로 얻는다.)
3) 대표 grip 의 stop 뒤에 24개 grip 이 모두 열려 있는지 직접 확인하고, 원래 조각이 몇 개로 갈라지는지 센다."""
import itertools
from collections import Counter
from fractions import Fraction as F

from cube import matvec, Piece
from sphere import sphere_puzzle, sixteen_cell_sphere


def nrm(v):
    return tuple(F(t) for t in v)


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


M = [nrm(s) for s in itertools.product((1, -1), repeat=4)]
AX = [nrm(2 * s if j == i else 0 for j in range(4)) for i in range(4) for s in (1, -1)]

P16 = sixteen_cell_sphere(F(1, 2))
gens = [T.R for m, c in P16.grips for T in P16.available_turns(m, c)]
word = {nrm(P16.grips[0][0]): [[F(int(i == j)) for j in range(4)] for i in range(4)]}   # normal -> 대표 grip 을 그리로 보내는 회전
todo = list(word)
while todo:
    v = todo.pop()
    for R in gens:
        w = nrm(matvec(R, v))
        if w not in word:
            word[w] = mul(R, word[v])
            todo.append(w)
cuts = set(word)
print("normal 이 닫힌 개수:", len(cuts), " = (±1)^4 과 ±2e_i:", cuts == set(M) | set(AX))

P24 = sphere_puzzle(4, [(list(v), F(1)) for v in M + AX])
print("조각:", len(P16.pieces), "->", len(P24.pieces))
stops = P24.available_turns(*P24.grips[0])
print("대표 grip 의 stop:", len(stops), " 뒤에 열린 grip 수:", dict(Counter(len(T.open_grips) for T in stops)))

bad = 0
for G in word.values():
    Gi = [list(r) for r in zip(*G)]
    for T in stops:
        R = mul(mul(G, T.R), Gi)
        bad += {nrm(matvec(R, v)) for v in cuts} != cuts
print("모든 grip 의 stop:", len(word) * len(stops), " cut 24개를 보존하지 않는 것:", bad)

inside = Counter(tuple(Piece.side(p, m, c) for m, c in P16.grips) for p in P24.pieces)
table = Counter((sum(s > 0 for s in k), n) for k, n in inside.items())
print("(들어 있는 grip 수, 갈라진 수): 원래 조각 수 =", dict(table), " 합", sum(inside.values()))
