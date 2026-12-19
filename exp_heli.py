"""
Helicopter Cube 테스트: 모서리 (1,1,0)의 grip을 symbolic 각도 θ로 돌리고,
어떤 θ에서 다른 grip이 열리는지 본다. 알려진 jumbling 각도는 cos θ = 1/3 (≈ 70.53°).
"""
import time
from cube import helicopter_cube
from param import rot_t, run, open_grip_table, jumbling_points

H = helicopter_cube()
names = ["(%s)" % ",".join("%+d" % a if a else "0" for a in m) for m, c in H.grips]
gi = names.index("(+1,+1,0)")


def fmt(op):
    return "{" + ", ".join(sorted(names[g] for g in op)) + "}" if len(op) < 12 else "{all 12}"


t0 = time.time()
# 축 (1,1,0)에 수직인 plane: span((1,-1,0), (0,0,1))
rows = open_grip_table(run(H, [(gi, rot_t(3, [1, -1, 0], [0, 0, 1]))]))
print("[(+1,+1,0) grip을 θ만큼 회전]")
for cell, op in rows:
    print("  ", cell, fmt(op))
print("jumbling 후보 (θ = 0 제외):")
for cell, op, kind in jumbling_points(rows, exclude_t=(0,)):
    print("  ", cell, fmt(op), kind)
print("(%.1fs)" % (time.time() - t0))
