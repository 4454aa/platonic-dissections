"""Integer box check for the face-centre inequality in diameter.md.

Coordinates have sum 3. The three smaller ones are sorted y >= z >= w.
Each box has lower endpoints y,z,w, side h, and common denominator N.
"""
from itertools import product


def check():
    t, r = 15, 8
    N = 1 << 17
    nodes = depth = 0
    stack = [(0, 0, 0, 2*N, 0)]
    while stack:
        y, z, w, h, k = stack.pop()
        nodes += 1
        depth = max(depth, k)
        # x/N and u/N bound the largest coordinate from above and below.
        x = 3*N-y-z-w
        if 3*x <= 5*N or y > x or z > y+h or w > z+h:
            continue
        u = max(x-3*h, (5*N)//3)
        upper = x*x+(y+h)**2+(z+h)**2+(w+h)**2
        lower = u*u+y*y+z*z+w*w
        if upper+2*N*(z+h) < 5*N*N:
            continue
        # Lower bounds for 2 N^2 P_z, 2 N^2 P_w, and upper for
        # N^2 (P_z + P_w - 1).
        lo_z = max(0, lower-3*N*N+2*N*z)
        lo_w = max(0, lower-3*N*N+2*N*w)
        hi_sum = upper-4*N*N+N*(z+w+2*h)
        if hi_sum < 0 or 4*hi_sum**2 < lo_z*lo_w:
            continue
        for v in (y, z, w):
            # Check t/r sqrt(P_v) > (t/r)^2 - (largest - v).
            rhs = t*t*N-(u-v-h)*r*r
            lo_v = max(0, lower-3*N*N+2*N*v)
            if rhs >= 0 and t*t*r*r*lo_v <= 2*rhs*rhs:
                break
        else:
            continue
        if h <= 1:
            raise RuntimeError(f"Unresolved box {y} {z} {w} {h}")
        half = h//2
        for a, b, c in product([0, half], repeat=3):
            stack.append((y+a, z+b, w+c, half, k+1))
    print(f"lambda={t}/{r} boxes={nodes} depth={depth}")
    print("PASS")


if __name__ == "__main__":
    check()
