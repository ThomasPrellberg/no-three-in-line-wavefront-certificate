"""Serial exact verification of directional sweeps with affine moving corners.

python3 -I -B slow/check.py win.json [zero-based group numbers]
With no group numbers every representative and hence every square is checked.
"""
import hashlib
import importlib.util
import json
from itertools import product
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
D = 256                         # units per terminal square, including box centres
SIDE = 96 * 32 * D
X, Y = -1, -2                   # symbolic receiver coordinates


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def source(name, digest):
    path = ROOT / name
    need(hashlib.sha256(path.read_bytes()).hexdigest() == digest, name)
    return path


spec = importlib.util.spec_from_file_location('pinned', source(
    'verify_c98a.py', 'ef25dc3b91439a6c47fd0a6aff1c8444b424e0774da0801da4206fb888aa5d62'))
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)


def chart(corners, px, py, cx, cy, swap, flip):
    # m in (0,1). Each term is c*[u + v/m]_+. The positive terms
    # use the vertex itself. A negative term's active branch is fixed
    # by the centre, but its affine value is still evaluated at the vertex.
    events = []
    a = b = 0
    for i, j, coeff in corners:
        c = -coeff if flip else coeff
        rx, ry = (cx, cy) if c < 0 else (px, py)
        dx = (i if i >= 0 else rx if i == X else ry) - rx
        dy = ry - (j if j >= 0 else rx if j == X else ry)
        du = (i if i >= 0 else px if i == X else py) - px
        dv = py - (j if j >= 0 else px if j == X else py)
        if swap:
            dx, dy, du, dv = -dy, -dx, -dv, -du
        if flip:
            dy, dv = -dy, -dv
        if dy == 0:
            need(dv == 0, 'moving edge through centre only')
            if dx > 0:
                a += c * du
            continue
        if dy > 0:
            a += c * du
            b += c * dv
        if dy * (dx + dy) < 0:
            p, q = abs(dy), abs(dx)
            sign = c if dx > 0 else -c
            # Distinct breakpoint slopes differ by at least 1/SIDE**2.
            events.append(((p << 48) // q, p, q, sign * du, sign * dv))
    need(b == 0, 'pole at zero')
    p, q, result = 0, 1, 0
    for _, r, t, da, db in sorted(events):
        if p * t != r * q:
            result += v.sq_int_up_int(a, b, p, q, r, t)
            p, q = r, t
        a += da
        b += db
    return result + v.sq_int_up_int(a, b, p, q, 1, 1)


def group(k, rows, directions, h, base, factor):
    rects = base.copy()
    for n, (i, j, a, b, e) in enumerate(rows):
        x, y = (32 * i + a) * D, (32 * j + b) * D
        rho = h[i][j] * 100000073

        def add(l, r, d, u, w):
            rects.append((l, r, d, u, w))
            if x != y:
                rects.append((d, u, l, r, w))

        add(x, x + D, y, y + D, e * 10**8 if n < k else -rho)
        if n == k:
            t = directions[k]
            add(X if t == 0 else x, X if t == 1 else x + D,
                Y if t == 2 else y, Y if t == 3 else y + D, rho + e * 10**8)
            root = (x, y, D)
    # Combine corners as affine functions, before evaluating them.
    corners = v.corners_of_rects(rects)
    todo = [root]
    boxes = worst = 0
    while todo:
        x, y, w = todo.pop()
        boxes += 1
        d = w // 2
        worst_in_box = 0
        for px, py in product((x, x+w), (y, y+w)):
            val = sum(chart(corners, px, py, x + d, y + d, s, f)
                      for s in (False, True) for f in (False, True))
            if val * factor >= 1:
                break
            worst_in_box = max(worst_in_box, val)
        else:
            worst = max(worst, worst_in_box)
            continue
        need(d >= 2, f'group {k} unresolved at {(x, y, w)}')
        todo.extend((i, j, d) for i in (x, x + d) for j in (y, y + d))
    return worst * factor, boxes


def main(filename, *sample):
    data = json.loads(Path(filename).read_bytes())
    ref = json.loads(source('ar.json', 'a93fb07ce05f892f1e27318dc8e3613208497881ef920a5f0f8b70e973bc8df5').read_bytes())
    rows, directions = data['groups'], data['orientation']
    need(data['G'] == ref['G'] == 32 and len(rows) == len(directions) == 107, 'dimensions')
    need(all(len(r) == 5 and all(type(u) == int for u in r) for r in rows), 'groups')
    need(all(type(t) == int and 0 <= t < 4 for t in directions), 'clocks')
    need(sorted(r[:4] for r in rows) == sorted(r[:4] for r in ref['groups']), 'support')
    need(v.validate_patch_structure(32, [r[:4]+[1] for r in rows]) == 194, 'geometry')
    h = v.load_table(source('v96_c98a_record.dat', v.EXPECTED_TABLE_SHA256))
    need(all(h[i][j]*100000073 + e*10**8 > 0 for i,j,a,b,e in rows), 'nonpositive height')
    pi, _ = v.machin_pi_bounds()
    s = v.S_SCALE
    _, ext = v.verify_exterior(pi, s)
    line = v.check_line_loads(h, rows, s)[-1] * s
    excess = sum((1 if (i,a)==(j,b) else 2)*e for i,j,a,b,e in rows)
    mass = s*(v.LAM*Q(sum(map(sum,h)), 96**2*10**5) + Q(excess, 3072**2*10**5))
    print('excess', excess, 'mass', mass, v.fmt_frac(mass, 18))
    print('line', v.fmt_frac(line, 18), 'exterior', v.fmt_frac(ext, 18), flush=True)
    need(mass > Q(160575086273911499361104291091, 102400000000000000000000000000), 'gain')
    base = [(i*32*D,(i+1)*32*D,j*32*D,(j+1)*32*D,h[i][j]*100000073)
            for i in range(96) for j in range(96) if h[i][j]]
    factor = 3*(s/(pi*SIDE*v.SC))**2
    total = 0
    worst = (Q(0), -1)
    for k in map(int, sample) if sample else range(107):
        need(0 <= k < 107, 'group')
        r, boxes = group(k, rows, directions, h, base, factor)
        total += boxes
        worst = max(worst, (r, k))
        print(k, 'boxes', boxes, 'max', v.fmt_frac(r, 18), flush=True)
    print('PARTIAL' if sample else 'PASS', total, 'boxes, worst group', worst[1],
          'coefficient <=', -(-worst[0]*10**15//1), '/10^15')


if __name__ == '__main__':
    main(*sys.argv[1:])
