#!/usr/bin/env python3
"""Independent arbitrary-precision replay for the periodic polygon data."""
from pathlib import Path
import sys

S = 10_000_000
D = 1 << 26
BIN = S // 5


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def floor_div(a, b):
    return a // b


def ceil_div(a, b):
    return -((-a) // b)


def read_coloring(path):
    w = Path(path).read_text().split()
    a, b, c, count = map(int, w[:4])
    assert a > 0 and c > 0 and count > 0
    i = 4
    polygons = []
    for _ in range(count):
        n = int(w[i])
        assert n >= 3
        i += 1
        vertices = [tuple(map(int, w[i + 2*j:i + 2*j + 2])) for j in range(n)]
        i += 2*n
        edges = [(vertices[j], sub(vertices[(j+1) % n], vertices[j])) for j in range(n)]
        for j, (p, e) in enumerate(edges):
            assert dot(e, e) > 0
            assert all(cross(e, sub(vertices[k], p)) > 0
                       for k in range(n) if k not in (j, (j+1) % n))
        xs, ys = zip(*vertices)
        polygons.append({
            "vertices": vertices,
            "edges": edges,
            "bounds": (min(xs), max(xs), min(ys), max(ys)),
        })
    example = None
    radius = 0
    if i < len(w):
        assert w[i] == "blue"
        length, sx, sy, p, q = map(int, w[i+1:i+6])
        i += 6
        if i < len(w):
            assert w[i] == "forced-radius"
            radius = int(w[i+1])
            i += 2
        example = (length, (sx, sy), p, q)
    assert i == len(w)
    return {"a": a, "b": b, "c": c, "polygons": polygons,
            "example": example, "radius": radius}


def translates(col, source, target):
    a, b, c = col["a"], col["b"], col["c"]
    sl, sr, sb, st = source
    tl, tr, tb, tt = target
    first = ceil_div(tb-st, c)
    last = floor_div(tt-sb, c)
    for j in range(first, last+1):
        skew = j*b
        left = ceil_div(tl-sr-skew, a)
        right = floor_div(tr-sl-skew, a)
        for i in range(left, right+1):
            yield i*a+skew, j*c


def separated_by_edge(poly, other, shift):
    for p, e in poly["edges"]:
        if all(cross(e, sub((v[0]+shift[0], v[1]+shift[1]), p)) < 0
               for v in other["vertices"]):
            return True
    return False


def vertex_edge_distance_exceeds_one(point, edge):
    p, e = edge
    d = sub(point, p)
    t, length2 = dot(e, d), dot(e, e)
    if t <= 0:
        return dot(d, d) > S*S
    if t >= length2:
        d = sub(d, e)
        return dot(d, d) > S*S
    return cross(e, d)**2 > S*S*length2


def check_red(col):
    polygons = col["polygons"]
    for i, p in enumerate(polygons):
        for v in p["vertices"]:
            for w in p["vertices"]:
                assert dot(sub(v, w), sub(v, w)) < S*S
        l, r, bot, top = p["bounds"]
        near = (l-2*S, r+2*S, bot-2*S, top+2*S)
        for j in range(i+1):
            q = polygons[j]
            for shift in translates(col, q["bounds"], near):
                if i == j and shift == (0, 0):
                    continue
                max2 = 0
                for v in p["vertices"]:
                    for w in q["vertices"]:
                        d = (v[0]-w[0]-shift[0], v[1]-w[1]-shift[1])
                        max2 = max(max2, dot(d, d))
                        if max2 >= S*S:
                            break
                    if max2 >= S*S:
                        break
                if max2 < S*S:
                    continue
                assert (separated_by_edge(p, q, shift) or
                        separated_by_edge(q, p, (-shift[0], -shift[1])))
                for v in p["vertices"]:
                    for e in q["edges"]:
                        assert vertex_edge_distance_exceeds_one(
                            (v[0]-shift[0], v[1]-shift[1]), e)
                for v in q["vertices"]:
                    point = (v[0]+shift[0], v[1]+shift[1])
                    for e in p["edges"]:
                        assert vertex_edge_distance_exceeds_one(point, e)


def check_blue_example(col):
    example = col["example"]
    if example is None:
        return
    length, start, p, q = example
    d = p*p + q*q
    step = (q*q-p*p, 2*p*q)
    for k in range(length):
        n = (d*start[0]+k*S*step[0], d*start[1]+k*S*step[1])
        cell = (floor_div(n[0], d), floor_div(n[0], d),
                floor_div(n[1], d), floor_div(n[1], d))
        for poly in col["polygons"]:
            for shift in translates(col, poly["bounds"], cell):
                if all(cross(e, (n[0]-d*(v[0]+shift[0]),
                                 n[1]-d*(v[1]+shift[1]))) >= 0
                       for v, e in poly["edges"]):
                    raise AssertionError("The displayed blue progression meets red")

    radius = col["radius"]
    if radius:
        for k in range(length):
            n = (d*start[0]+k*S*step[0], d*start[1]+k*S*step[1])
            x, y = floor_div(n[0], d), floor_div(n[1], d)
            nearby = (x-2*S, x+2*S, y-2*S, y+2*S)
            found = False
            inner, outer = 8*d*(S-radius), 8*d*(S+radius)
            for poly in col["polygons"]:
                for shift in translates(col, poly["bounds"], nearby):
                    close = far = False
                    for v, e in poly["edges"]:
                        v = v[0]+shift[0], v[1]+shift[1]
                        for j in range(8):
                            dx = 8*(d*v[0]-n[0])+j*d*e[0]
                            dy = 8*(d*v[1]-n[1])+j*d*e[1]
                            r2 = dx*dx+dy*dy
                            close |= r2 < inner*inner
                            far |= r2 > outer*outer
                        if close and far:
                            found = True
                            break
                    if found:
                        break
                if found:
                    break
            assert found, "Missing same-polygon witnesses for forced radius"


def direction(lo, hi, sign):
    den = 2*D
    s = lo+hi
    divisor = den*den+s*s
    x = S*(den*den-s*s)//divisor
    y = 2*S*den*s//divisor

    def endpoint(t):
        den2 = D*D+t*t
        return S*(D*D-t*t)//den2, 2*S*D*t//den2

    left, right = endpoint(lo), endpoint(hi)
    ex = max(left[0]+1-x, x-right[0])
    ey = max(right[1]+1-y, y-left[1])
    return (x, sign*y), ex, ey


def reduce_center(col, center):
    j = floor_div(center[1], col["c"])
    y = center[1]-j*col["c"]
    x = center[0]-j*col["b"]
    x -= floor_div(x, col["a"])*col["a"]
    return x, y


def build_index(col):
    a, c = col["a"], col["c"]
    columns, rows = 1+a//BIN, 1+c//BIN
    index = [[] for _ in range(columns*rows)]
    fundamental = (0, a, 0, c)
    for poly in col["polygons"]:
        for shift in translates(col, poly["bounds"], fundamental):
            l, r, bot, top = poly["bounds"]
            left = max(0, l+shift[0])//BIN
            right = min(a, r+shift[0])//BIN
            bottom = max(0, bot+shift[1])//BIN
            upper = min(c, top+shift[1])//BIN
            for j in range(bottom, upper+1):
                for i in range(left, right+1):
                    index[j*columns+i].append((poly, shift))
    return index, columns


def contained(col, index, columns, center, dx, dy):
    center = reduce_center(col, center)
    cell = index[(center[1]//BIN)*columns+center[0]//BIN]
    for poly, shift in cell:
        z = center[0]-shift[0], center[1]-shift[1]
        for p, e in poly["edges"]:
            allowance = abs(e[1])*dx+abs(e[0])*dy
            if cross(e, sub(z, p)) < allowance:
                break
        else:
            return True
    return False


def check_all_lines(col, length):
    index, columns = build_index(col)
    terms = range(-(length//2), (length+1)//2)
    nodes = accepted = 0

    def cover(rect, lo, hi, sign, direction_data):
        nonlocal nodes, accepted
        nodes += 1
        left, right, bottom, top = rect
        z = ((left+right)//2, (bottom+top)//2)
        dx, dy = right-z[0], top-z[1]
        step, ex, ey = direction_data
        spatial = max(dx, dy)
        angular = (length//2)*max(ex, ey)
        for k in terms:
            center = z[0]+k*step[0], z[1]+k*step[1]
            rx, ry = dx+abs(k)*ex, dy+abs(k)*ey
            if contained(col, index, columns, center, rx, ry):
                accepted += 1
                return
        if hi-lo > 1 and angular >= spatial:
            mid = (lo+hi)//2
            cover(rect, lo, mid, sign, direction(lo, mid, sign))
            cover(rect, mid, hi, sign, direction(mid, hi, sign))
        elif right-left > 1 and dx >= dy:
            cover((left, z[0], bottom, top), lo, hi, sign, direction_data)
            cover((z[0], right, bottom, top), lo, hi, sign, direction_data)
        elif top-bottom > 1:
            cover((left, right, bottom, z[1]), lo, hi, sign, direction_data)
            cover((left, right, z[1], top), lo, hi, sign, direction_data)
        else:
            raise AssertionError("An unresolved placement box remains")

    for sign in (-1, 1):
        cover((0, col["a"], 0, col["c"]), 0, D, sign, direction(0, D, sign))
    return nodes, accepted


def main():
    if not __debug__:
        raise SystemExit("Run the verifier with Python assertions enabled")
    if len(sys.argv) != 3:
        raise SystemExit("usage: python3 verify_bigint.py COLORING LENGTH")
    col = read_coloring(sys.argv[1])
    n = int(sys.argv[2])
    assert 2 <= n <= 100
    check_red(col)
    check_blue_example(col)
    nodes, leaves = check_all_lines(col, n)
    forced = "; forced-radius witnesses checked" if col["radius"] else ""
    print(f"arbitrary-precision check passed: no red unit pair; explicit blue line checked; "
          f"every {n}-point line meets red ({leaves} accepted boxes, {nodes} boxes checked)"
          f"{forced}")


if __name__ == "__main__":
    main()
