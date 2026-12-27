#!/usr/bin/env python3
"""Exact checks for Online signing of Gaussian matrices. Python 3.9+, stdlib."""
from fractions import Fraction as F
from math import ceil, comb, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent / "certificates"
Q, TIME, Y = 10**14, 10**12, 10**13
PI_LO, PI_HI = F(31415926, 10**7), F(31415927, 10**7)


# The Lean file takes the row summaries as input. Check their provenance.
LEAN_FILE = HERE.parent / "lean" / "Certificates.lean"
lean_input = []


def literals(data):
    return "[\n  " + ",\n  ".join("⟨" + ", ".join(map(str, r)) + "⟩" for r in data) + "]"


def check_lean_data():
    part = LEAN_FILE.read_text().split("-- BEGIN GENERATED\n")[1].split("-- END GENERATED")[0]
    assert part == "\n".join(lean_input) + "\n"


def rows(name):
    return [list(map(int, row.split()))
            for row in (HERE / (name + ".txt")).read_text().splitlines()]


def check_pi():
    # Machin's identity and successive alternating partial sums.
    def partial(q, n):
        return sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))
    assert PI_LO < 16*partial(5, 8) - 4*partial(239, 7)
    assert PI_HI > 16*partial(5, 7) - 4*partial(239, 8)
    assert F(112838, 100000)**2 * PI_LO > 4


def gain(s, delta, g):
    # Lower estimate in units of 1/Q. Zero gaps of a test give zero.
    return (16*s*s - delta*delta)*Y // (16*s*g) if s else 0


def pairs(y, x, z):
    """Odd symmetry. Return twice the gain sum and the rounded divergence."""
    m = len(y)
    sums = [a+b for a, b in zip(x, z)]
    diff = [a-b for a, b in zip(x, z)]
    div = [0]*m
    total = 0
    scale = Y*Y
    for i, g in enumerate(y):
        s, d = sums[i], diff[i]
        # Opposite ranks i and -i occur with half weight.
        total += gain(s, d, g)
        local = s*scale // (2*g*g)
        part = 0
        for j in range(i):
            a, b = s-sums[j], s+sums[j]
            u, v = g-y[j], g+y[j]
            f, r = a*scale // (u*u), b*scale // (v*v)
            local += f+r
            div[j] += r-f
            part += gain(a, d-diff[j], u) + gain(b, d+diff[j], v)
        div[i] += local
        total += 2*part
    return total, div


def lower(name, horizon, target):
    data = rows(name)
    m = (len(data[0])-2)//2
    assert 0 < m <= 324 and 0 < horizon <= 3
    assert sum(r[0] for r in data) == horizon*TIME
    assert sum(r[1] for r in data) == Q
    peak = name.startswith("p")
    if not peak:
        assert data[0][1] == Q
    w = [0]*m
    unit = 4*m*TIME
    value = error = 0
    terms = []
    for row in data:  # from the terminal time backwards
        h, b = row[:2]
        y, z = row[2:m+2], row[m+2:]
        assert h > 0 and b >= 0 and len(z) == m
        assert y[0] > 0 and all(a < c for a, c in zip(y, y[1:]))
        assert z[0] >= 0 and z == sorted(z)
        x = w[:]
        if not peak:  # terminal atom, otherwise a uniform price over the step
            x[-1] += b
        twice, div = pairs(y, x, z)
        delta = [j-i for i, j in zip(x, z)]
        if peak:
            delta[-1] -= b
        # Each row contains fewer than 2m floored fluxes.
        err = sum(abs(unit*q+h*f)+2*m*h for q, f in zip(delta, div))
        error += 108*err
        sq = sum(i*i+i*j+j*j for i, j in zip(x, z))
        cost = isqrt(112838**2*m*sq // (3*100000**2)) + 1
        value += h*(twice-4*m*cost)
        terms.append((h, h*twice, h*4*m*cost))
        w = z
    floor = (value-error)*10**6 // (Q*unit)
    print(name, "lower in millionths", floor, "residual <",
          error*10**9//(Q*unit)+1, "billionths")
    assert floor >= target
    lean_input.append(f"def {name} : Witness := ⟨{Q*unit}, {error}, {literals(terms)}⟩")
    return name, terms, error, Q*unit


def retime(proof, horizon, target):
    """Rescale each row by a rational factor, chosen by integer bisection."""
    name, terms, error, denom = proof
    a = F(horizon)
    scale = 10**9
    def factors(k):
        return [(g*scale*scale)//(2*(c*scale+k*h*denom//TIME))
                for h, g, c in terms]
    def fits(k):
        return sum(h*r*r for (h, _, _), r in zip(terms, factors(k))) <= a*TIME*scale**2
    lo, hi = -1, 100*scale
    assert fits(hi)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if fits(mid):
            hi = mid
        else:
            lo = mid
    assert fits(hi) and min(factors(hi)) > 0 and 0 < a <= 3
    net = sum(g*r*scale-c*r*r for (_, g, c), r in zip(terms, factors(hi)))
    n = int(a*100)
    assert n == a*100
    lean_input.append(f"theorem {name}At{n} : reaches {name} {hi} {n} {target} = true := by decide +kernel")
    return (net-error*scale**2)*10**6//(denom*scale**2)


def lower_checks():
    p = lower("p100", F(1), 736664)
    q = lower("p115", F(23, 20), 745642)
    r = lower("p200", F(2), 775382)
    e = lower("e300", F(3), 738991)
    # At a switch, certify the common height with BOTH neighboring tests.
    for num, end, peak, tests in [
        (100, 719531, 736938, [p]),
        (115, 726014, 746707, [p, q]),
        (125, 729094, 751809, [q]),
        (150, 734014, 759017, [q, r]),
        (175, 736570, 769445, [r]),
        (200, 737904, 775595, [r]),
        (225, 738600, 779073, [r]),
        (250, 738960, 780925, [r]),
        (275, 739143, 781797, [r]),
        (300, 739230, 782057, [r]),
    ]:
        a = F(num, 100)
        assert retime(e, a, end) >= end
        assert all(retime(proof, a, peak) >= peak for proof in tests)
        print("ratio", a, "lower E, P in millionths", end, peak)


# The quadrature is just a list of positive rational numbers.
RHO, DEG, NODE, SCALE = F(23, 20), 284, 10**24, 10**24
QUAD_ERR = F(2, 10**16)


def rule():
    pts = rows("rule")
    assert all(0 < x < NODE and w > 0 for x, w in pts)
    assert 2*sum(w for x, w in pts) == NODE
    assert all(i[0] < j[0] for i, j in zip(pts, pts[1:]))
    # Exact Chebyshev moments, scaling T_k by NODE**k.
    prev = [0]*len(pts)
    cur = [1]*len(pts)
    scale = 1
    err = F(0)
    for k in range(1, DEG+1):
        mult = 1 if k == 1 else 2
        prev, cur = cur, [mult*x*b - NODE**2*a
                          for (x, _), a, b in zip(pts, prev, cur)]
        scale *= NODE
        if k % 2 == 0:
            moment = F(2*sum(w*t for (_, w), t in zip(pts, cur)), NODE*scale)
            err += 2*abs(moment - F(1, 1-k*k))
    assert err + 4*RHO**(-DEG)/(RHO-1) < QUAD_ERR
    return [(-x, w) for x, w in reversed(pts)] + pts


def positive_bernstein(coef, depth):
    # de Casteljau subdivision, using twice the average and rescaling.
    if min(coef) > 0:
        return
    assert depth > 0
    left, right = [], []
    while coef:
        left.append(coef[0] << len(coef))
        right.append(coef[-1] << len(coef))
        coef = [a+b for a, b in zip(coef, coef[1:])]
    positive_bernstein(left, depth-1)
    positive_bernstein(right[::-1], depth-1)


def ellipse(poly):
    # Laurent coefficients of f'((w+1/w)/2). Combine opposite powers.
    n = 2*len(poly)-2
    laurent = [F(0)]*(n+1)
    for j, c in enumerate(poly):
        for r in range(j+1):
            laurent[2*r] += F((2*j+1)*c*comb(2*j, j-r), Q*4**j)
    harmonics = [c*(RHO**k+RHO**(-k)) if k else c
                 for k, c in enumerate(laurent)]
    assert sum(map(abs, harmonics)) < 6
    # Real part on the ellipse minus 1/20, polynomial in cos(theta).
    h = [F(-1, 20)] + [F(0)]*n
    prev, cur = [0]*(n+1), [1]+[0]*n
    for k, c in enumerate(harmonics):
        for j in range(k+1):
            h[j] += c*cur[j]
        prev, cur = cur, [(1 if k == 0 else 2)*(cur[j-1] if j else 0)
                          - prev[j] for j in range(n+1)]
    b = [sum(h[j]*F(comb(i, j), comb(n, j)) for j in range(i+1))
         for i in range(n+1)]
    denom = 1
    for t in b:
        denom *= t.denominator
    positive_bernstein([int(t*denom) for t in b], 10)


def samples(poly, pts):
    # Evaluate the odd polynomial and its derivative, flooring at SCALE.
    ellipse(poly)
    degree = len(poly)*2-1
    common = [c*NODE**(degree-2*j-1) for j, c in enumerate(poly)]
    den = Q*NODE**degree
    vals, deriv = [], []
    for x, _ in pts:
        f = df = 0
        for j in range(len(common)-1, -1, -1):
            f = f*x*x + common[j]
            df = df*x*x + (2*j+1)*common[j]
        vals.append(SCALE*f*x//den)
        deriv.append(SCALE*df*NODE//den)
    assert min(deriv) > 0
    inv = sum(w*(SCALE**3//(v*v)+1) for (_, w), v in zip(pts, deriv))
    force = PI_HI**2/12*(F(inv, NODE*SCALE)+400*QUAD_ERR)
    return vals, deriv, force


def ratio(first, second, pts):
    # The two off-diagonal triangles give equal contributions.
    f, df, _ = first
    g, dg, _ = second
    total = 0
    for i, (_, w) in enumerate(pts):
        a = 0
        for j in range(i):
            num, den = f[i]-f[j]+1, g[i]-g[j]-1
            assert den > 0 and num > 0
            a += pts[j][1]*(SCALE*num//den+1)
        b = SCALE*(df[i]+1)//dg[i]+1
        total += w*(2*a+w*b)
    return F(total, NODE**2*SCALE) + 240*QUAD_ERR


def upper(name, pts, horizon, target):
    data = rows(name)
    assert data[0][0] == 0 and data[-1][0] == horizon*Q
    t, *f = data[0]
    start = samples(f, pts)
    budget = start[2] if name == "hold" else F(0)
    segments = []
    if name == "hold":
        lean_input.append(f"theorem holdingCost : {ceil(budget*Q)} < 127323 * 10^9 := by decide +kernel")
    for u, *g in data[1:]:
        assert u > t and len(f) == len(g)
        stop = samples(g, pts)
        speed = [F(b-a, u-t) for a, b in zip(f, g)]
        sq = sum(v*w/(2*i+2*j+3) for i, v in enumerate(speed)
                 for j, w in enumerate(speed))
        force, rat = max(start[2], stop[2]), ratio(start, stop, pts)
        segments.append((u-t, ceil(force*Q), ceil(sq*Q), ceil(rat*Q)))
        cost = force + sq + (rat-1)*Q/(u-t)
        budget = max(budget, cost)
        t, f, start = u, g, stop
    radius = max(sum(r[1:]) for r in data) if name.startswith("peak") else sum(f)
    print(name, "radius x 10^14", radius, "squared speed <",
          budget*10**8//1+1, "x 10^-8")
    assert budget < F(127323, 100000) < 4/PI_HI
    assert radius <= target*Q
    assert int(horizon*100) == horizon*100
    lean_input.append(f"def {name} : List Segment := {literals(segments)}")
    lean_input.append(f"theorem {name}Cost : path {name} {int(horizon*100)} = true := by decide +kernel")
    radii = [sum(r[1:]) for r in data] if name.startswith("peak") else [radius]
    lean_input.append(f"theorem {name}Radius : ({radii} : List Nat).all "
                      f"(fun n => n ≤ {int(target*Q)}) = true := by decide +kernel")
    return F(radius, Q)


def upper_checks():
    pts = rule()
    upper("one", pts, F(1), F(729881, 10**6))
    upper("bridge", pts, F(23, 20), F(735411, 10**6))
    upper("hold", pts, F(68, 100), F(744629, 10**6))

    upper("peak1", pts, F(1), F(750162, 10**6))
    upper("peak15", pts, F(3, 2), F(774012, 10**6))
    upper("peak225", pts, F(9, 4), F(788457, 10**6))


def constants():
    assert F(803718, 10**6)**2 < PI_LO**3/48
    assert PI_HI**3/48 < F(803719, 10**6)**2
    for u, a, cap in [(F(841, 1000), F(2, 5), 744629),
                      (F(907, 1000), F(29, 50), 803719)]:
        assert u*u*PI_LO/4 > F(cap, 10**6)**2
        series = sum(u**j/j for j in range(2, 101))
        assert PI_HI*(series + u**101/(101*(1-u)))/8 < a


def small_cases():
    """Exact diagnostics, independent of the asymptotic claims."""
    from functools import lru_cache
    from itertools import product
    from random import Random

    # A two by two symmetric matrix has norm
    # (|a+c| + sqrt((a-c)^2+4*b^2))/2. Use integer comparisons.
    def inside(matrix):
        a, b, c = matrix
        gap = 3-abs(a+c)
        return gap >= 0 and (a-c)**2+4*b*b <= gap**2

    def move(matrix, fresh, sign):
        return tuple(a+sign*b for a, b in zip(matrix, fresh))

    choices = tuple(product((-1, 1), repeat=3))

    @lru_cache(None)
    def online(state, remaining, peak):
        if peak and not inside(state):
            return 0
        if remaining == 0:
            return int(inside(state))
        return sum(max(online(move(state, fresh, s), remaining-1, peak)
                       for s in (-1, 1)) for fresh in choices)

    zero = (0, 0, 0)
    offline = 0
    for stream in product(choices, repeat=4):
        states = {zero}
        for fresh in stream:
            states = {move(x, fresh, s) for x in states for s in (-1, 1)}
        offline += any(map(inside, states))
    counts = online(zero, 4, True), online(zero, 4, False), offline
    assert counts == (64, 1024, 1024)
    print("two by two, peak/end/offline success counts out of 4096", counts)

    # Compare the reduced kernel against every pair on the full signed list.
    rng = Random(1227)
    for m in range(1, 10):
        for _ in range(8):
            y = sorted(rng.sample(range(1, 10**13), m))
            x, z = (sorted(rng.choices(range(9), k=m)) for _ in range(2))
            total, div = pairs(y, x, z)
            yy, xx, zz = ([-v for v in reversed(a)]+a for a in (y, x, z))
            direct, flux = 0, [0]*(2*m)
            for i in range(2*m):
                for j in range(i):
                    gap = F(yy[i]-yy[j], Y)
                    a, d = xx[i]-xx[j], zz[i]-zz[j]
                    if a+d:
                        direct += int((a+d)/gap*(1-F(a-d, a+d)**2/16))
                    force = int((a+d)/gap**2)
                    flux[i] += force
                    flux[j] -= force
            assert total == direct and div == flux[m:]
    # Polynomial heat from the article, coefficients in increasing order.
    def heat(poly, t):
        m = len(poly)-1
        out = poly[:]
        term = poly[:]
        for k in range(1, m//2+1):
            term = [-F(t, 2*m*k)*j*(j-1)*term[j] for j in range(2, len(term))]
            for j, c in enumerate(term):
                out[j] += c
        return out

    for m in range(2, 12):
        for _ in range(6):
            poly = [rng.randrange(-8, 9) for _ in range(m)] + [1]
            assert heat(heat(poly, 2), 3) == heat(poly, 5)
        # Initial ties at zero. Compare with leading tridiagonal determinants.
        prev, cur = [1], [0, 1]
        for j in range(1, m):
            nxt = [0]+cur
            for i, c in enumerate(prev):
                nxt[i] -= F(3*j, m)*c
            prev, cur = cur, nxt
        assert cur == heat([0]*m+[1], 3)
    assert heat([-4, 0, 1], 10) == [-9, 0, 1]
    assert heat([0, -4, 0, 1], 5) == [0, -9, 0, 1]

    # Constant-slope test shapes have exactly known integrals.
    pts = rule()
    a, b = samples([Q], pts), samples([Q//2], pts)
    assert 2 <= ratio(a, b, pts) < 2+F(1, 10**12)
    assert PI_HI**2/3 <= b[2] < PI_HI**2/3+F(1, 10**12)
    print("small cases passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that all assertions are active.")
    check_pi()
    constants()
    small_cases()
    lower_checks()
    upper_checks()
    check_lean_data()
    print("All certificates passed. Lean input matches. Run Lean separately.")

