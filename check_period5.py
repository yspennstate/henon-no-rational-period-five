"""Exact checks for the period-five argument (standard library only).

1. Branches at infinity: for the sign patterns with one negative, two adjacent negatives and two
   nonadjacent negatives, solve U_i^2 = 1 + t(U_{i+1} - U_{i-1}) by power series, print the sums of
   the coefficients, the expansion of q = S^2 + c with S = (sum U_i)/t and c = -1/t^2, and the
   Laurent coefficients of f = 8 S^2 q (q+6) - 9 (q^3 + 8 q^2 + 20 q + 40) through t^0.
2. The algebra Y^2 = f(X) for X = q/2, Y = q(q+6)S/6.
3. Point counts and #J(F_p) for Y^2 = X(X+3)(X^3+4X^2+5X+5) at p = 7, 11, 19.
4. Squares of units in Z[theta]/4, theta^3 + 4 theta^2 + 5 theta + 5 = 0, and the reductions of
   eta = theta + 3, rho = (-3-theta)(25-theta)(28-theta) and eta*rho.
5. Local data at 2 for X = 25, 28, and the mod-8 projection table.
"""
from fractions import Fraction as Fr

N = 12  # series order in t


def branch(eps):
    b = [[Fr(0)] * (N + 1) for _ in range(5)]
    for i in range(5):
        b[i][0] = Fr(eps[i])
    for j in range(1, N + 1):
        for i in range(5):
            conv = sum(b[i][h] * b[i][j - h] for h in range(1, j))
            b[i][j] = (b[(i + 1) % 5][j - 1] - b[(i - 1) % 5][j - 1] - conv) / (2 * eps[i])
    # check the equations to order N
    for i in range(5):
        for j in range(N + 1):
            lhs = sum(b[i][h] * b[i][j - h] for h in range(j + 1))
            rhs = (1 if j == 0 else 0) + (b[(i + 1) % 5][j - 1] - b[(i - 1) % 5][j - 1] if j >= 1 else 0)
            assert lhs == rhs
    return b


def lmul(a, b, top):
    out = {}
    for p, x in a.items():
        for r, y in b.items():
            if p + r <= top:
                out[p + r] = out.get(p + r, 0) + x * y
    return out


def ladd(*args):
    out = {}
    for a in args:
        for p, x in a.items():
            out[p] = out.get(p, 0) + x
    return out


def lscale(a, k):
    return {p: k * x for p, x in a.items()}


def analyse(name, eps):
    b = branch(eps)
    sums = [sum(b[i][j] for i in range(5)) for j in range(N + 1)]
    print(name, "eps", eps)
    print("  coefficient sums j=0..6:", [str(x) for x in sums[:7]])
    S = {j - 1: sums[j] for j in range(N + 1)}  # S = sum U_i / t
    c = {-2: Fr(-1)}
    S2 = lmul(S, S, 4)
    q = ladd(S2, c)
    qs = sorted((p, x) for p, x in q.items() if x != 0 and p <= 4)
    print("  q =", " + ".join("(%s)t^%d" % (x, p) for p, x in qs))
    q2 = lmul(q, q, 8)
    q3 = lmul(q2, q, 8)
    lhs = lscale(lmul(lmul(S2, q, 8), ladd(q, {0: Fr(6)}), 8), 8)
    rhs = lscale(ladd(q3, lscale(q2, 8), lscale(q, 20), {0: Fr(40)}), 9)
    f = ladd(lhs, lscale(rhs, -1))
    lo = min(p for p in f)
    coeffs = [(p, f.get(p, 0)) for p in range(lo, 1)]
    print("  f coefficients t^%d..t^0:" % lo, [str(x) for _, x in coeffs])
    assert all(x == 0 for _, x in coeffs), name
    if all(p >= 0 for p, x in q.items() if x != 0):
        print("  limits at t=0: lhs", lhs.get(0, 0), "rhs", rhs.get(0, 0))


analyse("one negative", (-1, 1, 1, 1, 1))
analyse("two adjacent", (-1, -1, 1, 1, 1))
analyse("two nonadjacent", (-1, 1, -1, 1, 1))

# 2. Y^2 = f(X) with X = q/2, Y = q(q+6)S/6, using S^2 = 9(q^3+8q^2+20q+40)/(8q(q+6)).
#    Compare coefficients: Y^2 = q(q+6)(q^3+8q^2+20q+40)/32 as a polynomial in q equals f(q/2).
def pmul(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


lhs = [x / 32 for x in pmul(pmul([0, 1], [6, 1]), [40, 20, 8, 1])]  # coefficients in q, low to high
fX = pmul(pmul([0, 1], [3, 1]), [5, 5, 4, 1])  # f(X) = X(X+3)(X^3+4X^2+5X+5)
rhs = [Fr(c, 2**k) for k, c in enumerate(fX)]  # f(q/2)
assert lhs == rhs, (lhs, rhs)
print("f(X) =", fX, "; Y^2 = f(X) identity: ok (coefficients)")
assert 9 * 40 != 0 and 9 * ((-6) ** 3 + 8 * 36 - 120 + 40) == -72
print("q = 0 and q = -6 excluded by (1): ok")
for r in range(7):
    assert (r**3 + 8 * r**2 + 20 * r + 40) % 7 != 0
print("q^3+8q^2+20q+40 has no root mod 7: ok")


# 3. point counts
def fpoly(x, p):
    return x * (x + 3) * (x**3 + 4 * x**2 + 5 * x + 5) % p


def count_fp(p):
    sq = {(x * x) % p for x in range(1, p)}
    n = 1
    for x in range(p):
        v = fpoly(x, p)
        n += 1 if v == 0 else (2 if v in sq else 0)
    return n


def count_fp2(p):
    # F_{p^2} = F_p[i]/(i^2 - nr), nr a nonresidue
    nr = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1)

    def mul(a, b):
        return ((a[0] * b[0] + nr * a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p)

    def add(a, b):
        return ((a[0] + b[0]) % p, (a[1] + b[1]) % p)

    els = [(a, b) for a in range(p) for b in range(p)]
    squares = {}
    for e in els:
        s = mul(e, e)
        squares[s] = squares.get(s, 0) + 1
    n = 1
    for x in els:
        x2 = mul(x, x)
        g = add(add(add(mul(x2, x), mul((4, 0), x2)), mul((5, 0), x)), (5, 0))
        v = mul(mul(x, add(x, (3, 0))), g)
        n += squares.get(v, 0)
    return n


orders = []
for p in (7, 11, 19):
    n1, n2 = count_fp(p), count_fp2(p)
    nj = (n1 * n1 + n2) // 2 - p
    orders.append(nj)
    print("p=%d N1=%d N2=%d #J=%d" % (p, n1, n2, nj))
from math import gcd
print("gcd of #J(F_p):", gcd(gcd(orders[0], orders[1]), orders[2]))


# 4. Z[theta]/4 with theta^3 = -4theta^2 - 5theta - 5
def tmul(a, b, m=4):
    r = [0] * 5
    for i in range(3):
        for j in range(3):
            r[i + j] += a[i] * b[j]
    for k in (4, 3):
        # theta^k = theta^(k-3) * (-4 theta^2 - 5 theta - 5)
        c = r[k]
        r[k] = 0
        r[k - 1] += -4 * c
        r[k - 2] += -5 * c
        r[k - 3] += -5 * c
    return tuple(x % m for x in r[:3])


units_sq = set()
for a in range(2):
    for b_ in range(2):
        for c_ in range(2):
            if (a, b_, c_) == (0, 0, 0):
                continue
            for lift in [(a + 2 * x, b_ + 2 * y, c_ + 2 * z) for x in range(2) for y in range(2) for z in range(2)]:
                units_sq.add(tmul(lift, lift))
print("unit squares mod 4 (coefficients of 1, theta, theta^2):", sorted(units_sq))


def tfrom(n, m=4):  # n - theta
    return (n % m, (-1) % m, 0)


eta = (3, 1, 0)
rho = tmul(tmul(tfrom(-3), tfrom(25)), tfrom(28))
er = tmul(eta, rho)
for nm, v in (("eta", eta), ("rho", rho), ("eta*rho", er)):
    print("  %s mod 4 = %s, square: %s" % (nm, v, v in units_sq))
    assert v not in units_sq


# 5. local data at 2
def two_odd(n):
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v, n


for X in (25, 28):
    fval = X * (X + 3) * (X**3 + 4 * X**2 + 5 * X + 5)
    v, odd = two_odd(fval)
    print("X=%d f(X)=%d v2=%d odd part mod 8=%d" % (X, fval, v, odd % 8))
    assert v % 2 == 0 and odd % 8 == 1


def cls8(n):
    v, odd = two_odd(abs(n))
    assert v % 2 == 0
    return (odd * (1 if n > 0 else -1)) % 8


rows = {"d0": (15, 3), "d-3": (-3, 3), "d25": (25, 28), "d28": (28, 31)}
for k, (a, b2) in rows.items():
    print("  %s projects to (%d, %d)" % (k, cls8(a), cls8(b2)))
# rank of the four projections in (Z/8)^x x (Z/8)^x, written additively over F_2
def vec(a, b2):
    def e(r):
        return ((1 if r in (3, 7) else 0), (1 if r in (5, 7) else 0))
    return e(cls8(a)) + e(cls8(b2))


M = [vec(*rows[k]) for k in rows]
rank = 0
M = [list(r) for r in M]
for col in range(4):
    piv = next((i for i in range(rank, 4) if M[i][col]), None)
    if piv is None:
        continue
    M[rank], M[piv] = M[piv], M[rank]
    for i in range(4):
        if i != rank and M[i][col]:
            M[i] = [(x + y) % 2 for x, y in zip(M[i], M[rank])]
    rank += 1
print("rank of the local projections:", rank)
assert rank == 4

# 6. Arithmetic of f, g and k = Q(theta)
def disc_monic(cs):
    """Discriminant of a monic integer polynomial (coefficients low to high) via the resultant with its derivative."""
    n = len(cs) - 1
    d = [k * cs[k] for k in range(1, n + 1)]

    def res(a, b):  # Sylvester determinant, exact
        m, k = len(a) - 1, len(b) - 1
        size = m + k
        M = [[Fr(0)] * size for _ in range(size)]
        ar, br = a[::-1], b[::-1]
        for i in range(k):
            for j, x in enumerate(ar):
                M[i][i + j] = Fr(x)
        for i in range(m):
            for j, x in enumerate(br):
                M[k + i][i + j] = Fr(x)
        det = Fr(1)
        for col in range(size):
            piv = next((r for r in range(col, size) if M[r][col] != 0), None)
            if piv is None:
                return Fr(0)
            if piv != col:
                M[col], M[piv] = M[piv], M[col]
                det = -det
            det *= M[col][col]
            for r in range(col + 1, size):
                fct = M[r][col] / M[col][col]
                for cc in range(col, size):
                    M[r][cc] -= fct * M[col][cc]
        return det
    sign = (-1) ** (n * (n - 1) // 2)
    return sign * res(cs, d)


g = [5, 5, 4, 1]
fcoef = pmul(pmul([0, 1], [3, 1]), g)  # f(X) = X(X+3)g(X)
print("disc g =", disc_monic(g), " disc f =", disc_monic(fcoef))
assert disc_monic(g) == -255 and disc_monic(fcoef) == -(3**3) * 5**3 * 17


def roots_mod(cs, p):
    return [x for x in range(p) if sum(c * x**i for i, c in enumerate(cs)) % p == 0]


def deriv_at(cs, x, p):
    return sum(i * c * x ** (i - 1) for i, c in enumerate(cs) if i) % p


for p in (2, 7):
    assert roots_mod(g, p) == []
print("g has no root mod 2 or mod 7, so it is irreducible over Q and over Q_2: ok")
for p in (3, 5, 17):
    rs = roots_mod(g, p)
    print("  g mod %d: roots %s, double roots %s" % (p, rs, [r for r in rs if deriv_at(g, r, p) == 0]))
print("roots of f mod 3:", roots_mod(fcoef, 3), " mod 5:", roots_mod(fcoef, 5), " mod 17:", roots_mod(fcoef, 17))


def gval(a):
    return sum(c * a**i for i, c in enumerate(g))


# for monic cubic g with root theta: N(a - theta) = g(a), N(theta - a) = -g(a)
print("N(theta+1) =", -gval(-1), " N(theta+2) =", -gval(-2), " N(-theta) =", gval(0), " N(eta)=N(theta+3) =", -gval(-3))
assert (-gval(-1), -gval(-2), gval(0), -gval(-3)) == (-3, -3, 5, 1)
print("N(25-theta) =", gval(25), " N(28-theta) =", gval(28), " (odd, so these are 2-adic units)")
import math
mink = (4 / math.pi) * (math.factorial(3) / 27) * math.sqrt(255)
print("Minkowski bound %.4f" % mink)
assert mink < 5
# images of the two Weierstrass classes: at the root a, f'(a); at another root alpha, a - alpha
fp0 = 3 * gval(0)
fpm3 = (-3) * gval(-3)
print("f'(0) =", fp0, " f'(-3) =", fpm3, " so d0 = (15, 3, -theta), d_-3 = (-3, 3, -3-theta)")
assert (fp0, fpm3) == (15, 3)

# 7. Second proof of the identity: (x1 - x0) * H lies in the ideal of the cycle equations.
#    Polynomials in x0..x4 and c with integer coefficients, as dicts {exponent tuple (e0..e4, ec): coefficient}.
#    Rewrite x_i^2 -> x_{i+1} - x_{i-1} - c until no x_i has exponent 2 or more; each step lowers the x-degree.
def padd(a, b, k=1):
    r = dict(a)
    for m, v in b.items():
        r[m] = r.get(m, 0) + k * v
        if r[m] == 0:
            del r[m]
    return r


def ppmul(a, b):
    r = {}
    for m1, v1 in a.items():
        for m2, v2 in b.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            r[m] = r.get(m, 0) + v1 * v2
    return {m: v for m, v in r.items() if v}


def var(i):
    e = [0] * 6
    e[i] = 1
    return {tuple(e): 1}


ONE = {(0,) * 6: 1}
CC = var(5)
Sx = {}
for i in range(5):
    Sx = padd(Sx, var(i))
qx = padd(ppmul(Sx, Sx), CC)
qx2 = ppmul(qx, qx)
qx3 = ppmul(qx2, qx)
Hx = padd(ppmul(ppmul(ppmul(Sx, Sx), qx), padd(qx, {(0,) * 6: 6})), {}, 1)
Hx = {m: 8 * v for m, v in Hx.items()}
rhs = padd(padd(padd(qx3, qx2, 8), qx, 20), {(0,) * 6: 40})
Hx = padd(Hx, rhs, -9)
target = ppmul(padd(var(1), var(0), -1), Hx)
n_in = len(target)


def reduce_poly(P):
    P = dict(P)
    steps = 0
    while True:
        m = next((m for m in P if any(m[i] >= 2 for i in range(5))), None)
        if m is None:
            return P, steps
        v = P.pop(m)
        i = next(i for i in range(5) if m[i] >= 2)
        rest = list(m)
        rest[i] -= 2
        rest = {tuple(rest): v}
        repl = padd(padd(var((i + 1) % 5), var((i - 1) % 5), -1), CC, -1)
        P = padd(P, ppmul(rest, repl))
        steps += 1


R, steps = reduce_poly(target)
print("(x1-x0)*H: %d monomials, %d rewriting steps, %d terms left" % (n_in, steps, len(R)))
assert not R
# control: H itself does not reduce to zero (it is not in the ideal: constant cycles have H = -360 at c = 0)
R0, _ = reduce_poly(Hx)
print("control: H alone leaves %d terms (nonzero, as it must)" % len(R0))
assert R0
print("ALL CHECKS PASSED")
