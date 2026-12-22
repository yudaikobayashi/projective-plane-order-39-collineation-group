# Arithmetic checks for the paper on a projective plane of order 39.
# Standard library only. Every number printed here is also derived by hand in the paper.
from fractions import Fraction
import random

n = 39
v = n * n + n + 1  # 1561


def factor(m):
    m = abs(m)
    f = {}
    p = 2
    while p * p <= m:
        while m % p == 0:
            f[p] = f.get(p, 0) + 1
            m //= p
        p += 1
    if m > 1:
        f[m] = f.get(m, 0) + 1
    return f


def isprime(m):
    return m > 1 and factor(m) == {m: 1}


def ordmod(q, p):
    k, x = 1, q % p
    while x != 1:
        x = x * q % p
        k += 1
    return k


def sqfree(a):
    s = 1 if a > 0 else -1
    for p, e in factor(a).items():
        if e % 2:
            s *= p
    return s


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def hilbert(a, b, p):
    """Hilbert symbol (a,b)_p for non-zero integers a, b; p a prime or -1 (the real place)."""
    if p == -1:
        return -1 if (a < 0 and b < 0) else 1

    def split(x):
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        return e, x

    al, u = split(a)
    be, w = split(b)
    if p != 2:
        r = -1 if (al * be * ((p - 1) // 2)) % 2 else 1
        return r * legendre(u, p) ** be * legendre(w, p) ** al
    eps = lambda x: ((x - 1) // 2) % 2
    om = lambda x: ((x * x - 1) // 8) % 2
    u %= 8
    w %= 8
    e = eps(u) * eps(w) + al * om(w) + be * om(u)
    return -1 if e % 2 else 1


def hasse(diag, p):
    c = 1
    for i in range(len(diag)):
        for j in range(i + 1, len(diag)):
            c *= hilbert(diag[i], diag[j], p)
    return c


def reduce_form(pairs):
    """Expand a list of (value, multiplicity) into a diagonal form (square-free entries)."""
    out = []
    for val, cnt in pairs:
        out += [sqfree(val)] * cnt
    return out


def isometric(f, g):
    """Positive definite diagonal forms over Q (lists of positive integers)."""
    if len(f) != len(g):
        return False
    df, dg = 1, 1
    for a in f:
        df = sqfree(df * a)
    for a in g:
        dg = sqfree(dg * a)
    if df != dg:
        return False
    primes = {2}
    for a in f + g:
        primes |= set(factor(a))
    return all(hasse(f, p) == hasse(g, p) for p in primes)


def selftest():
    random.seed(1)
    for _ in range(300):
        a = random.choice([-1, 1]) * random.randint(1, 3000)
        b = random.choice([-1, 1]) * random.randint(1, 3000)
        ps = [-1, 2] + list(set(factor(a)) | set(factor(b)))
        prod = 1
        for p in set(ps):
            prod *= hilbert(a, b, p)
        assert prod == 1, (a, b)
    assert isometric([1, 1], [2, 2])
    assert not isometric([1, 1], [3, 3])
    assert isometric([1, 1, 1, 1], [7, 7, 7, 7])  # 7 is a sum of four squares
    print("self-test (product formula, small isometries): ok")


def notnorm_witness(p):
    """Primes q | 39, q != p, with -1 in <q mod p>: then 39 is not a norm from Q(zeta_p) to its real subfield."""
    return [q for q in (3, 13) if q != p and ordmod(q, p) % 2 == 0]


def section_types():
    print("\n[1] Collineations of prime order: candidate fixed structures, m = (v - f)/p, parity test")
    cands = {}
    def add(p, name, f):
        cands.setdefault(p, []).append((name, f))
    primes = set()
    for m in range(2, 6):
        for p in factor(n - m):
            if p != 2:
                add(p, "subplane of order %d" % m, m * m + m + 1)
    for p in factor(n - 1):
        if p != 2:
            for a in range(2, n + 2):
                if (a - (n + 1)) % p == 0:
                    add(p, "C plus %d points of a line" % a, a + 1)
    for p in factor(n + 1):
        if p != 2:
            add(p, "antiflag", 1)
    for p in factor(n):
        for a in range(1, n + 2):
            if (a - 1) % p == 0:
                add(p, "flag type F_%d" % a + (" (elation)" if a == n + 1 else ""), a)
    for p in factor(v):
        add(p, "no fixed point", 0)
    for p in sorted(cands):
        w = notnorm_witness(p)
        print(" p = %d: ord_p(3) = %s, ord_p(13) = %s, 39 not a norm via %s" % (
            p, ordmod(3, p) if p != 3 else "-", ordmod(13, p) if p != 13 else "-", w if w else "none"))
        for name, f in cands[p]:
            assert (v - f) % p == 0
            m = (v - f) // p
            verdict = "excluded (m odd)" if (m % 2 and w) else "allowed"
            print("    %-34s f = %4d  m = %4d  %s" % (name, f, m, verdict))


def section_sylow2():
    print("\n[2] Sylow 2: |S| = 16 would give phi = <8>^5 + <16>^95")
    phi = reduce_form([(8, 5), (16, 95)])
    print("  39*phi isometric to phi:", isometric([n * a for a in phi], phi))
    print("  (39,2)_3 =", hilbert(39, 2, 3), " (39,2)_13 =", hilbert(39, 2, 13))


def section_dihedral():
    print("\n[3] Dihedral groups <y> x| <sigma>, sign character with kernel <y> (Lemma sign of the order-15 paper)")
    tests = [
        ("order 19, triangle, sigma fixes 3 vertices", [(38, 22)], [(38, 22)]),
        ("order 19, triangle, sigma fixes 1 vertex", [(2, 1), (38, 21)], [(2, 1), (38, 21)]),
        ("order 3, elation with axis a", [(6, 253)], [(2, 19), (6, 234)]),
        ("order 13, elation with axis a", [(26, 58)], [(2, 19), (26, 39)]),
    ]
    for name, P, L in tests:
        fp = reduce_form(P)
        fl = reduce_form(L)
        print("  %-45s dim %d/%d  39*phi_P ~ phi_L: %s" % (name, len(fp), len(fl), isometric([n * a for a in fp], fl)))
    print("  Z38 (homology of order 19 with Y on a, C on b, and sigma): m =", 2 + 39, "(odd)")


def section_counts():
    print("\n[4] Counting arguments")
    print("  elements of order 25: 25 | 1540 or 1560?", 1540 % 25 == 0, 1560 % 25 == 0)
    print("  elements of order 49: 49 | 1540?", 1540 % 49 == 0)
    print("  elements of order 361: 361 | 1558 or 1520?", 1558 % 361 == 0, 1520 % 361 == 0)
    print("  elements of order 27: 27 | 1548 (P3) or 27 | 1521 (off the line)?", 1548 % 27 == 0, 1521 % 27 == 0)
    print("  elements of order 9: w^3 = F_a needs a = 1 mod 3 and 9 | 1561 - a:",
          [a for a in range(1, 41, 3) if (v - a) % 9 == 0], "; P3: 9 | 1548:", 1548 % 9 == 0)
    print("  elements of order 169: w^13 = F_a needs 169 | 1561 - a:", [a for a in (1, 14, 27, 40) if (v - a) % 169 == 0])
    print("  Z7^2: 49 | 1561 - 8*21 = %d?" % (v - 168), (v - 168) % 49 == 0)
    print("  Z5^2 with all 24 elements fixing 21 points: (1561 + 24*21)/25 =", Fraction(v + 24 * 21, 25))
    for k in range(1, 5):
        print("  Z3^%d with all elements planar: number of orbits 13 + 1548/3^%d =" % (k, k), Fraction(1548, 3 ** k) + 13)
    print("  3-group: 36 as a sum of powers of 3 that are >= 27:", any(27 * x + 81 * y == 36 for x in range(3) for y in range(2)))
    print("  Sylow 13, |T| = 13^3: sum of a_i = 40 + 13 f with f in {14, 27, 40}:")
    for name, s in (("(i) 13 elations + a*", None), ("(ii) 12 elations + F_14 + F_27", 12 * 40 + 14 + 27)):
        if s is None:
            for a in (1, 14, 27, 40):
                t = 13 * 40 + a - 40
                print("     %s, a* = %d: f = %s" % (name, a, Fraction(t, 13)))
        else:
            print("     %s: f = %s" % (name, Fraction(s - 40, 13)))
    print("  Lemma A: 1 + 40*12 =", 1 + 40 * 12, "> 169")


def section_q():
    print("\n[5] Theorem S: q = r^f with r odd in pi(G), f odd, q = +-3 mod 8, r^f within the Sylow bound, q > 3")
    bound = {3: 81, 5: 25, 7: 7, 13: 169, 17: 17, 19: 361, 37: 37}
    for r in sorted(bound):
        f = 1
        while r ** f <= bound[r]:
            q = r ** f
            if f % 2 == 1 and q % 8 in (3, 5) and q > 3:
                o = q * (q * q - 1) // 2
                fac = factor(o)
                ok = set(fac) <= {2, 3, 5, 7, 13, 17, 19, 37}
                print("  q = %3d  |PSL(2,q)| = %6d = %s  primes allowed: %s  7 or 37 divides: %s" % (
                    q, o, "*".join("%d^%d" % (p, e) if e > 1 else str(p) for p, e in sorted(fac.items())), ok,
                    7 in fac or 37 in fac))
            f += 1
    print("  orbits of PSL(2,5) and PSL(2,19) on 40 points, lengths 20 or 40: 60/40, 3420/40 integral?",
          60 % 40 == 0, 3420 % 40 == 0)


if __name__ == "__main__":
    selftest()
    section_types()
    section_sylow2()
    section_dihedral()
    section_counts()
    section_q()
