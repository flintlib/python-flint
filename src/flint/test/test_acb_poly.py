"""Tests for python-flint's `acb_poly` type."""

from __future__ import annotations

from flint import acb_series, ctx, acb, acb_poly, arb, arb_poly, fmpq, fmpq_poly, fmpz, fmpz_poly
from flint.test.helpers import is_close_acb, is_close_acb_poly as is_close, is_close_arb, raises


def test_acb_poly_constructor_and_basic() -> None:
    x = acb_poly([0, 1])
    p0 = acb_poly()
    assert len(p0) == 0
    assert p0.length() == 0
    assert p0.degree() == -1

    p = acb_poly([1, 2, 3])
    assert len(p) == 3
    assert p.length() == 3
    assert p.degree() == 2
    assert is_close(p, 3*x**2 + 2*x + 1)
    assert is_close_acb(p[-1], 0)
    assert p.repr() == "acb_poly([1.00000000000000, 2.00000000000000, 3.00000000000000])"

    q = acb_poly(p)
    assert q is not p
    assert is_close(q, p)

    assert is_close(acb_poly(5), acb_poly([5]))
    assert is_close(acb_poly(2 + 3j), acb_poly([acb(2, 3)]))
    assert is_close(acb_poly(arb_poly([1, 2])), 2*x + 1)
    assert is_close(acb_poly(fmpz_poly([1, 2])), 2*x + 1)
    assert is_close(acb_poly(fmpq_poly([1, fmpq(1, 2)])), 0.5*x + 1)

    mixed = acb_poly([1, 2.5, 3 + 4j, arb(4), fmpz(5), fmpq(7, 2), acb(1, -2)])
    assert is_close(mixed, (1 - 2j)*x**6 + 3.5*x**5 + 5*x**4 + 4*x**3 + (3 + 4j)*x**2 + 2.5*x + 1)

    assert raises(lambda: acb_poly([1, object()]), TypeError)  # type: ignore[list-item]


def test_acb_poly_setitem() -> None:
    p = acb_poly([1])
    p[3] = 5
    assert p.degree() == 3
    assert is_close_acb(p[3], 5)
    p[2] = acb(1.25, -0.5)
    assert is_close_acb(p[2], acb(1.25, -0.5))
    assert raises(lambda: p.__setitem__(-1, 1), ValueError)


def test_acb_poly_from_roots() -> None:
    x = acb_poly([0, 1])
    p = acb_poly.from_roots([0, 1, 2])
    assert is_close(p, x*(x - 1)*(x - 2))
    assert is_close_acb(p(0), 0)
    assert is_close_acb(p(1), 0)
    assert is_close_acb(p(2), 0)

    q = acb_poly.from_roots([1j, -1j])
    assert is_close(q, x**2 + 1)
    assert is_close_acb(q(1j), 0)
    assert is_close_acb(q(-1j), 0)

    one = acb_poly.from_roots([])
    assert one.degree() == 0
    assert is_close_acb(one[0], 1)


def test_acb_poly_evaluate() -> None:
    p = acb_poly([1, 2, 3])
    ys_fast = p.evaluate([0, 1, 2], algorithm="fast")
    ys_iter = p.evaluate([0, 1, 2], algorithm="iter")

    assert len(ys_fast) == 3
    assert is_close_acb(ys_fast[0], 1)
    assert is_close_acb(ys_fast[1], 6)
    assert is_close_acb(ys_fast[2], 17)

    assert len(ys_iter) == 3
    assert is_close_acb(ys_iter[0], 1)
    assert is_close_acb(ys_iter[1], 6)
    assert is_close_acb(ys_iter[2], 17)

    assert p.evaluate([], algorithm="fast") == []
    assert raises(lambda: p.evaluate([1], algorithm="bad"), AssertionError)


def test_acb_poly_interpolate() -> None:
    x = acb_poly([0, 1])
    xs = [0, 1, 2]
    ys = [1, 6, 17]

    p_fast = acb_poly.interpolate(xs, ys, algorithm="fast")
    p_newton = acb_poly.interpolate(xs, ys, algorithm="newton")
    p_bary = acb_poly.interpolate(xs, ys, algorithm="barycentric")

    assert is_close(p_fast, 3*x**2 + 2*x + 1)
    assert is_close(p_newton, 3*x**2 + 2*x + 1)
    assert is_close(p_bary, 3*x**2 + 2*x + 1)

    assert raises(lambda: acb_poly.interpolate([0], [1, 2]), ValueError)
    assert raises(lambda: acb_poly.interpolate([0], [1], algorithm="bad"), AssertionError)


def test_acb_poly_calculus_and_unary() -> None:
    x = acb_poly([0, 1])
    p = 3*x**2 + 2*x + 1
    assert is_close(p.derivative(), 6*x + 2)
    assert is_close(p.integral(), x**3 + x**2 + x)
    assert (+p) is p
    assert is_close(-p, -(3*x**2 + 2*x + 1))


def test_acb_poly_arithmetic_real_and_complex_coercions() -> None:
    x = acb_poly([0, 1])
    p = 3*x**2 + 2*x + 1

    assert is_close(p + 2, 3*x**2 + 2*x + 3)
    assert is_close(2 + p, 3*x**2 + 2*x + 3)
    assert is_close(p - 2, 3*x**2 + 2*x - 1)
    assert is_close(2 - p, -3*x**2 - 2*x + 1)
    assert is_close(p*2, 6*x**2 + 4*x + 2)
    assert is_close(2*p, 6*x**2 + 4*x + 2)

    assert is_close(p + 1j, 3*x**2 + 2*x + (1 + 1j))
    assert is_close((1 + 1j) + p, 3*x**2 + 2*x + (2 + 1j))
    assert is_close(p - 1j, 3*x**2 + 2*x + (1 - 1j))
    assert is_close((1 + 1j) - p, -3*x**2 - 2*x + 1j)
    assert is_close(p*(1 + 1j), (3 + 3j)*x**2 + (2 + 2j)*x + (1 + 1j))
    assert is_close((1 + 1j)*p, (3 + 3j)*x**2 + (2 + 2j)*x + (1 + 1j))

    assert is_close(p + fmpz(2), 3*x**2 + 2*x + 3)
    assert is_close(p + fmpq(1, 2), 3*x**2 + 2*x + 1.5)
    assert is_close(p + arb(1.25), 3*x**2 + 2*x + 2.25)
    assert is_close(p + acb(1, -2), 3*x**2 + 2*x + acb(2, -2))
    assert is_close(p + fmpz_poly([1, 1]), 3*x**2 + 3*x + 2)
    assert is_close(p + fmpq_poly([1, fmpq(1, 2)]), 3*x**2 + 2.5*x + 2)
    assert is_close(p + arb_poly([1, 1]), 3*x**2 + 3*x + 2)


def test_acb_poly_arithmetic_divmod_and_errors() -> None:
    x = acb_poly([0, 1])
    p = 3*x**2 + 2*x + 1
    d = x + 1

    q = p // d
    r = p % d
    q2, r2 = divmod(p, d)
    assert is_close(q, 3*x - 1)
    assert is_close(r, 2)
    assert is_close(q2, 3*x - 1)
    assert is_close(r2, 2)

    assert is_close(3 // d, 0)
    assert is_close(3 % d, 3)
    rq, rr = divmod(3, d)
    assert is_close(rq, 0)
    assert is_close(rr, 3)

    assert is_close(p // acb(2), 1.5*x**2 + x + 0.5)
    assert is_close(p % acb(2), 0)
    q3, r3 = divmod(p, acb(2))
    assert is_close(q3, 1.5*x**2 + x + 0.5)
    assert is_close(r3, 0)

    z = acb_poly([0])
    assert raises(lambda: p // z, ZeroDivisionError)
    assert raises(lambda: p % z, ZeroDivisionError)
    assert raises(lambda: divmod(p, z), ZeroDivisionError)


def test_acb_poly_arithmetic_unsupported_operands() -> None:
    p = acb_poly([1, 2, 3])
    assert raises(lambda: p + object(), TypeError)  # type: ignore[operator]
    assert raises(lambda: p - object(), TypeError)  # type: ignore[operator]
    assert raises(lambda: p * object(), TypeError)  # type: ignore[operator]
    assert raises(lambda: p // object(), TypeError)  # type: ignore[operator]
    assert raises(lambda: p % object(), TypeError)  # type: ignore[operator]
    assert raises(lambda: divmod(p, object()), TypeError)  # type: ignore[operator]
    assert raises(lambda: object() + p, TypeError)  # type: ignore[operator]
    assert raises(lambda: object() - p, TypeError)  # type: ignore[operator]
    assert raises(lambda: object() * p, TypeError)  # type: ignore[operator]
    assert raises(lambda: object() // p, TypeError)  # type: ignore[operator]
    assert raises(lambda: object() % p, TypeError)  # type: ignore[operator]
    assert raises(lambda: divmod(object(), p), TypeError)  # type: ignore[operator]


def test_acb_poly_truncate_shifts_pow() -> None:
    x = acb_poly([0, 1])
    p = 3*x**2 + 2*x + 1

    assert p.truncate(0).length() == 0
    assert is_close(p.truncate(-1), 0)
    assert is_close(p.truncate(2), 2*x + 1)
    assert is_close(p.truncate(5), p)
    assert is_close(p.left_shift(0), p)
    assert is_close(p.left_shift(2), x**2*p)
    assert is_close(p.right_shift(0), p)
    assert is_close(p.right_shift(2), 3)
    assert p.right_shift(6).length() == 0
    assert raises(lambda: p.left_shift(-1), ValueError)
    assert raises(lambda: p.right_shift(-1), ValueError)

    p3 = p**3
    assert is_close(p3, p*p*p)
    assert raises(lambda: pow(p, 2, 3), NotImplementedError)  # type: ignore[misc]


def test_acb_poly_call_paths() -> None:
    p = acb_poly([1, 2, 3])
    x = acb_poly([0, 1])

    assert is_close(p(acb_poly([1, 1])), 3*x**2 + 8*x + 6)
    assert is_close(p(fmpz_poly([1, 1])), 3*x**2 + 8*x + 6)
    assert is_close(p(fmpq_poly([1, 1])), 3*x**2 + 8*x + 6)
    assert is_close(p(arb_poly([1, 1])), 3*x**2 + 8*x + 6)

    assert is_close_acb(p(acb(2, 3)), acb(-10, 42))
    assert is_close_acb(p(2 + 3j), acb(-10, 42))
    assert is_close_acb(p(arb(2)), 17)
    assert is_close_acb(p(2), 17)
    assert is_close_acb(p(2.0), 17)
    assert is_close_acb(p(fmpz(2)), 17)
    assert is_close_acb(p(fmpq(1, 2)), 2.75)

    assert raises(lambda: p(object()), TypeError)  # type: ignore[call-overload]


def test_acb_poly_unique_fmpz_poly() -> None:
    p = acb_poly([1, 2, 3])
    q = acb_poly([1.1, 2, 3])
    assert p.unique_fmpz_poly() == fmpz_poly([1, 2, 3])
    assert q.unique_fmpz_poly() is None


def test_acb_poly_roots_and_complex_roots() -> None:
    x = acb_poly([0, 1])
    p = x**2 + 1
    rs0 = p.roots()
    assert len(rs0) == 2
    assert any(is_close_acb(r, 1j, tol=1e-5, max_width=1e-5) for r in rs0)
    assert any(is_close_acb(r, -1j, tol=1e-5, max_width=1e-5) for r in rs0)

    rs = p.roots(tol=1e-30, maxprec=128)
    assert len(rs) == 2
    assert any(is_close_acb(r, 1j, tol=arb("1e-20"), rel_tol=arb("1e-20")) for r in rs)
    assert any(is_close_acb(r, -1j, tol=arb("1e-20"), rel_tol=arb("1e-20")) for r in rs)
    assert is_close_acb(p(rs[0]), 0, tol=arb("1e-20"), rel_tol=arb("1e-20"))
    assert is_close_acb(p(rs[1]), 0, tol=arb("1e-20"), rel_tol=arb("1e-20"))

    rs2 = p.complex_roots(tol=1e-30, maxprec=128)
    assert len(rs2) == 2
    assert any(is_close_acb(r, 1j, tol=arb("1e-20"), rel_tol=arb("1e-20")) for r in rs2)
    assert any(is_close_acb(r, -1j, tol=arb("1e-20"), rel_tol=arb("1e-20")) for r in rs2)

    z = acb_poly()
    assert z.roots() == []
    assert z.complex_roots() == []

    squareful = x**2
    assert raises(lambda: squareful.roots(tol=1e-20, maxprec=128), ValueError)
    assert raises(lambda: (x**3 - 1).roots(tol=1e-30, maxprec=40), ValueError)


def test_acb_poly_root_bound() -> None:
    x = acb_poly([0, 1])
    p = x**2 + 1
    b = p.root_bound()
    assert is_close_arb(b, 1.4142135623730951, tol=1e-7, rel_tol=1e-7)
    assert (b >= 1) is True


def test_acb_poly_log_series() -> None:
    x = acb_poly([0, 1])
    assert is_close((1 + x).log_series(6), [0, 1, -fmpq(1, 2), fmpq(1, 3), -fmpq(1, 4), fmpq(1, 5)])
    assert is_close((2 + x).log_series(6), [0.6931471805599453, fmpq(1, 2), -fmpq(1, 8), fmpq(1, 24), -fmpq(1, 64), fmpq(1, 160)])
    # log(1) is exactly 0, so the length-1 result is the zero polynomial
    assert len((1 + x).log_series(1)) == 0
    for n in (1, 6, 20):
        assert len((2 + x).log_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (1 + x).log_series(n), ValueError)
    p = x.log_series(6)
    assert len(p) == 6 and all(not p[i].is_finite() for i in range(6))
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 20):
            ctx.cap, ctx.prec = n, 53
            for c0 in (1, 2):
                s = acb_series([c0, 1]).log()
                p = (c0 + x).log_series(n)
                for i in range(n):
                    assert is_close_acb(p[i], s[i])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_lgamma_series() -> None:
    x = acb_poly([0, 1])
    # lgamma(1 + x) = -euler*x + zeta(2)*x^2/2 - ...
    p = (1 + x).lgamma_series(3)
    assert is_close_acb(p[1], -0.5772156649015329)
    assert is_close_acb(p[2], 0.8224670334241132)
    for n in (2, 6, 20):
        assert len((3 + x).lgamma_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (1 + x).lgamma_series(n), ValueError)
    # pole at 0
    p = x.lgamma_series(4)
    assert not p[0].is_finite()
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 20):
            ctx.cap, ctx.prec = n, 100
            for c0 in (1, 3, 0.5):
                s = acb_series([c0, 1]).lgamma()
                p = (c0 + x).lgamma_series(n)
                for i in range(n):
                    assert is_close_acb(p[i], s[i])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_exp_series() -> None:
    x = acb_poly([0, 1])
    assert is_close(x.exp_series(5), [1, 1, fmpq(1, 2), fmpq(1, 6), fmpq(1, 24)])
    for n in (1, 6, 20):
        assert len((2 + x).exp_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: x.exp_series(n), ValueError)
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 20):
            ctx.cap, ctx.prec = n, 100
            for c0 in (0, 1, 3):
                s = acb_series([c0, 1]).exp()
                p = (c0 + x).exp_series(n)
                for i in range(n):
                    assert is_close_acb(p[i], s[i])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_gamma_series() -> None:
    x = acb_poly([0, 1])
    assert is_close((1 + x).gamma_series(4),
                    [1, -0.5772156649015329, 0.9890559953279726, -0.9074790760808862])
    for n in (1, 6, 20):
        assert len((2 + x).gamma_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (1 + x).gamma_series(n), ValueError)
    p = x.gamma_series(4)
    assert all(not p[i].is_finite() for i in range(4))
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 20):
            ctx.cap, ctx.prec = n, 100
            for c0 in (1, 2, 0.5):
                s = acb_series([c0, 1]).gamma()
                p = (c0 + x).gamma_series(n)
                for i in range(n):
                    assert is_close_acb(p[i], s[i])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_rgamma_series() -> None:
    x = acb_poly([0, 1])
    assert is_close((1 + x).rgamma_series(4),
                    [1, 0.5772156649015329, -0.6558780715202539, -0.04200263503409524])
    for n in (1, 6, 20):
        assert len((2 + x).rgamma_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (1 + x).rgamma_series(n), ValueError)
    # 1/gamma is entire with a zero at 0
    p = x.rgamma_series(4)
    assert is_close(p, [0, 1, 0.5772156649015329, -0.6558780715202539])
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 20):
            ctx.cap, ctx.prec = n, 100
            for c0 in (0, 1, 2, 0.5):
                s = acb_series([c0, 1]).rgamma()
                p = (c0 + x).rgamma_series(n)
                for i in range(n):
                    assert is_close_acb(p[i], s[i])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_digamma_series() -> None:
    x = acb_poly([0, 1])
    assert is_close((1 + x).digamma_series(4),
                    [-0.5772156649015329, 1.6449340668482264,
                     -1.2020569031595942, 1.0823232337111382])
    for n in (1, 6, 20):
        assert len((2 + x).digamma_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (1 + x).digamma_series(n), ValueError)
    # pole at 0
    p = x.digamma_series(4)
    assert all(not p[i].is_finite() for i in range(4))
    old_prec = ctx.prec
    try:
        ctx.prec = 100
        for n in (1, 6, 20):
            # d/dx lgamma(f) = digamma(f) * f'
            for f in (1 + x, 2 + x, 0.5 + x, 1 + x + x**2):
                d = f.lgamma_series(n + 1).derivative()
                q = (f.digamma_series(n) * f.derivative()).truncate(n)
                for i in range(n):
                    assert is_close_acb(q[i], d[i])
    finally:
        ctx.prec = old_prec


def test_acb_poly_sin_cos_series() -> None:
    x = acb_poly([0, 1])
    s, c = x.sin_cos_series(6)
    assert is_close(s, [0, 1, 0, -fmpq(1, 6), 0, fmpq(1, 120)])
    assert is_close(c, [1, 0, -fmpq(1, 2), 0, fmpq(1, 24), 0])
    for n in (1, 6, 20):
        s, c = (1 + x).sin_cos_series(n)
        assert len(s) == n and len(c) == n
    for n in (0, -1, -5):
        assert raises(lambda: x.sin_cos_series(n), ValueError)
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 20):
            ctx.cap, ctx.prec = n, 100
            for c0 in (0, 1, 2, 0.5):
                S, C = acb_series([c0, 1]).sin_cos()
                s, c = (c0 + x).sin_cos_series(n)
                for i in range(n):
                    assert is_close_acb(s[i], S[i])
                    assert is_close_acb(c[i], C[i])
            # sin^2 + cos^2 = 1
            f = 1 + x + x**2
            s, c = f.sin_cos_series(n)
            one = (s * s + c * c).truncate(n)
            assert is_close(one, [1])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_zeta_series() -> None:
    x = acb_poly([0, 1])
    assert is_close((2 + x).zeta_series(4),
                    [1.6449340668482264, -0.9375482543158437,
                     0.9946401171494505, -1.0000243004738408])
    # Hurwitz zeta: zeta(s, 2) = zeta(s) - 1
    assert is_close((2 + x).zeta_series(4, a=2),
                    [0.6449340668482264, -0.9375482543158437,
                     0.9946401171494505, -1.0000243004738408])
    # Deflated zeta around s = 1: coefficients (-1)^k gamma_k / k!
    assert is_close((1 + x).zeta_series(4, deflate=True),
                    [0.5772156649015329, 0.07281584548367672,
                     -0.004845181596436159, -0.0003423057367172243])
    # Simple pole at s = 1 without deflation
    p = (1 + x).zeta_series(4)
    assert all(not p[i].is_finite() for i in range(4))
    for n in (1, 6, 20):
        assert len((2 + x).zeta_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (2 + x).zeta_series(n), ValueError)
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 12):
            ctx.cap, ctx.prec = n, 100
            for c0 in (2, 3, 0.5, -1, acb(0.5, 14.134725141734693)):
                for a in (1, 2.5):
                    S = acb_series([c0, 1]).zeta(a)
                    p = (c0 + x).zeta_series(n, a)
                    for i in range(n):
                        assert is_close_acb(p[i], S[i])
            S = acb_series([1, 1]).zeta(deflate=True)
            p = (1 + x).zeta_series(n, deflate=True)
            for i in range(n):
                assert is_close_acb(p[i], S[i])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_lambertw_series() -> None:
    x = acb_poly([0, 1])
    # W(x) = x - x^2 + 3/2 x^3 - 8/3 x^4 + 125/24 x^5 - ...
    assert is_close(x.lambertw_series(5),
                    [0, 1, -1, fmpq(3, 2), -fmpq(8, 3)])
    assert is_close((1 + x).lambertw_series(4),
                    [0.5671432904097838, 0.3618962566348892,
                     -0.10727032314107185, 0.04561142071360023])
    for n in (1, 6, 20):
        assert len((1 + x).lambertw_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (1 + x).lambertw_series(n), ValueError)
    assert raises(lambda: (1 + x).lambertw_series(3, 1.5), TypeError)
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 12):
            ctx.cap, ctx.prec = n, 100
            for c0 in (0.5, 1, 2, acb(1, 2)):
                for k in (0, 1, -1, 2):
                    S = acb_series([c0, 1]).lambertw(k)
                    p = (c0 + x).lambertw_series(n, k)
                    for i in range(n):
                        assert is_close_acb(p[i], S[i])
            # W(z) exp(W(z)) = z
            f = 1 + x + x**2
            w = f.lambertw_series(n)
            e = w.exp_series(n)
            expected = [1, 1, 1][:n] + [0] * max(n - 3, 0)
            assert is_close((w * e).truncate(n), expected)
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_polylog_series() -> None:
    x = acb_poly([0, 1])
    # Li_s(1/2) expanded around s = 2
    assert is_close((2 + x).polylog_series(0.5, 4),
                    [0.5822405264650125, -0.06731475969639213,
                     0.030004056951975987, -0.00992472584381036])
    # Li_s(-1) at s = 2 is -pi^2/12
    assert is_close((2 + x).polylog_series(-1, 1), [-0.8224670334241132])
    for n in (1, 6, 20):
        assert len((2 + x).polylog_series(0.5, n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (2 + x).polylog_series(0.5, n), ValueError)
    # Pole at s = 1, z = 1
    p = (1 + x).polylog_series(1, 3)
    assert all(not p[i].is_finite() for i in range(3))
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in (1, 6, 12):
            ctx.cap, ctx.prec = n, 100
            for c0 in (2, 0.5, 0, acb(1, 2)):
                for z in (0.5, acb(0.3, 0.4), -1):
                    S = acb_series.polylog(acb_series([c0, 1]), z)
                    p = (c0 + x).polylog_series(z, n)
                    for i in range(n):
                        assert is_close_acb(p[i], S[i])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_acb_poly_real_imag() -> None:
    p = acb_poly([1 + 2j, 3 - 4j, 5])
    assert isinstance(p.real, arb_poly)
    assert isinstance(p.imag, arb_poly)
    assert [float(c) for c in p.real.coeffs()] == [1.0, 3.0, 5.0]
    # trailing zero coefficient is trimmed
    assert [float(c) for c in p.imag.coeffs()] == [2.0, -4.0]
    assert len(acb_poly().real) == 0
    assert len(acb_poly().imag) == 0
