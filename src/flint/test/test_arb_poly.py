"""Tests for python-flint's `arb_poly` type."""

from __future__ import annotations

from flint import arb_series, ctx, acb, acb_poly, arb, arb_poly, fmpq, fmpq_poly, fmpz, fmpz_poly
from flint.test.helpers import is_close_acb, is_close_arb, is_close_arb_poly as is_close, raises


def test_arb_poly_constructor_and_basic() -> None:
    x = arb_poly([0, 1])
    p0 = arb_poly()
    assert len(p0) == 0
    assert p0.length() == 0
    assert p0.degree() == -1

    p = arb_poly([1, 2, 3])
    assert len(p) == 3
    assert p.length() == 3
    assert p.degree() == 2
    assert is_close(p, 3*x**2 + 2*x + 1)
    assert is_close_arb(p[-1], 0)
    assert p.repr() == "arb_poly([1.00000000000000, 2.00000000000000, 3.00000000000000])"

    q = arb_poly(p)
    assert q is not p
    assert is_close(q, p)

    assert is_close(arb_poly(5), arb_poly([5]))
    assert is_close(arb_poly(fmpz_poly([1, 2])), 2*x + 1)
    assert is_close(arb_poly(fmpq_poly([1, fmpq(1, 2)])), 0.5*x + 1)

    mixed = arb_poly([1, 2.5, arb(3), fmpz(4), fmpq(5, 2)])
    assert is_close(mixed, 2.5*x**4 + 4*x**3 + 3*x**2 + 2.5*x + 1)

    assert raises(lambda: arb_poly([1, object()]), TypeError)  # type: ignore[list-item]


def test_arb_poly_setitem() -> None:
    p = arb_poly([1])
    p[3] = 5
    assert p.degree() == 3
    assert is_close_arb(p[3], 5)
    p[2] = arb(1.25)
    assert is_close_arb(p[2], 1.25)
    assert raises(lambda: p.__setitem__(-1, 1), ValueError)


def test_arb_poly_from_roots_and_complex_roots() -> None:
    x = arb_poly([0, 1])
    p = arb_poly.from_roots([0, 1, 2])
    assert is_close(p, x*(x - 1)*(x - 2))
    assert is_close_arb(p(0), 0)
    assert is_close_arb(p(1), 0)
    assert is_close_arb(p(2), 0)

    one = arb_poly.from_roots([])
    assert one.degree() == 0
    assert is_close_arb(one[0], 1)

    roots = arb_poly([1, 0, 1]).complex_roots()
    assert len(roots) == 2
    assert any(is_close_acb(r, acb(0, 1), tol=1e-5, max_width=1e-5) for r in roots)
    assert any(is_close_acb(r, acb(0, -1), tol=1e-5, max_width=1e-5) for r in roots)


def test_arb_poly_evaluate() -> None:
    p = arb_poly([1, 2, 3])
    ys_fast = p.evaluate([0, 1, 2], algorithm="fast")
    ys_iter = p.evaluate([0, 1, 2], algorithm="iter")

    assert len(ys_fast) == 3
    assert is_close_arb(ys_fast[0], 1)
    assert is_close_arb(ys_fast[1], 6)
    assert is_close_arb(ys_fast[2], 17)

    assert len(ys_iter) == 3
    assert is_close_arb(ys_iter[0], 1)
    assert is_close_arb(ys_iter[1], 6)
    assert is_close_arb(ys_iter[2], 17)

    assert p.evaluate([], algorithm="fast") == []
    assert raises(lambda: p.evaluate([1], algorithm="bad"), AssertionError)


def test_arb_poly_interpolate() -> None:
    x = arb_poly([0, 1])
    xs = [0, 1, 2]
    ys = [1, 6, 17]

    p_fast = arb_poly.interpolate(xs, ys, algorithm="fast")
    p_newton = arb_poly.interpolate(xs, ys, algorithm="newton")
    p_bary = arb_poly.interpolate(xs, ys, algorithm="barycentric")

    assert is_close(p_fast, 3*x**2 + 2*x + 1)
    assert is_close(p_newton, 3*x**2 + 2*x + 1)
    assert is_close(p_bary, 3*x**2 + 2*x + 1)

    assert raises(lambda: arb_poly.interpolate([0], [1, 2]), ValueError)
    assert raises(lambda: arb_poly.interpolate([0], [1], algorithm="bad"), AssertionError)


def test_arb_poly_calculus_and_unary() -> None:
    x = arb_poly([0, 1])
    p = 3*x**2 + 2*x + 1
    assert is_close(p.derivative(), 6*x + 2)
    assert is_close(p.integral(), x**3 + x**2 + x)

    assert (+p) is p
    assert is_close(-p, -(3*x**2 + 2*x + 1))


def test_arb_poly_arithmetic_real_coercions() -> None:
    x = arb_poly([0, 1])
    p = 3*x**2 + 2*x + 1

    assert is_close(p + 2, 3*x**2 + 2*x + 3)
    assert is_close(2 + p, 3*x**2 + 2*x + 3)
    assert is_close(p - 2, 3*x**2 + 2*x - 1)
    assert is_close(2 - p, -3*x**2 - 2*x + 1)
    assert is_close(p*2, 6*x**2 + 4*x + 2)
    assert is_close(2*p, 6*x**2 + 4*x + 2)

    assert is_close(p + fmpz(2), 3*x**2 + 2*x + 3)
    assert is_close(p + fmpq(1, 2), 3*x**2 + 2*x + 1.5)
    assert is_close(p + arb(1.25), 3*x**2 + 2*x + 2.25)
    assert is_close(p + fmpz_poly([1, 1]), 3*x**2 + 3*x + 2)
    assert is_close(p + fmpq_poly([1, fmpq(1, 2)]), 3*x**2 + 2.5*x + 2)
    assert is_close(p // 2, 1.5*x**2 + x + 0.5)
    assert is_close(p % 2, 0)
    q, r = divmod(p, 2)
    assert is_close(q, 1.5*x**2 + x + 0.5)
    assert is_close(r, 0)


def test_arb_poly_arithmetic_divmod_and_errors() -> None:
    x = arb_poly([0, 1])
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

    z = arb_poly([0])
    assert raises(lambda: p // z, ZeroDivisionError)
    assert raises(lambda: p % z, ZeroDivisionError)
    assert raises(lambda: divmod(p, z), ZeroDivisionError)


def test_arb_poly_arithmetic_notimplemented_paths() -> None:
    p = arb_poly([1, 2, 3])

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


def test_arb_poly_complex_coercion_branch() -> None:
    p = arb_poly([1, 2, 3])
    z = 2 + 3j
    a = acb(2, 3)

    r1 = p + z
    r2 = z + p
    r3 = p - a
    r4 = a - p
    r5 = p * z
    r6 = z * p

    assert isinstance(r1, acb_poly)
    assert isinstance(r2, acb_poly)
    assert isinstance(r3, acb_poly)
    assert isinstance(r4, acb_poly)
    assert isinstance(r5, acb_poly)
    assert isinstance(r6, acb_poly)


def test_arb_poly_truncate_shifts_pow() -> None:
    x = arb_poly([0, 1])
    p = 3*x**2 + 2*x + 1

    assert p.truncate(0).length() == 0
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


def test_arb_poly_call_paths() -> None:
    p = arb_poly([1, 2, 3])

    cp = p(arb_poly([1, 1]))
    x = arb_poly([0, 1])
    assert is_close(cp, 3*x**2 + 8*x + 6)

    assert is_close_arb(p(arb(2)), 17)
    assert is_close_arb(p(2), 17)
    assert is_close_arb(p(2.0), 17)
    assert is_close_arb(p(fmpz(2)), 17)
    assert is_close_arb(p(fmpq(1, 2)), 2.75)

    fp = p(fmpz_poly([1, 1]))
    fqp = p(fmpq_poly([1, 1]))
    assert is_close(fp, 3*x**2 + 8*x + 6)
    assert is_close(fqp, 3*x**2 + 8*x + 6)

    ac = p(acb(2, 3))
    cz = p(2 + 3j)
    assert is_close_acb(ac, acb(-10, 42))
    assert is_close_acb(cz, acb(-10, 42))

    assert raises(lambda: p(object()), TypeError)  # type: ignore[call-overload]


def test_arb_poly_unique_fmpz_poly() -> None:
    p = arb_poly([1, 2, 3])
    q = arb_poly([1.1, 2, 3])

    up = p.unique_fmpz_poly()
    assert up is not None
    assert up == fmpz_poly([1, 2, 3])
    assert q.unique_fmpz_poly() is None


def check_series(call, series_call, c0s, prec=100, ns=(1, 6, 20)):
    # call(c0, n) gives the poly result (or a tuple of them) for c0 + x;
    # series_call(c0) gives the corresponding series result(s). The
    # coefficients must agree, the length must be n, and n < 1 must raise.
    for n in ns:
        result = call(c0s[0], n)
        for p in result if isinstance(result, tuple) else (result,):
            assert len(p) == n
    for n in (0, -1, -5):
        assert raises(lambda: call(c0s[0], n), ValueError)
    old_cap, old_prec = ctx.cap, ctx.prec
    try:
        for n in ns:
            ctx.cap, ctx.prec = n, prec
            for c0 in c0s:
                polys = call(c0, n)
                series = series_call(c0)
                if not isinstance(polys, tuple):
                    polys, series = (polys,), (series,)
                for p, s in zip(polys, series):
                    for i in range(n):
                        assert is_close_arb(p[i], s[i])
    finally:
        ctx.cap, ctx.prec = old_cap, old_prec


def test_arb_poly_log_series() -> None:
    x = arb_poly([0, 1])
    assert is_close((1 + x).log_series(6), [0, 1, -fmpq(1, 2), fmpq(1, 3), -fmpq(1, 4), fmpq(1, 5)])
    assert is_close((2 + x).log_series(6), [0.6931471805599453, fmpq(1, 2), -fmpq(1, 8), fmpq(1, 24), -fmpq(1, 64), fmpq(1, 160)])
    # log(1) is exactly 0, so the length-1 result is the zero polynomial
    assert len((1 + x).log_series(1)) == 0
    p = x.log_series(6)
    assert len(p) == 6 and all(not p[i].is_finite() for i in range(6))
    check_series(lambda c0, n: (c0 + x).log_series(n),
                 lambda c0: arb_series([c0, 1]).log(), (2, 1), prec=53)


def test_arb_poly_lgamma_series() -> None:
    x = arb_poly([0, 1])
    # lgamma(1 + x) = -euler*x + zeta(2)*x^2/2 - ...
    p = (1 + x).lgamma_series(3)
    assert is_close_arb(p[1], -0.5772156649015329)
    assert is_close_arb(p[2], 0.8224670334241132)
    assert not x.lgamma_series(4)[0].is_finite()  # pole at 0
    check_series(lambda c0, n: (c0 + x).lgamma_series(n),
                 lambda c0: arb_series([c0, 1]).lgamma(), (3, 1, 0.5))


def test_arb_poly_exp_series() -> None:
    x = arb_poly([0, 1])
    assert is_close(x.exp_series(5), [1, 1, fmpq(1, 2), fmpq(1, 6), fmpq(1, 24)])
    check_series(lambda c0, n: (c0 + x).exp_series(n),
                 lambda c0: arb_series([c0, 1]).exp(), (2, 0, 1, 3))


def test_arb_poly_gamma_series() -> None:
    x = arb_poly([0, 1])
    assert is_close((1 + x).gamma_series(4),
                    [1, -0.5772156649015329, 0.9890559953279726, -0.9074790760808862])
    p = x.gamma_series(4)  # pole at 0
    assert all(not p[i].is_finite() for i in range(4))
    check_series(lambda c0, n: (c0 + x).gamma_series(n),
                 lambda c0: arb_series([c0, 1]).gamma(), (2, 1, 0.5))


def test_arb_poly_rgamma_series() -> None:
    x = arb_poly([0, 1])
    assert is_close((1 + x).rgamma_series(4),
                    [1, 0.5772156649015329, -0.6558780715202539, -0.04200263503409524])
    # 1/gamma is entire with a zero at 0
    assert is_close(x.rgamma_series(4), [0, 1, 0.5772156649015329, -0.6558780715202539])
    check_series(lambda c0, n: (c0 + x).rgamma_series(n),
                 lambda c0: arb_series([c0, 1]).rgamma(), (2, 0, 1, 0.5))


def test_arb_poly_digamma_series() -> None:
    x = arb_poly([0, 1])
    assert is_close((1 + x).digamma_series(4),
                    [-0.5772156649015329, 1.6449340668482264,
                     -1.2020569031595942, 1.0823232337111382])
    p = x.digamma_series(4)  # pole at 0
    assert all(not p[i].is_finite() for i in range(4))
    for n in (1, 6, 20):
        assert len((2 + x).digamma_series(n)) == n
    for n in (0, -1, -5):
        assert raises(lambda: (1 + x).digamma_series(n), ValueError)
    # No digamma for series types: use d/dx lgamma(f) = digamma(f) * f'
    old_prec = ctx.prec
    try:
        ctx.prec = 100
        for n in (1, 6, 20):
            for f in (1 + x, 2 + x, 0.5 + x, 1 + x + x**2):
                d = f.lgamma_series(n + 1).derivative()
                q = (f.digamma_series(n) * f.derivative()).truncate(n)
                for i in range(n):
                    assert is_close_arb(q[i], d[i])
    finally:
        ctx.prec = old_prec


def test_arb_poly_sin_cos_series() -> None:
    x = arb_poly([0, 1])
    s, c = x.sin_cos_series(6)
    assert is_close(s, [0, 1, 0, -fmpq(1, 6), 0, fmpq(1, 120)])
    assert is_close(c, [1, 0, -fmpq(1, 2), 0, fmpq(1, 24), 0])
    check_series(lambda c0, n: (c0 + x).sin_cos_series(n),
                 lambda c0: arb_series([c0, 1]).sin_cos(), (1, 0, 2, 0.5))
    # sin^2 + cos^2 = 1
    for n in (1, 6, 20):
        s, c = (1 + x + x**2).sin_cos_series(n)
        assert is_close((s * s + c * c).truncate(n), [1])


def test_arb_poly_zeta_series() -> None:
    x = arb_poly([0, 1])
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
    p = (1 + x).zeta_series(4)  # simple pole at s = 1 without deflation
    assert all(not p[i].is_finite() for i in range(4))
    for a in (1, 2.5):
        check_series(lambda c0, n, a=a: (c0 + x).zeta_series(n, a),
                     lambda c0, a=a: arb_series([c0, 1]).zeta(a),
                     (2, 3, 0.5, -1), ns=(1, 6, 12))
    check_series(lambda c0, n: (c0 + x).zeta_series(n, deflate=True),
                 lambda c0: arb_series([c0, 1]).zeta(deflate=True),
                 (1,), ns=(1, 6, 12))


def test_arb_poly_lambertw_series() -> None:
    x = arb_poly([0, 1])
    assert is_close(x.lambertw_series(5), [0, 1, -1, fmpq(3, 2), -fmpq(8, 3)])
    assert is_close((1 + x).lambertw_series(4),
                    [0.5671432904097838, 0.3618962566348892,
                     -0.10727032314107185, 0.04561142071360023])
    # lower real branch
    assert is_close((-0.2 + x).lambertw_series(3, -1),
                    [-2.5426413577735263, -8.241194056417904,
                     -11.945331481350212])
    for k in (1, -2, 2):
        assert raises(lambda: (1 + x).lambertw_series(3, k), ValueError)
    assert raises(lambda: (1 + x).lambertw_series(3, 0.5), TypeError)
    check_series(lambda c0, n: (c0 + x).lambertw_series(n),
                 lambda c0: arb_series([c0, 1]).lambertw(0),
                 (1, 0.5, 2, -0.2), ns=(1, 6, 12))
    check_series(lambda c0, n: (c0 + x).lambertw_series(n, -1),
                 lambda c0: arb_series([c0, 1]).lambertw(-1),
                 (-0.2,), ns=(1, 6, 12))


def test_arb_poly_polylog_series() -> None:
    x = arb_poly([0, 1])
    assert is_close((2 + x).polylog_series(0.5, 4),
                    [0.5822405264650125, -0.06731475969639213,
                     0.030004056951975987, -0.00992472584381036])
    assert is_close((2 + x).polylog_series(-1, 1), [-0.8224670334241132])
    # z > 1 is on the branch cut: the result is not real, so nan
    p = (2 + x).polylog_series(2, 3)
    assert all(not p[i].is_finite() for i in range(3))
    # a non-real z is rejected
    assert raises(lambda: (2 + x).polylog_series(0.3 + 0.4j, 3), TypeError)
    # Compare against acb_poly, taking real parts
    for z in (0.5, -1):
        check_series(lambda c0, n, z=z: (c0 + x).polylog_series(z, n),
                     lambda c0, z=z: acb_poly(c0 + x).polylog_series(z, 12).real,
                     (2, 0.5, 0), ns=(1, 6, 12))
