from cpython.list cimport PyList_Size as PyList_GET_SIZE
from flint.utils.typecheck cimport typecheck
from flint.flint_base.flint_context cimport getprec
from flint.flint_base.flint_base cimport flint_poly
from flint.types.fmpz_poly cimport fmpz_poly
from flint.types.fmpq_poly cimport fmpq_poly
from flint.types.arb_poly cimport arb_poly
from flint.types.acb cimport acb_set_python
from flint.types.acb cimport any_as_acb
from flint.types.acb cimport acb
from flint.types.fmpz cimport fmpz
from flint.types.fmpz cimport any_as_fmpz
from flint.types.fmpq cimport fmpq
from flint.types.arb cimport arb

from flint.flintlib.functions.mag cimport *
from flint.flintlib.functions.arf cimport *
from flint.flintlib.functions.arb cimport *
from flint.flintlib.types.arb cimport arb_midref
from flint.flintlib.functions.acb cimport *
from flint.flintlib.types.acb cimport acb_struct
from flint.flintlib.functions.acb_poly cimport *
cimport libc.stdlib

cdef acb_poly_coerce_operands(x, y):
    if isinstance(y, (int, float, complex, fmpz, fmpq, arb, acb, fmpz_poly, fmpq_poly, arb_poly)):
        return x, acb_poly(y)
    return NotImplemented, NotImplemented

cdef acb_poly_set_list(acb_poly_t poly, list val, long prec):
    cdef long i, n
    cdef acb_t x
    n = PyList_GET_SIZE(val)
    acb_poly_fit_length(poly, n)
    acb_init(x)
    for i in range(n):
        if typecheck(val[i], acb):
            acb_poly_set_coeff_acb(poly, i, (<acb>(val[i])).val)
        elif acb_set_python(x, val[i], 1):
            acb_poly_set_coeff_acb(poly, i, x)
        else:
            acb_clear(x)
            raise TypeError("unsupported coefficient type for acb_poly")
    acb_clear(x)

cdef int acb_vec_check_tol(acb_srcptr vec, long n, tol) except -1:
    cdef acb t
    tol = arb(tol)
    for i in range(n):
        t = acb.__new__(acb)
        acb_set(t.val, &vec[i])
        if not (abs(t.rad()) <= tol):
            return 0
    return 1

cdef class acb_poly(flint_poly):

    # cdef acb_poly_t val

    def __cinit__(self):
        acb_poly_init(self.val)

    def __dealloc__(self):
        acb_poly_clear(self.val)

    def __init__(self, val=None):
        if val is not None:
            if typecheck(val, acb_poly):
                acb_poly_set(self.val, (<acb_poly>val).val)
            elif typecheck(val, arb_poly):
                acb_poly_set_arb_poly(self.val, (<arb_poly>val).val)
            elif typecheck(val, fmpz_poly):
                acb_poly_set_fmpz_poly(self.val, (<fmpz_poly>val).val, getprec())
            elif typecheck(val, fmpq_poly):
                acb_poly_set_fmpq_poly(self.val, (<fmpq_poly>val).val, getprec())
            elif typecheck(val, list):
                acb_poly_set_list(self.val, val, getprec())
            else:
                val = any_as_acb(val)
                acb_poly_set_acb(self.val, (<acb>val).val)

    def __len__(self):
        return acb_poly_length(self.val)

    cpdef long length(self):
        return acb_poly_length(self.val)

    cpdef long degree(self):
        return acb_poly_degree(self.val)

    def __getitem__(self, long i):
        cdef acb x
        x = acb()
        if i >= 0:
            acb_poly_get_coeff_acb(x.val, self.val, i)
        return x

    def __setitem__(self, long i, x):
        if i < 0:
            raise ValueError("cannot assign to index < 0 of polynomial")
        if not typecheck(x, acb):
            x = acb(x)
        acb_poly_set_coeff_acb(self.val, i, (<acb>x).val)

    def repr(self):
        return "acb_poly([%s])" % (", ".join(map(str, self)))

    @classmethod
    def from_roots(cls, roots):
        """
        Constructs the monic polynomial whose roots are the given complex numbers.

            >>> acb_poly.from_roots(range(4))
            1.00000000000000*x^4 + (-6.00000000000000)*x^3 + 11.0000000000000*x^2 + (-6.00000000000000)*x
        """
        cdef acb_ptr xs
        cdef long i, n
        roots = [any_as_acb(x) for x in roots]
        n = len(roots)
        xs = <acb_ptr> libc.stdlib.malloc(sizeof(acb_struct) * n)
        for i in range(n):
            xs[i] = (<acb>(roots[i])).val[0]
        u = acb_poly.__new__(acb_poly)
        acb_poly_product_roots((<acb_poly>u).val, xs, n, getprec())
        libc.stdlib.free(xs)
        return u

    def evaluate(self, xs, algorithm='fast'):
        """
        Multipoint evaluation: evaluates *self* at the list of
        points *xs*. The algorithm can be 'iter' or 'fast'. The 'fast'
        algorithm is asymptotically fast, but has worse numerical stability.

        Note: for ordinary single-point evaluation, just call the polynomial
        with the point as the argument.
        """
        cdef acb_ptr xsv, ysv
        cdef long i, n
        assert algorithm in ('fast', 'iter')
        xs = [any_as_acb(x) for x in xs]
        n = len(xs)
        if n == 0:
            return []
        ys = [acb.__new__(acb) for _ in range(n)]
        xsv = <acb_ptr> libc.stdlib.malloc(sizeof(acb_struct) * n)
        ysv = <acb_ptr> libc.stdlib.malloc(sizeof(acb_struct) * n)
        for i in range(n):
            xsv[i] = (<acb>(xs[i])).val[0]
            ysv[i] = (<acb>(ys[i])).val[0]
        if algorithm == 'fast':
            acb_poly_evaluate_vec_fast(ysv, (<acb_poly>self).val, xsv, n, getprec())
        else:
            acb_poly_evaluate_vec_iter(ysv, (<acb_poly>self).val, xsv, n, getprec())
        for i in range(n):  # move values
            (<acb>(ys[i])).val[0] = ysv[i]
        libc.stdlib.free(xsv)
        libc.stdlib.free(ysv)
        return ys

    @classmethod
    def interpolate(cls, xs, ys, algorithm='fast'):
        """
        Constructs the unique interpolating polynomial of length at most *n*
        taking the values *ys* when evaluated at the *n* distinct points *xs*.
        Algorithm can be 'newton', 'barycentric' or 'fast'. The 'fast'
        algorithm is asymptotically fast, but has worse numerical stability.
        """
        cdef acb_ptr xsv, ysv
        cdef long i, n
        assert algorithm in ('fast', 'newton', 'barycentric')
        xs = [any_as_acb(x) for x in xs]
        ys = [any_as_acb(y) for y in ys]
        n = len(xs)
        if len(ys) != n:
            raise ValueError("xs and ys must have the same length")
        xsv = <acb_ptr> libc.stdlib.malloc(sizeof(acb_struct) * n)
        ysv = <acb_ptr> libc.stdlib.malloc(sizeof(acb_struct) * n)
        for i in range(n):
            xsv[i] = (<acb>(xs[i])).val[0]
            ysv[i] = (<acb>(ys[i])).val[0]
        u = acb_poly.__new__(acb_poly)
        if algorithm == 'fast':
            acb_poly_interpolate_fast((<acb_poly>u).val, xsv, ysv, n, getprec())
        elif algorithm == 'newton':
            acb_poly_interpolate_newton((<acb_poly>u).val, xsv, ysv, n, getprec())
        else:
            acb_poly_interpolate_barycentric((<acb_poly>u).val, xsv, ysv, n, getprec())
        libc.stdlib.free(xsv)
        libc.stdlib.free(ysv)
        return u

    def derivative(self):
        u = acb_poly.__new__(acb_poly)
        acb_poly_derivative((<acb_poly>u).val, (<acb_poly>self).val, getprec())
        return u

    def integral(self):
        u = acb_poly.__new__(acb_poly)
        acb_poly_integral((<acb_poly>u).val, (<acb_poly>self).val, getprec())
        return u

    def __pos__(self):
        return self  # ?

    def __neg__(s):
        u = acb_poly.__new__(acb_poly)
        acb_poly_neg((<acb_poly>u).val, (<acb_poly>s).val)
        return u

    def __add__(s, t):
        if not isinstance(t, acb_poly):
            u, v = acb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u + v
        u = acb_poly.__new__(acb_poly)
        acb_poly_add((<acb_poly>u).val, (<acb_poly>s).val, (<acb_poly>t).val, getprec())
        return u

    def __radd__(s, t):
        u, v = acb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v + u

    def __sub__(s, t):
        if not isinstance(t, acb_poly):
            u, v = acb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u - v
        u = acb_poly.__new__(acb_poly)
        acb_poly_sub((<acb_poly>u).val, (<acb_poly>s).val, (<acb_poly>t).val, getprec())
        return u

    def __rsub__(s, t):
        u, v = acb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v - u

    def __mul__(s, t):
        if not isinstance(t, acb_poly):
            u, v = acb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u * v
        u = acb_poly.__new__(acb_poly)
        acb_poly_mul((<acb_poly>u).val, (<acb_poly>s).val, (<acb_poly>t).val, getprec())
        return u

    def __rmul__(s, t):
        u, v = acb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v * u

    def __floordiv__(s, t):
        if not isinstance(t, acb_poly):
            u, v = acb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u // v
        q = acb_poly.__new__(acb_poly)
        r = acb_poly.__new__(acb_poly)
        if acb_poly_divrem((<acb_poly>q).val, (<acb_poly>r).val,
                           (<acb_poly>s).val, (<acb_poly>t).val, getprec()):
            return q
        else:
            raise ZeroDivisionError("acb_poly leading coefficient must be nonzero")

    def __rfloordiv__(s, t):
        u, v = acb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v // u

    def __mod__(s, t):
        if not isinstance(t, acb_poly):
            u, v = acb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u % v
        q = acb_poly.__new__(acb_poly)
        r = acb_poly.__new__(acb_poly)
        if acb_poly_divrem((<acb_poly>q).val, (<acb_poly>r).val,
                           (<acb_poly>s).val, (<acb_poly>t).val, getprec()):
            return r
        else:
            raise ZeroDivisionError("acb_poly leading coefficient must be nonzero")

    def __rmod__(s, t):
        u, v = acb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v % u

    def __divmod__(s, t):
        if not isinstance(t, acb_poly):
            u, v = acb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return divmod(u, v)
        q = acb_poly.__new__(acb_poly)
        r = acb_poly.__new__(acb_poly)
        if acb_poly_divrem((<acb_poly>q).val, (<acb_poly>r).val,
                           (<acb_poly>s).val, (<acb_poly>t).val, getprec()):
            return q, r
        else:
            raise ZeroDivisionError("acb_poly leading coefficient must be nonzero")

    def __rdivmod__(s, t):
        u, v = acb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return divmod(v, u)

    def truncate(self, slong n):
        r"""
        Notionally truncate the polynomial to have length ``n``. If
        ``n`` is larger than the length of the input, then a copy of ``self`` is
        returned. If ``n`` is not positive, then the zero polynomial
        is returned.

        Effectively returns this polynomial :math:`\mod x^n`.

            >>> f = acb_poly([1,2,3])
            >>> f.truncate(3)
            3.00000000000000*x^2 + 2.00000000000000*x + 1.00000000000000
            >>> f.truncate(2)
            2.00000000000000*x + 1.00000000000000
            >>> f.truncate(1)
            1.00000000000000
            >>> f.truncate(0)
            0
            >>> f.truncate(-1)
            0

        """
        cdef acb_poly res
        res = acb_poly.__new__(acb_poly)

        length = acb_poly_length(self.val)
        if n <= 0:  # return zero
            return res
        elif n > length:  # do nothing
            acb_poly_set(res.val, self.val)
        else:
            acb_poly_set_trunc(res.val, self.val, n)

        return res

    def left_shift(self, slong n):
        """
        Returns ``self`` shifted left by ``n`` coefficients by inserting
        zero coefficients. This is equivalent to multiplying the polynomial
        by x^n

            >>> f = acb_poly([1,2,3])
            >>> f.left_shift(0)
            3.00000000000000*x^2 + 2.00000000000000*x + 1.00000000000000
            >>> f.left_shift(1)
            3.00000000000000*x^3 + 2.00000000000000*x^2 + 1.00000000000000*x
            >>> f.left_shift(4)
            3.00000000000000*x^6 + 2.00000000000000*x^5 + 1.00000000000000*x^4

        """
        cdef acb_poly res
        res = acb_poly.__new__(acb_poly)

        if n < 0:
            raise ValueError("Value must be shifted by a non-negative integer")
        if n > 0:
            acb_poly_shift_left(res.val, self.val, n)
        else:  # do nothing, just copy self
            acb_poly_set(res.val, self.val)

        return res

    def right_shift(self, slong n):
        """
        Returns ``self`` shifted right by ``n`` coefficients.
        This is equivalent to the floor division of the polynomial
        by x^n

            >>> f = acb_poly([1,2,3])
            >>> f.right_shift(0)
            3.00000000000000*x^2 + 2.00000000000000*x + 1.00000000000000
            >>> f.right_shift(1)
            3.00000000000000*x + 2.00000000000000
            >>> f.right_shift(4)
            0
        """
        cdef acb_poly res
        res = acb_poly.__new__(acb_poly)

        if n < 0:
            raise ValueError("Value must be shifted by a non-negative integer")
        if n > 0:
            acb_poly_shift_right(res.val, self.val, n)
        else:  # do nothing, just copy self
            acb_poly_set(res.val, self.val)

        return res

    def __pow__(acb_poly s, ulong exp, mod):
        if mod is not None:
            raise NotImplementedError("acb_poly modular exponentiation")
        u = acb_poly.__new__(acb_poly)
        acb_poly_pow_ui((<acb_poly>u).val, (<acb_poly>s).val, exp, getprec())
        return u

    def __call__(s, t):
        if typecheck(t, acb_poly):
            u = acb_poly.__new__(acb_poly)
            acb_poly_compose((<acb_poly>u).val, (<acb_poly>s).val, (<acb_poly>t).val, getprec())
            return u
        if typecheck(t, acb):
            u = acb.__new__(acb)
            acb_poly_evaluate((<acb>u).val, (<acb_poly>s).val, (<acb>t).val, getprec())
            return u
        if isinstance(t, (int, float, complex, fmpz, fmpq, arb)):
            return s(acb(t))
        if isinstance(t, (fmpz_poly, fmpq_poly, arb_poly)):
            return s(acb_poly(t))
        raise TypeError("cannot call acb_poly with input of type %s", type(t))

    def unique_fmpz_poly(self):
        u = fmpz_poly.__new__(fmpz_poly)
        if acb_poly_get_unique_fmpz_poly((<fmpz_poly>u).val, self.val):
            return u
        else:
            return None

    def roots(s, tol=None, maxprec=None):
        """
        Attempts to isolate all the complex roots of *s*.
        If *tol* is specified, the roots are further refined
        to at least the requested tolerance.
        The input polynomial must be squarefree and sufficiently
        accurate. Raises an exception if unsuccessful.

            >>> for c in acb_poly.from_roots([1,2,3,4,5]).roots(1e-10): print(float(c.real))
            ...
            1.0
            2.0
            3.0
            4.0
            5.0
            >>> for c in acb_poly.from_roots([1,2,2,4,5]).roots(1e-10): print(c)
            ...
            Traceback (most recent call last):
              ...
            ValueError: roots() failed to converge: insufficient precision, or squareful input

        """
        cdef long prec, initial_prec, isolated, maxiter, deg, i
        cdef acb_ptr roots
        cdef acb_poly_t tmp
        deg = s.degree()
        if deg < 0:
            return []

        roots = _acb_vec_init(deg)
        acb_poly_init(tmp)
        pyroots = []

        try:
            initial_prec = 32
            prec = initial_prec

            if maxprec is None:
                maxprec = 2 * getprec()

            while 1:
                maxiter = min(max(deg, 32), prec)
                acb_poly_set_round(tmp, s.val, prec)

                if prec == initial_prec:
                    isolated = acb_poly_find_roots(roots, tmp, NULL, maxiter, prec)
                else:
                    isolated = acb_poly_find_roots(roots, tmp, roots, maxiter, prec)

                if isolated == deg:
                    if tol is None:
                        break
                    elif acb_vec_check_tol(roots, deg, tol) == 1:
                        break

                prec *= 2

                if prec > maxprec:
                    raise ValueError("roots() failed to converge: insufficient precision, or squareful input")

            _acb_vec_sort_pretty(roots, deg)
            pyroots = [acb.__new__(acb) for _ in range(deg)]
            for i in range(deg):
                acb_set((<acb>(pyroots[i])).val, &roots[i])

        finally:
            acb_poly_clear(tmp)
            _acb_vec_clear(roots, deg)

        return pyroots

    complex_roots = roots

    def root_bound(self):
        """Returns an upper bound for the absolute value of
        the roots of self."""
        cdef mag_t m
        mag_init(m)
        r = arb()
        acb_poly_root_bound_fujiwara(m, self.val)
        arf_set_mag(arb_midref((<arb>r).val), m)
        mag_clear(m)
        return r

    @property
    def real(self):
        """
        Coefficientwise real part of this polynomial as an *arb_poly*.

        >>> from flint import acb_poly
        >>> acb_poly([1 + 2j, 3 - 4j]).real
        3.00000000000000*x + 1.00000000000000
        """
        return arb_poly([c.real for c in self.coeffs()])

    @property
    def imag(self):
        """
        Coefficientwise imaginary part of this polynomial as an *arb_poly*.

        >>> from flint import acb_poly
        >>> acb_poly([1 + 2j, 3 - 4j]).imag
        (-4.00000000000000)*x + 2.00000000000000
        """
        return arb_poly([c.imag for c in self.coeffs()])

    def log_series(self, slong n):
        """
        Return the power series of log(self) truncated to length n.

        >>> from flint import acb_poly
        >>> x = acb_poly([0, 1])
        >>> (1 + x).log_series(6)
        ([0.200000000000000 +/- 4.45e-17])*x^5 + (-0.250000000000000)*x^4 + ([0.333333333333333 +/- 3.71e-16])*x^3 + (-0.500000000000000)*x^2 + 1.00000000000000*x
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = acb_poly.__new__(acb_poly)
        acb_poly_log_series(u.val, self.val, n, getprec())
        return u

    def lgamma_series(self, slong n):
        """
        Return the power series of lgamma(self) truncated to length n.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([0, 1])
        >>> p = (1 + x).lgamma_series(3)
        >>> ctx.dps = 10
        >>> print(p[1].str(8, radius=False), p[2].str(8, radius=False))
        -0.57721566 0.82246703
        >>> ctx.default()
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = acb_poly.__new__(acb_poly)
        acb_poly_lgamma_series(u.val, self.val, n, getprec())
        return u

    def exp_series(self, slong n):
        """
        Return the power series of exp(self) truncated to length n.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([0, 1])
        >>> p = x.exp_series(4)
        >>> ctx.dps = 10
        >>> print(p[2].str(8, radius=False), p[3].str(8, radius=False))
        0.50000000 0.16666667
        >>> ctx.default()
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = acb_poly.__new__(acb_poly)
        acb_poly_exp_series(u.val, self.val, n, getprec())
        return u

    def gamma_series(self, slong n):
        """
        Return the power series of gamma(self) truncated to length n.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([1, 1])
        >>> p = x.gamma_series(4)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        1.0000000 -0.57721566
        >>> ctx.default()
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = acb_poly.__new__(acb_poly)
        acb_poly_gamma_series(u.val, self.val, n, getprec())
        return u

    def rgamma_series(self, slong n):
        """
        Return the power series of 1/gamma(self) truncated to length n.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([1, 1])
        >>> p = x.rgamma_series(4)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        1.0000000 0.57721566
        >>> ctx.default()
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = acb_poly.__new__(acb_poly)
        acb_poly_rgamma_series(u.val, self.val, n, getprec())
        return u

    def digamma_series(self, slong n):
        """
        Return the power series of digamma(self) truncated to length n.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([1, 1])
        >>> p = x.digamma_series(4)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        -0.57721566 1.6449341
        >>> ctx.default()
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = acb_poly.__new__(acb_poly)
        acb_poly_digamma_series(u.val, self.val, n, getprec())
        return u

    def sin_cos_series(self, slong n):
        """
        Return the power series of sin(self) and cos(self), as a tuple
        ``(sin, cos)``, each truncated to length n.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([0, 1])
        >>> s, c = x.sin_cos_series(4)
        >>> ctx.dps = 10
        >>> print(s[3].str(8, radius=False), c[2].str(8, radius=False))
        -0.16666667 -0.50000000
        >>> ctx.default()
        """
        cdef acb_poly u, v
        if n < 1:
            raise ValueError("n must be positive")
        u = acb_poly.__new__(acb_poly)
        v = acb_poly.__new__(acb_poly)
        acb_poly_sin_cos_series(u.val, v.val, self.val, n, getprec())
        return u, v

    def zeta_series(self, slong n, a=1, bint deflate=False):
        """
        Return the power series of the Riemann or Hurwitz zeta function
        zeta(self, a) truncated to length n.

        If ``deflate`` is true, zeta(self, a) - 1/(self - 1) is
        computed instead, which is regular at self = 1.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([2, 1])
        >>> p = x.zeta_series(3)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        1.6449341 -0.93754825
        >>> ctx.default()
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        a = acb(a)
        u = acb_poly.__new__(acb_poly)
        acb_poly_zeta_series(u.val, self.val, (<acb>a).val, deflate, n, getprec())
        return u

    def lambertw_series(self, slong n, branch=0):
        """
        Return the power series of the Lambert W function W_k(self)
        truncated to length n, where ``branch`` is the integer k.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([0, 1])
        >>> p = x.lambertw_series(5)
        >>> ctx.dps = 10
        >>> print(p[3].str(8, radius=False), p[4].str(8, radius=False))
        1.5000000 -2.6666667
        >>> ctx.default()
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        k = any_as_fmpz(branch)
        if k is NotImplemented:
            raise TypeError("branch must be an integer")
        u = acb_poly.__new__(acb_poly)
        acb_poly_lambertw_series(u.val, self.val, (<fmpz>k).val, 0, n, getprec())
        return u

    def polylog_series(self, z, slong n):
        """
        Return the power series of the polylogarithm Li_s(z) truncated to
        length n, where ``self`` is the series for the order s and ``z``
        is a number.

        >>> from flint import acb_poly, ctx
        >>> x = acb_poly([2, 1])
        >>> p = x.polylog_series(0.5, 3)
        >>> ctx.dps = 10
        >>> print(p[0].real.str(8, radius=False), p[1].real.str(8, radius=False))
        0.58224053 -0.067314760
        >>> ctx.default()
        """
        cdef acb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        z = acb(z)
        u = acb_poly.__new__(acb_poly)
        acb_poly_polylog_series(u.val, self.val, (<acb>z).val, n, getprec())
        return u
