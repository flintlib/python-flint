from cpython.list cimport PyList_Size as PyList_GET_SIZE
from flint.utils.typecheck cimport typecheck
from flint.flint_base.flint_context cimport getprec
from flint.flint_base.flint_base cimport flint_poly
from flint.types.fmpq_poly cimport fmpq_poly
from flint.types.fmpz_poly cimport fmpz_poly
from flint.types.arb cimport arb_set_python
from flint.types.arb cimport any_as_arb
from flint.types.arb cimport arb
from flint.types.fmpz cimport fmpz
from flint.types.fmpq cimport fmpq
from flint.types.acb cimport acb
from flint.types.acb_poly cimport acb_poly

from flint.flintlib.types.arb cimport arb_struct, arb_poly_set_arb
from flint.flintlib.functions.arb cimport *
from flint.flintlib.functions.arb_poly cimport *
cimport libc.stdlib

cdef arb_poly_coerce_operands(x, y):
    if isinstance(y, (int, float, fmpz, fmpq, arb, fmpz_poly, fmpq_poly)):
        return x, arb_poly(y)
    if isinstance(y, (complex, acb)):
        return acb_poly(x), acb_poly(y)
    return NotImplemented, NotImplemented

cdef arb_poly_set_list(arb_poly_t poly, list val, long prec):
    cdef long i, n
    cdef arb_t x
    n = PyList_GET_SIZE(val)
    arb_poly_fit_length(poly, n)
    arb_init(x)
    for i in range(n):
        if typecheck(val[i], arb):
            arb_poly_set_coeff_arb(poly, i, (<arb>(val[i])).val)
        elif arb_set_python(x, val[i], 1):
            arb_poly_set_coeff_arb(poly, i, x)
        else:
            arb_clear(x)
            raise TypeError("unsupported coefficient type for arb_poly")
    arb_clear(x)

cdef class arb_poly(flint_poly):

    # cdef arb_poly_t val

    def __cinit__(self):
        arb_poly_init(self.val)

    def __dealloc__(self):
        arb_poly_clear(self.val)

    def __init__(self, val=None):
        if val is not None:
            if typecheck(val, arb_poly):
                arb_poly_set(self.val, (<arb_poly>val).val)
            elif typecheck(val, fmpz_poly):
                arb_poly_set_fmpz_poly(self.val, (<fmpz_poly>val).val, getprec())
            elif typecheck(val, fmpq_poly):
                arb_poly_set_fmpq_poly(self.val, (<fmpq_poly>val).val, getprec())
            elif typecheck(val, list):
                arb_poly_set_list(self.val, val, getprec())
            else:
                val = any_as_arb(val)
                arb_poly_set_arb(self.val, (<arb>val).val)

    def __len__(self):
        return arb_poly_length(self.val)

    cpdef long length(self):
        return arb_poly_length(self.val)

    cpdef long degree(self):
        return arb_poly_degree(self.val)

    def __getitem__(self, long i):
        cdef arb x
        x = arb()
        if i >= 0:
            arb_poly_get_coeff_arb(x.val, self.val, i)
        return x

    def __setitem__(self, long i, x):
        if i < 0:
            raise ValueError("cannot assign to index < 0 of polynomial")
        if not typecheck(x, arb):
            x = arb(x)
        arb_poly_set_coeff_arb(self.val, i, (<arb>x).val)

    def repr(self):
        return "arb_poly([%s])" % (", ".join(map(str, self)))

    @classmethod
    def from_roots(cls, roots):
        """
        Constructs the monic polynomial whose roots are the given real numbers.

            >>> from flint import arb_poly, ctx
            >>> ctx.prec = 53
            >>> arb_poly.from_roots(range(4))
            1.00000000000000*x^4 + (-6.00000000000000)*x^3 + 11.0000000000000*x^2 + (-6.00000000000000)*x

        There is currently no dedicated method to construct a real polynomial
        from complex conjugate roots (use :meth:`.acb_poly.from_roots`).
        """
        cdef arb_ptr xs
        cdef long i, n
        roots = [any_as_arb(x) for x in roots]
        n = len(roots)
        xs = <arb_ptr> libc.stdlib.malloc(sizeof(arb_struct) * n)
        for i in range(n):
            xs[i] = (<arb>(roots[i])).val[0]
        u = arb_poly.__new__(arb_poly)
        arb_poly_product_roots((<arb_poly>u).val, xs, n, getprec())
        libc.stdlib.free(xs)
        return u

    def complex_roots(self, **kwargs):
        """
        Compute the complex roots of the polynomial by converting
        from arb_poly to acb_poly
        """
        return acb_poly(self).roots(**kwargs)

    def evaluate(self, xs, algorithm='fast'):
        """
        Multipoint evaluation: evaluates *self* at the list of
        points *xs*. The algorithm can be 'iter' or 'fast'. The 'fast'
        algorithm is asymptotically fast, but has worse numerical stability.

        Note: for ordinary single-point evaluation, just call the polynomial
        with the point as the argument.
        """
        cdef arb_ptr xsv, ysv
        cdef long i, n
        assert algorithm in ('fast', 'iter')
        xs = [any_as_arb(x) for x in xs]
        n = len(xs)
        if n == 0:
            return []
        ys = [arb.__new__(arb) for _ in range(n)]
        xsv = <arb_ptr> libc.stdlib.malloc(sizeof(arb_struct) * n)
        ysv = <arb_ptr> libc.stdlib.malloc(sizeof(arb_struct) * n)
        for i in range(n):
            xsv[i] = (<arb>(xs[i])).val[0]
            ysv[i] = (<arb>(ys[i])).val[0]
        if algorithm == 'fast':
            arb_poly_evaluate_vec_fast(ysv, (<arb_poly>self).val, xsv, n, getprec())
        else:
            arb_poly_evaluate_vec_iter(ysv, (<arb_poly>self).val, xsv, n, getprec())
        for i in range(n):  # move values
            (<arb>(ys[i])).val[0] = ysv[i]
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
        cdef arb_ptr xsv, ysv
        cdef long i, n
        assert algorithm in ('fast', 'newton', 'barycentric')
        xs = [any_as_arb(x) for x in xs]
        ys = [any_as_arb(y) for y in ys]
        n = len(xs)
        if len(ys) != n:
            raise ValueError("xs and ys must have the same length")
        xsv = <arb_ptr> libc.stdlib.malloc(sizeof(arb_struct) * n)
        ysv = <arb_ptr> libc.stdlib.malloc(sizeof(arb_struct) * n)
        for i in range(n):
            xsv[i] = (<arb>(xs[i])).val[0]
            ysv[i] = (<arb>(ys[i])).val[0]
        u = arb_poly.__new__(arb_poly)
        if algorithm == 'fast':
            arb_poly_interpolate_fast((<arb_poly>u).val, xsv, ysv, n, getprec())
        elif algorithm == 'newton':
            arb_poly_interpolate_newton((<arb_poly>u).val, xsv, ysv, n, getprec())
        else:
            arb_poly_interpolate_barycentric((<arb_poly>u).val, xsv, ysv, n, getprec())
        libc.stdlib.free(xsv)
        libc.stdlib.free(ysv)
        return u

    def derivative(self):
        u = arb_poly.__new__(arb_poly)
        arb_poly_derivative((<arb_poly>u).val, (<arb_poly>self).val, getprec())
        return u

    def integral(self):
        u = arb_poly.__new__(arb_poly)
        arb_poly_integral((<arb_poly>u).val, (<arb_poly>self).val, getprec())
        return u

    def __pos__(self):
        return self  # ?

    def __neg__(s):
        u = arb_poly.__new__(arb_poly)
        arb_poly_neg((<arb_poly>u).val, (<arb_poly>s).val)
        return u

    def __add__(s, t):
        if not isinstance(t, arb_poly):
            u, v = arb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u + v
        u = arb_poly.__new__(arb_poly)
        arb_poly_add((<arb_poly>u).val, (<arb_poly>s).val, (<arb_poly>t).val, getprec())
        return u

    def __radd__(s, t):
        u, v = arb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v + u

    def __sub__(s, t):
        if not isinstance(t, arb_poly):
            u, v = arb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u - v
        u = arb_poly.__new__(arb_poly)
        arb_poly_sub((<arb_poly>u).val, (<arb_poly>s).val, (<arb_poly>t).val, getprec())
        return u

    def __rsub__(s, t):
        u, v = arb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v - u

    def __mul__(s, t):
        if not isinstance(t, arb_poly):
            u, v = arb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u * v
        u = arb_poly.__new__(arb_poly)
        arb_poly_mul((<arb_poly>u).val, (<arb_poly>s).val, (<arb_poly>t).val, getprec())
        return u

    def __rmul__(s, t):
        u, v = arb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v * u

    def __floordiv__(s, t):
        if not isinstance(t, arb_poly):
            u, v = arb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u // v
        q = arb_poly.__new__(arb_poly)
        r = arb_poly.__new__(arb_poly)
        if arb_poly_divrem((<arb_poly>q).val, (<arb_poly>r).val,
                           (<arb_poly>s).val, (<arb_poly>t).val, getprec()):
            return q
        else:
            raise ZeroDivisionError("arb_poly leading coefficient must be nonzero")

    def __rfloordiv__(s, t):
        u, v = arb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v // u

    def __mod__(s, t):
        if not isinstance(t, arb_poly):
            u, v = arb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return u % v
        q = arb_poly.__new__(arb_poly)
        r = arb_poly.__new__(arb_poly)
        if arb_poly_divrem((<arb_poly>q).val, (<arb_poly>r).val,
                           (<arb_poly>s).val, (<arb_poly>t).val, getprec()):
            return r
        else:
            raise ZeroDivisionError("arb_poly leading coefficient must be nonzero")

    def __rmod__(s, t):
        u, v = arb_poly_coerce_operands(s, t)
        if u is NotImplemented:
            return u
        return v % u

    def __divmod__(s, t):
        if not isinstance(t, arb_poly):
            u, v = arb_poly_coerce_operands(s, t)
            if u is NotImplemented:
                return u
            return divmod(u, v)
        q = arb_poly.__new__(arb_poly)
        r = arb_poly.__new__(arb_poly)
        if arb_poly_divrem((<arb_poly>q).val, (<arb_poly>r).val,
                           (<arb_poly>s).val, (<arb_poly>t).val, getprec()):
            return q, r
        else:
            raise ZeroDivisionError("arb_poly leading coefficient must be nonzero")

    def __rdivmod__(s, t):
        u, v = arb_poly_coerce_operands(s, t)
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

            >>> f = arb_poly([1,2,3])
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
        cdef arb_poly res
        res = arb_poly.__new__(arb_poly)

        length = arb_poly_length(self.val)
        if n <= 0:  # return zero
            return res
        elif n > length:  # do nothing
            arb_poly_set(res.val, self.val)
        else:
            arb_poly_set_trunc(res.val, self.val, n)

        return res

    def left_shift(self, slong n):
        """
        Returns ``self`` shifted left by ``n`` coefficients by inserting
        zero coefficients. This is equivalent to multiplying the polynomial
        by x^n

            >>> f = arb_poly([1,2,3])
            >>> f.left_shift(0)
            3.00000000000000*x^2 + 2.00000000000000*x + 1.00000000000000
            >>> f.left_shift(1)
            3.00000000000000*x^3 + 2.00000000000000*x^2 + 1.00000000000000*x
            >>> f.left_shift(4)
            3.00000000000000*x^6 + 2.00000000000000*x^5 + 1.00000000000000*x^4

        """
        cdef arb_poly res
        res = arb_poly.__new__(arb_poly)

        if n < 0:
            raise ValueError("Value must be shifted by a non-negative integer")
        if n > 0:
            arb_poly_shift_left(res.val, self.val, n)
        else:  # do nothing, just copy self
            arb_poly_set(res.val, self.val)

        return res

    def right_shift(self, slong n):
        """
        Returns ``self`` shifted right by ``n`` coefficients.
        This is equivalent to the floor division of the polynomial
        by x^n

            >>> f = arb_poly([1,2,3])
            >>> f.right_shift(0)
            3.00000000000000*x^2 + 2.00000000000000*x + 1.00000000000000
            >>> f.right_shift(1)
            3.00000000000000*x + 2.00000000000000
            >>> f.right_shift(4)
            0
        """
        cdef arb_poly res
        res = arb_poly.__new__(arb_poly)

        if n < 0:
            raise ValueError("Value must be shifted by a non-negative integer")
        if n > 0:
            arb_poly_shift_right(res.val, self.val, n)
        else:  # do nothing, just copy self
            arb_poly_set(res.val, self.val)

        return res

    def __pow__(arb_poly s, ulong exp, mod):
        if mod is not None:
            raise NotImplementedError("arb_poly modular exponentiation")
        u = arb_poly.__new__(arb_poly)
        arb_poly_pow_ui((<arb_poly>u).val, (<arb_poly>s).val, exp, getprec())
        return u

    def __call__(s, t):
        if typecheck(t, arb_poly):
            u = arb_poly.__new__(arb_poly)
            arb_poly_compose((<arb_poly>u).val, (<arb_poly>s).val, (<arb_poly>t).val, getprec())
            return u
        if typecheck(t, arb):
            u = arb.__new__(arb)
            arb_poly_evaluate((<arb>u).val, (<arb_poly>s).val, (<arb>t).val, getprec())
            return u
        if typecheck(t, acb):
            u = acb.__new__(acb)
            arb_poly_evaluate_acb((<acb>u).val, (<arb_poly>s).val, (<acb>t).val, getprec())
            return u
        if isinstance(t, (int, float, fmpz, fmpq)):
            return s(arb(t))
        if isinstance(t, (fmpz_poly, fmpq_poly)):
            return s(arb_poly(t))
        if isinstance(t, (complex)):
            return s(acb(t))
        raise TypeError("cannot call arb_poly with input of type %s", type(t))

    def unique_fmpz_poly(self):
        u = fmpz_poly.__new__(fmpz_poly)
        if arb_poly_get_unique_fmpz_poly((<fmpz_poly>u).val, self.val):
            return u
        else:
            return None

    def log_series(self, slong n):
        """
        Return the power series of log(self) truncated to length n.

        >>> from flint import arb_poly
        >>> x = arb_poly([0, 1])
        >>> (1 + x).log_series(6)
        ([0.200000000000000 +/- 4.45e-17])*x^5 + (-0.250000000000000)*x^4 + ([0.333333333333333 +/- 3.71e-16])*x^3 + (-0.500000000000000)*x^2 + 1.00000000000000*x
        """
        cdef arb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = arb_poly.__new__(arb_poly)
        arb_poly_log_series(u.val, self.val, n, getprec())
        return u

    def lgamma_series(self, slong n):
        """
        Return the power series of lgamma(self) truncated to length n.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([0, 1])
        >>> p = (1 + x).lgamma_series(3)
        >>> ctx.dps = 10
        >>> print(p[1].str(8, radius=False), p[2].str(8, radius=False))
        -0.57721566 0.82246703
        >>> ctx.default()
        """
        cdef arb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = arb_poly.__new__(arb_poly)
        arb_poly_lgamma_series(u.val, self.val, n, getprec())
        return u

    def exp_series(self, slong n):
        """
        Return the power series of exp(self) truncated to length n.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([0, 1])
        >>> p = x.exp_series(4)
        >>> ctx.dps = 10
        >>> print(p[2].str(8, radius=False), p[3].str(8, radius=False))
        0.50000000 0.16666667
        >>> ctx.default()
        """
        cdef arb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = arb_poly.__new__(arb_poly)
        arb_poly_exp_series(u.val, self.val, n, getprec())
        return u

    def gamma_series(self, slong n):
        """
        Return the power series of gamma(self) truncated to length n.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([1, 1])
        >>> p = x.gamma_series(4)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        1.0000000 -0.57721566
        >>> ctx.default()
        """
        cdef arb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = arb_poly.__new__(arb_poly)
        arb_poly_gamma_series(u.val, self.val, n, getprec())
        return u

    def rgamma_series(self, slong n):
        """
        Return the power series of 1/gamma(self) truncated to length n.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([1, 1])
        >>> p = x.rgamma_series(4)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        1.0000000 0.57721566
        >>> ctx.default()
        """
        cdef arb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = arb_poly.__new__(arb_poly)
        arb_poly_rgamma_series(u.val, self.val, n, getprec())
        return u

    def digamma_series(self, slong n):
        """
        Return the power series of digamma(self) truncated to length n.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([1, 1])
        >>> p = x.digamma_series(4)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        -0.57721566 1.6449341
        >>> ctx.default()
        """
        cdef arb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        u = arb_poly.__new__(arb_poly)
        arb_poly_digamma_series(u.val, self.val, n, getprec())
        return u

    def sin_cos_series(self, slong n):
        """
        Return the power series of sin(self) and cos(self), as a tuple
        ``(sin, cos)``, each truncated to length n.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([0, 1])
        >>> s, c = x.sin_cos_series(4)
        >>> ctx.dps = 10
        >>> print(s[3].str(8, radius=False), c[2].str(8, radius=False))
        -0.16666667 -0.50000000
        >>> ctx.default()
        """
        cdef arb_poly u, v
        if n < 1:
            raise ValueError("n must be positive")
        u = arb_poly.__new__(arb_poly)
        v = arb_poly.__new__(arb_poly)
        arb_poly_sin_cos_series(u.val, v.val, self.val, n, getprec())
        return u, v

    def zeta_series(self, slong n, a=1, bint deflate=False):
        """
        Return the power series of the Riemann or Hurwitz zeta function
        zeta(self, a) truncated to length n.

        If ``deflate`` is true, zeta(self, a) - 1/(self - 1) is
        computed instead, which is regular at self = 1.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([2, 1])
        >>> p = x.zeta_series(3)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        1.6449341 -0.93754825
        >>> ctx.default()
        """
        cdef arb_poly u
        if n < 1:
            raise ValueError("n must be positive")
        a = arb(a)
        u = arb_poly.__new__(arb_poly)
        arb_poly_zeta_series(u.val, self.val, (<arb>a).val, deflate, n, getprec())
        return u

    def lambertw_series(self, slong n, branch=0):
        """
        Return the power series of the Lambert W function W_k(self)
        truncated to length n. The branch k must be 0 or -1.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([0, 1])
        >>> p = x.lambertw_series(5)
        >>> ctx.dps = 10
        >>> print(p[3].str(8, radius=False), p[4].str(8, radius=False))
        1.5000000 -2.6666667
        >>> ctx.default()
        """
        cdef arb_poly u
        cdef int flags
        if n < 1:
            raise ValueError("n must be positive")
        if not isinstance(branch, int):
            raise TypeError("branch must be an integer")
        if branch == 0:
            flags = 0
        elif branch == -1:
            flags = 1
        else:
            raise ValueError("invalid branch")
        u = arb_poly.__new__(arb_poly)
        arb_poly_lambertw_series(u.val, self.val, flags, n, getprec())
        return u

    def polylog_series(self, z, slong n):
        """
        Return the power series of the polylogarithm Li_s(z) truncated to
        length n, where ``self`` is the series for the order s and ``z``
        is a real number.

        The result is computed with :meth:`.acb_poly.polylog_series`. If
        the result is not real, which happens for z > 1 (on the branch
        cut), the coefficients are nan.

        >>> from flint import arb_poly, ctx
        >>> x = arb_poly([2, 1])
        >>> p = x.polylog_series(0.5, 3)
        >>> ctx.dps = 10
        >>> print(p[0].str(8, radius=False), p[1].str(8, radius=False))
        0.58224053 -0.067314760
        >>> ctx.default()
        """
        if n < 1:
            raise ValueError("n must be positive")
        z = arb(z)
        if not z <= 1:
            return arb_poly([arb.nan()] * n)
        return acb_poly(self).polylog_series(z, n).real
