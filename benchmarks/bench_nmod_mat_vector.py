"""Diagnostic benchmarks for nmod_mat vector operations.

Run from the repository root in an environment with python-flint built:
    python benchmarks/bench_nmod_mat_vector.py

The comparisons measure the direct vector methods against equivalent
one-column/one-row matrix operations and the existing matrix solve API.
"""

import platform
import statistics
import sys
import timeit

import flint


def median_us(function, number):
    samples = timeit.repeat(function, number=number, repeat=5)
    return statistics.median(samples) * 1e6 / number


def main():
    modulus = 65537

    print(f"Python: {sys.version.split()[0]}")
    print(f"python-flint: {flint.__version__}")
    print(f"Platform: {platform.platform()}")
    print(f"CPU: {platform.processor() or platform.machine()}")
    print(f"FLINT threads: {flint.ctx.threads}")
    print()
    print("size  mul_vec speedup  vec_mul speedup  solve_vec speedup")

    for n in (8, 32, 128, 512):
        entries = [
            1 if i == j else ((17 * i + 11 * j + 1) % modulus if j < i else 0)
            for i in range(n)
            for j in range(n)
        ]
        matrix = flint.nmod_mat(n, n, entries, modulus)
        vector = [(i * i + 3 * i + 7) % modulus for i in range(n)]

        column = flint.nmod_mat(n, 1, vector, modulus)
        row = flint.nmod_mat(1, n, vector, modulus)
        rhs_values = matrix.mul_vec(vector)
        rhs_column = flint.nmod_mat(n, 1, rhs_values, modulus)

        assert matrix.mul_vec(vector) == (matrix * column).entries()
        assert matrix.vec_mul(vector) == (row * matrix).entries()
        assert matrix.solve_vec(rhs_values) == [
            flint.nmod(x, modulus) for x in vector
        ]
        assert matrix.solve_vec(rhs_values) == matrix.solve(rhs_column).entries()

        number = max(1, 4096 // (n * n))
        mul_vec_speedup = median_us(
            lambda: (matrix * column).entries(), number
        ) / median_us(lambda: matrix.mul_vec(vector), number)
        vec_mul_speedup = median_us(
            lambda: (row * matrix).entries(), number
        ) / median_us(lambda: matrix.vec_mul(vector), number)
        solve_vec_speedup = median_us(
            lambda: matrix.solve(rhs_column).entries(), number
        ) / median_us(lambda: matrix.solve_vec(rhs_values), number)

        print(
            f"{n:4d}  {mul_vec_speedup:14.2f}x  "
            f"{vec_mul_speedup:14.2f}x  {solve_vec_speedup:16.2f}x"
        )


if __name__ == "__main__":
    main()
