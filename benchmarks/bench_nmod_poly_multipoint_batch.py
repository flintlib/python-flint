"""Benchmark reuse of one FLINT subproduct tree across many polynomials.

Run from the repository root in an environment with python-flint built:
    python benchmarks/bench_nmod_poly_multipoint_batch.py
"""

import platform
import statistics
import sys
import timeit

import flint


def median_ms(function, number):
    samples = timeit.repeat(function, number=number, repeat=5)
    return statistics.median(samples) * 1e3 / number


def main():
    modulus = 65537
    degree = 512

    print(f"Python: {sys.version.split()[0]}")
    print(f"python-flint: {flint.__version__}")
    print(f"Platform: {platform.platform()}")
    print(f"CPU: {platform.processor() or platform.machine()}")
    print(f"FLINT threads: {flint.ctx.threads}")
    print()
    print("polys  points  shared_tree_ms  rebuild_each_ms  scalar_ms  reuse_speedup")

    for poly_count in (2, 8, 32):
        polynomials = [
            flint.nmod_poly(
                [
                    (17 * i * i + 3 * i + 1 + 13 * j * i + j) % modulus
                    for i in range(degree)
                ],
                modulus,
            )
            for j in range(poly_count)
        ]

        for point_count in (64, 256, 1024):
            points = list(range(point_count))
            expected = [[poly(x) for x in points] for poly in polynomials]
            shared = flint.nmod_poly.multipoint_evaluate_many(
                polynomials, points
            )
            assert shared == expected

            number = max(1, 512 // (poly_count * point_count))
            shared_ms = median_ms(
                lambda: flint.nmod_poly.multipoint_evaluate_many(
                    polynomials, points
                ),
                number,
            )
            rebuild_ms = median_ms(
                lambda: [
                    poly.multipoint_evaluate(points) for poly in polynomials
                ],
                number,
            )
            scalar_ms = median_ms(
                lambda: [
                    [poly(x) for x in points] for poly in polynomials
                ],
                number,
            )
            print(
                f"{poly_count:6d}  {point_count:6d}  {shared_ms:14.2f}  "
                f"{rebuild_ms:15.2f}  {scalar_ms:9.2f}  "
                f"{rebuild_ms / shared_ms:12.2f}x"
            )


if __name__ == "__main__":
    main()
