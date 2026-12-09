"""Diagnostic benchmark for multipoint nmod polynomial evaluation.

Run from the repository root in an environment with python-flint built:
    python benchmarks/bench_nmod_poly_multipoint_evaluate.py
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
    print("degree  points  scalar_us  multipoint_us  speedup")

    for degree in (64, 256, 1024):
        poly = flint.nmod_poly(
            [(17 * i * i + 3 * i + 1) % modulus for i in range(degree)],
            modulus,
        )
        for count in (16, 64, 256, 1024):
            points = list(range(count))
            number = max(1, 2048 // count)
            scalar_us = median_us(
                lambda: [poly(x) for x in points], number
            )
            multipoint_us = median_us(
                lambda: poly.multipoint_evaluate(points), number
            )
            print(
                f"{degree:6d}  {count:6d}  {scalar_us:9.2f}  "
                f"{multipoint_us:13.2f}  {scalar_us / multipoint_us:7.2f}x"
            )


if __name__ == "__main__":
    main()
