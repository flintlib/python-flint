"""Diagnostic benchmark for multipoint nmod polynomial evaluation.

Run from the repository root in an environment with python-flint built:
    python benchmarks/bench_nmod_poly_multipoint_evaluate.py

This uses only the Python standard library. For more rigorous measurements,
run on an otherwise idle machine and repeat the benchmark.
"""

import platform
import statistics
import sys
import timeit

import flint


def main():
    modulus = 65537
    poly = flint.nmod_poly([(17 * i * i + 3 * i + 1) % modulus for i in range(128)], modulus)

    print(f"Python: {sys.version.split()[0]}")
    print(f"python-flint: {flint.__version__}")
    print(f"Platform: {platform.platform()}")
    print(f"CPU: {platform.processor() or platform.machine()}")
    print(f"FLINT threads: {flint.ctx.threads}")
    print()
    print("points  scalar_us  multipoint_us  speedup")

    for count in (1, 4, 16, 64, 256, 1024):
        points = list(range(count))
        number = max(1, 2048 // count)

        scalar_times = timeit.repeat(
            lambda: [poly(x) for x in points],
            number=number,
            repeat=7,
        )
        multipoint_times = timeit.repeat(
            lambda: poly.multipoint_evaluate(points),
            number=number,
            repeat=7,
        )

        scalar_us = statistics.median(scalar_times) * 1e6 / number
        batch_us = statistics.median(batch_times) * 1e6 / number
        print(
            f"{count:6d}  {scalar_us:9.2f}  {batch_us:8.2f}  "
            f"{scalar_us / batch_us:7.2f}x"
        )


if __name__ == "__main__":
    main()
