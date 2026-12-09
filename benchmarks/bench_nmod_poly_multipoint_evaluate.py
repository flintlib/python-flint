"""Benchmark scalar and multipoint evaluation across degrees and point counts."""

import platform
import statistics
import sys
import timeit

import flint


def measure_us(function, number):
    function()  # warm-up
    samples = [x * 1e6 / number for x in timeit.repeat(function, number=number, repeat=7)]
    median = statistics.median(samples)
    mad = statistics.median(abs(x - median) for x in samples)
    return median, mad


def main():
    modulus = 65537
    print(f"Python: {sys.version.split()[0]}")
    print(f"python-flint: {flint.__version__}")
    print(f"Platform: {platform.platform()}")
    print(f"CPU: {platform.processor() or platform.machine()}")
    print(f"FLINT threads: {flint.ctx.threads}")
    print()
    print("degree points scalar_us scalar_MAD_us multipoint_us multipoint_MAD_us speedup")

    for degree in (16, 128, 1024):
        poly = flint.nmod_poly(
            [(17 * i * i + 3 * i + 1) % modulus for i in range(degree)],
            modulus,
        )
        for count in (10, 100, 1000, 10000, 100000):
            points = list(range(count))
            number = max(1, 2048 // count)
            scalar_us, scalar_mad = measure_us(lambda: [poly(x) for x in points], number)
            multipoint_us, multipoint_mad = measure_us(lambda: poly.multipoint_evaluate(points), number)
            print(f"{degree:6d} {count:6d} {scalar_us:10.2f} {scalar_mad:13.2f} {multipoint_us:13.2f} {multipoint_mad:17.2f} {scalar_us / multipoint_us:7.2f}x")


if __name__ == "__main__":
    main()
