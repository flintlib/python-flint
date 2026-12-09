"""Benchmark subproduct-tree reuse across polynomial batches and point scales."""

import platform
import statistics
import sys
import timeit

import flint


def measure_ms(function, number):
    function()  # warm-up
    samples = [x * 1e3 / number for x in timeit.repeat(function, number=number, repeat=5)]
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
    print("degree polys points shared_ms shared_MAD_ms rebuild_ms rebuild_MAD_ms scalar_ms reuse_speedup")

    for degree in (16, 128, 1024):
        for poly_count in (2, 8, 32):
            polynomials = [
                flint.nmod_poly(
                    [(17 * i * i + 3 * i + 1 + 13 * j * i + j) % modulus for i in range(degree)],
                    modulus,
                )
                for j in range(poly_count)
            ]
            for point_count in (10, 100, 1000, 10000, 100000):
                points = list(range(point_count))
                expected = [[poly(x) for x in points] for poly in polynomials]
                shared = flint.nmod_poly.multipoint_evaluate_many(polynomials, points)
                assert shared == expected
                number = max(1, 512 // (poly_count * point_count))
                shared_ms, shared_mad = measure_ms(lambda: flint.nmod_poly.multipoint_evaluate_many(polynomials, points), number)
                rebuild_ms, rebuild_mad = measure_ms(lambda: [poly.multipoint_evaluate(points) for poly in polynomials], number)
                scalar_ms, _ = measure_ms(lambda: [[poly(x) for x in points] for poly in polynomials], number)
                print(f"{degree:6d} {poly_count:5d} {point_count:7d} {shared_ms:9.2f} {shared_mad:13.2f} {rebuild_ms:10.2f} {rebuild_mad:14.2f} {scalar_ms:9.2f} {rebuild_ms / shared_ms:8.2f}x")


if __name__ == "__main__":
    main()
