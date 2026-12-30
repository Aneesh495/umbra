"""Independently verify real Fortran spectral CSV output for all bounded monomials."""
from __future__ import annotations

import csv
import math
import pathlib
import subprocess
import sys


def check(binary: pathlib.Path) -> None:
    cases = nodes = evaluations = 0
    for rule in ("gl", "lgl"):
        for order in range(0 if rule == "gl" else 1, 17):
            for power in range(order + 1):
                completed = subprocess.run(
                    [str(binary), "spectral", rule, str(order), str(power)],
                    check=True, capture_output=True, text=True,
                )
                rows = list(csv.reader(completed.stdout.splitlines()))
                assert rows[0] == ["spectral-v1", rule, str(order), str(power)], rows[0]
                n = order + 1
                assert len(rows) == 1 + n + 17
                xs, ws = [], []
                for i, row in enumerate(rows[1:n+1]):
                    assert row[:2] == ["node", str(i)]
                    x, w, value, derivative, coefficient = map(float, row[2:])
                    assert all(map(math.isfinite, (x, w, value, derivative, coefficient)))
                    assert -1 <= x <= 1 and w > 0
                    assert abs(value - x**power) < 1e-13
                    expect_derivative = power*x**(power-1) if power else 0.0
                    assert abs(derivative - expect_derivative) < 2e-10, (rule, order, power, i)
                    xs.append(x)
                    ws.append(w)
                assert all(a < b for a, b in zip(xs, xs[1:]))
                assert abs(sum(ws) - 2) < 2e-13
                expected_integral = 0.0 if power % 2 else 2/(power+1)
                assert abs(sum(w*x**power for x, w in zip(xs, ws)) - expected_integral) < 2e-13
                for i, row in enumerate(rows[n+1:]):
                    assert row[:2] == ["eval", str(i)]
                    x, value = map(float, row[2:])
                    expected_x = -1 + i/8
                    assert abs(x-expected_x) < 1e-14
                    assert abs(value-expected_x**power) < 2e-11, (rule, order, power, i)
                cases += 1
                nodes += n
                evaluations += 17
    invalid = [(), ("gl", "1"), ("bad", "3", "2"), ("gl", "17", "0"),
               ("lgl", "0", "0"), ("gl", "-1", "0"), ("gl", "4", "5"),
               ("gl", "1.0", "0"), ("gl", "1", "0", "extra")]
    for args in invalid:
        completed = subprocess.run([str(binary), "spectral", *args], capture_output=True, text=True)
        assert completed.returncode != 0 and "spectral-v1" not in completed.stdout, args
    print(f"Native spectral CLI: {cases} independent cases, {nodes} nodal rows, "
          f"{evaluations} evaluation rows, {len(invalid)} invalid controls")


if __name__ == "__main__":
    path = pathlib.Path(sys.argv[1] if len(sys.argv) == 2 else "bin/umbra").resolve()
    check(path)
