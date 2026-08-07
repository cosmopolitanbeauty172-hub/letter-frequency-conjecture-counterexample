"""Independent DP and transfer-matrix checks for forbidden 0000 and 0010."""

from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent / "vendor"))
import numpy as np  # type: ignore


def automaton(pattern: str) -> list[list[int | None]]:
    k = len(pattern)
    trans: list[list[int | None]] = [[None, None] for _ in range(k)]
    for state in range(k):
        prefix = pattern[:state]
        for bit in (0, 1):
            candidate = prefix + str(bit)
            if candidate.endswith(pattern):
                trans[state][bit] = None
                continue
            trans[state][bit] = max(j for j in range(k) if candidate.endswith(pattern[:j]))
    return trans


def parry_frequency(pattern: str) -> tuple[float, float]:
    trans = automaton(pattern)
    k = len(pattern)
    a = np.zeros((k, k), dtype=float)
    a1 = np.zeros((k, k), dtype=float)
    for i in range(k):
        for bit in (0, 1):
            j = trans[i][bit]
            if j is not None:
                a[i, j] += 1.0
                a1[i, j] += bit
    vals, right = np.linalg.eig(a)
    idx = int(np.argmax(vals.real))
    lam = float(vals[idx].real)
    r = right[:, idx].real
    vals_l, left = np.linalg.eig(a.T)
    idx_l = int(np.argmin(abs(vals_l - lam)))
    ell = left[:, idx_l].real
    if np.dot(ell, r) < 0:
        ell = -ell
    weights = ell * r
    # Stationary edge probability is ell_i A_ij r_j /(lambda * ell.r).
    rho = float(sum(ell[i] * a1[i, j] * r[j] for i in range(k) for j in range(k)) /
                (lam * np.dot(ell, r)))
    return lam, rho


def finite_dp(pattern: str, n: int) -> tuple[int, int, float]:
    trans = automaton(pattern)
    counts = [0] * len(pattern)
    ones = [0] * len(pattern)
    counts[0] = 1
    for _ in range(n):
        nc = [0] * len(pattern)
        no = [0] * len(pattern)
        for state in range(len(pattern)):
            for bit in (0, 1):
                target = trans[state][bit]
                if target is not None:
                    nc[target] += counts[state]
                    no[target] += ones[state] + bit * counts[state]
        counts, ones = nc, no
    total_count = sum(counts)
    total_ones = sum(ones)
    return total_count, total_ones, total_ones / (n * total_count)


def main() -> None:
    for pattern in ("0000", "0010"):
        lam, rho = parry_frequency(pattern)
        print(f"pattern={pattern} lambda={lam:.15f} parry_rho={rho:.15f}")
        for n in (50, 200, 1000):
            count, ones, finite = finite_dp(pattern, n)
            print(f"  n={n} count_digits={len(str(count))} ones_digits={len(str(ones))} rho_n={finite:.15f}")
    rho0 = parry_frequency("0000")[1]
    rho1 = parry_frequency("0010")[1]
    print(f"difference_rho_0000_minus_0010={rho0-rho1:.15f}")
    assert rho0 < rho1


if __name__ == "__main__":
    main()
