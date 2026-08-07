"""Exact rational-interval verifier for arXiv:2606.06655, Conjecture 3.1.

The conjecture predicts rho(v) > rho(w) whenever the equal-length binary
words v,w are outside R and |v|_1 < |w|_1.  We certify the reverse strict
inequality for v=0000 and w=0010.  Only Python's standard library is used.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


@dataclass(frozen=True)
class Interval:
    lo: Fraction
    hi: Fraction

    def __post_init__(self) -> None:
        require(self.lo <= self.hi, "reversed interval")

    @staticmethod
    def point(value: int | Fraction) -> "Interval":
        q = Fraction(value)
        return Interval(q, q)

    def __add__(self, other: "Interval") -> "Interval":
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self) -> "Interval":
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other: "Interval") -> "Interval":
        return self + (-other)

    def __mul__(self, other: "Interval") -> "Interval":
        values = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return Interval(min(values), max(values))

    def reciprocal(self) -> "Interval":
        require(not (self.lo <= 0 <= self.hi), "division interval contains zero")
        values = (1 / self.lo, 1 / self.hi)
        return Interval(min(values), max(values))

    def __truediv__(self, other: "Interval") -> "Interval":
        return self * other.reciprocal()

    def power(self, exponent: int) -> "Interval":
        require(exponent >= 0, "negative exponent")
        result = Interval.point(1)
        base = self
        e = exponent
        while e:
            if e & 1:
                result = result * base
            base = base * base
            e >>= 1
        return result


def borders(word: str) -> tuple[tuple[int, int], ...]:
    return tuple(
        (j, word[:j].count("1"))
        for j in range(1, len(word) + 1)
        if word[:j] == word[-j:]
    )


def exceptional_words(k: int) -> set[str]:
    return {
        "1" * (k - 1) + "0",
        "1" + "0" * (k - 1),
        "0" * (k - 1) + "1",
        "0" + "1" * (k - 1),
    }


def polynomial_from_borders(data: tuple[tuple[int, int], ...], k: int) -> tuple[int, ...]:
    """Coefficients of p(x)=-[(1-2x)S(x)+x^k], S=sum x^(k-j)."""
    f = [0] * (k + 1)
    for j, _ in data:
        degree = k - j
        f[degree] += 1
        f[degree + 1] -= 2
    f[k] += 1
    return tuple(-coefficient for coefficient in f)


def poly_value(coefficients: tuple[int, ...], x: Fraction) -> Fraction:
    value = Fraction(0)
    for coefficient in reversed(coefficients):
        value = value * x + coefficient
    return value


def isolate_root(coefficients: tuple[int, ...], steps: int = 120) -> Interval:
    derivative = tuple(i * coefficients[i] for i in range(1, len(coefficients)))
    # Both examples have p'(x)>0 on [1/2,1].  Exact endpoint/convexity
    # checks make uniqueness in the entropy-root interval explicit.
    require(poly_value(derivative, Fraction(1, 2)) > 0, "derivative not positive at 1/2")
    second = tuple(i * derivative[i] for i in range(1, len(derivative)))
    require(poly_value(second, Fraction(1, 2)) >= 0, "derivative not increasing")
    require(poly_value(second, Fraction(1)) >= 0, "derivative not increasing")
    lo, hi = Fraction(1, 2), Fraction(1)
    require(poly_value(coefficients, lo) < 0 < poly_value(coefficients, hi), "root not bracketed")
    for _ in range(steps):
        mid = (lo + hi) / 2
        if poly_value(coefficients, mid) < 0:
            lo = mid
        else:
            hi = mid
    require(poly_value(coefficients, lo) < 0 < poly_value(coefficients, hi), "bad root interval")
    return Interval(lo, hi)


def rho_interval(root: Interval, data: tuple[tuple[int, int], ...]) -> Interval:
    one = Interval.point(1)
    b = Interval.point(0)
    bx = Interval.point(0)
    by = Interval.point(0)
    for length, ones in data:
        inverse_power = one / root.power(length)
        b = b + inverse_power
        bx = bx + Interval.point(-length) * (one / root.power(length + 1))
        by = by + Interval.point(-ones) * inverse_power
    square = b * b
    dx = Interval.point(-2) - bx / square
    dy = -root - by / square
    return dy / (root * dx)


def decimal(q: Fraction, digits: int = 30) -> str:
    with localcontext() as ctx:
        ctx.prec = digits + 8
        value = Decimal(q.numerator) / Decimal(q.denominator)
        return f"{value:.{digits}f}"


def show_interval(name: str, interval: Interval) -> None:
    print(f"{name}=[{decimal(interval.lo)}, {decimal(interval.hi)}]")


def main() -> None:
    v, w = "0000", "0010"
    k = len(v)
    exceptions = exceptional_words(k)
    require(len(w) == k, "length mismatch")
    require(v.count("1") < w.count("1"), "weight order missing")
    require(v not in exceptions and w not in exceptions, "word is in R")
    bv, bw = borders(v), borders(w)
    require(bv == ((1, 0), (2, 0), (3, 0), (4, 0)), "unexpected v borders")
    require(bw == ((1, 0), (4, 1)), "unexpected w borders")

    pv = polynomial_from_borders(bv, k)
    pw = polynomial_from_borders(bw, k)
    require(pv == (-1, 1, 1, 1, 1), "unexpected v root polynomial")
    require(pw == (-1, 2, 0, -1, 1), "unexpected w root polynomial")
    rv = isolate_root(pv)
    rw = isolate_root(pw)
    rhov = rho_interval(rv, bv)
    rhow = rho_interval(rw, bw)
    require(rhov.hi < rhow.lo, "strict reverse inequality was not certified")

    print("Conjecture 3.1 scope check:")
    print(f"v={v}, |v|_1={v.count('1')}; w={w}, |w|_1={w.count('1')}; equal length={k}")
    print(f"R_{k}={sorted(exceptions)}; both outside=True")
    print(f"borders(v)={bv}; borders(w)={bw}")
    print(f"root_polynomial(v)=x^4+x^3+x^2+x-1")
    print(f"root_polynomial(w)=x^4-x^3+2x-1")
    show_interval("r_v", rv)
    show_interval("r_w", rw)
    show_interval("rho_v", rhov)
    show_interval("rho_w", rhow)
    gap = Interval(rhow.lo - rhov.hi, rhow.hi - rhov.lo)
    show_interval("rho_w-rho_v", gap)
    print("CERTIFIED: rho(0000) < rho(0010), opposite to the conjectured rho(0000) > rho(0010).")


if __name__ == "__main__":
    main()
