"""Elimination rules and comparison criteria, using one-based positions.

Notation follows the Ukrainian manuscript (17-page revised version).
A means the first rule wins, B the second, T a tie.
"""
from fractions import Fraction
from itertools import groupby, islice, cycle
from typing import Callable, Iterable


def dyadic(n: int) -> tuple[int, int]:
    """Return m, k such that n = 2**m + k."""
    if n < 1:
        raise ValueError("n must be positive")
    m = n.bit_length() - 1
    return m, n - (1 << m)


def J(n: int) -> int:
    return 2 * dyadic(n)[1] + 1


def K(n: int) -> int:
    return n + 1 - J(n)


def H(n: int) -> int:
    return 1 << dyadic(n)[0]


def directions(pattern: str, m: int) -> str:
    """First m directions of the repetition of a nonempty finite pattern."""
    if not pattern or set(pattern) - {"L", "R"}:
        raise ValueError("pattern must be a nonempty L/R string")
    return "".join(islice(cycle(pattern), m))


def row_sim(n: int, sigma: Iterable[str]) -> int:
    """Direct elimination, without using the bitwise survivor formula."""
    if n < 1:
        raise ValueError("n must be positive")
    people = list(range(1, n + 1))
    it = iter(sigma)
    while len(people) > 1:
        d = next(it)
        if d == "L":
            people = people[1::2]
        elif d == "R":
            people = people[::-1][1::2][::-1]
        else:
            raise ValueError("direction must be L or R")
    return people[0]


def left_mask(sigma: Iterable[str], m: int) -> int:
    prefix = "".join(islice(sigma, m))
    if len(prefix) != m or set(prefix) - {"L", "R"}:
        raise ValueError("provide at least m valid directions")
    return sum(1 << t for t, d in enumerate(prefix) if d == "L")


def M_sigma(n: int, sigma: Iterable[str]) -> int:
    """Theorem 3.1: 1 + (k OR Lambda_m)."""
    m, k = dyadic(n)
    return 1 + (k | left_mask(sigma, m))


def M(n: int) -> int:
    m, k = dyadic(n)
    d = 2 * ((m + 1) // 2)
    S_odd = sum(1 << t for t in range(1, m, 2) if (k >> t) & 1)
    return ((1 << d) + 2) // 3 + S_odd


def circle_sim(n: int, step: Callable[[int], int], reverse=False) -> int:
    """Direct circular elimination. step(r) is the step with r survivors."""
    if n < 1:
        raise ValueError("n must be positive")
    people = list(range(n, 0, -1) if reverse else range(1, n + 1))
    pos = 0
    while len(people) > 1:
        r = len(people)
        q = step(r)
        if q < 1:
            raise ValueError("step must be positive")
        pos = (pos + q - 1) % r
        people.pop(pos)
    return people[0]


def circle_table(N: int, step: Callable[[int], int]) -> list[int]:
    """Recurrence (2.1), indexed by n; index 0 is a dummy zero."""
    if N < 1:
        raise ValueError("N must be positive")
    v = [0, 1]
    for n in range(2, N + 1):
        q = step(n)
        if q < 1:
            raise ValueError("step must be positive")
        v.append((v[-1] + q - 1) % n + 1)
    return v


def Jq_table(q: int, N: int) -> list[int]:
    return circle_table(N, lambda n: q)


def V_table(a: int, b: int, N: int) -> list[int]:
    return circle_table(N, lambda n: a if n % 2 == 0 else b)


def P(x: int) -> int:
    """Regular paperfolding bit (OEIS A038189), starting at x=1."""
    if x < 1:
        raise ValueError("x must be positive")
    return (x // (2 * (x & -x))) & 1


def thue_morse(x: int) -> int:
    return x.bit_count() & 1


def D1(x: int, n: int) -> int:
    return min(x - 1, n - x + 1)


def rho(x: int, n: int) -> int:
    return abs(2 * x - n - 1)


def compare(a: int, b: int) -> str:
    return "A" if a > b else "B" if a < b else "T"


def score(x: int, n: int, criterion: str, alpha: Fraction | None = None):
    """Greater score wins; smaller distances are expressed as negative scores."""
    if criterion == "position":
        return x
    if criterion == "D1":
        return -D1(x, n)
    if criterion == "center":
        return -rho(x, n)
    if criterion == "depth":
        return -(x.bit_length() - 1)
    if criterion == "paperfolding":
        return P(x)
    if criterion == "thue_morse":
        return thue_morse(x)
    if criterion == "target":
        if alpha is None or not 0 < alpha < 1:
            raise ValueError("target requires 0 < alpha < 1")
        return -abs(alpha.denominator * x - alpha.numerator * n)
    raise ValueError(f"unknown criterion {criterion!r}")


def winner(a, b, n, criterion="position", alpha=None):
    return compare(score(a, n, criterion, alpha), score(b, n, criterion, alpha))


def word(first, second, start, end, criterion="position", alpha=None) -> str:
    """Inclusive n range; first and second are functions of n."""
    return "".join(winner(first(n), second(n), n, criterion, alpha)
                   for n in range(start, end + 1))


def block(first, second, m, criterion="position", alpha=None):
    return word(first, second, 1 << m, (1 << (m + 1)) - 1, criterion, alpha)


def runs(w: str):
    """Maximal runs as (letter, length), including ties."""
    return [(c, sum(1 for _ in items)) for c, items in groupby(w)]


def hamming(a, b):
    if len(a) != len(b):
        raise ValueError("Hamming distance requires equal lengths")
    return sum(x != y for x, y in zip(a, b))


def jacobsthal(j):
    return ((1 << j) - (-1)**j) // 3


def reset_points(values, step):
    return [n for n in range(2, len(values))
            if values[n] != values[n-1] + step(n)]


def periodic_automaton(n: int, preperiod: str, period: str) -> str:
    """Theorem 3.6: LSD-first DFA with position class, g and g_old.

    The saved sign before the last read 1 discards the leading bit of n.
    The preperiod may be empty; period must be nonempty.
    """
    if n < 2 or not period or set(preperiod + period) - {"L", "R"}:
        raise ValueError("invalid n or direction sequence")
    sequence = preperiod + period
    h = len(preperiod)
    t = 0
    g = previous = 0
    for bit in reversed(bin(n)[2:]):
        if bit == "1":
            previous, g = g, 1
        elif sequence[t] == "L":
            g = -1
        t += 1
        if t == len(sequence):
            t = h
    return compare(previous, 0)
