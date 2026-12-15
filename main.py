import os
from itertools import compress
from math import gcd, isqrt

# Deterministic Miller-Rabin for n < 2,152,302,898,747: bases 2,3,5,7,11.
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
_PRIMORIAL = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37


def is_prime(n):
    if n < 2:
        return False
    if n <= 37:
        return n in _SMALL
    if gcd(n, _PRIMORIAL) != 1:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 3, 5, 7, 11):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def count_narrow(left, right):
    total = 1 if left <= 2 <= right else 0
    start = left if left & 1 else left + 1
    for n in range(max(start, 3), right + 1, 2):
        if is_prime(n):
            total += 1
    return total


def odd_primes(limit):
    """Odd primes up to limit, by a plain odd-only sieve."""
    if limit < 3:
        return []
    size = (limit + 1) // 2
    sieve = bytearray(b"\x01") * size
    sieve[0] = 0
    root = isqrt(limit)
    for i in range(3, root + 1, 2):
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start::i] = bytes((size - 1 - start) // i + 1)
    return list(compress(range(3, limit + 1, 2), sieve[1:]))


# Presieve pattern over odd residues for primes 3, 5, 7, 11, 13.
# Index j stands for the odd number 2j + 1 modulo 2 * 15015.
_PATTERN_PERIOD = 3 * 5 * 7 * 11 * 13


def make_pattern():
    pattern = bytearray(b"\x01") * _PATTERN_PERIOD
    for p in (3, 5, 7, 11, 13):
        start = (p - 1) // 2
        pattern[start::p] = bytes((_PATTERN_PERIOD - 1 - start) // p + 1)
    return pattern


def sieve_span(left, right, primes, pattern, zeros):
    """Odd-only segmented sieve of [left, right]; returns (first_odd, seg)."""
    lo = left if left & 1 else left + 1
    if lo > right:
        return lo, bytearray()
    n = (right - lo) // 2 + 1
    offset = ((lo - 1) // 2) % _PATTERN_PERIOD
    seg = (pattern * ((n + offset) // _PATTERN_PERIOD + 1))[offset:offset + n]
    if lo == 1:
        seg[0] = 0
    if lo <= 13:
        for p in (3, 5, 7, 11, 13):
            if lo <= p <= right:
                seg[(p - lo) // 2] = 1
    zero_view = memoryview(zeros)
    zero_len = len(zeros)
    for p in primes:
        square = p * p
        if square > right:
            break
        if square >= lo:
            start = square
        else:
            rem = lo % p
            start = lo if rem == 0 else lo + (p - rem)
            if not start & 1:
                start += p
        if start > right:
            continue
        i = (start - lo) // 2
        count = (n - 1 - i) // p + 1
        if count <= zero_len:
            seg[i::p] = zero_view[:count]
        else:
            seg[i::p] = bytes(count)
    return lo, seg


def count_in_span(seg, lo, left, right):
    total = 1 if left <= 2 <= right else 0
    first = left if left & 1 else left + 1
    if first < lo:
        first = lo
    if first > right:
        return total
    return total + sum(seg[(first - lo) // 2:(right - lo) // 2 + 1])


def solve(intervals):
    answers = {}
    sieve_jobs = []
    for left, right in intervals:
        if (left, right) in answers:
            continue
        width = right - left
        if width == 0:
            answers[(left, right)] = 1 if is_prime(left) else 0
        elif width <= 4000 and right > 40_000_000_000:
            answers[(left, right)] = count_narrow(left, right)
        else:
            answers[(left, right)] = None
            sieve_jobs.append((left, right))
    if not sieve_jobs:
        return [answers[pair] for pair in intervals]

    max_right = max(right for _, right in sieve_jobs)
    total_width = sum(right - left for left, right in sieve_jobs)
    primes = [p for p in odd_primes(isqrt(max_right)) if p >= 17]
    pattern = make_pattern()
    zeros = bytes(1 << 20)

    # One sieve from the bottom when it covers the work cheaply:
    # many small intervals, or intervals starting near 1.
    if max_right <= 25_000_000 and (
        len(sieve_jobs) >= 50 or total_width * 2 >= max_right
    ):
        lo, seg = sieve_span(1, max_right, primes, pattern, zeros)
        for left, right in sieve_jobs:
            answers[(left, right)] = count_in_span(seg, lo, left, right)
        return [answers[pair] for pair in intervals]


    # Merge overlapping or close intervals so each stretch is sieved once;
    # merging across a gap up to a million beats another prime loop high up.
    sieve_jobs.sort()
    spans = []
    for left, right in sieve_jobs:
        if spans:
            span_left, span_right, members = spans[-1]
            gap = left - span_right
            if gap <= 1_000_000 and right - span_left <= 25_000_000:
                if right > span_right:
                    spans[-1] = (span_left, right, members)
                members.append((left, right))
                continue
        spans.append((left, right, [(left, right)]))

    for span_left, span_right, members in spans:
        lo, seg = sieve_span(span_left, span_right, primes, pattern, zeros)
        for left, right in members:
            answers[(left, right)] = count_in_span(seg, lo, left, right)
    return [answers[pair] for pair in intervals]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        nums = list(map(int, handle.read().split()))
    count = nums[0]
    intervals = [
        (nums[1 + 2 * i], nums[2 + 2 * i]) for i in range(count)
    ]
    result = solve(intervals)
    os.makedirs(out_dir, exist_ok=True)
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as handle:
        handle.write("\n".join(map(str, result)))
        handle.write("\n")


if __name__ == "__main__":
    main()
