"""Exact arithmetic for 'Rescaling the two-stage sweep'.

The input bounds are those of DualverseAI / radon_spectrist at
https://github.com/dualverse-ai/no-three-in-line/tree/a200c690514e8dbcd07d8a47d8d9a77e4a69cdce/lower-bound-1.5682883
See replays/h4_ubsan_32t_replay.log lines 1, 8 and 29, and
m83_verify_int128.cpp lines 26 and 540-549. This checks the deduction
from the reported certificate. It does not run the geometric verifier.
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Please run without -O.")

M = Q(1445334499, 921600000)
A = Q(19192320, 9600000)
q0 = Q(17279991828882727034256, 17280000000000000000000)
q1 = Q(4423679998341573347235636, 4423680000000000000000000)
c = Q(303964, 10**6)
assert 0 < q0 < q1 < 1 and A == Q("1.9992")
assert M == Q(134946167 + 1310388332, 96**2 * 100000)

# The angular coefficient after rescaling is at most s^2 B / pi^2.
B = 3 * max(q0, q1) / c
assert B == Q(4851100786432574633, 491520000000000000)

def atan_sum(q, n):
    """Alternating series for arctan(1/q), truncated after n terms."""
    return sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))

# Machin's identity. Even partial sums are lower bounds for arctan.
lo = 16 * atan_sum(5, 18) - 4 * atan_sum(239, 7)
hi = 16 * atan_sum(5, 19) - 4 * atan_sum(239, 8)
assert 0 < lo < hi and 3 < c * lo**2

# A single rational multiplier with strict margins.
s = Q("1.00000073888263036")
target = Q("1.568289460647305")
assert 1 < s and s*A < 2 and s**2 * B < Q("3.141592653589793238")**2 < lo**2
assert s*M > target

# For s_* = pi/sqrt(B), bound the line load and the limiting mass.
assert (A * hi)**2 < Q("1.999202")**2 * B
lower = Q("1.568289460647305094")
upper = lower + Q(1, 10**18)
assert lower**2 * B < (M * lo)**2 < (M * hi)**2 < upper**2 * B
print("Fixed scale 1.00000073888263036 gives sM > 1.568289460647305.")
print("Limiting line load < 1.999202.")
print("1.568289460647305094 < M pi / sqrt(B) < 1.568289460647305095.")
