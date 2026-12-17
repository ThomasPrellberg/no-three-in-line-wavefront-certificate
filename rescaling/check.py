"""Exact arithmetic for 'A further application of Theorem 2'.

Inputs from D. Wright, d3lefts/d3lefts at 3f2d5f2, 98a-graded/NOTE.md,
checkA.py (EXT) and logs/replay.log. The geometric bounds are assumed.
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Please run without -O.")

lam = Q("1.00000073")
M = lam * Q(1445165795, 921600000) + Q(5291163, 10**5 * 3072**2)
assert M == Q(115613761369791803, 73728000000000000)
A = lam * Q(9599039, 4800000)
patch = Q("0.999999")  # both printed maxima are 0.9999984267
K = Q(8422049967282687, 2560 * 10**12)
s = Q("1.00000000942659")

# Machin's identity and alternating bounds for arctan(1/q).
def atan_sum(q, n):
    return sum(Q((-1)**j, (2*j+1) * q**(2*j+1)) for j in range(n))

lo = 16 * atan_sum(5, 16) - 4 * atan_sum(239, 7)
hi = 16 * atan_sum(5, 17) - 4 * atan_sum(239, 8)
assert Q("3.141592653589793") < lo < hi < Q("3.141592653589794")

# Enclose B = 3 lambda^2 K / pi^2 and verify the fixed scale.
b_lo = 3 * lam**2 * K / hi**2
b_hi = 3 * lam**2 * K / lo**2
assert max(A**2 / 4, patch) < b_lo < b_hi < 1
assert 1 < s and s*A < 2 and 3*(s*lam)**2*K < Q("3.141592653589793")**2
assert s*M > Q("1.5681120125276")

# Check the displayed digits without taking a floating-point square root.
limit = Q("1.5681120125276185")
assert limit**2 * b_hi < M**2 < (limit + Q(1, 10**16))**2 * b_lo
print("Fixed scale 1.00000000942659 gives sM > 1.5681120125276.")
print("Limiting bound lies strictly between 1.5681120125276185 and 1.5681120125276186.")
