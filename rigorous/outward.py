"""Decimal output of the ends of mpmath intervals, rounded outward with exact rational arithmetic."""
from fractions import Fraction
def _dec(t, up, sig=25):                     # t: end of an interval as (sign, mantissa, exponent, bits)
    s, m, e, _ = t; v = Fraction(int(m))*Fraction(2)**int(e)*(-1 if s else 1)
    if v == 0: return '0.0'
    k = len(str(abs(v.numerator)))-len(str(v.denominator))                             # 10^(k-1) < |v| < 10^(k+1)
    if abs(v) < Fraction(10)**k: k -= 1
    q = v*Fraction(10)**(sig-1-k); n = -((-q.numerator)//q.denominator) if up else q.numerator//q.denominator
    d = str(abs(n)); return '%s%s.%se%d' % ('-' if n < 0 else '', d[0], d[1:], k+len(d)-sig)
def hi(x): z = _dec(x._mpi_[1], True); return '[%s, %s]' % (z, z)        # an upper bound, in the format [z, z] of the files
def lo(x): z = _dec(x._mpi_[0], False); return '[%s, %s]' % (z, z)       # a lower bound
