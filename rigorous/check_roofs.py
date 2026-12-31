"""Lower bounds for the roofs r_rho in ball arithmetic (python3 check_roofs.py)."""
import json, glob
from flint import arb, arb_poly, fmpq, fmpq_poly, ctx
ctx.prec = 200
def q(s):
    m, e = s.split('e'); a, _, b = m.partition('.'); e = int(e)-len(b); n = int(a+b); return fmpq(n*10**e) if e >= 0 else fmpq(n, 10**(-e))
def poly(c):
    x = fmpq_poly([-1, 2]); T0, T1 = fmpq_poly([1]), x; s = fmpq_poly([0])
    for a in c: s += q(a)*T0; T0, T1 = T1, 2*x*T1-T0
    return s
for f in sorted(glob.glob('../model/model_*.json')):
    M = json.load(open(f)); lu = (arb(int(M.get('disc', 1201))).sqrt()-11)/2; al = arb(8)/3/lu; R = arb_poly(poly(M['r_cheb'])); n = 2000; lo = 1e9
    for i in range(n):           # on u in [i/n,(i+1)/n]:  r = R - log(u)/(alpha lambda_u), and -log u is smallest at the right end
        m, r = (arb(2*i+1)/(2*n)).mid(), arb(1)/(2*n)*arb('1.0001'); v = R(arb_poly([m, 1]))(arb(0, r))-(arb(i+1)/n).log()/(al*lu); lo = min(lo, float(v.lower()))
    print(f.split('/')[-1], 'r >= %.6f' % lo)
