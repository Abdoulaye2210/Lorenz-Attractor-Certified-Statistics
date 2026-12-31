import numpy as np, json, re
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
def load(fn):
    rows=[]
    for line in open(fn):
        if line.startswith('batch'):
            p=line.split(); rows.append([float(p[3]),float(p[5]),float(p[7])])
    return np.array(rows)
runs=[load('../lorenz_numerics/lstats_h5e-4.txt'),load('../lorenz_numerics/long_A.txt'),load('../lorenz_numerics/long_B.txt')]
X=np.vstack(runs); n=len(X)
mean=X.mean(0); se=X.std(0,ddof=1)/np.sqrt(n)
returns=n*20000
C=json.load(open('../runs/rho28/certified_16384_1048576.json'))
def num(s): return Decimal(re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?',str(s))[0])
def iv(key,d):
    a,b=C[key]; q=Decimal(1).scaleb(-d)
    return '[%s,\\ %s]'%(num(a).quantize(q,rounding=ROUND_FLOOR),num(b).quantize(q,rounding=ROUND_CEILING))
def pm(m,s,d): return '%.*f \\pm %.*f'%(d,m,d,s)
out=r'''\begin{table}[t]
\caption{Certified values for $f_L$ (Theorem~\ref{thm:main}) and direct simulation of~\eqref{eq:lorenz}: %d batches of $2\cdot10^4$ returns in three independent runs, about $%.1f\cdot10^{%d}$ returns in total; mean $\pm$ one standard error. The last column is the periodic orbit value of~\cite{Viswanath04}, with its estimated error.}\label{tab:compare}
\centering\small
\begin{tabular}{llll}
\toprule
quantity & certified for $f_L$ & simulation & \cite{Viswanath04}\\
\midrule
mean return time & $%s$ & $%s$ & \\
largest exponent & $%s$ & $%s$ & $0.905630\pm0.00005$\\
mean of $z$ & $%s$ & $%s$ & \\
\bottomrule
\end{tabular}
\end{table}
'''
e=int(np.floor(np.log10(returns))); mant=returns/10**e
txt=out%(n,mant,e,iv('rbar',9),pm(mean[0],se[0],6),iv('lam1',8),pm(mean[1],se[1],6),iv('nuz',7),pm(mean[2],se[2],5))
open('tab_compare_main.tex','w').write(txt)     # gen_new.py adds the second simulation
print(txt)
print("batches per run:",[len(r) for r in runs])
for i,nm in enumerate(['ret','lam1','z']):
    cert={'ret':C['rbar'],'lam1':C['lam1'],'z':C['nuz']}[nm]; c=float(num(cert[0]))
    print(nm,"mean %.9f se %.2e  certified-sim = %.2e (%.2f se)"%(mean[i],se[i],c-mean[i],(c-mean[i])/se[i]))
