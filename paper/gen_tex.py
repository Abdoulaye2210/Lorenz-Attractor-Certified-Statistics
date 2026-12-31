"""Generate LaTeX tables and number macros directly from the computation outputs."""
import json, os, re
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING, getcontext
getcontext().prec=60
CAP='../runs/rho28/'
def num(s):
    s=str(s); m=re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?',s); return Decimal(m[0])
def dn(x,d): q=Decimal(1).scaleb(-d); return str(Decimal(x).quantize(q,rounding=ROUND_FLOOR))
def up(x,d): q=Decimal(1).scaleb(-d); return str(Decimal(x).quantize(q,rounding=ROUND_CEILING))
def upsig(x,sig):   # round up to 'sig' significant digits, LaTeX scientific if small
    x=Decimal(x); e=x.adjusted(); q=Decimal(1).scaleb(e-sig+1); v=x.quantize(q,rounding=ROUND_CEILING)
    if e<-3 or e>4:
        mant=(v.scaleb(-e)).quantize(Decimal(1).scaleb(-(sig-1)),rounding=ROUND_CEILING)
        return r'%s\cdot 10^{%d}'%(mant,e)
    return str(v)
C=json.load(open(CAP+'certified_16384_1048576.json'))
mac={}
def iv(key,d):
    a,b=C[key]; return dn(num(a),d), up(num(b),d)
mac['lamlo'],mac['lamhi']=iv('lam',9)
mac['rbarlo'],mac['rbarhi']=iv('rbar',9)
mac['zintlo'],mac['zinthi']=iv('zint',8)
mac['lamonelo'],mac['lamonehi']=iv('lam1',8)
mac['nuzlo'],mac['nuzhi']=iv('nuz',7)
a,b=C['lam3']; mac['lamthreelo']=dn(num(a),8); mac['lamthreehi']=up(num(b),8)
mac['dkylo'],mac['dkyhi']=iv('dky',8)
mac['epsbound']=upsig(num(C['eps']),3)
mac['Vdiff']=upsig(num(C['Vdiff']),3)
mac['suph']=up(num(C['suph']),6)
for k in ['P','Q','PV','QV','An','Bn','an','bn','rho','am','bm']:
    mac[k]=upsig(num(C[k]),5 if k in ('P','PV','QV','bn','bm') else 4)
mac['mcut']=str(C['m']); mac['nblock']=str(C['n'])
mac['rhoone']=upsig(num(C['rho1']),4); mac['Vrho']=upsig(num(C['Vrho']),4)
# fine and obs files
def kv(fn):
    d={}
    for line in open(fn):
        p=line.split()
        if len(p)>=2: d[p[0]]=p[1]
    return d
F=kv(CAP+'fine_1048576.txt'); O=kv(CAP+'obs_1048576.txt')
mac['VarD']=upsig(Decimal(F['VarD']),5); mac['supw']=up(Decimal(F['supw']),7); mac['Vw']=up(Decimal(F['Vw']),7)
mac['maxres']=upsig(Decimal(F['maxres']),3)
for nm,key in [('logFp','A'),('r','B'),('Z','C')]:
    mac['obs'+key+'lo']=dn(Decimal(O[nm+'_lo']),12); mac['obs'+key+'hi']=up(Decimal(O[nm+'_hi']),12); mac['sup'+key]=up(Decimal(O[nm+'_sup']),4)
mac['Sone']=upsig(Decimal(O['S1']),4); mac['Stwo']=upsig(Decimal(O['S2']),4); mac['Sthree']=upsig(Decimal(O['S3']),4)
# LY
LY=[l.split() for l in open(CAP+'ly_12_1e-4.txt') if not l.startswith('#')]
mac['Lamone']=up(Decimal(LY[0][1]),6); mac['Bone']=up(Decimal(LY[0][2]),4)
mac['Lamtw']=up(Decimal(LY[-1][1]),6); mac['Btw']=up(Decimal(LY[-1][2]),4); mac['gtw']=up(Decimal(LY[-1][3]),6); mac['Wtw']=up(Decimal(LY[-1][4]),6)
with open('tab_ly.tex','w') as f:
    for l in LY:
        p,lam,B,g,W,nb=l
        f.write(r'%s & %s & %s & %s & %s & %s \\'%(p,up(Decimal(g),6),up(Decimal(W),6),up(Decimal(lam),6),up(Decimal(B),4),nb)+'\n')
# decay
DC=[l.split()[:2] for l in open(CAP+'decay_16384.txt') if not l.startswith('#')]
D={int(a):Decimal(b) for a,b in DC}
sel=[30,31,32,33,34,35,36,38,40,45,50,55,60,65,70,80,90]
with open('tab_decay.tex','w') as f:
    rows=[]
    for k in sel:
        v=D[k]; s='1' if v>=1 else '$'+upsig(v,4)+'$'
        rows.append((k,s))
    half=(len(rows)+1)//2
    for i in range(half):
        a=rows[i]; b=rows[i+half] if i+half<len(rows) else ('','')
        f.write(r'%s & %s & %s & %s \\'%(a[0],a[1],b[0],b[1])+'\n')
# coefficients
M=json.load(open('../model/model_28.00.json'))
with open('tab_coeffs.tex','w') as f:
    f.write('\\begin{table}[!htb]\n\\caption{The coefficients $c_k$, $d_k$ and $e_k$ of $S$, $R$ and $Z$. They are exact decimal numbers.}\\label{tab:coeffs}\n\\centering\\small\n\\begin{tabular}{@{}rlll@{}}\n\\toprule\n')
    f.write('$k$ & \\multicolumn{1}{c}{$c_k$} & \\multicolumn{1}{c}{$d_k$} & \\multicolumn{1}{c}{$e_k$}\\\\\n\\midrule\n')
    for k in range(32):
        f.write(r'%d & \texttt{%s} & \texttt{%s} & \texttt{%s}\\'%(k,M['f_cheb'][k],M['r_cheb'][k],M['Z_cheb'][k])+'\n')
    f.write('\\bottomrule\n\\end{tabular}\n\\end{table}\n')
with open('numbers_main.tex','w') as f:
    for k,v in mac.items():
        name=re.sub(r'[^A-Za-z]','',k)
        f.write('\\newcommand{\\N%s}{%s}\n'%(name,v))
print(len(mac), 'numbers of Theorem 1.1 written to numbers_main.tex')
# the rows of Tables 7.1 and 7.2 are written out in the text of the paper: check that they are the rows made here (if the LaTeX source is in this folder)
T = open('lorenz_certified.tex').read() if os.path.exists('lorenz_certified.tex') else None
for n in ('tab_ly.tex', 'tab_decay.tex') if T else ():
    R = [l for l in open(n).read().split('\n') if l]; print(n, len(R), 'rows,', sum(l in T for l in R), 'of them in the text')
