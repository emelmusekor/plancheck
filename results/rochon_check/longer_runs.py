"""Longer runs for four of the fifteen rates, made after the first results were seen (a plain loop outside plancheck, same analysis).
python longer_runs.py exponential 10 .254 one 11 200000      # distribution, n, published value, one stream or one per data set, seed, R"""
import sys,time; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","examples"))
import numpy as np, rochon_check as K
from scipy import stats
from scipy.special import stdtr
from scipy.stats._ansari_swilk_statistics import swilk
def sh(x):                                   # stats.shapiro without its overhead
    n=len(x); y=np.sort(x); y-=x[n//2]; return swilk(y,np.zeros(n//2),0)[1]
r=np.random.default_rng(0); print("shapiro check",max(abs(sh(x)-stats.shapiro(x).pvalue) for x in r.exponential(1,(300,10))))
def rej(x,y):
    n=len(x)
    if sh(x)>=.05 and sh(y)>=.05:
        t=(x.mean()-y.mean())/((x.var(ddof=1)+y.var(ddof=1))/n)**.5; return 2*stdtr(2*n-2,-abs(t))<.05
    return K.u_test(x,y)<.05
dist,n,pub,mode,seed,R=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),sys.argv[4],int(sys.argv[5]),int(sys.argv[6])
t0=time.time(); c=0; S=K.SCENARIOS["true"]
if mode=="one":
    g=np.random.default_rng(seed)
    for _ in range(R): c+=rej(*K.generate(g,n,S,dist))
else:
    kids=np.random.SeedSequence(seed).spawn(2)[0]
    for q in kids.spawn(R): c+=rej(*K.generate(np.random.default_rng(q),n,S,dist))
p=c/R; print(dist,n,mode,"seed",seed,"R",R,f"rate {p:.5f} MCSE {(p*(1-p)/R)**.5:.5f} published {pub} ({time.time()-t0:.0f} s)")
