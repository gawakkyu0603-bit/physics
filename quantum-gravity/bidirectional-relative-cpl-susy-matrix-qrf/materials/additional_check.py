import numpy as np
from scipy import linalg,stats
import json
from pathlib import Path
root=Path(__file__).parent
x=json.loads((root/'docs/numerical_verification.json').read_text())["S6_autonomous_sym_comb"]["selection_rule_matched_random_control"]
def herm(z):return (z+z.conj().T)*.5
def ratio(delta,h,b):
    H=np.kron(np.eye(2),delta*h)+np.kron([[0,.05],[.05,0]],b)
    w,V=linalg.eigh(H)
    rt=[]
    for t in np.linspace(.5,2.5,41):
        U=(V*np.exp(-1j*t*w))@V.conj().T
        rf,rc=[],[]
        for j in (0,1):
            J=slice(4*j,4*j+4)
            K=slice(4*(1-j),4*(1-j)+4)
            O=U[J,::4]
            A=U[K,J]@O
            E=O.conj().T@O
            rc.append(linalg.eigvalsh(A.conj().T@A,E)[-1])
            rf.append(linalg.norm(U[K,4*j])**2)
        rt.append(max(rc)/max(rf))
    return np.median(rt)
def check(delta):
    tab=[];floor=[]
    for i in range(20):
        r=np.random.default_rng(20261830+i)
        sample=lambda:herm(r.normal(size=(4,4))+1j*r.normal(size=(4,4)))
        w,V=linalg.eigh(sample())
        E=np.diag(np.r_[0,1+(w[1:]-w[1])/(w[-1]-w[1])]).astype(complex)
        B=herm(V.conj().T@sample()@V)
        if abs(B[0,0])<.25:floor.append(i);B[0,0]=.5
        M=B.copy();M[0,0]=0
        t=[ratio(delta,E,k/linalg.norm(k,2)) for k in (B,M)]
        tab.append(t)
    g,m=np.array(tab).T; s=m/g
    for k,a in zip(["generic_nonzero_gBg","selection_rule_matched_zero_gBg"],(g,m)):
        z=next(r for r in x[k]["by_delta"] if r["Delta"]==delta)
        y=np.array([z[f'ratio_pointwise_{j}_41pt'] for j in ('q10','median','q90')])
        print(delta,k,np.percentile(a,[10,50,90]),max(abs(np.percentile(a,[10,50,90])/y-1)))
    print('n+, p, min, max, median, CI, floor idx, without floor n+, median',sum(m>g),stats.binomtest(sum(m>g),20).pvalue,min(s),max(s),np.median(s),np.sort(s)[[5,14]],floor,sum(np.delete(s,floor)>1),np.median(np.delete(s,floor)))
    for k in range(20): print('pair',delta,k+20261830,format(g[k],'.12g'),format(m[k],'.12g'),format(s[k],'.12g'),int(k in floor))
for delta in (1,2,4,8,16,32):check(delta)
print('coverage',1-2*stats.binom.cdf(5,20,.5))
