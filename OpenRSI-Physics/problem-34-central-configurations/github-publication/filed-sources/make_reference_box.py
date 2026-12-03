"""Rebuild a full-system interval box around the axial eight-body example."""
import argparse
import json
import math
from pathlib import Path


def residual_jacobian(radii):
    xs=[-v for v in reversed(radii)]+list(radii)
    h=[(1+x*x)**(-1.5) for x in xs]
    lam=.25+sum(h)
    dl=[-3*x*(1+x*x)**(-2.5) for x in xs]
    residual=[];matrix=[]
    for i in range(3,6):
        x=xs[i]
        f=sum((x-y)/abs(x-y)**3 for j,y in enumerate(xs) if i!=j)+2*x*h[i]-lam*x
        d=[2/abs(x-y)**3 if i!=j else 0 for j,y in enumerate(xs)]
        d[i]=-sum(d)+2*(1-2*x*x)*(1+x*x)**(-2.5)-lam
        d=[v-x*dl[j] for j,v in enumerate(d)]
        residual.append(f);matrix.append([d[3+k]-d[2-k] for k in range(3)])
    return residual,matrix,lam


def solve(A,b):
    rows=[list(row)+[y] for row,y in zip(A,b)]
    for i in range(3):
        k=max(range(i,3),key=lambda j:abs(rows[j][i]));rows[i],rows[k]=rows[k],rows[i]
        scale=rows[i][i];rows[i]=[v/scale for v in rows[i]]
        for j in range(3):
            if i==j:continue
            z=rows[j][i];rows[j]=[a-z*c for a,c in zip(rows[j],rows[i])]
    return [r[-1] for r in rows]


def make():
    # Tenths as independent Newton seeds, not any published configuration.
    x=[.2,.8,1.4]
    for _ in range(9):
        f,A,lam=residual_jacobian(x)
        x=[v-d for v,d in zip(x,solve(A,f))]
    f,_,lam=residual_jacobian(x)
    assert max(map(abs,f))<1.e-12
    # In the reduced geometry the transverse pair has unit height.
    # Scaling about the centre by lambda^(1/3) normalizes the multiplier.
    scale=lam**(1/3)
    r=[z*scale for z in x]
    coords=[(r[2],0),(-r[2],0),(r[1],0),(-r[1],0),(r[0],0),(-r[0],0),(0,scale),(0,-scale)]
    def around(z):return [z-1e-9,z+1e-9]
    box=[[around(u),around(v)] for u,v in coords];box[0][1]=[0,0]
    return {'n':8,'ccs':[box]}


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('output',type=Path);out=ap.parse_args().output
    out.write_text(json.dumps(make(),separators=(',',':'))+'\n',encoding='utf8')
