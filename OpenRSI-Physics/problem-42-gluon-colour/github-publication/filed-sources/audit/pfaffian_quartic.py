"""Exact Pfaffian, planar Taylor coefficient and spot values in the paper's basis."""
from itertools import permutations, combinations
from pathlib import Path
from sympy import I, Matrix, conjugate as bar, factor, prod, Rational, symbols, simplify
import json


def pf(a):
    if a.rows==0:return 1
    return sum((-1)**(j+1)*a[0,j]*pf(a.extract([k for k in range(a.rows) if k not in (0,j)],[k for k in range(a.rows) if k not in (0,j)])) for j in range(1,a.rows))


def calc(legs):
    b=lambda i,j:legs[i][0]*legs[j][1]-legs[i][1]*legs[j][0]
    V=prod(b(i,j) for i,j in combinations(range(6),2))
    M=Matrix([[m*q for m in (u*u,u*v,v*v) for q in (bar(u),bar(v))] for u,v in legs])
    h=Matrix([[0,0,1],[0,-2,0],[1,0,0]])
    from sympy import kronecker_product
    H=kronecker_product(h,Matrix([[0,1],[-1,0]]))
    assert pf(H)==2
    signs=(-1,-1,1,1,1,1)
    K=Matrix(6,6,lambda i,j: signs[i]*signs[j]*b(i,j)**2*bar(b(i,j)))
    D=factor(M.det())
    assert factor(pf(K)-2*D)==0
    return D,V,b


def main():
    e,t,T=symbols('e t T',real=True)
    M=Matrix([[q,q*q,Q,q*Q] for q,Q in [(-1,-1),(t,T),(-t,-T),(1,1)]])
    minor=factor(M.det())
    assert factor(minor+4*t*(t-T)**2)==0
    z=2+I*e
    full=[(1,0),(0,1),(1,1),(1,-1),(1,z),(1,-z)]
    d,v,b=calc(full)
    dc=factor((d*bar(d)/e**4).subs(e,0))
    v0=factor((v*bar(v)).subs(e,0))
    zero=[(1,0),(0,1),(1,1),(1,-1),(1,2),(1,-2)]
    L=0
    from sympy import Integer
    for w in permutations(range(1,6)):
        if w[0]>w[-1]:continue
        seq=(0,)+w
        P=prod(zero[a][0]*zero[b][1]-zero[a][1]*zero[b][0] for a,b in zip(seq,seq[1:]+seq[:1]))
        L+=1/Integer(P*P)
    ratio=factor(1728*dc/(1296*v0*L))
    assert ratio==Rational(128,21555)
    assert d.subs(e,0)==0
    assert factor(d*bar(d)/e**4).subs(e,0)==dc
    record={'physical_Pfaffian_factor':2,'matrix_row_order':'(0,infinity,1,-1,z,-z)','minor_order_in_manuscript':'(-1,z,-z,1)',
       'minor_in_manuscript':str(minor),'full_chart_determinant_at_r2':str(d),'leading_abs_det_squared':str(dc),'abs_V_squared_at_zero':str(v0),
       'sum_60_cyclic_reciprocal_squares_at_zero':str(L),'SU3_ratio_quartic_coefficient':str(ratio)}
    Path(__file__).with_name('quartic-pfaffian.json').write_text(json.dumps(record,indent=2)+'\n')
    print(record)

if __name__=='__main__':main()
