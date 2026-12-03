"""Construct and count mappings saturating the weight-one extremum via GF(2)."""
import argparse
from collections import Counter
from pathlib import Path


def solve(chain,edges):
    sites=len(chain); nq=2*sites; mask=(1<<nq)-1
    def sp(a,b):
        return (((a & (b>>nq)) ^ ((a>>nq) & b)) & mask).bit_count() & 1
    def project(v,a,b):
        return v^(a if sp(v,b) else 0)^(b if sp(v,a) else 0)
    g=[(1<<j)|(((1<<j)-1 + k*(1<<j))<<nq) for j in range(nq) for k in (0,1)]
    pairs=[];singles=[]
    lifted=[(v,j%2) for j,v in enumerate(chain)]
    for spin in (0,1):
        path=[4*v+2*spin+(sheet^p) for sheet in (0,1)
              for v,p in (lifted if not sheet else lifted[::-1])]
        for i in range(0,len(path),3):
            q=[g[j] for j in path[i:i+3]]
            if len(q)==3:pairs.append((q[0]^q[1],q[1]^q[2]))
            elif len(q)==2:singles.append(q[0]^q[1])
    basis=[1<<j for j in range(2*nq)]
    for a,b in pairs:
        assert sp(a,b)
        basis=[project(q,a,b) for q in basis]
    basis=[q for q in basis if q]
    while singles:
        a,*rest=singles
        constraints=[a]+rest
        attainable={0:0}
        for q in basis:
            bits=sum(sp(q,v)<<i for i,v in enumerate(constraints))
            if bits not in attainable:
                attainable.update({k^bits:v^q for k,v in list(attainable.items())})
            if 1 in attainable:break
        b=attainable[1];pairs.append((a,b))
        basis=[p for q in basis if (p:=project(q,a,b))]
        singles=rest
    while basis:
        a=basis.pop()
        b=next(x for x in basis if sp(a,x))
        pairs.append((a,b))
        basis=[p for q in basis if (p:=project(q,a,b))]
    assert len(pairs)==nq
    gammas=[sum(sp(v,b)<<j | sp(v,a)<<(j+nq) for j,(a,b) in enumerate(pairs)) for v in g]
    hist=Counter()
    terms=[]
    for v in range(sites):
        j=4*v
        terms.extend([(j,j+1),(j+2,j+3),(j,j+1,j+2,j+3)])
    for v,w in edges:
        terms.extend((4*v+o+k,4*w+o+(1^k)) for o in (0,2) for k in (0,1))
    for term in terms:
        z=0
        for i in term:z^=gammas[i]
        hist[((z | z>>nq) & mask).bit_count()]+=1
    assert hist[1]==2*((4*sites)//3)
    assert sum(hist.values())==4*len(edges)+3*sites
    return hist,gammas



if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('size',type=int,nargs='+')
    parser.add_argument('--write',type=Path)
    args=parser.parse_args()
    for side in args.size:
        chain=[y*side+x for y in range(side) for x in list(range(side))[::1 if y%2==0 else -1]]
        edges=[(y*side+x,y*side+x+d) for y in range(side) for x in range(side)
               for d in ([1] if x<side-1 else [])+([side] if y<side-1 else [])]
        hist,table=solve(chain,edges)
        print(f'L={side} terms={sum(hist.values())} weight-one={hist[1]}')
        if args.write:
            args.write.mkdir(parents=True,exist_ok=True)
            nq=2*side*side
            with (args.write/f'majoranas_L{side}.txt').open('w',encoding='ascii',newline='\n') as stream:
                for v in table:
                    print(''.join('IXZY'[((v>>q)&1)+2*((v>>(q+nq))&1)] for q in range(nq)),file=stream)
