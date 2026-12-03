"""Rebuild finite Hubbard Majorana inputs from an explicit ternary tree."""
import argparse
from pathlib import Path


def majoranas(L,links):
    n=L*L
    adj=[[] for _ in range(3*n+2)]
    for i,j in links:
        adj[i].append(j);adj[j].append(i)
    removed=2*n+1
    root,=adj[removed]
    single=[None]*(2*n+1)
    def visit(i,parent,x,z):
        if i<=2*n:
            single[i]=(x,z)
            return
        q=1<<(i-2*n-2)
        kids=sorted(j for j in adj[i] if j!=parent)
        for j,xx,zz in zip(kids,(q,q,0),(0,q,q)):
            visit(j,i,x|xx,z|zz)
    visit(root,removed,0,0)
    # The extra unused gamma anticommutes with every used first-spin Majorana.
    kx,kz=single[2*n]
    paulis=[]
    for v in range(n):
        for spin in (0,1):
            for k in (0,1):
                x,z=single[2*v+k]
                if spin:x,z=kx|(x<<n),kz|(z<<n)
                paulis.append((x,z))
    return paulis


def score(L,paulis):
    def weight(ids):
        x=z=0
        for i in ids:
            xx,zz=paulis[i];x^=xx;z^=zz
        return (x|z).bit_count()
    cost=0
    for y in range(L):
        for x in range(L):
            u=4*(L*y+x)
            for seq in [(u,u+1),(u+2,u+3),(u,u+1,u+2,u+3)]:
                cost+=weight(seq)
            for d in ([4] if x<L-1 else [])+([4*L] if y<L-1 else []):
                for o in [0,2]:
                    for k in [0,1]:
                        cost+=weight((u+o+k,u+d+o+(k^1)))
    return cost


def write_table(L,paulis,directory):
    directory.mkdir(parents=True,exist_ok=True)
    with (directory/f'majoranas_L{L}.txt').open('w',encoding='ascii',newline='\n') as f:
        for x,z in paulis:
            print(''.join('IXZY'[((x>>q)&1)+2*((z>>q)&1)] for q in range(2*L*L)),file=f)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('L',type=int)
    p.add_argument('--routing',type=Path,required=True)
    p.add_argument('--write',type=Path,required=True)
    a=p.parse_args()
    (side,count),*links=[tuple(map(int,s.split())) for s in a.routing.read_text().splitlines()]
    assert a.L==side and len(links)==count
    table=majoranas(side,links)
    print(f'L={side} weight={score(side,table)}')
    write_table(side,table,a.write)
