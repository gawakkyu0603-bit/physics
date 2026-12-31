"""Rooted generalized loops of the unit-activity honeycomb lattice."""
from fractions import Fraction as F
from collections import Counter

def adjacent(v):
    i,j = v
    return ((i,j-1),(i,j+1),(i+1 if (i+j)%2==0 else i-1,j))

def words(limit):
    known = set()
    counts = Counter()
    def visit(fringe,degree):
        if not fringe:
            counts[len(known),degree] += 1
            return
        if len(known) + len(fringe) > limit:
            return
        v = min(fringe)
        k = fringe.pop(v)
        known.add(v)
        free = [u for u in adjacent(v) if u not in known]
        for bits in range(1<<len(free)):
            a = k+bits.bit_count()
            if a<2:
                continue
            todo = fringe.copy()
            for j,u in enumerate(free):
                if bits>>j&1:
                    todo[u] = todo.get(u,0)+1
            visit(todo,degree+(a==3))
        known.remove(v)
    visit({(0,0):0},0)
    return counts

if __name__=='__main__':
    counts=words(12)
    print(sorted(counts.items()))
    w=F(27,100)
    assert counts=={(6,0):3,(10,0):15,(10,2):15,(12,0):12,(12,2):18}
    subtotal=sum(count*w**n*F(3,2)**(b//2) for (n,b),count in counts.items())
    tail=F(8,9)*(3*w)**13
    print(float(subtotal),float(tail),float(subtotal+tail))
    assert subtotal+tail<F(3,50)
    assert 1/(1-F(7,100))<4*w
    print('weighted bound',subtotal+tail)
    assert F(30,12)-F(7,4)==F(3,4)
