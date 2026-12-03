"""Evaluate path-monomial covariances by binary transfers on a finite tree."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from math import prod
from decimal import Decimal, localcontext


@lru_cache(None)
def uniform(n,k):
    if k%2: return Fraction(0)
    return prod((Fraction(2*j-1,n+2*j-2) for j in range(1,k//2+1)),start=Fraction(1))


@lru_cache(None)
def moment(n,j,k):
    if not j: return Decimal(uniform(n,k).numerator)/Decimal(uniform(n,k).denominator)
    def series(k):
        l=k%2
        base=uniform(n,k+l)
        term=(Decimal(base.numerator)/Decimal(base.denominator)) * (j if l else 1)
        answer=term
        while term:
            term=term*j*j*(k+l+1)/((l+1)*(l+2)*(n+k+l))
            l+=2; answer+=term
            if abs(term)<Decimal("1e-78"):break
        return answer
    return series(k)/series(0)


def evaluate(n,edges,P,Q,a,b,m):
    """Evaluate a finite forest. Edges are sorted vertex pairs; m(e,k) is a scalar moment."""
    if not isinstance(n, int) or n < 2:
        raise ValueError("sphere dimension parameter n must be an integer of at least two")
    physical = defaultdict(list)
    for u,v in edges:
        if u >= v:
            raise ValueError("use one ordered pair (u,v), u<v, for each physical edge")
        physical[u].append(v)
        physical[v].append(u)
    seen = set()
    for root in physical:
        if root in seen:
            continue
        seen.add(root)
        stack = [(root, None)]
        while stack:
            vertex, parent = stack.pop()
            for neighbor in physical[vertex]:
                if neighbor == parent:
                    continue
                if neighbor in seen:
                    raise ValueError("physical interactions must form a forest")
                seen.add(neighbor)
                stack.append((neighbor, vertex))
    for powers in (a,b):
        if any(edge not in edges or not isinstance(k,int) or k < 0 for edge,k in powers.items()):
            raise ValueError("bond powers must be nonnegative integers on physical edges")
    key=lambda u,v: (u,v) if u<v else (v,u)
    counts=[defaultdict(int),defaultdict(int)]
    incident=defaultdict(set)
    turns=defaultdict(list)
    pinned=set()
    for color,family in enumerate([P,Q]):
        for path in family:
            if len(path)<2 or len(path)!=len(set(path)):
                raise ValueError("every path must be simple and contain an edge")
            span=[key(u,v) for u,v in zip(path,path[1:])]
            for e in span:
                if e not in edges or counts[color][e]:
                    raise ValueError("each color must contain edge-disjoint physical paths")
                counts[color][e]=1
                for v in e: incident[v].add(e)
            for i in range(1,len(path)-1):turns[path[i]].append((span[i-1],span[i]))
            pinned.update([(path[0],span[0]),(path[-1],span[-1])])
    for e in edges:
        if counts[0][e]+counts[1][e]==1:
            pinned.update((v,e) for v in e)
    classes={}; fixed={}; total_components=0
    for v,halfedges in incident.items():
        neighbours={e:set() for e in halfedges}
        for e,f in turns[v]:
            neighbours[e].add(f);neighbours[f].add(e)
        for e in halfedges:
            if (v,e) in classes: continue
            j=total_components;total_components+=1;fixed[j]=False
            stack=[e]
            while stack:
                f=stack.pop()
                if (v,f) in classes: continue
                classes[v,f]=j
                fixed[j] |= (v,f) in pinned
                stack.extend(neighbours[f])
    first=second=longitudinal=scalar=1
    graph={j:[] for j in fixed}
    for e in edges:
        d=a.get(e,0)+b.get(e,0)
        u,v=e
        i,j=counts[0][e],counts[1][e]
        first*=m(e,a.get(e,0)+i)
        second*=m(e,b.get(e,0)+j)
        longitudinal*=m(e,d+i+j)
        if i+j<2:
            scalar*=m(e,d+i+j)
            continue
        lo,hi=m(e,d),m(e,d+2)
        mix=(lo-hi)/(n-1)
        T=((hi,mix),(mix,((n-2)*lo+hi)/(n-1)**2))
        c1,c2=classes[u,e],classes[v,e]
        graph[c1].append((c2,T));graph[c2].append((c1,T))
    visited=set()
    joint=scalar
    for root in graph:
        if root in visited:
            continue
        visited.add(root)
        parents={root:None}
        order=[root]
        for vertex in order:
            for child,transfer in graph[vertex]:
                if child==parents[vertex]:
                    continue
                assert child not in visited, "splitting a physical forest must give a forest"
                visited.add(child)
                parents[child]=vertex
                order.append(child)
        messages={}
        for vertex in reversed(order):
            weights=[1,0 if fixed[vertex] else n-1]
            for child,transfer in graph[vertex]:
                if child==parents[vertex]:
                    continue
                child_zero,child_one=messages.pop(child)
                for label,(to_zero,to_one) in enumerate(transfer):
                    weights[label]*=to_zero*child_zero+to_one*child_one
            messages[vertex]=weights
        joint*=sum(messages[root])
    mean_product=first*second
    return dict(mean_f=first,mean_g=second,joint=joint,cov=joint-mean_product,
                lower=longitudinal-mean_product,free_components=sum(not v for v in fixed.values()))


if __name__=="__main__":
    with localcontext() as ctx:
        ctx.prec=65
        edges={(0,k):Decimal(1)/i for k,i in enumerate([8,7,6,5],1)}
        P=[(1,0,2),(3,0,4)];Q=[(1,0,3),(2,0,4)]
        out=evaluate(3,edges,P,Q,{}, {}, lambda e,k:moment(3,edges[e],k))
        print({k:str(v) for k,v in out.items()})
