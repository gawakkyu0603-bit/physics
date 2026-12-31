"""Finite diagnostics for square.md and free.md. Python 3.10+, standard library."""
from itertools import combinations, product
from random import Random

Q = 101
E = range(6)
SUBSETS = [tuple(i for i in E if mask >> i & 1) for mask in range(64)]


def require(test):
    if not test:
        raise ArithmeticError("profile transfer failed")


def rank(a, p):
    basis = {}
    for row in a:
        u = [x % p for x in row]
        for j in range(len(u)):
            if u[j] == 0:
                continue
            if j not in basis:
                inv = pow(u[j], -1, p)
                basis[j] = [(x*inv) % p for x in u]
                break
            u = [(x-u[j]*y) % p for x,y in zip(u,basis[j])]
    return len(basis)


def profile(generator, e, p):
    return tuple(rank(([r[e*i+j] for i in s for j in range(e)]
                       for r in generator), p) for s in SUBSETS)


def source_codes(a,b,d):
    """All codewords of the Z/4 code, encoded by two bits per coordinate."""
    rows = [[x+2*y for x,y in zip(u,v)] for u,v in zip(a,d)] + [
        [2*x for x in v] for v in b]
    words = set()
    for v in product(*([range(4)]*len(a) + [range(2)]*len(b))):
        w = sum((sum(c*r[i] for c,r in zip(v,rows)) % 4) << (2*i)
                for i in E)
        words.add(w)
    return words


def target_profile(a,b,d):
    def pair(u,v):
        return [x for i in E for x in (u[i],v[i])]
    zero = [0]*6
    g = [pair(row,zero) for row in a+b]
    g += [pair(row,copy) for row,copy in zip(d,a)]
    return profile(g,2,Q)


def square_case(m):
    if m == 3:
        a = [[1,1,0,0,1,0],[0,0,1,1,1,0]]
        b = [[0,1,0,1,0,1]]
        at, bt = a, [[0,1,0,-1,0,1]]
    else:
        # Columns of the orthogonal row basis are y=(f2,f1+f2,f1,f1,f1,f1).
        a = [[1,1,0,1,1,1],[0,0,1,1,0,0]]
        at = [[-1,1,0,1,-1,-1],[0,0,-1,1,0,0]]
        bt = [[0,0,-1,0,1,0],[0,0,-1,0,0,1]]
        b = [[x % 2 for x in row] for row in bt]
    require(rank(a+b,2) == m and rank(at+bt,Q) == m)
    masks = [sum(3 << (2*i) for i in s) for s in SUBSETS]
    cache = {}
    for bits in product(range(2), repeat=12):
        d = [bits[:6],bits[6:]]
        dt = [[0]*6 for _ in range(2)]
        if m == 3:
            dt[1][1] = (d[1][0]+d[1][1]+d[1][5]) % 2
            dt[0][3] = (d[0][2]+d[0][3]+d[0][5]) % 2
        else:
            dt[1][0] = (d[1][0]+d[1][1]) % 2
        key = tuple(map(tuple, dt))
        if key not in cache:
            cache[key] = tuple(2**r for r in target_profile(at,bt,dt))
        words = source_codes(a,b,d)
        require(len(words) == 2**(2+m))
        require(tuple(len({w & mask for w in words}) for mask in masks)
                == cache[key])
    print(f"(r,m)=(2,{m}): 4096 binary lifts, {len(cache)} target profiles, all 64 sets")


# Polynomials modulo Q in ascending order of degree.
def add(u,v):
    n = max(len(u),len(v))
    return tuple((x+y) % Q for x,y in zip(u+(0,)*(n-len(u)),v+(0,)*(n-len(v))))


def mul(u,v):
    w = [0]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            w[i+j] += x*y
    return tuple(x%Q for x in w)


def pcross(u,v):
    return tuple(add(mul(u[i-2],v[i-1]), mul((-1,),mul(u[i-1],v[i-2])))
                 for i in range(3))


def pdot(u,v):
    w = ()
    for x,y in zip(u,v):
        w = add(w,mul(x,y))
    return w


def order(poly):
    return next((i for i,x in enumerate(poly) if x % Q), None)


def det(x,y,z):
    return sum(x[i]*(y[i-2]*z[i-1]-y[i-1]*z[i-2]) for i in range(3))


def val(v,p):
    require(v != 0)
    e = 0
    while v % p == 0:
        v //= p
        e += 1
    return e


def transfer(v,p):
    # First three columns of v are the standard basis.
    cols = [tuple((x,) for x in col) for col in v[:3]]
    for i in range(3,6):
        pairs = list(combinations(range(i),2))
        forms = [pcross(cols[a],cols[b]) for a,b in pairs]
        weights = [val(det(v[a],v[b],v[i]),p) for a,b in pairs]
        def score(idx):
            a,b,c = idx
            o = order(pdot(forms[a],pcross(forms[b],forms[c])))
            return 10**6 if o is None else o-sum(weights[j] for j in idx)
        idx = min(combinations(range(len(forms)),3),key=score)
        pivot = score(idx)+sum(weights[j] for j in idx)
        co = [pcross(forms[idx[j-2]],forms[idx[j-1]]) for j in range(3)]
        for z in range(1,Q):
            x = [(),(),()]
            for j in range(3):
                for l in range(3):
                    x[l] = add(x[l], (0,)*weights[idx[j]]+mul((z**j,),co[j][l]))
            require(all(not any(a[:pivot]) for a in x))
            x = [a[pivot:] or (0,) for a in x]
            if all(order(pdot(u,x)) == w for u,w in zip(forms,weights)):
                cols.append(x)
                break
        else:
            raise ArithmeticError("no extension found")
    for a,b,c in combinations(E,3):
        require(val(det(v[a],v[b],v[c]),p) == order(pdot(cols[a],pcross(cols[b],cols[c]))))
    return cols


def free_trials():
    rng = Random(91576)
    count = 0
    for p,e in [(2,2),(2,4),(3,3),(5,2),(7,1)]:
        for _ in range(8):
            v = [(1,0,0),(0,1,0),(0,0,1)]
            while len(v) < 6:
                u = tuple(rng.randrange(1,100)*p**rng.randrange(e+1) for _ in range(3))
                if all(det(a,b,u) for a,b in combinations(v,2)):
                    v.append(u)
            cols = transfer(v,p)
            generator = [[(col[i][l-j] if 0 <= l-j < len(col[i]) else 0)
                          for col in cols for l in range(e)]
                         for i in range(3) for j in range(e)]
            weights = {frozenset(I):val(det(*(v[j] for j in I)),p)
                       for I in combinations(E,3)}
            src = tuple(3*e-min(w+e*len(I.difference(s)) for I,w in weights.items())
                        for s in SUBSETS)
            require(src == profile(generator,e,Q))
            count += 1
    print(f"free transfers: {count} matrices, 20 maximal minors and 64 sets per matrix")


if __name__ == "__main__":
    for m in (3,4):
        square_case(m)
    free_trials()
    print("All exact checks passed.")
