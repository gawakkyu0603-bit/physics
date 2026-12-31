"""Checks for digits.md. Standard Python 3.10+, with no imported research code."""
from itertools import combinations
from random import Random


def require(b):
    if not b:
        raise ArithmeticError("length test failed")


def valuation(x,p,e):
    for a in range(e):
        if x % p:
            return a
        x //= p
    return e


def digits(x,p,e):
    return [x//p**j % p for j in range(e)]


def transfer(g,p,e):
    x,y,*z = g
    a = min(valuation(x,p,e), valuation(y,p,e))
    if a == e:
        return [[0]*(2*e)+z]
    x, y = x//p**a, y//p**a
    swap = x%p == 0
    if swap:
        x,y = y,x
    u = digits(x,p,e-a)
    v = digits(y*pow(x,-1,p**(e-a)) % p**(e-a),p,e-a)
    w = [sum(u[i]*v[j-i] for i in range(j+1))%p for j in range(e-a)]
    if swap:
        u,w = w,u
    return [[0]*(a+j)+u[:e-a-j]+[0]*(a+j)+w[:e-a-j]+
            (z if j == 0 else [0]*len(z)) for j in range(e-a)]


def rank(rows,p):
    pivots = {}
    for row in rows:
        for i in range(len(row)):
            a = row[i]
            if a == 0:
                continue
            if i not in pivots:
                pivots[i] = [(v*pow(a,-1,p))%p for v in row]
                break
            row = [(v-a*b)%p for v,b in zip(row,pivots[i])]
    return len(pivots)


def size(gens,mods):
    # Enumerate each subgroup as a union of distinct cosets.
    zero = tuple(0 for _ in mods)
    group = {zero}
    for g in gens:
        old = list(group)
        v = g
        while v not in group:
            group.update(tuple((x+y)%m for x,y,m in zip(v,u,mods)) for u in old)
            v = tuple((x+y)%m for x,y,m in zip(v,g,mods))
    return len(group)


def test(gens,p,e,k):
    moduli = [p**e,p**e]+[p]*k
    rows = [v for g in gens for v in transfer(g,p,e)]
    require(size(gens,moduli)==p**rank(rows,p))


def run():
    small = [(i,j,k) for i in range(4) for j in range(4) for k in range(2)]
    count = 0
    for n in range(4):
        for gens in combinations(small,n):
            test(gens,2,2,1)
            count += 1
    print("Z/4 x Z/4 x F2, generator sets of size 0 to 3:",count)
    rng = Random(576)
    count = 0
    for p,e,k in [(2,3,2),(2,5,1),(3,2,2),(3,3,1),(5,2,1)]:
        mods = [p**e,p**e]+[p]*k
        for _ in range(40):
            gens = [tuple(rng.randrange(m) for m in mods) for _ in range(5)]
            test(gens,p,e,k)
            count += 1
    print("Further lists in mixed groups:",count)
    # Two copies of each of three order-four coordinates and one
    # independent order-two coordinate. The latter dual label is zero.
    lengths = [2]*6+[1]
    def h(s):
        return 2*len({j//2 for j in s if j < 6})+int(6 in s)
    def dual(s):
        return 2*len({j//2 for j in s if j < 6})
    E = set(range(7))
    require(sum(dual({j}) for j in E)==12 < sum(lengths)==13)
    for mask in range(128):
        s = {j for j in E if mask>>j&1}
        w = sum(lengths[j] for j in s)
        require(dual(s)==w-h(E)+h(E-s))
        require(h(s)==w-dual(E)+dual(E-s))
    print("Dual with a lost singleton and original padding: 128 sets")


if __name__ == "__main__":
    run()
