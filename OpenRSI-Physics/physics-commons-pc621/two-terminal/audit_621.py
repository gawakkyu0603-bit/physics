"""Independent O(3) quadratures and a six-vertex graph-minor check. Python 3."""
from itertools import combinations
from math import fsum, sinh, sqrt, tanh


def average(function, panels):
    terms = []
    for i in range(panels + 1):
        t = -1 + 2 * i / panels
        weight = 1 if i in (0, panels) else 4 if i % 2 else 2
        terms.append(weight * function(t))
    return fsum(terms) / (3 * panels)


def z(h):
    return sinh(h) / h if h else 1.


def langevin(h):
    return 1 / tanh(h) - 1 / h


def params(t, spec):
    a, b, p, q = spec
    return sqrt(a*a + b*b + 2*a*b*t), p, q


def independent_fields(t, spec):
    h, p, q = params(t, spec)
    hp, hq = h*p, h*q
    up, uq = langevin(hp) / hp, langevin(hq) / hq
    return z(hp)*z(hq), (1-2*up)*(1-2*uq) + 2*up*uq


def channel(t, s, spec, factor=1.):
    h, p, q = params(t, spec)
    return z(h * factor * sqrt(p*p + q*q + 2*p*q*s))


def integrated_channel(t, spec):
    norm = average(lambda s: channel(t, s, spec), 96)
    m2 = average(lambda s: s*s*channel(t, s, spec), 96) / norm
    return norm, m2


specs = [(1., .4, .8, 1.4), (.6, .9, 1.1, .5)]


def covariance(evaluation):
    def raw(idx):
        def integrand(t):
            (za, ma), (zb, mb) = [evaluation(t, spec) for spec in specs]
            return za*zb*(ma if idx & 1 else 1)*(mb if idx & 2 else 1)
        return average(integrand, 128)
    norm, a, b, ab = map(raw, range(4))
    return ab/norm - a*b/(norm*norm)


def minor_ratio(eps):
    s, zeta = (-.7, .65), (-.45, .85)
    def entry(x, y):
        return average(lambda t: channel(t, x, specs[0], eps) *
                       channel(t, y, specs[1], eps), 384)
    det = entry(s[0], zeta[0])*entry(s[1], zeta[1])-entry(s[0], zeta[1])*entry(s[1], zeta[0])
    lower = (s[1]-s[0])*(zeta[1]-zeta[0]) / (36*3)
    for a,b,p,q in specs:
        lower *= 4*a*b*p*q*eps*eps
    return det/lower


def nonproportional(t):
    h1 = sqrt(600**2+200**2+2*600*200*t)
    h2 = sqrt(400**2+200**2+2*400*200*t)
    return langevin(h1)*langevin(h2)*(600*400+200**2+(600*200+400*200)*t)/(h1*h2)


def wheel5(graph, vertices):
    # Five-vertex subgraph test with one hub and a cycle on its four neighbors.
    from itertools import permutations
    for h in vertices:
        rim = sorted(vertices - {h})
        if any(frozenset([h, r]) not in graph for r in rim):
            continue
        for order in permutations(rim[1:]):
            cycle = [rim[0], *order]
            if all(frozenset([cycle[i], cycle[(i+1)%4]]) in graph for i in range(4)):
                return True
    return False


def graph_check():
    vertices = set(range(6))
    graph = {frozenset((h, u)) for h in (0,1) for u in range(2,6)}
    graph.update([frozenset((2,3)),frozenset((4,5))])
    # Six vertices to five allows exactly one vertex deletion or contraction,
    # plus edge deletions. Testing the W4 subgraph permits all edge deletions.
    for v in vertices:
        assert not wheel5({e for e in graph if v not in e}, vertices-{v})
    for h,v in map(sorted,graph):
        contracted = {frozenset(h if u==v else u for u in e) for e in graph}
        assert not wheel5(contracted,vertices-{v})


if __name__ == '__main__':
    a = covariance(independent_fields)
    b = covariance(integrated_channel)
    print("Cov(S1^2,S2^2), axial tensors and integrated channel", a, b)
    assert a>0 and abs(a-b)<1e-9
    ratios=[minor_ratio(e) for e in (1.,.5,.25,.125)]
    print("minor/bound at eps=1,1/2,1/4,1/8", ratios)
    assert all(i>j>1 for i,j in zip(ratios,ratios[1:]))
    print("counterexample means at -0.99999, 0", nonproportional(-.99999), nonproportional(0.))
    assert nonproportional(-.99999)>nonproportional(0.)
    graph_check()
    print("W4 absent from the augmented K2,4; all one-vertex minors checked")
