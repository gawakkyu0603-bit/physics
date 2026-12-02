"""Independent exact symbolic checks, including an equilibrium hidden-sign comparison."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
from math import log
from random import Random


def randomized_cycle(m, seed):
    # Build a line graph inductively from the directed two-symbol transitions.
    admissible = list(permutations(range(6), 2))
    for _ in range(2, m):
        admissible = [w+(j,) for w in admissible for j in range(6) if j not in w[-2:]]
    outgoing = defaultdict(list)
    for w in admissible:
        outgoing[w[:-1]].append(w[-1])
    rng = Random(seed)
    for symbols in outgoing.values():
        rng.shuffle(symbols)
    vertex = next(iter(outgoing))
    vertices = [vertex]
    appendages = []
    while vertices:
        vertex = vertices[-1]
        if outgoing[vertex]:
            symbol = outgoing[vertex].pop()
            vertices.append(vertex[1:]+(symbol,))
        else:
            appendages.append(vertices.pop()[-1])
    cycle = list(reversed(appendages))[1:]
    assert len(cycle) == len(admissible)
    words = [tuple(cycle[(j+k)%len(cycle)] for k in range(m)) for j in range(len(cycle))]
    assert len(set(words)) == len(admissible)
    return cycle


def step(laws, cycle, forward, backward):
    result = [defaultdict(int) for _ in cycle]
    for site, words in enumerate(laws):
        for new_site, weight in [((site+1)%len(cycle),forward),((site-1)%len(cycle),backward)]:
            target = result[new_site]
            color = (cycle[new_site],)
            for word, count in words.items():
                target[word+color] += count*weight
    return result


def collapse(laws):
    hist = Counter()
    for law in laws:
        hist.update(law)
    return hist


def check(m, forward, backward):
    c = randomized_cycle(m, 108+m)
    fa = [{(s,):1} for s in c]
    ba = [{(s,):1} for s in c]
    for n in range(1,m+1):
        fa = step(fa,c,forward,backward)
        ba = step(ba,c,backward,forward)
        A,B = collapse(fa),collapse(ba)
        assert all(B[word]==count for word,count in ((w[::-1],mass) for w,mass in A.items()))
        assert (A == B) == (n<m)
        # R corresponds to averaging two complete histories of opposite fixed sign.
        R = {w:A[w]+B[w] for w in A}
        assert all(R[w] == R[w[::-1]] for w in R)
        if n<m:
            assert all(R[w]==2*A[w] for w in A)
        if n==2:
            palindrome = sum(v for w,v in A.items() if w[0]==w[2])
            normalized = Fraction(palindrome, sum(A.values()))
            expected = Fraction(2*forward*backward,(forward+backward)**2)
            assert expected==normalized
            assert A[(0,1,0)]*30 == palindrome
        if n==m:
            positive = max(Fraction(a,B[w]) for w,a in A.items())
            assert positive == Fraction(max(forward,backward),min(forward,backward))**m
            # Positive full-law divergence of the observed m-step block.
            kl = sum(a*log(a/B[w]) for w,a in A.items())/sum(A.values())
            print(f"m={m}, p={forward}/{forward+backward}, asymmetric KL={kl:.10g}, "
                  f"max ratio={positive}, ABA={expected}, reversible mixture checked")


if __name__ == "__main__":
    for m in (3,4,5):
        for weights in ((2,5),(7,3)):
            check(m,*weights)
