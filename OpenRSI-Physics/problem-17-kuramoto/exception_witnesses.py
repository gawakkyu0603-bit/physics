"""Two explicit Kuramoto witnesses for the finite circulant correction and the sharp gap."""
from fractions import Fraction
from math import pi
from pathlib import Path
from certify_envelope import S, sin_pi


def intervals_cos_n(n, j):
    return [Fraction(a, S) for a in sin_pi(Fraction(1, 2) + Fraction(2*j, n))]


def write_graph(root, n, angle, adjacent):
    root.mkdir(parents=True, exist_ok=True)
    with (root/'graph.txt').open('w', encoding='ascii', newline='\n') as sink:
        sink.write(f'n {n}\nedges\n')
        for i in range(n):
            for j in range(i+1, n):
                if adjacent(i, j):
                    sink.write(f'{i} {j}\n')
    (root/'theta.txt').write_text(''.join(f'{2*pi*angle(i)/8:.17g}\n' for i in range(n)), encoding='ascii')


def main():
    directory=Path(__file__).resolve().parent
    n=40
    shifts=[s for s in range(1,n) if min(s%8,8-s%8)<=2 or s==20]
    assert len(shifts)==25
    gaps=[]
    for f in range(1,n):
        lower=Fraction()
        for s in shifts:
            a,b=intervals_cos_n(n,f*s)
            lower+=min(x*y for x in intervals_cos_n(8,s) for y in (1-b,1-a))
        gaps.append(lower)
    assert min(gaps)>Fraction(71,1000)
    write_graph(directory/'circulant-40', n, lambda i:i%8, lambda i,j:(j-i)%40 in shifts)

    k=34; r=5
    def joined(s,t):
        i,a=divmod(s,k);j,b=divmod(t,k);d=(j-i)%8
        if d in (0,1,2,6,7):return True
        if d==4:return a==b
        return ((b-a) if d==3 else (a-b))%k<r

    assert sum(joined(0,t) for t in range(1,8*k))==180
    gaps=[]
    for f in range(1,8):
        lower=Fraction()
        for s,amount in [(1,2*k),(2,2*k),(3,2*r),(4,1)]:
            a,b=intervals_cos_n(8,f*s)
            lower+=amount*min(x*y for x in intervals_cos_n(8,s) for y in (1-b,1-a))
        gaps.append(lower)
    assert min(gaps)>Fraction(1,100)
    # Diameter matching contributes >= -2, the two partial blocks together >= -4r |c3|.
    transverse=k+2*k*intervals_cos_n(8,1)[0]+4*r*intervals_cos_n(8,3)[0]-2
    assert transverse>65
    write_graph(directory/'arbitrary-272', 8*k, lambda i:i//k, joined)
    print('40-vertex circulant degree 25, all exact-phase Fourier eigenvalues > 0.071')
    print('272-vertex degree 180, exact-phase gap > 0.01, transverse gap > 65')


if __name__=='__main__': main()
