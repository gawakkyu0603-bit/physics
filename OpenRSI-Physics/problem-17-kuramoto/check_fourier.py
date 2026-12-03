"""Exact comparisons of Fourier multipliers and a rational enclosure of the discrepancy threshold."""
from fractions import Fraction as F
from math import isqrt
from certify_envelope import PI, S


def sine_part(j):
    return F((0, 1, -1)[j % 3], j)


def main():
    # For these modes the coefficient from the cosine antiderivatives is rational in units d.
    for j in range(3, 6001):
        multiplier=j*j*(sine_part(j)+2*sine_part(j-1)+2*sine_part(j+1)-sine_part(j-2)-sine_part(j+2))
        if j%3==0:
            assert multiplier==j*j*(-F(2,j-1)+F(2,j+1)-F(1,j-2)+F(1,j+2))
            assert multiplier<0
        elif j%3==1:
            assert multiplier==4-F(2,j+1)+F(4,j-2)
        else:
            assert multiplier==4+F(2,j-1)-F(4,j+2)
        assert multiplier<=F(28,5)
    # Exact checks for every j in each residue's rational-function identity: after multiplying by
    # (j-2)(j-1)j(j+1)(j+2), the difference is a polynomial of degree at most 6.
    # The previous loop evaluates more than seven distinct admissible integers per residue.
    p,q=(F(n,S) for n in PI)
    s=isqrt(3*S*S);lo,hi=F(s,S),F(s+1,S)
    meanlo=F(2,9)+5*lo/(6*q);meanhi=F(2,9)+5*hi/(6*p)
    coefflo=14*p*lo/15;coeffhi=14*q*hi/15
    dmin,dmax=lo/(6*q),hi/(6*p)
    assert F(4,9)-dmin<F(28,5)*dmin and 5*dmax-F(8,9)<0
    boundlo=(F(2760,3987)-meanhi)/coeffhi
    boundhi=(F(2760,3987)-meanlo)/coefflo
    assert F(45657235,10**9)**2<boundlo<=boundhi<F(45657236,10**9)**2
    print('maximum one-sided multiplier at degree 4; exact residue identities checked')
    print('required discrepancy root strictly between 0.045657235 and 0.045657236')


if __name__=='__main__':main()
