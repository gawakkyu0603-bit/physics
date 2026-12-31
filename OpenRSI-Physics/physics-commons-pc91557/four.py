"""Independent rational bounds for the four-time test. Python stdlib."""
from fractions import Fraction as F
from math import comb, factorial, isqrt

Q = 1 << 96
N = 1024
M = 24*N


def check(t):
    if not t:
        raise ArithmeticError("unresolved bound")


def exp_neg(x):
    check(0 < x < 2)
    lo = sum(x**j/factorial(j) for j in range(24))
    return (1/(lo+2*x**24/factorial(24)), 1/lo)


def sqrt(x):
    k = isqrt((x.numerator * Q**2)//x.denominator)
    return F(k,Q), F(k+1,Q)


def floor(x):
    return x.numerator//x.denominator


def ceil(x):
    return -floor(-x)


def positive_poly():
    b = [1517,-17443,50170,0,0,0,-20647]
    # lower bound for P at its minimum on [0,1]
    z = [sum(F(comb(i,j),comb(6,j))*b[j] for j in range(i+1))
         for i in range(7)]
    pending = [(z,0)]
    depth = 0
    while pending:
        c,d = pending.pop()
        depth = max(d,depth)
        if min(c)>0:
            continue
        check(d<20)
        left,right = [],[]
        while c:
            left.append(c[0])
            right.append(c[-1])
            c = [(x+y)/2 for x,y in zip(c,c[1:])]
        pending.extend([(left,d+1),(right[::-1],d+1)])
    print("Derivative positivity, subdivision depth",depth)


def main():
    positive_poly()
    S = A = error = F(0)
    terms = []
    el, eu = exp_neg(F(1,5))
    for j,b in [(5,1517),(7,-17443),(9,50170),(17,-20647)]:
        t = F(j,10)
        rl,ru = sqrt(t)
        l,u = exp_neg(t)
        if b>0:
            wlo,whi = b/(t*t*ru), b/(t*t*rl)
            S += wlo*t*l
            A += whi
            coeff = -wlo*(1-u)/t
            amp = whi*(1-l)/t
        else:
            wlo,whi = b/(t*t*rl), b/(t*t*ru)
            S += wlo*t*u
            if j==17:
                A += whi*F(6,5)*el
                coeff = amp = -wlo*eu
            else:
                A += whi
                coeff = amp = -wlo
        error += amp*(1+1/(N*t))/(8*N*N*t)
        lo,hi = exp_neg(1/(N*t))
        terms.append([t,ceil(coeff*Q),floor(lo*Q),ceil(hi*Q)])
    acc = 0
    for k in range(M+1):
        acc += max(0,sum(v[1] for v in terms))*(1 if k in (0,M) else 2)
        if k<M:
            for v in terms:
                v[1] = -((-v[1]*(v[2] if v[1]<0 else v[3]))//Q)
    tail = sum(t*max(0,val) for t,val,lo,hi in terms)/Q
    loss = F(acc,2*Q*N)+error+tail
    check(S>0)
    check(A+loss < 2*S*F(131584,100000))
    print("S lower, A upper, integral upper (decimal display only)")
    print(float(S),float(A),float(loss))
    print("C_plus < 131584/100000")


if __name__ == "__main__":
    main()
