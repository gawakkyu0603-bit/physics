"""Integer-only checks of the local comparison and the axial benchmark."""
from fractions import Fraction as F

Q = 2**48
EPS = F(1,96)


def limits(i,B,db,n):
    # Enclose (t*(t-b)+c)^2/4 in units of 1/(4*n^4), |c| <= EPS.
    offset = n*n//EPS.denominator
    if offset*EPS.denominator != n*n:
        raise ValueError("non-integral offset")
    low = max(0, i*max(0, B-i-1, i-B-db)-offset)**2
    high = ((i+1)*max(B+db-i, i+1-B)+offset)**2
    return low, high


def local(n, db, dv):
    # t in [i/n,(i+1)/n], b in [B/n,(B+db)/n], d^2 in [V/n,(V+dv)/n].
    H = 4*n**4
    worst = None
    for B in range(2*n, 11*n//4, db):
        bounds = [limits(i,B,db,n) for i in range(8*n)]
        for V in range(0, n//4, dv):
            total = 0
            for i, (xl, xh) in enumerate(bounds):
                yl, yh = V*i*n*n, (V+dv)*(i+1)*n*n
                num = 3*xh-H-yl
                if num > 0:
                    den = (H+xl)*((H+xl-yh)**2+4*H*yl)
                    t = i+1
                else:
                    den = (H+xh)*((H+xh-yl)**2+4*H*yh)
                    t = i
                total += 1 + (Q*t*num*H*H)//(4*n*n*den)
            if worst is None or total > worst:
                worst = total
    return F(worst,Q)+F(128,8**6)


def hessian(n,db):
    H = 4*n**4
    worst = None
    for B in range(2*n,11*n//4,db):
        m0 = m1 = m2 = 0
        for i in range(8*n):
            xl,xh = limits(i,B,db,n)
            X = min(xh,max(H,xl))
            g = 1+(Q*H*H*(3*X-H))//(2*(H+X)**3)
            m0 += g
            m1 += g*(2*i+1)
            m2 += g*(3*i*i+3*i+1)
        a = F(m0,Q*n)+F(384,7*8**7)
        b = F(m1,2*Q*n*n)+F(384,6*8**6)
        c = F(m2,3*Q*n**3)+F(384,5*8**5)
        det = a*c-b*b
        if a>=0 or det<=0:
            raise ArithmeticError((B,float(a),float(b),float(c),float(det)))
        if worst is None or det<worst:
            worst = det
    return worst


def axial():
    n = 8192
    H = 4*n**4
    b = 157*n//64
    return F(sum((H*Q)//(H+(i+1)**2*max(b-i,i+1-b)**2)
                 for i in range(20*n)), Q*n)


if __name__ == "__main__":
    low = axial()
    high = local(384, 4, 8)
    print("axial lower bound",low)
    print("local upper bound",high)
    if low-EPS/2 <= F(2720,1000)/(1-EPS/2) or high >= 0:
        raise ArithmeticError("insufficient margin")
    print("least Hessian determinant",hessian(768,4))
    print("PASS (also run verify.cpp)")

