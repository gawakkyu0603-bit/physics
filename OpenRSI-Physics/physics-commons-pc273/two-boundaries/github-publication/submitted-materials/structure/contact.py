"""Exact local existence test for the ten-site contact in PC-273."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt, prod

SITES = [(-1,-1,0,-2), (3,1,-1,0), (-2,3,3,3), (-3,-2,1,-2),
         (-3,1,0,2), (3,3,-2,-3), (1,-1,0,1), (-2,3,1,1),
         (0,-1,2,1), (-3,1,-3,-3), (0,-3,-1,2)]
INDEX = (0,5,7,2,6,9,10,1,4,8)
GROUP = (0,0,0,1,1,1,1,2,2,2)
N = 68
SEED = [
    -10151202988,-9471211294,-11281904917,-11800924040,
    1688478872,-1502141099,1322127116,51229963,
    244281078776,230345081776,34809786838,31398440763,213662996280,
    245502615566,13257051967,716820110497,120378832969,162801056534,
    96186947380,669060605761,98481097877,136271348982,176101365346,
    256903977553,566994657101,-97020463702,881776256,82881635479,
    -916553864796,-918515354127,-1040080227,-1876856509938,
    2992990925467,2902813518834,-1919992742187,-3023438893088,
    -1965921977877,2884437332004,1077717713869,941028455536,
    -2043420984618,3209153402033,2819472589486,2925918905312,
    1052139259488,-1032345651720,21944123671,934419498413,
    -3213583535192,996450213815,-2928374632208,-2845509591316,
    -17578541189,-3115353851875,-952270743924,1846076297523,
    3102143242265,1072532530412,-1007785758709,100480893361,
    -3067565796660,1093396715948,-92524382788,2039953304734,
    80876903366,-1077103617101,2122275921507,1025944035297]

def require(test):
    if not test:
        raise ArithmeticError("contact certificate failed")

class Polynomial(dict):
    def __add__(self, b):
        b = {(): b} if isinstance(b, int) else b
        out = Polynomial(self)
        for k, v in b.items():
            out[k] = out.get(k, 0)+v
        return out
    __radd__ = __add__

    def __mul__(self, b):
        b = {(): b} if isinstance(b, int) else b
        out = Polynomial()
        for j, a in self.items():
            for k, v in b.items():
                term = tuple(sorted(j+k))
                out[term] = out.get(term, 0)+a*v
        return out
    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, b):
        return self+(-b)

def normals(x):
    return [x[:4], x[4:8], [-x[k]-x[k+4] for k in range(4)]]

def moments(a,b,c,d):
    return [a*a+b*b,c*c+d*d,a*c+b*d,a*d-b*c]

def equations():
    x = [Polynomial({(j,): 1}) for j in range(N)]
    ns = normals(x)
    p = x[15:25]
    eq = [sum(x[8:14])-1]
    for g in range(3):
        eq.append(sum(p[k] for k in range(10) if GROUP[k]==g)-1)
    grams = [[0]*6 for k in range(3)]
    for k, g in enumerate(GROUP):
        a,b,c,d = x[28+4*k:32+4*k]
        A,B,C,D = SITES[INDEX[k]]
        s,t = x[8+2*g:10+2*g]
        u,v,w,z = ns[g]
        eq.extend([2*(s-u)*a-w*c-z*d-2*s*A,
                   2*(s-u)*b-w*d+z*c-2*s*B,
                   2*(t-v)*c-w*a+z*b-2*t*C,
                   2*(t-v)*d-w*b-z*a-2*t*D,
                   s*(A*(a-A)+B*(b-B))+t*(C*(c-C)+D*(d-D))-x[25+g]])
        vals = moments(a,b,c,d)+moments(a-A,b-B,c-C,d-D)[:2]
        for j in range(6):
            grams[g][j] += p[k]*vals[j]
    for g in range(3):
        if g:
            eq.extend(grams[g][j]-grams[0][j] for j in range(4))
        eq.extend(grams[g][j]-x[14] for j in [4,5])
    require(len(eq)==N and all(max(map(len,f))<=3 for f in eq))
    require(max(sum(map(abs,f.values())) for f in eq)<=1000)
    return eq

# The residual and Jacobian below have denominators Q^3 and Q^2.
Q = 10**82
B = 10**28
def evaluate(eq, center):
    vals, jac = [], []
    for f in eq:
        row = [0]*N
        value = 0
        for k, a in f.items():
            numbers = [center[j] for j in k]
            b = a*Q**(3-len(k))
            value += b*prod(numbers)
            for i, j in enumerate(k):
                row[j] += b*prod(numbers[:i]+numbers[i+1:])
        vals.append(value)
        jac.append(row)
    return vals, jac

def inverse(J):
    """Only proposes an inverse. The residual is checked over the integers."""
    with localcontext() as ctx:
        ctx.prec = 58
        a = [[Decimal(y)/Q**2 for y in row]+[Decimal(int(i==j)) for j in range(N)]
             for i,row in enumerate(J)]
        for k in range(N):
            h = max(range(k,N), key=lambda j: abs(a[j][k]))
            a[k], a[h] = a[h], a[k]
            a[k] = [y/a[k][k] for y in a[k]]
            for i in range(N):
                if i!=k and a[i][k]:
                    a[i] = [y-a[i][k]*z for y,z in zip(a[i],a[k])]
        return [[round(y*B) for y in row[N:]] for row in a]

def dot(x,y):
    return sum(map(lambda pair: pair[0]*pair[1],zip(x,y)))

def contact():
    eq = equations()
    z = [v*(Q//10**12) for v in SEED]
    for step in range(4):
        vals, J = evaluate(eq,z)
        A = inverse(J)
        z = [v-round(F(dot(row,vals),Q**2*B)) for v,row in zip(z,A)]
    vals, J = evaluate(eq,z)
    require(max(map(abs,z))<5*Q)
    require(max(sum(map(abs,row)) for row in A)<10**8*B)
    err = max(sum(abs(dot(row,col)-int(i==j)*Q**2*B)
                  for j,col in enumerate(zip(*J))) for i,row in enumerate(A))
    require(4*err<Q**2*B)
    # Radius 10^-55 in infinity norm. The Jacobian is 60000-Lipschitz
    # on the 10-box by the cubic coefficient bound. In particular
    # 10^8 * 60000 * 10^-55 < 1/4.
    require(4*10**55*max(abs(dot(row,vals)) for row in A)<B*Q**3)
    require(min(z[8:25])>Q//100)
    for k,(a,b,c,d) in enumerate(normals(z)):
        s,t = z[8+2*k:10+2*k]
        require(min(s-a,t-b)>Q//40)
        require(abs(c)+abs(d)<Q//25)
    low = isqrt((z[14]-Q//10**55)*10**100//Q)
    require((low+1)**2*Q > (z[14]+Q//10**55)*10**100)
    print("Contact radius in (a, a+10^-50) with a = 0."+str(low).zfill(50))
    return [F(v,Q) for v in z]

if __name__ == '__main__':
    contact()
