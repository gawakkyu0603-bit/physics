"""Diagonal version of the three-group contact. Numerical inversion proposes
a preconditioner. All acceptance tests use integers."""
from contact import Polynomial, normals, moments, GROUP, INDEX, SITES, require
from math import prod, isqrt
from fractions import Fraction as F
import numpy as np

N = 79
SEED = [
    -10384564677,-9707585440,-11573724412,-12074257132,1716979610,
    -1521816359,1376686924,44546664,13578266908,726444580214,
    120331361826,153224057960,96399096395,681862426395,98541389537,
    123197087673,168544496416,253106742565,578348761019,250803608607,
    250026229125,204833267519,164589598703,257467541559,196409254932,
    63961908282,54362822601,19575972149,18738460231,63933030684,
    47480395230,35012662389,45017297731,235669050803,218318218647,
    217579491500,218950771631,209579691255,269026345187,-916685651741,
    -918532299148,-926194494,-1883477860165,2991070526510,2883816819586,
    -1888028995477,-3032260828479,-1967016808974,2888239649169,1092723834927,
    929426936127,-2022127499071,3114405597297,2892157565618,2955860717558,
    1098734705462,-1061884770707,38496935584,890017033780,-3116477144734,
    996632261503,-2951062533474,-2894248445505,-18709197259,-3115014054993,
    -966086166917,1888518526949,3094963953403,1067528619577,-1009033323013,
    116175152177,-3068167761981,1094506206857,-107001062287,2046141516852,
    84307516547,-1080439477632,2113994113786,1024157999298]
Q = 10**85
B = 10**20

def equations():
    x = [Polynomial({(i,):1}) for i in range(N)]
    m = normals(x)
    delta = x[8]
    p = x[9:19]
    eq = [sum(p[j] for j in range(10) if GROUP[j]==g)-1 for g in range(3)]
    eq.append(sum(p[j]*(x[19+2*j]+x[20+2*j]) for j in range(10))-1)
    grams = [[0]*4 for _ in range(3)]
    scores = [[] for _ in range(3)]
    for j,g in enumerate(GROUP):
        a,b,c,d = x[39+4*j:43+4*j]
        A,B0,C,D = SITES[INDEX[j]]
        s,t = x[19+2*j:21+2*j]
        u,v,w,z = m[g]
        eq.extend([2*(s-u)*a-w*c-z*d-2*s*A,
                   2*(s-u)*b-w*d+z*c-2*s*B0,
                   2*(t-v)*c-w*a+z*b-2*t*C,
                   2*(t-v)*d-w*b-z*a-2*t*D,
                   (a-A)*(a-A)+(b-B0)*(b-B0)-delta,
                   (c-C)*(c-C)+(d-D)*(d-D)-delta])
        q = moments(a,b,c,d)
        for k in range(4):
            grams[g][k] += p[j]*q[k]
        scores[g].append(sum(q[k]*m[g][k] for k in range(4)))
    for g in range(3):
        eq.extend(w-scores[g][0] for w in scores[g][1:])
        if g:
            eq.extend(grams[g][k]-grams[0][k] for k in range(4))
    require(len(eq)==N and all(max(map(len,f))<=3 for f in eq))
    require(max(sum(map(abs,f.values())) for f in eq)<=1000)
    return eq

def evaluate(eq,z):
    vals,jac = [],[]
    for f in eq:
        v = 0
        row = [0]*N
        for indices,a in f.items():
            c = a*Q**(3-len(indices))
            values = [z[k] for k in indices]
            v += c*prod(values)
            for j,k in enumerate(indices):
                row[k] += c*prod(values[:j]+values[j+1:])
        vals.append(v)
        jac.append(row)
    return np.array(vals,dtype=object), np.array(jac,dtype=object)

def certify():
    eq = equations()
    z = np.array([x*(Q//10**12) for x in SEED],dtype=object)
    vals,J = evaluate(eq,z)
    approx = np.linalg.inv(np.array([[v/Q**2 for v in row] for row in J]))
    A = np.array([[round(float(x)*B) for x in row] for row in approx],dtype=object)
    for _ in range(10):
        z -= (A@vals)//(Q**2*B)
        vals,J = evaluate(eq,z)
    require(max(abs(z)) < 5*Q)
    require(max(abs(A).sum(1)) < 10**8*B)
    err = np.eye(N,dtype=object)*(Q**2*B)-A@J
    require(4*max(abs(err).sum(1)) < Q**2*B)
    require(4*10**55*max(abs(A@vals)) < B*Q**3)
    require(min(z[8:39])>Q//100)
    m = normals(z)
    for k,g in enumerate(GROUP):
        a,b,c,d = m[g]
        s,t = z[19+2*k:21+2*k]
        require(min(s-a,t-b)>Q//100)
        require(2*min(s-a,t-b)-abs(c)-abs(d)>Q//100)
    low = isqrt((z[8]-Q//10**55)*10**100//Q)
    require((low+1)**2*Q > (z[8]+Q//10**55)*10**100)
    print("Diagonal radius in (b,b+10^-50) with b = 0."+str(low).zfill(50))
    return [F(t,Q) for t in z]

if __name__ == '__main__':
    certify()
