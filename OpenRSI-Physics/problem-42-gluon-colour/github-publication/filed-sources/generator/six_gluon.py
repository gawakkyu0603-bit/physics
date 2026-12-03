"""Six-gluon circuit with exact finite-color determinant and four NMHV basis amplitudes."""
from functools import cache, reduce
from itertools import combinations, permutations
from arithmetic import Circuit, Optimizer, distribute, tighten
from color import LEGS, ORDERS, colour_matrix, reduced_metric, transfer


def choose_frame(c,original,chart):
    angle0=lambda i,j:original(i,j)
    zero,one=chart
    edge=angle0(one,6); nextedge=angle0(zero,one)
    m={i:c.norm(angle0(i,6)) for i in range(1,6)}
    w=c.div(c.norm(nextedge),c.mul(m[zero],m[one]))
    m[6]=c.div('1',w)
    k={i:c.neg(j) if i<=2 else j for i,j in m.items()}
    ratio=c.product(edge,c.inverse(nextedge))
    zs={zero:('0','0'),one:('1','0')}
    for i in range(1,6):
        if i not in zs:zs[i]=c.product(ratio,c.product(angle0(zero,i),c.inverse(angle0(i,6))))

    @cache
    def angle(i,j):
        if i==j:return '0','0'
        if i>j:return tuple(c.neg(t) for t in angle(j,i))
        if j==6:return '1','0'
        return c.minus(zs[j],zs[i])

    @cache
    def square(i,j):
        real,imag=angle(i,j)
        return c.scale(c.mul(k[i],k[j]),(real,c.neg(imag)))

    @cache
    def sij(i,j):return c.mul(c.mul(k[i],k[j]),c.norm(angle(i,j)))

    def scale(h):
        v=reduce(c.mul,[m[i] for i in sorted(h)])
        sq=c.mul(v,v)
        return c.mul(sq,sq)
    g=reduce(c.mul,[w,*m.values()]);overall=c.div('1',c.mul(g,g))
    return angle,square,sij,scale,overall,k


def create(c,angle,invariant,k,mask):
    legs=frozenset(range(1,7))
    basis=tuple((1,*p,5,6) for p in permutations((2,3,4)))
    conjugate=lambda z:(z[0],c.neg(z[1]))
    neg=lambda z:tuple(c.neg(v) for v in z)

    @cache
    def contracted(i,I,j):
        if i>j:return conjugate(contracted(j,I,i))
        other=legs-I-{i,j}
        if tuple(sorted(I))>tuple(sorted(other)):
            return neg(contracted(i,other,j))
        a,b=sorted(I)
        def addend(t):
            return c.scale(k[t], c.product(conjugate(angle(i,t)),angle(t,j)))
        return c.plus(addend(a),addend(b))

    @cache
    def pair_quart(i,j):
        return c.square(c.scale(c.mul(k[i],k[j]),c.square(angle(i,j))))

    @cache
    def num(I,H):
        both=I&H
        if len(both)==0:return '0','0'
        if len(both)==3:
            s=invariant(I);s=c.mul(s,s);return c.mul(s,s),'0'
        if len(both)==1:
            u,v=sorted(I-H);x,y=sorted(H-I)
            return c.product(conjugate(pair_quart(u,v)),pair_quart(x,y))
        a,=I-H; b,=H-I
        return c.square(c.scale(c.mul(k[a],k[b]),c.square(contracted(a,both,b))))

    @cache
    def weight(word):
        a,b,d,x,y,z=word
        first=contracted(a,frozenset((b,d)),x)
        second=contracted(d,frozenset((x,y)),z)
        factors=(conjugate(angle(a,b)),conjugate(angle(b,d)),angle(x,y),angle(y,z),first,second)
        den=c.scale(invariant(frozenset(word[:3])),c.chain(factors))
        return c.inverse(den)

    def evaluate(word,H):
        val=('0','0');start=(mask>>basis.index(word))&1
        for n in (start,start+2,start+4):
            rot=word[n:]+word[:n];g=num(frozenset(rot[:3]),H)
            if g!=('0','0'):val=c.plus(val,c.product(weight(rot),g))
        return val
    return evaluate


def matchings(vertices):
    if not vertices:
        yield ()
        return
    a=vertices[0]
    for n,b in enumerate(vertices[1:],1):
        for rest in matchings(vertices[1:n]+vertices[n+1:]):
            yield ((a,b),*rest)


def mhv_norm(c,angle,chart):
    alllegs=tuple(range(1,7)); finite=alllegs[:-1]
    @cache
    def distance(i,j):return c.norm(angle(min(i,j),max(i,j)))
    @cache
    def E(i,j):return c.div('1',distance(min(i,j),max(i,j)))
    @cache
    def branch(m,A):
        a,b=A
        return c.mul(E(a,b),c.add(E(m,a),E(m,b)))
    leading=c.total(c.mul(branch(m,A),branch(m,B)) for m in finite
                    for A,B in matchings(tuple(i for i in finite if i!=m)))
    zero,one=chart; free=tuple(i for i in finite if i not in chart)
    total=('0','0')
    for n,i in enumerate(free):
        j,k=free[(n+1)%3],free[(n+2)%3]
        yi=angle(zero,i)[1];yj=angle(zero,j)[1]
        term=c.chain((angle(i,j),angle(zero,k),angle(one,k)))
        total=c.plus(total,c.scale(c.mul(yi,yj),term))
    P='1'
    for i,j in combinations(finite,2):P=c.mul(P,distance(i,j))
    return c.add(c.mul('3',leading),c.div(c.mul('64',c.norm(total)),P))


def generate():
    c=Circuit()
    def la(i,j):return f'la{i}_{j}r',f'la{i}_{j}i'
    @cache
    def original(i,j):
        if i==j:return '0','0'
        if i>j:return tuple(c.neg(v) for v in original(j,i))
        return c.minus(c.product(la(i,1),la(j,2)),c.product(la(i,2),la(j,1)))
    chart=(1,2)
    angle,sq,sij,_,overall,k=choose_frame(c,original,chart)
    @cache
    def invariant(I):
        return c.total(sij(i,j) for i,j in combinations(sorted(I),2))
    amplitude=create(c,angle,invariant,k,51)
    matrix=colour_matrix()
    basis=tuple(w for w in ORDERS if w[-2]==5)
    omit=(2,3)
    chosen,trans=transfer(c,sq,basis,omit)
    seed={(i,j):('1' if i==k else '0') if i in chosen else trans[k][omit.index(i)]
          for i in range(6) for j,k in enumerate(chosen)}
    reduced=reduced_metric(c,sij,matrix,ORDERS,basis,seed)
    mhv=mhv_norm(c,angle,chart)
    h4=c.total(c.mul(y,y) for i,j in combinations(LEGS,2) for x in [sij(i,j)] for y in [c.mul(x,x)])
    total=c.mul(h4,mhv)
    for n,(a,b) in enumerate(combinations(LEGS[1:],2)):
        h=frozenset((1,a,b))
        if (328>>n)&1:h=frozenset(LEGS)-h
        amps=[amplitude(basis[i],h) for i in chosen]
        value=c.total(c.mul(g,c.add(c.mul(amps[i][0],amps[j][0]),c.mul(amps[i][1],amps[j][1])))
                      for (i,j),g in reduced.items())
        total=c.add(total,value)
    last=c.mul('864',c.mul(overall,total))
    output=tighten(distribute(Optimizer().optimize(c.serialize(last))))
    return output.encode('ascii')
