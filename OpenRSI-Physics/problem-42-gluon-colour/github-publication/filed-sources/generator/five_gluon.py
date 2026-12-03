"""Five-gluon circuit generated from the Gram and opposite-edge channel identities."""
from functools import reduce


class Slp:
    def __init__(self):
        self.lines=[];self.cache={}
    def op(self,kind,a,b):
        if kind=='mul' and ('0' in (a,b) or '1' in (a,b)):
            if '0' in (a,b):return '0'
            return b if a=='1' else a
        if kind=='add' and '0' in (a,b):return b if a=='0' else a
        if kind=='sub' and b=='0':return a
        if kind=='sub' and a==b:return '0'
        if kind=='div' and (a=='0' or b=='1'):return a
        if kind in ('mul','add') and b<a: a,b=b,a
        key=kind,a,b
        if key not in self.cache:
            name=f'v{len(self.lines)}';self.lines.append(f'{name} = {kind} {a} {b}');self.cache[key]=name
        return self.cache[key]
    def mul(self,a,b):return self.op('mul',a,b)
    def add(self,a,b):return self.op('add',a,b)
    def sub(self,a,b):return self.op('sub',a,b)
    def div(self,a,b):return self.op('div',a,b)
    def prod(self,x):return reduce(self.mul,x)
    def sum(self,x):return reduce(self.add,x)


class SignedSlp(Slp):
    """Defer signs to consuming multiplications or oriented subtractions."""
    def op(self,kind,a,b):
        from fractions import Fraction
        def split(x):
            return (x[1:],-1) if x.startswith('-') else (x,1)
        def signed(x,s):
            return x if s>0 or x=='0' else '-'+x
        a,i=split(a);b,j=split(b)
        if a[0].isdigit() and b[0].isdigit():
            x,y=i*Fraction(a),j*Fraction(b)
            if kind=='add':v=x+y
            elif kind=='sub':v=x-y
            elif kind=='mul':v=x*y
            else:v=x/y
            return str(v)
        if kind in ('mul','div'):
            return signed(super().op(kind,a,b),i*j)
        if kind=='sub':j=-j
        if a=='0':return signed(b,j)
        if b=='0':return signed(a,i)
        if i==j:return signed(super().op('add',a,b),i)
        if b<a:a,b,i=b,a,j
        return signed(super().op('sub',a,b),i)


def generate():
    q=SignedSlp()
    def dot(i,j):
        return reduce(q.sub,(q.mul(f'p{i+1}_{k}',f'p{j+1}_{k}') for k in range(4)))
    def square(x):return q.mul(x,x)
    splits=((0,1,2,3),(0,2,1,3),(0,3,1,2))
    edges={}
    for i,j,k,l in splits[:2]:
        for a,b in [(i,j),(k,l)]:edges[a,b]=dot(a,b)
    i,j,k,l=splits[2]
    edges[i,j]=dot(i,j)
    front=[q.add(edges[i,j],edges[k,l]) for i,j,k,l in splits[:2]]
    last=q.sub('0',q.add(*front))
    edges[k,l]=q.sub(last,edges[i,j])
    u=front+[last]
    sides=[(edges[i,j],edges[k,l]) for i,j,k,l in splits]
    p=[q.mul(a,b) for a,b in sides]
    d=[q.sub(b,a) for a,b in sides]
    pair=q.add(p[0],p[1]);total=q.add(pair,p[2]);cross=q.mul(p[0],p[1])
    delta=q.sub(pair,p[2]);gram=q.sub(square(delta),q.mul('4',cross))
    norm=q.mul('2',q.sub(square(u[2]),q.mul(u[0],u[1])))
    fourth=q.sub(square(q.sub(norm,q.mul('3',total))),q.mul('3',gram))
    constant=q.mul(total,q.sub(q.prod(u),q.prod(d)))
    correction=q.sub('0',q.add(*[
        q.prod([q.sub(p[i],p[2]),q.add(total,q.add(p[1-i],p[1-i])),u[i]]) for i in range(2)]))
    numerator=q.add(constant,correction)
    outer=q.sub(gram,q.add(q.prod([u[0],u[1],p[2]]),
        q.mul(u[2],q.add(q.mul(p[0],u[1]),q.mul(p[1],u[0])))))
    denominator=q.prod([cross,p[2],outer])
    result=q.mul('432',q.div(q.mul(fourth,numerator),denominator))
    if result.startswith('-'):result=Slp.op(q,'mul','-1',result[1:])
    used={result};output=[]
    for line in reversed(q.lines):
        name,_,op,a,b=line.split()
        if name in used:used.update((a,b));output.append(line)
    return ('\n'.join([*reversed(output),'return '+result])+'\n').encode('ascii')
