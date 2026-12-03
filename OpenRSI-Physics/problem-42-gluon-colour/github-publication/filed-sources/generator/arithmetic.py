"""Shared real straight-line operations and exact rewrites."""
from collections import Counter
from fractions import Fraction
from itertools import combinations


class Circuit:
    def __init__(self):
        self.ops = []
        self.ids = {}

    def put(self, operation, *args):
        if operation in ('mul','add'):
            args = tuple(sorted(args))
        key=(operation,*args)
        if key not in self.ids:
            self.ids[key] = 'v'+str(len(self.ops))
            self.ops.append(key)
        return self.ids[key]

    def add(self,a,b):
        if a=='0':return b
        if b=='0':return a
        return self.put('add',a,b)

    def sub(self,a,b):
        if a==b:return '0'
        if b=='0':return a
        if a=='0':return self.neg(b)
        return self.put('sub',a,b)

    def neg(self,a):
        if a=='0':return a
        if a.startswith('v') and self.ops[int(a[1:])][0]=='neg':
            return self.ops[int(a[1:])][1]
        return self.put('neg',a)

    def mul(self,a,b):
        if a=='0' or b=='0':return '0'
        if a=='1':return b
        if b=='1':return a
        if a=='-1':return self.neg(b)
        if b=='-1':return self.neg(a)
        return self.put('mul',a,b)

    def div(self,a,b):
        if a=='0':return a
        if b=='1':return a
        return self.put('div',a,b)

    def total(self,a):
        result='0'
        for x in a: result=self.add(result,x)
        return result

    def plus(self,a,b):
        return tuple(self.add(x,y) for x,y in zip(a,b))

    def minus(self,a,b):
        return tuple(self.sub(x,y) for x,y in zip(a,b))

    def scale(self,k,a):
        return tuple(self.mul(k,x) for x in a)

    def product(self,a,b):
        ar,ai=a;br,bi=b
        return (self.sub(self.mul(ar,br),self.mul(ai,bi)),
                self.add(self.mul(ar,bi),self.mul(ai,br)))

    def square(self,z):
        a,b=z;m=self.mul(a,b)
        return self.sub(self.mul(a,a),self.mul(b,b)), self.add(m,m)

    def norm(self,z):
        return self.add(*(self.mul(a,a) for a in z))

    def inverse(self,z):
        v=self.div('1',self.norm(z))
        return self.mul(z[0],v),self.neg(self.mul(z[1],v))

    def quad(self,z): return self.square(self.square(z))

    def chain(self,zs):
        result=('1','0')
        for v in zs:result=self.product(result,v)
        return result

    def serialize(self,last):
        active={last}
        program=[]
        for index in reversed(range(len(self.ops))):
            name='v'+str(index)
            if name in active:
                op,*args=self.ops[index]
                program.append(name+' = '+' '.join((op,*args)))
                active.update(args)
        return '\n'.join(reversed(program))+'\nreturn '+last+'\n'


class Optimizer:
    def __init__(self):
        self.keys=[('zero',)]
        self.index={}

    def node(self,key):
        if key not in self.index:
            self.index[key]=len(self.keys); self.keys.append(key)
        return self.index[key]

    def constant(self,x):
        if not x:return 0
        j=self.node(('constant',abs(x)))
        return j if x>0 else -j

    def add(self,a,b):
        if not a:return b
        if not b:return a
        if a==-b:return 0
        if a==b:return self.mul(self.constant(Fraction(2)),a)
        if a<0 and b<0:return -self.add(-a,-b)
        if a<0:return self.add(b,a)
        x,y=self.keys[abs(a)],self.keys[abs(b)]
        if x[0]==y[0]=='constant':
            return self.constant(x[1]+(y[1] if b>0 else -y[1]))
        if b>0:return self.node(('add',*sorted((a,b))))
        if a<-b:return self.node(('sub',a,-b))
        return -self.node(('sub',-b,a))

    def mul(self,a,b):
        if not a or not b:return 0
        if a<0:return -self.mul(-a,b)
        if b<0:return -self.mul(a,-b)
        x,y=self.keys[a],self.keys[b]
        if x[0]=='constant':
            if x[1]==1:return b
            if y[0]=='constant':return self.constant(x[1]*y[1])
        if y[0]=='constant' and y[1]==1:return a
        return self.node(('mul',*sorted((a,b))))

    def div(self,a,b):
        if not b:raise ZeroDivisionError()
        if not a:return 0
        if a<0:return -self.div(-a,b)
        if b<0:return -self.div(a,-b)
        x,y=self.keys[a],self.keys[b]
        if a==b:return self.constant(Fraction(1))
        if y[0]=='constant':return self.mul(a,self.constant(1/y[1]))
        return self.node(('div',a,b))

    def input(self,s):
        if s[0].isalpha():return self.node(('input',s))
        return self.constant(Fraction(s))

    def optimize(self,data):
        values={}
        def val(t):
            return values[t] if t in values else self.input(t)
        for line in data.splitlines():
            args=line.split()
            if args[0]=='return':break
            name,_,op,*args=args
            a=val(args[0])
            if op=='neg':t=-a
            else:
                b=val(args[1])
                t={'add':self.add,'sub':lambda u,v:self.add(u,-v),'mul':self.mul,'div':self.div}[op](a,b)
            values[name]=t
        last=val(args[1]);res=[]; names={}
        def materialize(i):
            if i in names:return names[i]
            if i<0:
                x=self.keys[-i]
                if x[0]=='constant':return str(-x[1])
                op='neg'; operands=[materialize(-i)]
            elif i==0:return '0'
            else:
                x=self.keys[i];op,*args=x
                if op in ('input','constant'):return str(args[0])
                operands=[materialize(a) for a in args]
            name='v'+str(len(res)); names[i]=name
            res.append(name+' = '+' '.join([op,*operands]));return name
        final=materialize(last)
        return '\n'.join(res)+'\nreturn '+final+'\n'


def compress(data,family):
    rows={};uses=Counter()
    for line in data.splitlines():
        name,*args=line.split()
        if name=='return':last=args[0];break
        _,op,*terms=args;rows[name]=(op,terms);uses.update(terms)
    uses[last]+=1
    blocks={};skip=set()
    def group(op):return ('add' if op in ('add','sub') else 'mul' if op=='mul' else op)
    for name,(op,terms) in reversed(list(rows.items())):
        if name in skip or group(op)!=family:continue
        def flat(a,sign,root=False):
            if a in rows and (root or uses[a]==1) and group(rows[a][0])==family:
                if not root:skip.add(a)
                oper,vals=rows[a];l,r=vals
                return flat(l,sign)+flat(r,sign if oper!='sub' else -sign)
            return [(sign,a)]
        terms=flat(name,1,True)
        if family=='mul':
            factor=Fraction(1);rest=[]
            for s,t in terms:
                try:factor*=Fraction(t)
                except ValueError:rest.append((s,t))
            terms=rest+([(1,str(factor))] if factor!=1 or not rest else [])
        blocks[name]=terms
    def normalized(x,y):
        x,y=sorted((x,y),key=lambda z:(z[1],z[0]))
        s=x[0] if family=='add' else 1
        return ((s*x[0],x[1]),(s*y[0],y[1])),s
    patterns={}
    while True:
        counts=Counter()
        for b in blocks.values():
            counts.update({normalized(x,y)[0] for x,y in combinations(b,2)})
        if not counts:break
        p,count=min(counts.items(),key=lambda item:(-item[1],item[0]))
        if count<2:break
        symbol='pair'+str(len(patterns));patterns[symbol]=p
        for n,b in blocks.items():
            replacements=[]
            for i,j in combinations(range(len(b)),2):
                pat,s=normalized(b[i],b[j])
                if p==pat:
                    replacements.append((i,j,s));break
            if replacements:
                i,j,s=replacements[0];blocks[n]=[x for k,x in enumerate(b) if k not in (i,j)]+[(s,symbol)]
    c=Circuit(); transforms={}
    def resolve(x):
        if x in transforms:return transforms[x]
        if x not in rows and x not in patterns:return x
        if x in blocks or x in patterns:
            vals=blocks[x] if x in blocks else patterns[x]
            s,t=vals[0];result=resolve(t)
            if s<0:result=c.neg(result)
            for sign,term in vals[1:]:
                val=resolve(term)
                if family=='add':result=c.add(result,val) if sign>0 else c.sub(result,val)
                else:result=c.mul(result,val)
        else:
            op,args=rows[x];vs=[resolve(a) for a in args]
            result=getattr(c,op)(*vs)
        transforms[x]=result;return result
    return Optimizer().optimize(c.serialize(resolve(last)))


def distribute(data):
    lines=data.splitlines();uses=Counter(t for line in lines for t in line.split()[3:]);c=Circuit()
    key={};nodes={}
    for line in lines:
        name,*args=line.split()
        if name=='return':break
        _,op,*terms=args;a,*others=terms;va=key.get(a,a)
        if op=='neg':v=c.neg(va)
        else:
            b,=others;vb=key.get(b,b)
            shared=None
            if op in ('add','sub') and uses[a]==uses[b]==1 and a in nodes and b in nodes:
                A=nodes[a];B=nodes[b]
                if A[0]==B[0]=='mul':
                    common=set(A[1])&set(B[1])
                    if common:
                        f=min(common);l=A[1].copy();r=B[1].copy();l.remove(f);r.remove(f)
                        shared=c.mul(key.get(f,f),getattr(c,op)(key.get(l[0],l[0]),key.get(r[0],r[0])))
            v=shared if shared is not None else getattr(c,op)(va,vb)
        key[name]=v;nodes[name]=(op,terms)
    return Optimizer().optimize(c.serialize(key[args[0]]))


def tighten(data):
    for _ in range(3):
        last=data
        for fun in (distribute,lambda x:compress(x,'mul'),lambda x:compress(x,'add')):
            t=fun(data)
            if len(t.splitlines())<len(data.splitlines()):data=t
        if data==last:break
    return data
