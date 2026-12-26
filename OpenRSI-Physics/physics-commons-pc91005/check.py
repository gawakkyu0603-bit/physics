"""PC-91005. Certify the exclusion for 3 through 11 particles.

Each mass endpoint and each impulse bound is scaled by S.
See solution.md for the definitions of p, q, A and B.
"""
from collections import Counter
from functools import lru_cache
S=3*2**32

@lru_cache(maxsize=32768)
def extend(a,b,c,d,p,q):
    return min(2*c*p//(a+c),2*c*q//(b+c)),min(2*d*p//(a+d),2*d*q//(b+d))

def lower(box):
    p=q=S
    out=[p]
    for left,right in zip(box,box[1:]):
        p,q=extend(*left,*right,p,q)
        out.append(min(p,q))
    return out

def upper(box,p,q):
    # Upper bounds on A_i. A repeated input before first output
    # requires the preceding cumulative input to exceed 2*A_(i-1).
    out=[S]
    for i in range(1,len(box)-1):
        a,b=box[i-1]
        c,d=box[i]
        h=S-q[i-1]
        h=min(h,S-(S-d)*S//(2*(S-q[i])))
        if 2*p[i-1]>=S or (2*p[i-1]>=S-q[i-2] and 2*c*(S-min(S//2,out[-1]))>h*(b+c)):
            h=min(h,(2*d*out[-1]+a+d-1)//(a+d))
        out.append(h)
    out.append(S)  # Dummy endpoint bound.
    for i in range(len(box)-2,0,-1):
        b=box[i][1]
        c=box[i+1][0]
        out[i]=min(out[i],(out[i+1]*(b+c)+2*c-1)//(2*c))
    return out

def reject(box):
    p=lower(box)
    q=lower(box[::-1])[::-1]
    if any(x+y>S for x,y in zip(p[1:],q)):
        return 'sum'
    for i in range(1,len(box)-1):
        a,b=box[i]
        w=(S-a)*S//2
        if p[i+1]*q[i-1]>w:
            return 'overlap'
        if 2*(S-p[i])*(S-q[i])<(S-b)*S:
            return 'area'
        for r,s,j in ((p[i],q[i-1],i+1),(q[i],p[i+1],i-1)):
            c=box[j][0]
            if 2*c*min(r*(S-r),s*(S-s))>w*(b+c):
                return 'first'
    f=upper(box,p,q)
    g=upper(box[::-1],q[::-1],p[::-1])[::-1]
    for i in range(1,len(box)-1):
        a,b=box[i]
        if f[i]<p[i] or g[i]<q[i]:
            return 'range'
        u=S-f[i]
        v=S-g[i]
        # Two rectangles, with their intersection counted just once.
        if 2*(p[i+1]*u+q[i-1]*v-p[i+1]*q[i-1])>(S-a)*S:
            return 'both'
    return None

def run(n):
    unit=(S,S)
    half=(S//3,S)
    stack=[((unit,)+(half,)*(n-1)+(unit,),0)]
    counts=Counter()
    deepest=0
    while stack:
        box,depth=stack.pop()
        deepest=max(depth,deepest)
        why=reject(box)
        if why:
            counts[why]+=1
            continue
        if depth>128:
            raise ArithmeticError("Unresolved box", box)
        i=max(range(1,n),key=lambda i:box[i][1]-box[i][0])
        a,b=box[i]
        c=(a+b)//2
        if not a<c<b:
            raise ArithmeticError("Precision exhausted", box)
        for pair in ((c,b),(a,c)):
            stack.append((box[:i]+(pair,)+box[i+1:],depth+1))
    print(n+1, sum(counts.values()), deepest, dict(counts),flush=True)

if __name__ == '__main__':
    for n in range(2,11):
        run(n)
