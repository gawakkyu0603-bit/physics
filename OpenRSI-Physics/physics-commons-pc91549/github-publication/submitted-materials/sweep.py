"""Cover the compact time band. Defaults to two processes."""
from middle import *
from concurrent.futures import ProcessPoolExecutor
from math import ceil
def strip(args):
    j,i=args
    t=(i+0.5)*2.0**j/16
    end=max(ceil(4.3/t),44,ceil(17*t))
    if not (100*end*t>=429 and end>=44 and 10*end>=169*t):
        raise ArithmeticError("rate mesh")
    tests=0
    terms=0
    for a in range(end):
        c=a+.5
        z=.25/t
        v=(c/t)**.5
        n=(22 if v<35 else 28 if v<75 else 34 if v<120 else 44)
        if t>=2 and c>35: n=30
        dx=.03125
        db=.5
        target=A("1e-14")*A(-v if c>=z else -z-c).exp()
        for attempt in range(3):
            try:
                data,errors,m=prepare(A(t),A(c),n,dx,db,.25,4,target)
                tests+=check(data,errors,-dx,dx,-db,db)
                terms+=m
                break
            except (ArithmeticError,ValueError):
                if attempt==2:
                    return 'FAILED',j,i,t,c,n
                n+=6
    return 'passed',j,i,end,tests,terms
if __name__=='__main__':
    import os
    args=[(j,i) for j in range(-7,2) for i in range(16,32) if (i+1)*2**j*100>=16]
    start=perf_counter()
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 2) as pool:
        results=[]
        for result in pool.map(strip,args):
            print(*result,'at',int(perf_counter()-start),'seconds',flush=True)
            results.append(result)
        if not all(r[0]=='passed' for r in results):
            raise ArithmeticError('Incomplete certificate')
        print('PASS',len(results),[sum(r[i] for r in results) for i in (3,4,5)])

