"""Auxiliary integer checks for the cluster-swap calculation. Python 3."""
from math import comb, factorial, gcd

def order_of_cycles(n):
    # A relation rA+sB pairs trivially with A -> 1, B -> -n.
    rel = [(n,1), (n,-1), (0,n)]
    assert all((r-n*s) % (2*n)==0 for r,s in rel)
    minors=[abs(a*d-b*c) for a,b in rel for c,d in rel]
    index=0
    for x in minors:
        index=gcd(index,x)
    assert index==2*n
    assert gcd(1+n,index)==1
    # The projection kills the second coordinate.
    assert all(r % n == 0 for r,s in rel)
    return index

def block_check(m):
    assert comb(2*m,m) % 4 == 2
    a,b=m*(m+1)//2,m*(m-1)//2
    assert (2*a-(m-1)*m,2*b-(m-1)*m)==(2*m,0)

for j in range(1,11):
    n=2**j
    block_check(n)
    print("block",n,"swap order",order_of_cycles(n))

for N in range(2,513):
    blocks = [1<<j for j in range(N.bit_length()) if (N>>j)&1]
    assert sum(blocks)==N
    index=factorial(N)
    for b in blocks:
        assert index%factorial(b)==0
        index//=factorial(b)
    assert index%2==1
    order=max(blocks)
    c=2*(N.bit_length()-1)+1
    assert (1<<((c-2)//2))<order==(1<<((c-1)//2))
    assert c<=N+1
print("PASS: presentations and half-block indices through 1024, binary partitions and dimension comparisons through 512")
