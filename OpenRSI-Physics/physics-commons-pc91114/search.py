"""Exploratory antipodal decomposition test for polygonal waves."""
import itertools
from collections import defaultdict


def paths(w, n):
    f = [0, *itertools.accumulate(1 if i in w else -1 for i in range(2*n))]
    graph = defaultdict(list)
    for i in range(2*n):
        for j in range(i, i+n+1):
            if f[i] != f[j%(2*n)]:
                continue
            for a,b in ((-1,1),(1,-1),(1,1)):
                if not 0 <= j+b-(i+a) <= n+1 or f[(i+a)%(2*n)] != f[(j+b)%(2*n)]:
                    continue
                x, y = (i,j-i), ((i+a)%(2*n),j+b-i-a)
                if x[1] == n or y[1] == 0 or x[1] == y[1] == 0:
                    continue
                edge = ((2*i+a)%(4*n), 2*(j-i)+b-a)
                graph[x].append(edge)
                if y[1] < n:
                    graph[edge].append(y)
                    graph[y].append(edge)
                graph[edge].append(x)
    todo = [x for x in graph if x[1] == 0]
    visited = set(todo)
    while todo:
        for y in graph[todo.pop()]:
            if y not in visited:
                visited.add(y)
                todo.append(y)
    return {x for x in visited if x[0]%2}


def test(w, n):
    ss = paths(w,n)
    paired = {i for i,h in ss if h==2*n or ((i+h)%(4*n),2*n-h) in ss}
    paired.update(i-1 for i,h in ss if h==2*n-2)
    return not any(i+2*n in paired for i in paired)


if __name__ == '__main__':
    for n in range(3,10):
        ret = 0
        for w in itertools.combinations(range(2*n),n):
            if w[0] or w[-1] == 2*n-1:
                continue
            if test(set(w),n):
                if ret<3:
                    print(''.join('+' if i in w else '-' for i in range(2*n)))
                ret+=1
        print(n,ret,flush=True)
