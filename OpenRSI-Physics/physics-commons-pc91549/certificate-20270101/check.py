"""Audit integer geometry and reported signs. --replay also recomputes every enclosure."""
from concurrent.futures import ProcessPoolExecutor
import csv
from fractions import Fraction as F
import gzip
from itertools import groupby
from math import ceil
from pathlib import Path
import sys

here = Path(__file__).resolve().parent


def require(test):
    if not test:
        raise ValueError("failed certificate check")


def check_strip(task):
    (j, i), rows, replay = task
    t = (2*i+1)*F(2)**j/32
    end = max(ceil(F(43,10)/t),44,ceil(17*t))
    require(100*end*t >= 429 and 10*end >= 169*t)
    cells = bins = terms = 0
    if replay:
        sys.path.insert(0,str(here.parent))
        from middle import A, P, prepare
    for cell, group in groupby(rows,key=lambda l:l[2]):
        block = list(group)
        require(cells == cell < end)
        cells += 1
        n, m, *powers = block[0][3:10]
        require(n in {n0+k for n0 in (22,28,30,34,44) for k in (0,6,12)} and 1<=m<64)
        terms += m
        if replay:
            tau, c = float(t), cell+0.5
            v, z = (c/tau)**.5, .25/tau
            target = A("1e-14")*A(-v if c>=z else -z-c).exp()
            data, err, count = prepare(A(tau),A(c),n,1/32,.5,.25,4,target)
            require(count==m and all(A(2)**(k-1)<=e.rad()<A(2)**k for k,e in zip(powers,err)))
        bnext = 0
        for (b0,b1), sub in groupby(block,key=lambda l:l[10:12]):
            require(b0==bnext<b1<=1024)
            bnext = b1
            bins += 1
            if replay:
                box = A(b0/1024-.5).union(A(b1/1024-.5))
                a,d,f,g,h = [P([w(box) for w in column])+r for column,r in zip(zip(*data),err)]
                det = 2*a*g*d - f*d*d - h*a*a
            xnext = 0
            for row in sub:
                require(len(row)==17 and row[:10]==block[0][:10])
                x0,x1,unit,mid,rad = row[12:]
                require(x0==xnext<x1<=256 and mid>rad>=0)
                xnext = x1
                if replay:
                    y = det(A(x0/4096-1/32).union(A(x1/4096-1/32)))
                    scale = A(2)**unit
                    require(y>0 and mid*scale<=y.mid()<(mid+1)*scale)
                    require((rad-1)*scale<y.rad()<=rad*scale)
            require(xnext==256)
        require(bnext==1024)
    require(cells==end)
    return j,i,cells,bins,terms,len(rows)


def tasks(replay):
    grid = iter((j,i) for j in range(-7,2) for i in range(16,32) if (i+1)*F(2)**j*100>=16)
    with gzip.open(here/'boxes.csv.gz','rt',encoding='ascii') as stream:
        reader = csv.reader(stream)
        require(next(reader)=='j i cell n m e0 e1 e2 e3 e4 b0 b1 x0 x1 unit mid rad'.split())
        for pair,group in groupby((tuple(map(int,row)) for row in reader),key=lambda l:l[:2]):
            require(pair==next(grid,None))
            yield pair,list(group),replay
    require(next(grid,None) is None)


if __name__=='__main__':
    replay = '--replay' in sys.argv
    with ProcessPoolExecutor(max_workers=4 if replay else 1) as pool:
        result = list(pool.map(check_strip,tasks(replay)))
    expected = [tuple(map(int,line.split()[1:6])) for line in
                (here.parent/'verification.txt').read_text().splitlines() if line.startswith('passed ')]
    require([row[:5] for row in result]==expected and len(result)==140)
    print('PASS', 'recomputed enclosures' if replay else 'coverage and recorded signs',
          len(result), *map(sum, list(zip(*result))[2:]))
