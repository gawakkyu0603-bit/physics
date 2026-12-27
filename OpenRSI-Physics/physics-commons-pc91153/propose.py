"""Optional proposal generator. None of its numerical assumptions are needed by check.py."""
from pathlib import Path
import numpy as np
from scipy.linalg import solve

def propose(n):
    j = np.arange(1, n)
    a = (-1.)**(j+1)
    t = j*np.pi - 5/(np.pi*j)
    c = 4.39
    for _ in range(8):
        z = j[:, None]*t/n
        V = np.sin(z)
        lengths = np.diff(np.r_[0,t,np.pi*n])
        levels = np.cumsum(np.r_[0., lengths*(-1.)**(np.arange(n)+1)])
        slope = -(((levels[1:]+levels[:-1])*lengths).sum())/(2*np.pi*n)
        F = np.cos(z)@a - .5*(1+(-1.)**(j+n)) - np.pi/4*(j/n)**3*c
        F *= -n/j
        H = np.r_[F, (slope-c/(6*n*n))/2]
        M = np.zeros((n,n))
        M[:-1,:-1] = V*a
        M[:-1,-1] = np.pi/4*(j/n)**2
        M[-1,:-1] = (1-t/(np.pi*n))*a
        M[-1,-1] = -1/(12*n*n)
        delta = solve(M,H)
        t -= delta[:-1]
        c -= delta[-1]
    w = solve(np.sin(t[:,None]*j/n), 1-t/(np.pi*n))
    return [f'{c:.17g}']+[f'{x:.17g} {y:.17g}' for x,y in zip(t,w)]

if __name__ == '__main__':
    lines = propose(1024)
    Path(__file__).with_name('candidate.txt').write_bytes(('\n'.join(lines)+'\n').encode('ascii'))
