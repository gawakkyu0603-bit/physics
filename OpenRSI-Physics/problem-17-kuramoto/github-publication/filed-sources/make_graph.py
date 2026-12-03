"""Create the uniform 16-phase lower witness. Each cell is a clique of size 239."""
from pathlib import Path
from math import pi


def write(directory,k=239,thinned=232):
    directory.mkdir(exist_ok=True,parents=True); m=16
    with (directory/'graph.txt').open('w',encoding='ascii',newline='\n') as f:
        f.write(f'n {m*k}\nnonedges\n')
        for i in range(m):
            for j in range(i+1,m):
                diff=j-i; distance=min(diff,m-diff)
                if distance<=4:continue
                for a in range(k):
                    for b in range(k):
                        forward=(b-a if diff==5 else a-b)%k
                        if distance==5 and forward<thinned:continue
                        f.write(f'{i*k+a} {j*k+b}\n')
    (directory/'theta.txt').write_text(''.join(f'{2*pi*i/m:.17g}\n'*k for i in range(m)),encoding='ascii')


if __name__=='__main__':
    write(Path(__file__).resolve().parent/'submission')
