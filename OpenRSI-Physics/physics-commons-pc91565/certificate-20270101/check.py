import sys, csv, io
from pathlib import Path
d=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(d.resolve()))
import check_spheres as t, crosscheck as c
v=[(b,n,i) for n in range(1,45) for i,b in enumerate(t.bernstein(t.schur(n)))]
assert v==c.data and min(v)==(c.F(1177,30720),1,6)
with io.StringIO(newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['n','j','numerator','denominator'])
 for a,n,i in v:w.writerow([n,i,a.numerator,a.denominator])
 assert f.getvalue().encode() == (d/'certificate-20270101/bernstein.csv').read_bytes()
print('exact match',len(v))
