"""Supplement to check.py. Run both scripts without -O."""
from check import D, N, M, evaluate, matrix, eye, pd
from pathlib import Path
import json

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O or -OO')
    inputs=json.loads(Path(__file__).with_name('centers.json').read_text())
    assert len(inputs)==3
    outputs=[j for j in range(N) if j>=264 or j%24>=8]
    assert len(outputs)==181
    for i,(x,w) in enumerate(inputs):
        J=evaluate(x,w)[1]
        B=matrix([[row[j] for j in outputs] for row in J[16:]])
        assert B.nrows()==M-16==96
        pd(250*B*B.transpose()-D*D*eye(96), D*D)
        print('case',i,'fixed-code derivative has full row rank')
