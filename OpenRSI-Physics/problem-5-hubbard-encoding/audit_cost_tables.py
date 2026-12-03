"""Independent verifier for the two fixed total-cost witnesses (numpy only)."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

EXPECTED = {8: "e436335cfd626bb04ee98d5548655ac28bfc1cfd2ef2783bfa632a8fd200dda8",
            16: "71f3c687b94b02fa35ade210f771ad057ec6ffd341b64dc296275d86c30f4a93"}


def verify(path, side):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == EXPECTED[side]
    n = 2*side**2
    rows = [line.strip().lstrip(b"+-") for line in data.splitlines() if line.strip() and not line.startswith(b"#")]
    assert len(rows)==2*n and all(len(row)==n and set(row)<=set(b"IXYZ") for row in rows)
    lookup=np.full(256,255,dtype=np.uint8)
    for i,letter in enumerate(b"IXZY"):
        lookup[letter]=i
    table=lookup[np.frombuffer(b"".join(rows),dtype=np.uint8)].reshape(2*n,n)
    counts=[]
    for column in table.T:
        masks=[int.from_bytes(np.packbits(column == a, bitorder="little").tobytes(),"little") for a in (1,2,3)]
        counts.append([0,masks[1]|masks[2],masks[0]|masks[2],masks[0]|masks[1]])
    universe=(1<<(2*n))-1
    for i,row in enumerate(table):
        gram_row=0
        for q in np.flatnonzero(row):
            gram_row ^= counts[q][row[q]]
        assert gram_row == (universe^(1<<i))
    mat=np.concatenate((table & 1,table >> 1),axis=1).astype(bool)
    rank=0
    for column in range(mat.shape[1]):
        nonzero=np.flatnonzero(mat[rank:,column])
        if nonzero.size:
            j=rank+nonzero[0]
            mat[[rank,j]]=mat[[j,rank]]
            lower=np.flatnonzero(mat[rank+1:,column])+rank+1
            mat[lower] ^= mat[rank]
            rank+=1
    assert rank == 2*n
    gamma=table.reshape(side,side,2,2,n)
    density=gamma[:,:,:,0,:]^gamma[:,:,:,1,:]
    termgroups={"onsite_bilinear":density, "onsite_quartic":density[:,:,0,:]^density[:,:,1,:],
                "hopping_horizontal": gamma[:,:-1,:,:,:]^gamma[:,1:,:,::-1,:],
                "hopping_vertical": gamma[:-1,:,:,:,:]^gamma[1:,:,:,::-1,:]}
    classes={}; unique=set(); all_weights=Counter()
    for name,block in termgroups.items():
        strings=block.reshape(-1,n)
        weights=Counter(int(x) for x in np.count_nonzero(strings,axis=1))
        for array in strings:
            unique.add(array.tobytes())
        all_weights.update(weights)
        classes[name]={"terms":len(strings),"cost":sum(i*c for i,c in weights.items()),"weight_one":weights[1]}
    assert all_weights[0]==0 and len(unique)==all_weights.total()==11*side**2-8*side
    return dict(sha256=EXPECTED[side],bytes=len(data),qubits=n,majoranas=len(rows),
                checked_pairs=n*(2*n-1),rank=rank,distinct_terms=len(unique),term_classes=classes,
                weight_histogram=dict(sorted(all_weights.items())), weight_one=all_weights[1],
                total_weight=sum(k*v for k,v in all_weights.items()))


if __name__=="__main__":
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("publication-candidate")/"materials/submission"
    print(json.dumps({side:verify(folder/f"majoranas_L{side}.txt",side) for side in EXPECTED},indent=2))
