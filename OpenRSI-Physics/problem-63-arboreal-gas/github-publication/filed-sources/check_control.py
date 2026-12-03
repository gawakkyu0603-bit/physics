"""Compare the supplied Linux-checker stdout with independent forest enumeration."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from check_wheels import exact_forests


def main():
    base=Path(__file__).resolve().parent
    graph=base/"submission"/"graph.json"
    data=json.loads(graph.read_bytes())
    record=json.loads((base/"check_output.txt").read_text(encoding="utf8").strip().splitlines()[-1])
    values=[Fraction(p,q) for _,_,p,q in data["edges"]]
    assert data["n"]==4
    assert [(u,v) for u,v,_,_ in data["edges"]]==[edge for k in range(3) for edge in [(3,k),(k,(k+1)%3)]]
    i,j=data["designated"]
    z,singles,pairs=exact_forests(values[::2],values[1::2])
    z1,z2,z12=singles[i],singles[j],pairs[i,j]
    gap=z12*z-z1*z2
    scaled=record["scaled_sums"]; scale=int(scaled["Q"])
    official={key:int(val) for key,val in scaled.items()}
    for key,exact in zip(["Z","Z_e","Z_f","Z_ef"],[z,z1,z2,z12]):
        assert Fraction(official[key],scale)==exact,(key,official,exact)
    assert gap<0 and int(record["scaled_gap"])==gap*scale**2
    assert record["valid"] and record["score"]==0 and record["milestone"]=="L0"
    print("sha256",sha256(graph.read_bytes()).hexdigest(),"D",gap,"covariance",gap/z**2)


if __name__=="__main__":main()
