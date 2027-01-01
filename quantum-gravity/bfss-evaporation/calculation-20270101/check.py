from pathlib import Path
import json
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'materials/scripts'))
import verify_haar_collapse_planar_momentum_stieltjes as h

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
x = json.loads((here / 'm16.json').read_text())
assert len(x['c']) == 16
result = h._certify_m16_k103_pure_fraction(
    x['b'], x['c'], h._compute_exact_v_reg_ak(103), h._frac_pi_bounds(45)[0])
print(result['m_deg'], result['K_ord'], result['H_ub_sci3'])
