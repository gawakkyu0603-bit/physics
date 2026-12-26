import numpy as np
from mod2_holonomy_d9_bs_2pi import solve_thermal_gap,solve_holonomy_dirac_2pi
for q in (1.2,1.6,2.0):
 s=np.sqrt(np.sqrt(3)/2)*np.exp(-3*q*q/8)
 print(q,s,s**6)
m,u=solve_thermal_gap(8,1.,1.5)
for n in (8192,16384,32768):
 for w in (0.10,0.15,0.3):
  d=solve_holonomy_dirac_2pi(2*u,1.5,holonomy_kind="confined",P1=0.0,D=8,lam=1.,n_grid=n,w_max=40.,gamma_B_ratio=w,exploit_ph_sym=True)
  W=d["w"];s=d["S_intra"]; assert d["delta_conv"]<1e-10
  print(n,w,d["delta_conv"],d["dw"]*s.sum()**2/(s*s).sum(),d['dw']*s[abs(W)<0.5*u].sum()/(2*np.pi),flush=True)
