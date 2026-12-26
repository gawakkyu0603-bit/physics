import numpy as np
from mod2_holonomy_d9_bs_2pi import (
    solve_thermal_gap, solve_holonomy_dirac_2pi, compute_fv_matrices_k2
)

m, u = solve_thermal_gap(8, 1.0, 1.5)
for n in (4096, 8192, 16384, 32768):
    for phase,p1 in ([("confined",0.),("gww_ungap",0.05),("deconfined",1.)] if n<=8192 else [("confined",0.)]):
      for width in ((0.,0.05,0.1,0.15,0.2,0.3) if n<=8192 else (0.10,0.15,0.30)):
        d = solve_holonomy_dirac_2pi(
            2*u, 1.5, holonomy_kind=phase, P1=p1, D=8, lam=1.0,
            n_grid=n, w_max=40.0, gamma_B_ratio=width,
            conv_tol=1e-9, exploit_ph_sym=True
        )
        w, dw, s = d["w"], d["dw"], d["S_intra"]
        W = dw*np.sum(s[abs(w) < 0.5*u])/(2*np.pi)
        pm = compute_fv_matrices_k2(w,dw,s,dt=0.6,g_coup=1.0)["p_minus"]
        print(n,phase,p1,width,float(W),float(pm),d["delta_conv"],d["iters_used"],flush=True)
