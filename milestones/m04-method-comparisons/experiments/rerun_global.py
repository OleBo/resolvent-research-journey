import sys,time,json,statistics
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from comparison_methods import make_oscillatory_chain, exact_chain_hinf, hamiltonian_hinf_bisection
from global_hinf_certifier import smv_style_hinf_bisection
rows=[]
out_path = ROOT/'results'/'global_rerun_again.json'
for N in [4,8,16,32,64,128]:
    k=0.5**(1.0/(N-1)); A,E,B,C,D=make_oscillatory_chain(N,damping=1.,coupling=k,omega0=1.2,io_scale=1.)
    row={'N':N,'n':2*N}
    if N<=64:
        t=time.perf_counter(); h=hamiltonian_hinf_bisection(A,B,C,.4,.58,rel_tol=5e-4,max_iter=30,imag_axis_tolerance=1e-7); row['dense']={'elapsed':time.perf_counter()-t,'lower':h['lower'],'upper':h['upper'],'tests':h['tests'],'rel_width_to_exact':(h['upper']-h['lower'])/.5}
        t=time.perf_counter(); s=smv_style_hinf_bisection(A,B,C,.4,.58,4.,rel_tol=5e-4,max_iter=30,max_intervals=120,k=8,arnoldi_tol=1e-8); row['smv']={'elapsed':time.perf_counter()-t,'lower':s['lower'],'upper':s['upper'],'tests':s['tests'],'converged':s['converged'],'reason':s['reason'],'rel_width_to_exact':(s['upper']-s['lower'])/.5}
    else:
        t=time.perf_counter(); s=smv_style_hinf_bisection(A,B,C,.4,.58,4.,rel_tol=5e-4,max_iter=30,max_intervals=120,k=8,arnoldi_tol=1e-8); row['smv']={'elapsed':time.perf_counter()-t,'lower':s['lower'],'upper':s['upper'],'tests':s['tests'],'converged':s['converged'],'reason':s['reason'],'rel_width_to_exact':(s['upper']-s['lower'])/.5}
    rows.append(row); print(json.dumps(row),flush=True)
    out_path.write_text(json.dumps(rows,indent=2))
