import sys,time,json,mpmath as mp
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from comparison_methods import make_oscillatory_chain
from certified_gain_band import certify_maximum_gain_on_band
mp.iv.dps=90
rows=[]
out_path = ROOT/'results'/'band_budget_rerun.json'
for N in [4,8,16]:
 k=0.5**(1.0/(N-1)); kn,kd=k.as_integer_ratio(); ki=mp.iv.mpf(kn)/kd
 biv=1-ki*mp.iv.cos(mp.iv.pi/(N+1)); beta=str(mp.iv.nstr(biv.a,85)).strip('[]').split(',')[0]
 A,E,B,C,D=make_oscillatory_chain(N,damping=1.,coupling=k,omega0=1.2,io_scale=1.)
 t=time.perf_counter(); cert=certify_maximum_gain_on_band(A,E,B,C,D,-4.,4.,abs_tol=0.,rel_tol=1e-3,initial_cells=8,max_cells=650,max_depth=30,block_size=2,precision_digits=45,global_beta_lower=beta,use_goal_curvature=True)
 elapsed=time.perf_counter()-t
 row={'N':N,'n':2*N,'elapsed_s':elapsed,'certified':cert.certified,'target_met':cert.target_met,'cells':len(cert.cells),'evaluations':cert.evaluations,'subdivisions':cert.subdivisions,'lower':cert.gain_lower,'upper':cert.gain_upper,'gap':cert.absolute_gap,'target_gap':cert.target_gap,'relative_width_to_exact':(float(cert.gain_upper)-float(cert.gain_lower))/.5}
 rows.append(row); print(json.dumps(row),flush=True)
 out_path.write_text(json.dumps(rows,indent=2))
