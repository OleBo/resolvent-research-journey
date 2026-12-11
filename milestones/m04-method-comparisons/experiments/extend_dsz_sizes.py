import sys,time,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from comparison_methods import make_oscillatory_chain
from dsz_adaptive_rk import adaptive_dsz_trksm
rows=[]
out_path = ROOT/'results'/'dsz_extended_rerun.json'
for N,maxb in [(256,100),(512,140)]:
 k=0.5**(1.0/(N-1)); A,E,B,C,D=make_oscillatory_chain(N,damping=1.,coupling=k,omega0=1.2,io_scale=1.)
 t=time.perf_counter(); r=adaptive_dsz_trksm(A,B,C,D,(-4.,4.),0.5,max_basis=maxb,gain_rtol=0.,grid_size=201,samples_per_edge=12)
 elapsed=time.perf_counter()-t
 row={'N':N,'n':2*N,'max_basis':maxb,'basis':r['basis_dimension'],'elapsed_s':elapsed,'gain':r['reduced_hinf'],'relative_error':abs(r['reduced_hinf']-.5)/.5,'factorizations':r['factorizations'],'shift_solves':r['shifted_rhs_solves']}
 rows.append(row); print(json.dumps(row),flush=True)
 out_path.write_text(json.dumps(rows,indent=2))
