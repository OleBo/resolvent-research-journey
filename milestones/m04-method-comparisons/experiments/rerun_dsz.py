import sys,time,statistics,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from comparison_methods import make_oscillatory_chain, exact_chain_hinf
from dsz_adaptive_rk import adaptive_dsz_trksm
rows=[]
out_path = ROOT/'results'/'dsz_rerun_again.json'
for N,maxb,reps in [(4,8,3),(8,16,3),(16,22,3),(32,32,3),(64,44,1),(128,66,1)]:
    k=0.5**(1.0/(N-1)); A,E,B,C,D=make_oscillatory_chain(N,damping=1.0,coupling=k,omega0=1.2,io_scale=1.0)
    tvals=[]; last=None
    for _ in range(reps):
        r=adaptive_dsz_trksm(A,B,C,D,(-4.,4.),0.5,max_basis=maxb,gain_rtol=0.0,grid_size=401)
        tvals.append(r['elapsed_seconds']); last=r
    row={'N':N,'n':2*N,'max_basis':maxb,'repeats':reps,'median_seconds':statistics.median(tvals),'times':tvals,'basis':last['basis_dimension'],'gain':last['reduced_hinf'],'relative_error':abs(last['reduced_hinf']-0.5)/0.5,'factorizations':last['factorizations'],'shift_solves':last['shifted_rhs_solves']}
    rows.append(row); print(json.dumps(row),flush=True)
    out_path.write_text(json.dumps(rows,indent=2))
