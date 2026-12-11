import sys,time,json
from decimal import Decimal
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from comparison_methods import make_oscillatory_chain, exact_chain_hinf
from verified_resolvent_bounds import certify_all_real_frequencies_from_hermitian_part
from certified_gain_band import certify_maximum_gain_on_band
def verified_tail_upper(N, coupling, W=4.0, damping=1.0, omega0=1.2, digits=90):
    """Outward interval upper endpoint for the vanishing-moment tail bound."""
    mp.iv.dps = digits
    kn, kd = float(coupling).as_integer_ratio()
    on, od = float(omega0).as_integer_ratio()
    ki = mp.iv.mpf(kn) / kd
    oi = mp.iv.mpf(on) / od
    di = mp.iv.mpf(float(damping))
    wi = mp.iv.mpf(float(W))
    a = mp.iv.sqrt(di**2 + oi**2) + ki
    if wi.a <= a.b:
        raise ValueError("tail frequency W must exceed the certified operator norm upper bound")
    tail = a**(N-1) / (wi**N) / (1 - a/wi)
    return mp.iv.nstr(tail.b, digits)

rows=[]
out_path = ROOT/'results'/'band_rerun.json'
for N in [4,8,16,32,64]:
    k=0.5**(1.0/(N-1)); A,E,B,C,D=make_oscillatory_chain(N,damping=1.,coupling=k,omega0=1.2,io_scale=1.)
    hb=certify_all_real_frequencies_from_hermitian_part(A,E,precision_digits=60)
    t=time.perf_counter()
    try:
        max_cells=260 if N<64 else 80
        band=certify_maximum_gain_on_band(A,E,B,C,D,-4.,4.,abs_tol=0.,rel_tol=1e-1,
            initial_cells=8,max_cells=max_cells,max_depth=22,block_size=2,precision_digits=45,
            global_beta_lower=hb.beta,use_goal_curvature=True)
        elapsed=time.perf_counter()-t
        tail_upper=verified_tail_upper(N,k,W=4.0)
        rows.append({'N':N,'n':2*N,'elapsed':elapsed,'certified':band.certified,'target_met':band.target_met,'tail_upper':tail_upper,'global_certified_with_tail':bool(band.certified and Decimal(tail_upper.strip('[]').split(',')[-1]) < Decimal(band.gain_lower)),
          'lower':band.gain_lower,'upper':band.gain_upper,'cells':len(band.cells),'evals':band.evaluations,
          'subdivisions':band.subdivisions,'reason':band.reason if hasattr(band,'reason') else None,
          'relative_width_to_exact':float((float(band.gain_upper)-float(band.gain_lower))/.5)})
    except Exception as e:
        rows.append({'N':N,'n':2*N,'elapsed':time.perf_counter()-t,'error':repr(e)})
    print(json.dumps(rows[-1]),flush=True)
    out_path.write_text(json.dumps(rows,indent=2))
