import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parent
D=json.load(open(ROOT/'results/benchmark_results.json'))['results']
figdir=ROOT/'results'/'figures'; figdir.mkdir(parents=True,exist_ok=True)

# Runtime comparison. Band curves use different tolerances and are explicitly labeled.
fig,ax=plt.subplots(figsize=(8.8,5.2))
for key,label,marker in [
    ('rational_krylov','Adaptive tangential rational Krylov (fixed post-hoc order)','o'),
    ('smv_style_threshold','SMV-style sparse threshold scan (floating point)','s'),
    ('dense_hamiltonian','Dense Hamiltonian threshold diagnostic','^'),
    ('verified_band_coarse','Verified interval enclosure (10% target)','D'),
]:
    rows=D[key]
    xs=[r['n'] for r in rows if r.get('seconds') is not None]
    ys=[r['seconds'] for r in rows if r.get('seconds') is not None]
    if xs: ax.plot(xs,ys,marker=marker,label=label)
# Strict band results are a separate accuracy level.
rows=D['verified_band_strict']; xs=[r['n'] for r in rows if r.get('seconds') is not None]; ys=[r['seconds'] for r in rows if r.get('seconds') is not None]
ax.plot(xs,ys,marker='x',linestyle='--',label='Verified interval enclosure (0.1% target)')
ax.set_xscale('log',base=2); ax.set_yscale('log'); ax.set_xlabel('State dimension n'); ax.set_ylabel('Wall time (seconds)')
ax.set_title('Runtime on the sparse oscillatory chain benchmark')
ax.grid(True,which='both',alpha=.25); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(figdir/'runtime_comparison.png',dpi=180); plt.close(fig)

# Accuracy or enclosure width.
fig,ax=plt.subplots(figsize=(8.8,5.2))
for key,label,marker,ykey in [
    ('rational_krylov','Rational Krylov: relative peak-gain error','o','relative_gain_error'),
    ('smv_style_threshold','SMV-style: bracket width / exact norm','s','relative_bracket_width_to_exact'),
    ('dense_hamiltonian','Dense Hamiltonian: bracket width / exact norm','^','relative_bracket_width_to_exact'),
    ('verified_band_coarse','Verified enclosure: width / exact norm (10% target)','D','relative_enclosure_width_to_exact'),
    ('verified_band_strict','Verified enclosure: width / exact norm (0.1% target)','x','relative_enclosure_width_to_exact'),
]:
    rows=D[key]
    if key=='smv_style_threshold': rows=[r for r in rows if r.get('resolved', True)]
    xs=[r['n'] for r in rows if r.get(ykey) is not None]; ys=[r[ykey] for r in rows if r.get(ykey) is not None]
    if xs: ax.plot(xs,ys,marker=marker,label=label)
ax.set_xscale('log',base=2); ax.set_yscale('log'); ax.set_xlabel('State dimension n'); ax.set_ylabel('Relative error or enclosure width')
ax.set_title('Accuracy measures are not equivalent certificates')
ax.grid(True,which='both',alpha=.25); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(figdir/'accuracy_comparison.png',dpi=180); plt.close(fig)

# Exact response and lower/upper cell bands for benchmark N=16 block (n=32).
N=16; k=.5**(1/(N-1)); w=np.linspace(-4,4,1201)
g=k**(N-1)/(1+(np.abs(w)-1.2)**2)**(N/2)
fig,ax=plt.subplots(figsize=(8.8,4.7)); ax.plot(w,g,label='Exact gain'); ax.axhline(.5,linestyle=':',label='Exact global H∞ = 0.5')
ax.set_xlabel('Frequency ω'); ax.set_ylabel('σmax(H(iω))'); ax.set_title('Analytic reference response for n=32'); ax.grid(True,alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(figdir/'exact_reference_response.png',dpi=180); plt.close(fig)
