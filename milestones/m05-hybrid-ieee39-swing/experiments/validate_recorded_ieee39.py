#!/usr/bin/env python3
"""Validate and replot the recorded 11-Dec IEEE39 reduced-swing experiment.

This is archival post-processing, not a re-execution of the expensive full
experiment. Raw JSON and sampled curve are retained in results/recorded/.
"""
from pathlib import Path
import csv, json
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
REC=ROOT/'results'/'recorded'; OUT=ROOT/'results'/'reproduced_analysis'; OUT.mkdir(parents=True,exist_ok=True)
data=json.loads((REC/'ieee39_local_band_hybrid.json').read_text())
H=data['hybrid_predict_then_verify']; U=data['uniform_full_order_control']
def flat(name, sec):
    v=sec['verifier']
    return {'method':name,'runtime_seconds':sec.get('runtime_seconds'),'cells':v.get('cells', len(v.get('cell_details', []))),
      'evaluations':v.get('evaluations'),'subdivisions':v.get('subdivisions'),'gain_lower':v.get('gain_lower'),
      'gain_upper':v.get('gain_upper'),'certified':v.get('certified'),'target_met':v.get('target_met'),
      'coverage_ok':v.get('coverage_ok')}
rows=[flat('hybrid_predictor_plus_full_order_verifier',H),flat('uniform_full_order_verifier',U)]
with (OUT/'local_band_comparison.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
assert all(r['certified'] and r['target_met'] and r['coverage_ok'] for r in rows)
assert H['certificate_rule'].startswith('Only the full-order verifier')
wide=json.loads((REC/'ieee39_full_band_unresolved.json').read_text())
curve=np.genfromtxt(REC/'ieee39_full_order_sampled_curve.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
fig,ax=plt.subplots(figsize=(8.5,4.8))
ax.plot(curve['omega_rad_s'],curve['sampled_sigma_max_gain'],label='Full-order sampled sweep (diagnostic)')
for name,sec,style in [('Hybrid+verifier',H,'--'),('Uniform verifier',U,':')]:
    v=sec['verifier']; ax.hlines([float(v['gain_lower']),float(v['gain_upper'])],7.4,7.9,linestyles=style,label=f'{name} enclosure endpoints')
ax.axvspan(7.4,7.9,alpha=.08,label='Certified local band')
ax.set_xlabel('Frequency ω [rad/s]');ax.set_ylabel('σmax(H(iω))')
ax.set_title('IEEE39-based reduced swing DAE: diagnostic sweep and local enclosures')
ax.grid(alpha=.25);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/'ieee39_local_band.png',dpi=180);plt.close(fig)
summary={'source':'Recorded experiment from 11 December 2026; this script validates and post-processes stored outputs only.',
 'hybrid_certified':rows[0]['certified'],'uniform_certified':rows[1]['certified'],'hybrid_cells':rows[0]['cells'],
 'uniform_cells':rows[1]['cells'],'hybrid_evaluations':rows[0]['evaluations'],'uniform_evaluations':rows[1]['evaluations'],
 'full_band_status':'unresolved; no global H-infinity claim','full_band_recorded_certified':bool(wide.get('certified',False)),
 'claim_limit':'The sampled full-order curve is diagnostic only; local bounds are the only certificates in this benchmark.'}
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
