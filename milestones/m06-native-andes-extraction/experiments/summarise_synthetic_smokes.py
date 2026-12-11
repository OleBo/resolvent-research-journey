#!/usr/bin/env python3
"""Summarise native-harness synthetic fixtures (not a native grid case)."""
from pathlib import Path
import csv,json
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
records=[]
for name in ['synthetic_engine_smoke.json','synthetic_index1_engine_smoke.json']:
    d=json.loads((ROOT/'results'/name).read_text());h=d['hybrid']['verifier'];u=d['uniform']
    records.append({'fixture':name,'hybrid_valid':h['certified'],'hybrid_target_met':h['target_met'],
      'uniform_valid':u['certified'],'uniform_target_met':u['target_met'],'hybrid_cells':len(h['cells']),
      'uniform_cells':len(u['cells']),'hybrid_lower':h['gain_lower'],'hybrid_upper':h['gain_upper']})
for name in ['synthetic_smoke','synthetic_index1_smoke']:
    d=json.loads((ROOT/'results'/'rerun_2026-12-11'/f'{name}_hybrid.json').read_text())
    h=d['hybrid']['verifier'];u=d['uniform']
    records.append({'fixture':name+'_fresh_rerun','hybrid_valid':d['hybrid_certificate_status']['enclosure_valid'],
      'hybrid_target_met':d['hybrid_certificate_status']['target_met'],'uniform_valid':d['uniform_certificate_status']['enclosure_valid'],
      'uniform_target_met':d['uniform_certificate_status']['target_met'],'hybrid_cells':len(h['cells']),
      'uniform_cells':len(u['cells']),'hybrid_lower':h['gain_lower'],'hybrid_upper':h['gain_upper']})
out=ROOT/'results'/'reproduced_analysis';out.mkdir(parents=True,exist_ok=True)
with (out/'synthetic_smoke_summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
fig,ax=plt.subplots(figsize=(8,4.5)); labels=[r['fixture'].replace('synthetic_','') for r in records]
x=range(len(records));hy=[r['hybrid_cells'] for r in records];un=[r['uniform_cells'] for r in records]
ax.bar([i-.18 for i in x],hy,width=.36,label='Hybrid');ax.bar([i+.18 for i in x],un,width=.36,label='Uniform')
ax.set_xticks(list(x),labels,rotation=15,ha='right');ax.set_ylabel('Final interval cells')
ax.set_title('Synthetic integration fixtures: cell counts (not grid-case results)')
ax.grid(axis='y',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(out/'synthetic_smoke_cells.png',dpi=180);plt.close(fig)
summary={'fixtures':len(records),'all_hybrid_certified':all(r['hybrid_valid'] and r['hybrid_target_met'] for r in records),
'all_uniform_certified':all(r['uniform_valid'] and r['uniform_target_met'] for r in records),
'warning':'Synthetic standard/index-1 fixtures only. ANDES was not installed; no native IEEE39 power-system DAE matrices were exported.'}
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
