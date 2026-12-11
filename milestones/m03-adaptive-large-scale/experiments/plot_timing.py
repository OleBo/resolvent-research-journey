#!/usr/bin/env python3
"""Plot the fresh five-repeat 5,000-state timing record."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
d=json.loads((ROOT/'results'/'n5000'/'timing_matched_workload.json').read_text())
labels=['Direct FP64\n22-frequency union','Adaptive FP64\ntrain + validation','Adaptive mixed precision\ntrain + validation']
vals=[d['median_seconds']['direct_fp64_union'],d['median_seconds']['adaptive_fp64_train_plus_validation'],d['median_seconds']['adaptive_auto_precision_train_plus_validation']]
fig,ax=plt.subplots(figsize=(8,4.6));bars=ax.bar(range(3),vals)
ax.set_xticks(range(3),labels);ax.set_ylabel('Median wall time [s]')
ax.set_title('5,000-state matched-output-workload experiment (five repetitions)')
ax.grid(axis='y',alpha=.25)
for b,v in zip(bars,vals):ax.text(b.get_x()+b.get_width()/2,b.get_height(),f'{v:.3f}s',ha='center',va='bottom')
fig.tight_layout();out=ROOT/'results'/'figures'/'timing_matched_workload_rerun.png';out.parent.mkdir(parents=True,exist_ok=True);fig.savefig(out,dpi=180);plt.close(fig)
print(out)
