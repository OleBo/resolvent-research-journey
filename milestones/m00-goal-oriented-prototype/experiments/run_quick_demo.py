#!/usr/bin/env python3
"""Small reproducible matrix-free goal-oriented resolvent demonstration.

The full historical benchmark results are retained in results/recorded. This
quick run regenerates a deterministic frequency sweep, residual corrections,
and a diagnostic figure on a smaller sparse non-normal chain.
"""
from __future__ import annotations
import argparse, csv, json, sys
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from resolvent_sparse import SolverConfig, SparseResolventTransfer
from block_krylov import FrequencySharedBlockArnoldi

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=120)
    ap.add_argument('--channels',type=int,default=3)
    ap.add_argument('--basis',type=int,default=36)
    ap.add_argument('--seed',type=int,default=20261209)
    ap.add_argument('--output',type=Path,default=ROOT/'results'/'rerun_quick')
    args=ap.parse_args()
    n,p=args.n,args.channels
    if n<12 or p<1 or p>n: ap.error('require n>=12 and 1<=channels<=n')
    rng=np.random.default_rng(args.seed)
    # Stable upper-banded non-normal matrix with seeded weak off-band links.
    A=(-2.0*sp.eye(n,format='csr') + 0.85*sp.diags(np.ones(n-1),1,format='csr')
       + 0.15*sp.diags(np.ones(n-2),2,format='csr')).tocsr()
    A=A+sp.diags(rng.uniform(-0.02,0.02,n),0,format='csr')
    B=np.zeros((n,p)); C=np.zeros((p,n))
    for j in range(p):
        B[(j*n)//p,j]=1.0
        C[j,((p-1-j)*n)//p]=1.0
    D=np.zeros((p,p))
    cfg=SolverConfig(method='gmres',rtol=1e-11,maxiter=80,restart=24,use_jacobi=True)
    solver=SparseResolventTransfer(A,B,C,D,cfg)
    rom=FrequencySharedBlockArnoldi(A,B,C,D,max_basis_dim=min(args.basis,n))
    rows=[]
    for w in np.linspace(0.0,3.0,7):
        z=1j*float(w)
        triplet=solver.leading_singular_triplet(z,svd_tol=1e-9,svd_maxiter=200,rng_seed=args.seed)
        Hdirect=C@np.linalg.solve(z*np.eye(n)-A.toarray(),B)+D
        exact_gain=float(np.linalg.svd(Hdirect,compute_uv=False)[0])
        projected=rom.evaluate(z)
        Hhat,Xhat,F=solver.transfer_matrix_by_block_solves(z)
        correction,indicator,_=solver.goal_oriented_transfer_correction(z,Xhat,F)
        rows.append({
          'omega':float(w),'direct_dense_gain_diagnostic':exact_gain,
          'matrix_free_gain':triplet.sigma,'rom_gain':projected.sigma,
          'rom_relative_gain_difference':abs(projected.sigma-exact_gain)/max(exact_gain,1e-300),
          'left_singular_residual':triplet.relative_left_residual,
          'right_singular_residual':triplet.relative_right_residual,
          'transfer_residual_fro':float(np.linalg.norm(F,'fro')),
          'goal_oriented_correction_norm':float(indicator),
          'gain_difference_bounded_by_correction_diagnostic':bool(abs(exact_gain-triplet.sigma)<=indicator+1e-7),
        })
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'frequency_sweep.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    summary={'model':{'n':n,'channels':p,'nnz_A':int(A.nnz),'seed':args.seed},
      'frequencies':len(rows),'basis_dimension':rom.basis_dimension,
      'max_matrix_free_left_residual':max(r['left_singular_residual'] for r in rows),
      'max_matrix_free_right_residual':max(r['right_singular_residual'] for r in rows),
      'max_rom_relative_gain_difference':max(r['rom_relative_gain_difference'] for r in rows),
      'max_goal_oriented_correction_indicator':max(r['goal_oriented_correction_norm'] for r in rows),
      'interpretation':'All residuals and corrections in this quick experiment are floating-point diagnostics. No verified inverse norm or interval arithmetic is used; none of these quantities is a certificate.'}
    (args.output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    fig,ax=plt.subplots(figsize=(8,4.6))
    ax.plot([r['omega'] for r in rows],[r['direct_dense_gain_diagnostic'] for r in rows],marker='o',label='Direct dense diagnostic')
    ax.plot([r['omega'] for r in rows],[r['matrix_free_gain'] for r in rows],marker='s',linestyle='--',label='Matrix-free estimate')
    ax.plot([r['omega'] for r in rows],[r['rom_gain'] for r in rows],marker='^',linestyle=':',label='Projected model')
    ax.set_xlabel('Frequency ω');ax.set_ylabel('σmax(H(iω))');ax.set_title('Goal-oriented matrix-free resolvent prototype')
    ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(args.output/'frequency_gain.png',dpi=180);plt.close(fig)
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
