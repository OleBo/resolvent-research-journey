"""Sparse shift-and-invert threshold diagnostic for standard E=I, D=0 systems.

This is an experimental translation of the structured even-pencil strategy in
Schwerdtner--Mengi--Voigt (2020). It uses the symmetry-preserving transform
K(xi)=(M_gamma+xi*N)^(-1) N (M_gamma-xi*N)^(-1) N and sparse shift-invert
Arnoldi. It is not a formally verified implementation of that paper: all
Arnoldi eigenvalue tests and interval removals are floating-point diagnostics.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
import time
from typing import Any
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as la

@dataclass
class ThresholdRecord:
    gamma: float
    detected: bool
    resolved: bool
    intervals_processed: int
    arnoldi_calls: int
    total_eigenpairs: int
    shifted_factorizations: int
    rhs_solves: int
    elapsed_seconds: float
    intervals_left: list[tuple[float,float]]
    candidate_frequencies: list[float]
    message: str


def build_even_pencil_standard(A, B, C, gamma):
    """Return sparse N,M for s*N-M from the paper, E=I,D=0."""
    A = sp.csr_matrix(A, dtype=float)
    n = A.shape[0]
    B = np.asarray(B, dtype=float)
    C = np.asarray(C, dtype=float)
    m = B.shape[1]
    p = C.shape[0]
    Znn = sp.csr_matrix((n,n)); Znp=sp.csr_matrix((n,p)); Znm=sp.csr_matrix((n,m))
    Zpn=sp.csr_matrix((p,n)); Zpm=sp.csr_matrix((p,m)); Zmp=sp.csr_matrix((m,p))
    Zpp=sp.csr_matrix((p,p)); Zmm=sp.csr_matrix((m,m))
    I=sp.eye(n,format='csr')
    N=sp.bmat([[Znn,-I,Znp,Znm],
               [I,Znn,Znp,Znm],
               [Zpn,Zpn,Zpp,Zpm],
               [Zpn,Zpn,Zmp,Zmm]],format='csc')
    M=sp.bmat([[Znn,-A.T.tocsr(),-sp.csr_matrix(C.T),Znm],
               [-A,Znn,Znp,-sp.csr_matrix(B)],
               [-sp.csr_matrix(C),Zpn,gamma*sp.eye(p,format='csr'),Zpm],
               [Zpn,-sp.csr_matrix(B.T),Zmp,gamma*sp.eye(m,format='csr')]],format='csc')
    return N,M


def _shifted_operator(M, N, theta, *, k=6, tol=1e-9, maxiter=3000, seed=1234):
    """Compute pencil eigenvalue candidates near i*theta via symmetry-preserving K."""
    xi=1j*float(theta)
    P=(M+xi*N).tocsc()
    Q=(M-xi*N).tocsc()
    luP=spla.splu(P); luQ=spla.splu(Q)
    n=M.shape[0]
    counters={"matvecs":0,"solves":0}
    def mv(v):
        counters["matvecs"] += 1
        y=N @ v
        y=luQ.solve(y); counters["solves"] += 1
        y=N @ y
        y=luP.solve(y); counters["solves"] += 1
        return y
    K=spla.LinearOperator((n,n),matvec=mv,dtype=np.complex128)
    kk=min(k,n-2)
    vals, vecs=spla.eigs(K,k=kk,which='LM',tol=tol,maxiter=maxiter,ncv=min(n,max(2*kk+1,20)),v0=np.random.default_rng(seed).standard_normal(n)+1j*np.random.default_rng(seed+1).standard_normal(n))
    lambdas=[]
    for eta in vals:
        if abs(eta) < 1e-300:
            continue
        root=np.sqrt(xi*xi+1.0/eta)
        lambdas.extend([root,-root])
    # Eigenpair residuals in K, used as diagnostics only.
    resid=[]
    for j,eta in enumerate(vals):
        resid.append(float(la.norm(mv(vecs[:,j])-eta*vecs[:,j])))
    return np.asarray(lambdas), vals, np.asarray(resid), 2, counters["solves"]


def threshold_test_sparse_smv(A,B,C,gamma,omega_max,*,eig_tol=1e-7,transfer_tol=1e-8,k=8,max_intervals=200,arnoldi_tol=1e-9):
    """Numerically test if ||H||_Linf >= gamma using an SMV-style interval scan.

    This is not a rigorous certificate. The radius removed around a shift is
    based on floating-point Arnoldi eigenvalue approximations without verified
    eigenvalue inclusion bounds. It is a research baseline only.
    """
    t0=time.perf_counter()
    A=sp.csr_matrix(A,dtype=float); B=np.asarray(B,float); C=np.asarray(C,float)
    N,M=build_even_pencil_standard(A,B,C,gamma)
    intervals=[(0.0,float(omega_max))]
    processed=calls=neigs=factors=rhs=0
    candidates=[]
    detected=False
    resolved=True
    msg='critical intervals exhausted without an imaginary-axis eigenvalue'
    while intervals and processed<max_intervals:
        a,b=intervals.pop(0)
        if b<=a: continue
        theta=0.5*(a+b)
        # early transfer sample at center can certify the lower-threshold branch
        X=spla.spsolve((1j*theta)*sp.eye(A.shape[0],format='csc')-A.tocsc(),B)
        rhs+=B.shape[1]
        if la.svdvals(C@X)[0] > gamma*(1+transfer_tol):
            detected=True; candidates.append(theta); msg='transfer value at interval center exceeds threshold'; processed+=1; break
        try:
            lambdas, eta, resids, nf, nr=_shifted_operator(M,N,theta,k=k,tol=arnoldi_tol)
        except spla.ArpackNoConvergence as exc:
            calls += 1
            factors += 2
            resolved = False
            msg = f"ARPACK did not converge sufficiently in shift-invert Arnoldi ({len(exc.eigenvalues)} partial eigenvalues); threshold unresolved"
            break
        except (RuntimeError, ValueError, la.LinAlgError) as exc:
            calls += 1
            factors += 2
            resolved = False
            msg = f"shift-invert Arnoldi failed; threshold unresolved: {exc}"
            break
        calls+=1; neigs+=len(eta); factors+=nf; rhs+=nr
        # Convert eigenvalues of the pencil to distances from i*theta.
        distances=np.abs(lambdas-1j*theta)
        order=np.argsort(distances)
        # A purely imaginary candidate at an in-band frequency is checked
        # against the transfer function as in the published algorithm.
        found=False
        for idx in order:
            lam=lambdas[idx]
            if abs(lam.real)<=eig_tol and a-eig_tol<=lam.imag<=b+eig_tol:
                w=float(np.clip(lam.imag,a,b))
                Xw=spla.spsolve((1j*w)*sp.eye(A.shape[0],format='csc')-A.tocsc(),B)
                rhs+=B.shape[1]
                gain=float(la.svdvals(C@Xw)[0])
                candidates.append(w)
                if gain>gamma*(1+transfer_tol):
                    detected=True; found=True; msg='imaginary-axis pencil eigenvalue confirmed by transfer evaluation'; break
        processed+=1
        if found: break
        # The nearest computed eigenvalue supplies a numerical eigenvalue-free
        # disk radius. Use safety factor 0.75, but this is not a verified gap.
        r=float(np.min(distances))*0.75 if distances.size else 0.0
        half=0.5*(b-a)
        if r<=1e-10*max(1.0,abs(theta)):
            # Refine around a tiny unresolved region rather than deleting it.
            r=0.0
        if r>=half*(1-1e-12):
            continue
        if theta-r>a: intervals.append((a,theta-r))
        if theta+r<b: intervals.append((theta+r,b))
    if intervals and processed>=max_intervals:
        resolved = False
        msg='max_intervals reached; threshold decision unresolved'
    if detected:
        resolved = True
    return ThresholdRecord(float(gamma),bool(detected),bool(resolved),processed,calls,neigs,factors,rhs,
                           time.perf_counter()-t0,intervals,candidates,msg)


def smv_style_hinf_bisection(A,B,C,lower,upper,omega_max,*,rel_tol=1e-5,max_iter=24,
                             eig_tol=1e-7,transfer_tol=1e-8,k=8,max_intervals=200,
                             arnoldi_tol=1e-9):
    """Bracket the Hinf value by repeated SMV-style threshold tests.

    This is still a floating-point research implementation, not a verified
    eigenvalue-inclusion certificate. It assumes the caller has established
    that the high-frequency tail is below `lower` at `omega_max`.
    """
    t0=time.perf_counter(); lo=float(lower); hi=float(upper); history=[]
    if not (0 < lo < hi): raise ValueError('require 0 < lower < upper')
    ntests=0; converged=False; reason='maximum bisection iterations reached'
    # Validate that the initial bracket actually straddles the norm. This
    # prevents a formally narrow but incorrectly placed threshold interval.
    low_rec=threshold_test_sparse_smv(A,B,C,lo,omega_max,eig_tol=eig_tol,
                                      transfer_tol=transfer_tol,k=k,
                                      max_intervals=max_intervals,arnoldi_tol=arnoldi_tol)
    high_rec=threshold_test_sparse_smv(A,B,C,hi,omega_max,eig_tol=eig_tol,
                                       transfer_tol=transfer_tol,k=k,
                                       max_intervals=max_intervals,arnoldi_tol=arnoldi_tol)
    ntests += 2
    history.extend([asdict(low_rec),asdict(high_rec)])
    if not low_rec.resolved or not high_rec.resolved or not low_rec.detected or high_rec.detected:
        reason='initial threshold bracket was not validated; bisection not started'
        return {"lower":lo,"upper":hi,"relative_width":(hi-lo)/max(hi,1.0),
                "converged":False,"valid_initial_bracket":False,"reason":reason,
                "tests":ntests,"elapsed_seconds":time.perf_counter()-t0,"history":history}
    while ntests < max_iter:
        mid=0.5*(lo+hi)
        rec=threshold_test_sparse_smv(A,B,C,mid,omega_max,eig_tol=eig_tol,
                                      transfer_tol=transfer_tol,k=k,
                                      max_intervals=max_intervals,arnoldi_tol=arnoldi_tol)
        history.append(asdict(rec)); ntests += 1
        if not rec.resolved:
            reason=rec.message
            break
        if rec.detected: lo=mid
        else: hi=mid
        if (hi-lo) <= rel_tol*max(hi,1.0):
            converged=True; reason='threshold bisection reached requested bracket width'; break
    return {"lower":lo,"upper":hi,"relative_width":(hi-lo)/max(hi,1.0),
            "converged":converged,"valid_initial_bracket":True,"reason":reason,"tests":ntests,
            "elapsed_seconds":time.perf_counter()-t0,"history":history}
