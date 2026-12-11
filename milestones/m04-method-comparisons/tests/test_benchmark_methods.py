import sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from comparison_methods import (
    make_oscillatory_chain, exact_chain_gain, exact_chain_hinf,
    hamiltonian_hinf_bisection,
)
from dsz_adaptive_rk import adaptive_dsz_trksm
from global_hinf_certifier import smv_style_hinf_bisection
from verified_resolvent_bounds import certify_all_real_frequencies_from_hermitian_part
from certified_gain_band import certify_maximum_gain_on_band


def test_exact_chain_hinf_and_sampled_transfer():
    N=4; k=0.5**(1/(N-1))
    A,E,B,C,D=make_oscillatory_chain(N,1.0,k,1.2,1.0)
    assert abs(exact_chain_hinf(N,1.0,k,1.0)-0.5)<1e-14
    # The analytic transfer singular value at the peak is exactly 0.5.
    assert abs(exact_chain_gain(1.2,N,1.0,k,1.2,1.0)-0.5)<1e-14
    # Every block is sparse; no dense resolvent is formed by this construction.
    assert A.nnz==6*N-2


def test_dsz_tangential_rational_krylov_small_chain():
    N=4; k=0.5**(1/(N-1))
    A,E,B,C,D=make_oscillatory_chain(N,1.0,k,1.2,1.0)
    result=adaptive_dsz_trksm(A,B,C,D,(-4.,4.),0.5,max_basis=8,
                              gain_rtol=0.0,grid_size=151,samples_per_edge=12)
    assert result['basis_dimension']<=8
    assert abs(result['reduced_hinf']-0.5)<1e-8


def test_dense_hamiltonian_threshold_brackets_exact_norm():
    N=4; k=0.5**(1/(N-1))
    A,E,B,C,D=make_oscillatory_chain(N,1.0,k,1.2,1.0)
    result=hamiltonian_hinf_bisection(A,B,C,.4,.58,rel_tol=5e-4,
                                     imag_axis_tolerance=1e-7,max_iter=30)
    assert result['lower']<=0.5<=result['upper']


def test_smv_style_scan_returns_numerical_bracket_not_certificate():
    N=4; k=0.5**(1/(N-1))
    A,E,B,C,D=make_oscillatory_chain(N,1.0,k,1.2,1.0)
    result=smv_style_hinf_bisection(A,B,C,.4,.58,4.0,rel_tol=5e-4,
                                   max_iter=20,max_intervals=120,k=8,
                                   arnoldi_tol=1e-8)
    assert result['converged']
    assert result['lower']<=0.5<=result['upper']
    # The implementation deliberately does not claim interval verification.
    assert 'not a formally verified' in __import__('global_hinf_certifier').__doc__


def test_verified_continuous_band_small_chain():
    N=4; k=0.5**(1/(N-1))
    A,E,B,C,D=make_oscillatory_chain(N,1.0,k,1.2,1.0)
    hb=certify_all_real_frequencies_from_hermitian_part(A,E,precision_digits=45)
    assert hb.verified and float(hb.beta)>0
    cert=certify_maximum_gain_on_band(
        A,E,B,C,D,-4.,4.,abs_tol=0.0,rel_tol=0.1,initial_cells=8,
        max_cells=100,max_depth=20,block_size=2,precision_digits=45,
        global_beta_lower=hb.beta,use_goal_curvature=True)
    assert cert.certified
    assert cert.target_met
    assert float(cert.gain_lower)<=0.5<=float(cert.gain_upper)
