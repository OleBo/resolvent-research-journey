# Selected references

This list collects the principal external method and software references cited in the research reports. The full source notes remain in the individual milestones and original reports.

## Global H-infinity / L-infinity methods

- P. Schwerdtner, E. Mengi and M. Voigt, “Certifying Global Optimality for the \(L_\infty\)-Norm Computation of Large-Scale Descriptor Systems,” *IFAC-PapersOnLine*, 53(2), 4279–4284, 2020. [DOI: 10.1016/j.ifacol.2020.12.2482](https://doi.org/10.1016/j.ifacol.2020.12.2482).
- M. Voigt, “MATLAB Codes for Computing the \(H_\infty\)-/\(L_\infty\)-Norm for Large-Scale Descriptor Systems,” HINORM/LINORM software page. [Software page](https://cscproxy.mpi-magdeburg.mpg.de/mpcsc/software/infnorm.php?lang=en). The packages were not executed in the recorded benchmark comparison.

## Rational Krylov and model reduction

- V. Druskin and V. Simoncini, “Adaptive Rational Krylov Subspaces for Large-Scale Dynamical Systems,” *Systems & Control Letters*, 60(8), 546–560, 2011. [DOI: 10.1016/j.sysconle.2011.04.013](https://doi.org/10.1016/j.sysconle.2011.04.013).
- V. Druskin, V. Simoncini and M. Zaslavsky, “Adaptive Tangential Interpolation in Rational Krylov Subspaces for MIMO Model Reduction,” *SIAM Journal on Matrix Analysis and Applications*, 35(2), 476–498, 2014. [DOI: 10.1137/120898784](https://doi.org/10.1137/120898784).
- N. Aliyev, E. Mengi, P. Schwerdtner and M. Voigt, “LINORM_SUBSP v1.3: \(L_\infty\)-norm computation for high-dimensional problems via rational approximation,” Zenodo software record, 2024. [Zenodo record](https://zenodo.org/records/11506531).

## Power-system DAE model and software

- CURENT/ANDES, IEEE 39-bus RAW case. [Case file](https://github.com/CURENT/andes/blob/master/andes/cases/ieee39/ieee39.raw).
- CURENT/ANDES, DAE formulation, Jacobian blocks and mass matrix documentation. [DAE formulation](https://docs.andes.app/en/latest/modeling/concepts/dae-formulation.html).
- CURENT/ANDES, system architecture and DAE storage. [System architecture](https://docs.andes.app/en/stable/modeling/concepts/system-architecture.html).
- L. Zhang, C. Wen, X. Xue, Y. Gao and Y. Zhao, “Headroom-Constrained Adaptive Power Oscillation Damping for Grid-Forming Battery Energy Storage Systems Under Modal-Estimation Uncertainty,” *Energies*, 19(20), 4871, 2026. [DOI: 10.3390/en19204871](https://doi.org/10.3390/en19204871). This is listed as the source for selected inertia and nominal damping reference values in the reduced swing benchmark; it is not the source of the complete benchmark model.

## Source boundaries

The M04 SMV-style code is an experimental translation for comparison, not a faithful implementation of the published verified eigenvalue-exclusion algorithm. Official HINORM/LINORM was not executed. The M05 reduced IEEE39 swing model uses explicit simplifications documented in `milestones/m05-hybrid-ieee39-swing/references/SOURCES.md`; it is not a native ANDES dynamic model.
