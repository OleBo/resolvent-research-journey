# Provenance and evidence classes

This research repository was assembled from the following user-provided archives and earlier generated research artefacts:

- `resolvent_research_archive_v0.4.0(1).zip`
- `resolvent_gain_enclosure.zip`
- `resolvent_reproducibility_handoff_2026-12-11.zip`
- `hybrid_rk_verifier_ieee39_2026-12-11.zip`
- `andes_native_ieee39_2026-12-11.zip`
- the earlier referee-reviewed LaTeX chapter and research reports.

The original archives are not all copied wholesale into this repository. Their relevant source modules, tests, experiment scripts, result records and research reports are retained within the milestone directories and `reports/original/`.

## Result labels

- **Fresh rerun:** script was executed during the repository assembly and produced the corresponding `rerun_*` or current result file.
- **Recorded:** raw output was supplied by an earlier experiment and has been retained without pretending it was newly run.
- **Reproduced analysis:** a post-processing script re-read a recorded result, checked documented invariants and regenerated tables/figures. This is not a rerun of the original expensive numerical calculation.
- **Synthetic smoke:** a controlled standard or index-1 descriptor fixture used to test software integration. It is not a physical power-system result.
- **Unresolved:** the verifier failed to establish all conditions or the experiment did not complete within the recorded budget. This is a result, not a missing value to be filled by interpolation.

## Important lineage distinctions

- M05 is a reduced classical swing-equation/lossless network benchmark based on the IEEE39 topology, not a complete native ANDES dynamic model.
- M06 implements a native ANDES extraction path but was not run against ANDES in the original environment. The included smoke tests use synthetic DAE fixtures.
- The SMV-style code in M04 is an experimental floating-point comparator, not a faithful reproduction of the published validated global certifier. Official HINORM/LINORM software was not executed.
- The rational-Krylov peak-finding experiments are approximations. They do not prove a continuous-frequency bound.
