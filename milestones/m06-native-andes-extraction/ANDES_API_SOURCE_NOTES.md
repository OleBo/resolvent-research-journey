# ANDES API source notes used by the exporter

Source revision inspected: `9341e6270cec68ebf118e67e612d28c85bc000b8` in the public `CURENT/andes` repository. These notes record why the exporter uses specific interfaces; they are not a replacement for running the case under the matching installed ANDES version.

1. **DAE blocks and mass matrix** — `docs/source/modeling/concepts/dae-formulation.md` documents `ss.dae.fx`, `fy`, `gx`, `gy` and `ss.dae.Tf`. The mass matrix is diagonal and comes from each state variable's time constant.
2. **Initialization sequence** — ANDES examples and `andes/routines/tds.py` use `PFlow.run()` followed by `TDS.init()`.
3. **Initialization residual test** — `TDS.init()` invokes `test_init()` by default. `test_init()` computes `system.j_update(models=system.exist.pflow_tds)`, then checks the DAE residual against `TDS.config.tol`. The exporter explicitly enables this test, requires `TDS.test_ok is True`, and then refreshes Jacobians with the same `pflow_tds` model set. This set includes static network/load equations that are not necessarily in the narrower `tds` set.
4. **Bus residual sign** — `andes/models/bus.py` documents the power-balance convention as load minus injection. A declared additive positive active-load disturbance therefore enters the corresponding `Bus.a` equation residual with `+1`.
5. **PQ model distinction** — `andes/models/static/pq.py` documents the TDS conversion among constant-power, constant-current and constant-impedance parts (`p2p`, `p2i`, `p2z`). The exported `B` is therefore defined as an additive exogenous load-disturbance port, not silently equated with the derivative with respect to the model's `PQ.p0` parameter.
6. **Power-flow return value** — `PFlow.run()` is documented in its source as returning its convergence status, which the exporter checks together with `PFlow.converged`.

Links:

- <https://github.com/CURENT/andes/blob/9341e6270cec68ebf118e67e612d28c85bc000b8/docs/source/modeling/concepts/dae-formulation.md>
- <https://github.com/CURENT/andes/blob/9341e6270cec68ebf118e67e612d28c85bc000b8/andes/routines/tds.py>
- <https://github.com/CURENT/andes/blob/9341e6270cec68ebf118e67e612d28c85bc000b8/andes/models/bus.py>
- <https://github.com/CURENT/andes/blob/9341e6270cec68ebf118e67e612d28c85bc000b8/andes/models/static/pq.py>
- <https://github.com/CURENT/andes/blob/9341e6270cec68ebf118e67e612d28c85bc000b8/andes/routines/pflow.py>
