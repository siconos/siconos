<!--
SPDX-FileCopyrightText: INRIA

SPDX-License-Identifier: Apache-2.0
-->

# Event-driven integrator: CvodeOSI

An `EventDriven` simulation integrates the smooth dynamics between two events with an ODE
solver that locates the next non-smooth event (impact, detachment) as a root of the
*g functions*, then handles the event (impact LCP at velocity level, new index sets) and
restarts. The ODE solver is a `OneStepIntegrator`:

| OSI | solver | status |
|---|---|---|
| `CvodeOSI` | CVODE (SUNDIALS >= 6.0, C, LLNL, BSD-3-Clause) | the event-driven integrator (`WITH_SUNDIALS=ON`, default) |
| `LsodarOSI` | DLSODAR (ODEPACK, Fortran 77) | removed in 2026-12; deprecated empty shell, the constructor throws |
| `Hem5OSI` | HEM5 (Hairer, Fortran) | removed in 2026-12 (was not fully working); deprecated empty shell |

LSODAR and HEM5 (with Hairer's `decsol`/`linsp`) were the Fortran code of the default build;
`externals/netlib/odepack` and `externals/hairer` were deleted with them. `ql0001` was
removed with the LCP_QP/LCP_NSQP solvers, and the non-free `n2qn1` (mechanisms,
`WITH_NONFREE_EXTERNALS`) is compiled from its C translation `externals/optim_misc/qnb.c`:
no Fortran is left in the build.

The other users of an ODE solver, `MatrixIntegrator` (zero-order hold, `ZeroOrderHoldOSI`),
`ControlCvodeSimulation` (formerly `ControlLsodarSimulation`, a deprecated alias) and
`LinearSMCOT2` (control), use `CvodeOSI`. Without SUNDIALS (`WITH_SUNDIALS=OFF`), there is no
event-driven integrator, zero-order hold or control simulation.

## Coupling with EventDriven

`CvodeOSI` took over the coupling of the former `LsodarOSI` with `EventDriven`
(`is_ode_integrator` in `EventDriven.cpp`):

- **State** `x`: for a Lagrangian DS, `(q, v)`; otherwise the DS state `x`, all the DS of the
  OSI stacked (`_xWork`, a `BlockVector` pointing to the DS vectors).
- **Right-hand side** `f(t, x)` (`EventDriven::computef`): set the DS states from `x`,
  compute the Jacobians of the relations, solve the LCP at acceleration level
  (`SICONOS_OSNSP_ED_SMOOTH_ACC`) on the closed contacts (index set 2) to get the contact
  forces `p[2]`, then `xdot = (v, M^{-1}(F + p[2]))` (`CvodeOSI::computeRhs`).
- **Root functions** `g(t, x)` (`EventDriven::computeg`): for a contact not in index set 2,
  the gap `y`; for a closed contact, the normal force `lambda[2]`. A root is an impact
  (gap reaching 0) or a detachment (force reaching 0).
- **Jacobian** of `f` with respect to `x` (`EventDriven::computeJacobianfx`, BDF only):
  computed by the DS (`computeJacobianRhsOver_x`), dense; only the Jacobian of one DS is
  copied (multiple DS per OSI not supported).
- After the integration, if no root was found, the acceleration and `lambda[2]` are
  recomputed at the time reached (`computeRhs(_tout)` in `EventDriven::advanceToEvent`).

## CvodeOSI scheme

- **Method**: variable-order, variable-step linear multistep method, BDF orders 1 to 5
  (default) or Adams–Moulton orders 1 to 12 (`setMethod(CvodeOSI::Method::ADAMS)`). The
  implicit equations are solved by a modified Newton method with a dense direct linear
  solver and the DS Jacobian (as LSODAR with `jt = 1`). LSODAR switched automatically
  between Adams (non-stiff) and BDF (stiff); CVODE does not, the method is chosen by the
  user. The default is BDF, the safe choice for stiff problems; Adams is cheaper on
  non-stiff mechanical systems.
- **Error control**: weighted RMS norm of the local error estimate,
  `w_i = 1 / (rtol |x_i| + atol_i)`, from the tolerances of `CvodeOSI::setTol`
  (`itol = 1`: scalar `rtol` and `atol`; `itol = 2`: one `atol` per component). LSODAR used
  a max norm; CVODE an RMS norm, slightly less strict at equal tolerances. CVODE has no
  per-component `rtol` (`itol = 3, 4` are rejected).
- **Root finding**: CVODE checks the sign of the `g` functions at the end of each internal
  step and locates a sign change by the Illinois (modified secant) method on the dense
  output (interpolating polynomial), to a time tolerance of about
  `100 * uround * max(|t|, |h|)`. Like LSODAR, a root stops `integrate()` at the time of the
  root (`ioparam = 3`); the state returned is the interpolated state at that time.
- **Restarts**: after a non-smooth event (`ioparam = 1` or `3` on input), CVODE is
  reinitialised from the current DS state (`CVodeReInit`: order 1, new initial step), as
  LSODAR with `istate = 1`. A time-discretisation event (`ioparam = 2`) does not restart
  CVODE: it continues from its history and interpolates at the output time (`CV_NORMAL`,
  CVODE may step past `tend`). A state modified outside the integrator at such an event is
  ignored, as with LSODAR. A first call after a (re)start with `tend` within a few ulps of
  `tinit` (`CV_TOO_CLOSE`, e.g. an impact at the initial time,
  `BouncingBallED-initialImpact`) does no step and leaves the state unchanged, as LSODAR
  returned at once when `tout = t` on its first call; the next call restarts CVODE from the
  DS state, which the event at `tinit` has changed (impact).
- **Options**: `setMaxNstep` (internal steps per call, CVODE default 500), `setMinMaxStepSizes`,
  `setMaxOrder` (Adams, BDF). Counters: `numberOfSteps`, `numberOfRhsEvaluations`,
  `numberOfRootEvaluations`, `numberOfRestarts`.
- SUNDIALS 6 and 7 (Debian 12 and Ubuntu 24.04 ship 6.4, conda-forge 7.x): the only API
  difference used is the communicator argument of `SUNContext_Create`; the CMake targets are
  `SUNDIALS::cvode` (>= 6.5) or `SUNDIALS::cvode_shared`/`_static` (older).
- Exceptions thrown by Siconos in `f`, `g` or the Jacobian are caught in the callbacks
  (they must not cross CVODE's C code), CVODE stops with an error, and the exception is
  rethrown by `integrate()`.

## Tolerances

The default tolerances are those of the former `LsodarOSI`: `rtol = 10 eps`,
`atol = 100 eps` (`LsodarOSI::setTol(itol, rtol, atol)` set `atol` to `rtol`).

## Validation (`CvodeTest`)

- smooth systems with constant gradients (linear and non-linear DS);
- a bouncing ball (`q(0) = 1`, `e = 0.9`), whose impact times are known in closed form:
  `t_1 = sqrt(2/g)`, `t_{k+1} = t_k + 2 e^k sqrt(2 g)/g`; Adams and BDF,
  `rtol = atol = 1e-12`. Errors on the first five impact times: 3e-13 (Adams), 9e-12 (BDF);
  LSODAR (before its removal): 3e-12.
- the zero-order hold (`ZOHTest`) and the control tests (`PIDTest`, `SMCTest`,
  `ObserverTest`, `TwistingTest`) with their former LSODAR references.

## Python

`siconos.integrators.CvodeOSI` (`setMethod(CvodeOSI.Method.BDF)`, `setJacobian`,
`setTol(rtol, atol)` with a scalar or one `atol` per component, `setMaxNstep`,
`setMinMaxStepSizes`, `setMaxOrder`, counters) and `siconos.simulation.EventDriven`
(`insertIntegrator`, `insertNonSmoothProblem(osnspb, constants.SICONOS_OSNSP_ED_IMPACT /
SICONOS_OSNSP_ED_SMOOTH_ACC)`, `setToleranceED`, Newton settings). The loop:

```python
events = simulation.eventsManager()
while simulation.hasNextEvent():
    simulation.advanceToEvent()
    impact = events.nextEvent().getType() == ss.EventType.NS
    simulation.processEvents()
    if impact:  # pre-impact state: ds.qMemory(1), ds.velocityMemory(1)
        ...
```

Test `kernel/python/tests/test_event_driven.py` (the bouncing ball of `CvodeTest`: impact
times and velocities in closed form); tutorial notebook
`siconos-notebooks/st03_bouncing_ball_ed.ipynb`. Like the C++ examples, it sets
`setToleranceED(1e-8)`: with the default (2.2e-12), the ball keeps bouncing after the
accumulation point of the impacts (26877 impacts up to t = 10 instead of 147 and rest).

## Builds and CI

- default: `WITH_SUNDIALS=ON`, `WITH_FORTRAN=OFF`: no Fortran compiler needed. CI: GitLab
  ubuntu24.04 and debian-bookworm jobs (SUNDIALS 6.4), GitHub Actions (no Fortran compiler
  installed), the conda dev recipe (`ci_gitlab/conda`, conda-forge `sundials` 7.x).
- `config_samples/siconos_ci_no_sundials.cmake`: Ubuntu 22.04 (SUNDIALS 5.8 < 6.0), without
  event-driven integrator.
- `with_mechanisms.cmake` keeps Fortran ON (`n2qn1`).

## Plan

1. Tutorials (siconos-tutorials, branch `feature/remove_fortran_code`): `LsodarOSI` replaced
   by `CvodeOSI`; regenerate the references of the event-driven examples with a tolerance
   check (event location is sensitive to `DEFAULT_TOL_ED`, close to round-off).
2. Python bindings of `CvodeOSI` and `EventDriven` (done, see above); `sundials` in the
   conda-forge recipe at the next release.
3. Constrained mechanical systems with IDA (SUNDIALS, index-1 DAE) as further development
   (what HEM5 was meant for).
