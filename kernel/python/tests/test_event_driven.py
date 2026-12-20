# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.
"""Python tests of event-driven simulations (EventDriven + CvodeOSI)."""

import math

import numpy as np
import pytest
import siconos
import siconos.integrators as si
import siconos.modeling as sm
import siconos.nonsmooth_formulations as nsf
import siconos.simulation as ss

pytestmark = pytest.mark.skipif(
    not siconos.WITH_SUNDIALS, reason="CvodeOSI needs SUNDIALS"
)

G = 9.81
E = 0.9
HEIGHT = 1.0


def bouncing_ball(final_time):
    ball = sm.LagrangianLinearTIDS(
        np.array([HEIGHT, 0.0, 0.0]), np.zeros(3), np.eye(3), sm.copy_t
    )
    ball.setConstantFext(np.array([-G, 0.0, 0.0]), sm.copy_t)
    H = np.zeros((1, 3), order="F")
    H[0, 0] = 1.0
    inter = sm.Interaction(sm.NewtonImpactNSL(E), sm.LagrangianLinearTIR(H))
    nsds = sm.NonSmoothDynamicalSystem(0.0, final_time)
    nsds.insertDynamicalSystem(ball)
    nsds.link(inter, ball)

    osi = si.CvodeOSI()
    osi.setTol(1e-10, 1e-12)
    simulation = ss.EventDriven(nsds, ss.TimeDiscretisation(0.0, 0.01))
    simulation.insertIntegrator(osi)
    simulation.insertNonSmoothProblem(nsf.LCP(), ss.constants.SICONOS_OSNSP_ED_IMPACT)
    simulation.insertNonSmoothProblem(
        nsf.LCP(), ss.constants.SICONOS_OSNSP_ED_SMOOTH_ACC
    )
    simulation.setToleranceED(1e-8)
    return ball, inter, osi, simulation


def test_bouncing_ball_impacts():
    """Impact times and velocities of a bouncing ball: t_1 = sqrt(2 h / g), then flights
    of 2 e^k v_1 / g; the velocity changes from -v_k to e v_k at each impact."""
    ball, inter, osi, simulation = bouncing_ball(2.2)  # 3 impacts, the 3rd at t = 2.0
    v1 = math.sqrt(2.0 * G * HEIGHT)
    expected_times = [v1 / G]
    for k in range(1, 3):
        expected_times.append(expected_times[-1] + 2.0 * E**k * v1 / G)

    impacts = []  # (time, pre-impact velocity, post-impact velocity)
    events = simulation.eventsManager()
    while simulation.hasNextEvent():
        simulation.advanceToEvent()
        nonsmooth = events.nextEvent().getType() == ss.EventType.NS
        simulation.processEvents()
        if nonsmooth:
            # the pre-impact state is stored in the memories
            impacts.append(
                (
                    simulation.startingTime(),
                    ball.velocityMemory(1)[0],
                    ball.velocity()[0],
                )
            )
            assert ball.qMemory(1)[0] == pytest.approx(0.0, abs=1e-7)

    assert len(impacts) == 3
    for k, (time, v_minus, v_plus) in enumerate(impacts):
        assert time == pytest.approx(expected_times[k], abs=1e-6)
        assert v_minus == pytest.approx(-(E**k) * v1, rel=1e-6)
        assert v_plus == pytest.approx(-E * v_minus, rel=1e-10)
    assert inter.y(0)[0] >= -1e-7
    assert osi.numberOfSteps() > 0
    assert osi.getRtol() == [1e-10]
    with pytest.raises(IndexError):
        ball.qMemory(10)


def test_cvode_options():
    osi = si.CvodeOSI()
    assert osi.method() == si.CvodeOSI.Method.ADAMS
    osi.setMethod(si.CvodeOSI.Method.BDF)
    osi.setJacobian(si.CvodeOSI.Jacobian.DIFFERENCE_QUOTIENT)
    assert osi.method() == si.CvodeOSI.Method.BDF
    osi.setTol(1e-8, [1e-9, 1e-9, 1e-9, 1e-10, 1e-10, 1e-10])
    assert osi.getAtol() == [1e-9, 1e-9, 1e-9, 1e-10, 1e-10, 1e-10]


if __name__ == "__main__":
    test_bouncing_ball_impacts()
    test_cvode_options()
