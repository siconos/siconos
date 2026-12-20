.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _time_integrators:

Time integration of the dynamics
================================

The integration of dynamical systems over a time step or between two events is defined by
'one-step integrators'.

* Euler-Moreau (:cpp:class:`EulerMoreauOSI`)

For first-order dynamical systems, in an 'event-capturing' simulation strategy.

.. math::

   M x_{k+1} &= M x_{k} +h\theta f(x_{k+1},t_{k+1})+h(1-\theta) f(x_k,t_k) + h \gamma r(t_{k+1}) + h(1-\gamma)r(t_k) \\
   y_{k+1} &=  h(t_{k+1},x_{k+1},\lambda _{k+1}) \\
   r_{k+1} &= g(x_{k+1},\lambda_{k+1},t_{k+1})\\

with a nonsmooth law linking :math:`y_{k+1}` and :math:`\lambda_{k+1}`,
and :math:`\theta \in [0,1], \gamma \in [0,1]`.

Another variant can also be used (FullThetaGamma scheme):

.. math::

   M x_{k+1} = M x_{k} +h f(x_{k+\theta},t_{k+1}) + h r(t_{k+\gamma}) \\[2mm]
   y_{k+\gamma} =  h(t_{k+\gamma},x_{k+\gamma},\lambda _{k+\gamma}) \\[2mm]
   r_{k+\gamma} = g(x_{k+\gamma},\lambda_{k+\gamma},t_{k+\gamma})\\[2mm]
   \mbox{nslaw} ( y_{k+\gamma} , \lambda_{k+\gamma})

* Moreau-Jean (:cpp:class:`MoreauJeanOSI`)

For mechanical (second-order) systems, in an 'event-capturing' simulation strategy.

.. math::

   M (v_{k+1}-v_k) + h K q_{k+\theta} + h C v_{k+\theta} - h F_{k+\theta} = p_{k+1} = G P_{k+1}\\
   q_{k+1} = q_{k} + h v_{k+\theta}, \\
   U_{k+1} = G^\top\, v_{k+1}, \\
   \begin{array}{lcl}
   0 \leq U^\alpha_{k+1} + e  U^\alpha_{k} \perp P^\alpha_{k+1}  \geq 0,& \quad&\alpha \in \mathcal I_1, \\
   P^\alpha_{k+1}  =0,&\quad& \alpha \in \mathcal I \setminus \mathcal I_1,\end{array}

with :math:`\theta \in [0,1]`. The index set :math:`\mathcal I_1` is the discrete equivalent
of the rule that allows us to apply the Signorini condition at the velocity level.
Numerically, this set is defined as

.. math::

   \mathcal I_1 = \{\alpha \in \mathcal I \mid G^\top (q_{k} + h v_{k}) + w \leq 0\text{ and } U_k \leq 0 \}.

* Schatzman-Paoli (:cpp:class:`SchatzmanPaoliOSI`)
* Zero-order hold (:cpp:class:`ZeroOrderHoldOSI`)
* CVODE (:cpp:class:`CvodeOSI`)

For the 'event-driven' simulation strategy. Integrator based on CVODE (SUNDIALS, https://computing.llnl.gov/projects/sundials),
a variable-order, variable-step multistep solver (Adams-Moulton with fixed-point iterations by default, or BDF with Newton
iterations for stiff problems) with root finding. In Siconos, CVODE is used by the event-driven algorithm to integrate the
dynamics and stop at new nonsmooth events (violation of a constraint). It replaces LsodarOSI (odepack LSODAR, Fortran) and
Hem5OSI (Hairer's HEM5), removed: these names remain as deprecated classes whose constructor throws.

* Newmark (:cpp:class:`NewMarkAlphaOSI`)
