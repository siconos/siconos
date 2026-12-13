.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _slider_crank_example:

Slider Crank
============

.. highlight:: c++

This is an example of a simple multibody system, introduced in :cite:`FloresGlockerLeine` and shown in the figure below:

.. image:: /figures/mechanics/slider_crank/slider_crank.*


In Siconos, this example is simulated in several different ways:

* examples/mechanics/SliderCrank/SliderCrankMoreauJeanOSI.cpp
* examples/mechanics/SliderCrank/SliderCrankD1MinusLinear.cpp
* examples/mechanics/SliderCrank/SliderCrankD1MinusLinearVelocityLevel.cpp
* examples/mechanics/SliderCrank/SliderCrankMoreauJeanCombinedProjectionOSI.cpp
* examples/mechanics/SliderCrank/SliderCrankMoreauJeanDirectProjectionOSI.cpp
* examples/mechanics/Mechanisms/SliderCrank/bodydef.py (siconos_mechanisms toolbox, with OpenCASCADE)

Usage
-----

::

   siconos example_name.cpp

or, for the version using the mechanisms toolbox (component mechanisms, OFF by default, see
:ref:`siconos_install_guide`)::

  cd examples/mechanics/Mechanisms/SliderCrank
  siconos -Psiconos_mechanisms .

.. note::

   The mechanisms version still relies on user functions loaded by name from SliderCrankPlugin,
   a mechanism removed from Siconos (see :ref:`siconos_plugins`): it does not run with the
   current version.

To plot the results, you can use for example::

  gnuplot -p result.gp

This should reproduce Fig. 11 (d) of the paper.

The mechanisms version is based on CAD files located in examples/mechanics/Mechanisms/SliderCrank/CAD.

The option WITH_CLEARANCE_ON_RODE can be set to 1 to add clearance between rods 1 and 2.

All variable names and parameter values are those of the paper cited above.
