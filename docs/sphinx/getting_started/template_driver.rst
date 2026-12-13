.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _template_siconos_driver:


C++ template for a Siconos driver
=================================

.. highlight:: c++

.. code::

   // Header file
   #include <SiconosKernel.hpp>
   #include <chrono>
   #include <iostream>

   int main(int argc, char* argv[])
   {
     // Exception handling
     try
     {
       // == User-defined parameters ==
       // double t0 = 0., T = 10., h = 1e-3;

       // ================= Creation of the model =======================

       // -- NonSmoothDynamicalSystem --
       // auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(t0, T);
       // -- DynamicalSystem(s) --
       // nsds->insertDynamicalSystem(ds);
       // -- Interaction(s): NonSmoothLaw + Relation --
       // auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
       // nsds->link(inter, ds);

       // ================= Creation of the Simulation ===================
       // -- TimeDiscretisation --
       // auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(t0, h);
       // -- OneStepIntegrator --
       // auto osi = std::make_shared<siconos::integrators::MoreauJeanOSI>(0.5);
       // -- OneStepNSProblem --
       // auto osnspb = std::make_shared<siconos::nonsmooth_formulations::LCP>();
       // -- Simulation (time stepping or event-driven) --
       // auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);

       // ================================= Computation =================================
       auto start = std::chrono::steady_clock::now();
       // --- Time loop ---
       // while (s->hasNextEvent()) {
       //   s->computeOneStep();
       //   // save the results...
       //   s->nextStep();
       // }
       auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start);
       std::cout << "Computation time: " << elapsed.count() << " s" << std::endl;
     }
     // == Catch exceptions ==
     catch (...)
     {
       siconos::exception::process();
       return 1;
     }
     return 0;
   }
