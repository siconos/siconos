.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _running_siconos:

Running a simulation
====================

Basics
------

At this point, you should have:

* installed Siconos as explained in :ref:`siconos_install_guide`,
* created a directory for your simulation,
* written a 'driver' file in this directory, in C++ or in Python, as in the many examples of :ref:`siconos_examples`.

Then run the siconos script on your driver (driver.cpp or driver.py)::

  siconos driver.cpp

Reminder: if *siconos_install_path* is not a standard path on your system, you may need to set some environment variables, mainly:

    * append *siconos_install_path*/bin to PATH


User-defined functions
----------------------

Some classes (mainly dynamical systems and relations) let users give their own functions to compute
some specific operators (external forces, mass matrix, constraint functions...): any C++ callable
(function, lambda) or Python callable, given to the ``setCompute...Function`` methods. No separate
plugin library is built. This is detailed in :ref:`siconos_plugins`.

Extra source files
------------------

If needed, user-defined source files can be taken into account. This is useful to define new classes derived from standard Siconos classes
(see for instance the example examples/biology/StepSystem), to interface Siconos with other software, and so on.
To do this, run::

  siconos --src-dirs=path_to_extra_src YourDriver.cpp

where *path_to_extra_src* is the directory containing the extra source files (the option may be
repeated).
Note that by default, Siconos always looks for additional sources in the "src" directory next to the driver.
