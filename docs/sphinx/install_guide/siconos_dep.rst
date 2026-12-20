.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _siconos_dependencies:

Siconos required and optional dependencies
==========================================

.. warning::

   This page might be outdated. For an up-to-date list of the Siconos dependencies, look at the configurations used for continuous integration.
   The Dockerfiles and requirements.txt files in the `ci_gitlab/dockerfiles directory <https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/-/tree/main/ci_gitlab/dockerfiles?ref_type=heads>`_
   of the Siconos sources show the list of required dependencies and how to install them.



* a compiler suite, with C++ and C compilers. A Fortran compiler is only needed for the
  non-free external n2qn1 (mechanisms, option WITH_FORTRAN, OFF by default).

  C++20 support is required.

* cmake, version >= 3.19 - https://cmake.org

  cmake is easy to install or update, whatever your system, e.g.:

  .. code-block:: bash

     python3 -m pip install cmake

* Eigen https://libeigen.gitlab.io/

* boost, version >= 1.75 (http://www.boost.org)

* nlohmann/json, version >= 3.2 (https://github.com/nlohmann/json); downloaded and installed with Siconos if not found

* BLAS and LAPACK (see :ref:`about_blas_lapack`)

* SuiteSparse (https://github.com/DrTimothyAldenDavis/SuiteSparse): CXSparse and LDL are required,
  KLU is used when found (sparse LU factorizations)

* GMP (see :ref:`about_gmp`)

* SUNDIALS, version >= 6.0 (https://computing.llnl.gov/projects/sundials): CVODE, the ODE
  solver of the event-driven integrator CvodeOSI, of the zero-order hold and of the control
  simulations (conda-forge: sundials, Debian/Ubuntu: libsundials-dev, Homebrew: sundials).
  Option WITH_SUNDIALS, ON by default.

* Python 3, with the packaging and wheel modules (used by the siconos script)


To generate the documentation, you need:

* doxygen
* sphinx

For the python bindings (option WITH_PYB11_WRAPPER, ON by default):

* python (>= 3.8), with numpy
* pybind11 (>= 3.0.2)
* pytest, to run the Python tests

  We strongly recommend using Python virtual environments (e.g. `Micromamba <https://mamba.readthedocs.io/en/latest/user_guide/micromamba.html>`_, `venv <https://docs.python.org/3/library/venv.html>`_...)

  See the details in :ref:`about_python`.


To run the tests:

* cppunit


.. _about_python:

About Python
------------

We strongly recommend using Python virtual environments (e.g. `Micromamba <https://mamba.readthedocs.io/en/latest/user_guide/micromamba.html>`_, `venv <https://docs.python.org/3/library/venv.html>`_...)


Siconos venv example
""""""""""""""""""""

Installation:

.. code-block:: bash

   python3 -m venv $HOME/siconosenv
   source $HOME/siconosenv/bin/activate
   pip install -U -r requirements.txt


A requirements.txt file for Siconos is available in the source directory, in `ci_gitlab/dockerfiles <https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/-/tree/main/ci_gitlab/dockerfiles?ref_type=heads>`_

Activation:

.. code-block:: bash

   source $HOME/siconosenv/bin/activate


Siconos micromamba env example
""""""""""""""""""""""""""""""

Download the file `sicolabenv.yml <https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/-/blob/main/ci_gitlab/sicolabenv.yml?ref_type=heads>`_ from the Siconos sources.

Change the name "base" to sicoenv in this file.


Installation:

.. code-block:: bash

   micromamba install -y -f sicolabenv.yml

Activation:

.. code-block:: bash

   micromamba activate sicoenv



.. warning::
   To get a proper mamba configuration and the right channel, you may need to run the following commands first:

   .. code-block::

      micromamba config prepend channels conda-forge
      micromamba config set channel_priority strict
      micromamba self-update



.. _about_blas_lapack:

About BLAS and LAPACK
---------------------

The BLAS (Basic Linear Algebra Subprograms, http://www.netlib.org/blas/) are routines that provide standard building blocks for performing basic vector and matrix operations, while LAPACK (http://www.netlib.org/lapack/#_presentation) provides routines for solving systems of simultaneous linear equations, least-squares solutions of linear systems of equations, eigenvalue problems, and singular value problems.
Different implementations are available, such as:

* openblas (http://www.openblas.net),
* the one from MKL (https://software.intel.com/en-us/intel-mkl),
* the Accelerate framework on macOS (https://developer.apple.com/library/prerelease/mac/documentation/Accelerate/Reference/BLAS_Ref/index.html)...

For Siconos we recommend:

* Accelerate on macOS,
* OpenBLAS + LAPACKE on Linux.

Warning: we do not support ATLAS.

Power users can still choose their favourite BLAS and LAPACK(E) vendor.

The BLAS/LAPACK setup of your system is checked when cmake runs.

If this fails, or if you need a specific implementation, the following variables can be given to cmake to help the search (see :ref:`siconos_detailed_install`):

* BLA_VENDOR: BLAS implementation type (also used as a hint for LAPACK),
  one of:

  * OpenBLAS
  * Matlab
  * Intel10_32 (intel mkl v10 32 bit)
  * Intel10_64lp (intel mkl v10+ 64 bit, threaded code, lp64 model)
  * Intel10_64lp_seq (intel mkl v10+ 64 bit, sequential code, lp64 model)
  * Intel10_64ilp (intel mkl v10+ 64 bit, threaded code, ilp64 model)
  * Intel10_64ilp_seq (intel mkl v10+ 64 bit, sequential code, ilp64 model)
  * Apple
  * Generic

* BLAS_ROOT: location of the BLAS implementation.
* LAPACK_ROOT: location of the LAPACK implementation.


About Boost
-----------

Siconos uses the header-only part of Boost: the Boost Graph Library for the graphs of
dynamical systems and interactions, and Boost serialization when Siconos is built with
WITH_SERIALIZATION (the serialization library is then required). Matrices and vectors are
Eigen objects in the kernel; uBLAS is no longer used, except by the optional vkernel component
(cxd backend).

About Boost: http://www.boost.org/

Installation: a suitable Boost version (at least 1.75) comes with most Linux distributions, so
no extra installation is usually required.

To get and install Boost, see
Boost Getting Started.

.. _about_gmp:

GMP
---

"GMP is a free library for arbitrary precision arithmetic, operating on signed integers, rational numbers, and floating point numbers ... "

GMP is required by the kernel (event times of the event-driven simulations). It usually comes with gcc. If not, see http://gmplib.org/ for download and installation instructions.
