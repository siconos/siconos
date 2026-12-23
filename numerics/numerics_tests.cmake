# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

include(tools4tests)

if(WITH_TESTING)

  add_custom_target(numerics-tests echo "Start numerics tests")
  begin_tests(src/tools/test)

  new_test(SOURCES test_op3x3.c DEPS externals)
  new_test(SOURCES test_op5x5.c DEPS externals)

  new_test(SOURCES test_timers_interf.c)

  new_test(SOURCES test_blas_lapack.c DEPS externals)

  #if(HAS_LAPACK_dgesvd) # Some lapack versions miss dgesvd
  new_test(SOURCES test_pinv.c)# DEPS "externals")
  #endif()

  new_test(SOURCES test_graph.c)

  new_test(NAME tools_projection SOURCES test_projection.c)
  new_test(NAME tools_natural_map_cone SOURCES test_natural_map_cone.c)
  new_test(NAME tools_soc_projection_stack SOURCES test_soc_projection_stack.c)
  new_test(NAME tools_soc_projection_stack_perf SOURCES test_soc_projection_stack_perf.c)
  new_test(NAME tools_modified_local_velocity SOURCES test_modified_local_velocity.c)
  new_test(NAME tools_natural_map_error_scaling SOURCES test_natural_map_error_scaling.c)
  new_test(NAME tools_natural_map_error_properties SOURCES test_natural_map_error_properties.c)

  new_test(SOURCES NumericsArrays.c)

  #  tests for NumericsMatrix

  new_test(SOURCES NM_test.c DEPS "SuiteSparse::CXSparse;externals")
  new_test(NAME tools_NM_pcg_jacobi SOURCES test_NM_pcg_jacobi.c DEPS "SuiteSparse::CXSparse")


  #  tests for JordanAlgebra
  NEW_TEST(NAME tools_test_JordanAlgebra SOURCES JordanAlgebra_test.c)

  # MUMPS interface tests
  if(WITH_MUMPS)
    new_test(SOURCES NM_MUMPS_test.c)
  endif()

  # Specfic tests for SBM matrices
  new_test(SOURCES SBM_test.c DEPS "SuiteSparse::CXSparse;externals")
  new_test(SOURCES SBCM_to_SBM.c)

  # Specfic tests for sparse matrices
  new_test(SOURCES SparseMatrix_test.c DEPS "SuiteSparse::CXSparse")


  # Specfic tests for sparse matrices
  new_test(SOURCES NM_conversions_test.c DEPS "${suitesparse}")

  if(HAS_ONE_LP_SOLVER)
    new_test(SOURCES vertex_problem.c DEPS externals)
  endif(HAS_ONE_LP_SOLVER)

  # ----------- LCP solvers tests -----------
  # Start tests for LCP dir.
  begin_tests(src/LCP/test)

  # Two kinds of tests :
  # * those with existing source file ('standards') and those where sources
  #  --> use new_test function (see details in cmake/tools4tests.cmake)
  #   new_test(NAME <test_name> SOURCES <source file name>)
  # * those generated from a global driver for a collection of solvers and data : run a test
  #  for each couple (data file, solver name).
  #  Usually, solvers list is defined in test_solvers_collection* files and data files list
  #  in data_collection* files.
  #  Use new_tests_collection function as below.

  new_test(NAME lcp_test_DefaultSolverOptions SOURCES LinearComplementarity_DefaultSolverOptions_test.c)

  new_tests_collection(
    DRIVER lcp_test_collection.c.in FORMULATION lcp COLLECTION TEST_LCP_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c)
  new_tests_collection(
    DRIVER lcp_test_collection.c.in FORMULATION lcp COLLECTION TEST_LCP_COLLECTION_2
    EXTRA_SOURCES data_collection_2.c)
  new_tests_collection(
    DRIVER lcp_test_collection.c.in FORMULATION lcp COLLECTION TEST_LCP_COLLECTION_3
    EXTRA_SOURCES data_collection_3.c)
  new_tests_collection(
    DRIVER lcp_test_collection.c.in FORMULATION lcp COLLECTION TEST_LCP_COLLECTION_4
    EXTRA_SOURCES data_collection_4.c)
  new_tests_collection(
    DRIVER lcp_test_collection.c.in FORMULATION lcp COLLECTION TEST_LCP_COLLECTION_5
    EXTRA_SOURCES data_collection_5.c)


  # LCP with Petsc / MPI tests
  if (WITH_OPENMP AND WITH_PETSC)
    new_tests_collection(
      DRIVER lcp_test_collection_mpi.c.in FORMULATION lcp COLLECTION TEST_LCP_MPI_COLLECTION_1
      EXTRA_SOURCES data_collection_1.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")
    new_tests_collection(
      DRIVER lcp_test_collection_mpi.c.in FORMULATION lcp COLLECTION TEST_LCP_MPI_COLLECTION_2
      COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC"
      EXTRA_SOURCES data_collection_2.c DEPS "PkgConfig::PETSC")
  endif()

  # ----------- Relay solvers tests -----------
  # Start tests for Relay dir.
  begin_tests(src/Relay/test)

  new_tests_collection(
    DRIVER relay_test_collection.c.in FORMULATION relay COLLECTION TEST_RELAY_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c)

  # ----------- MLCP solvers tests -----------
  begin_tests(src/MLCP/test)

  new_tests_collection(
    DRIVER mlcp_test_collection.c.in FORMULATION mlcp COLLECTION TEST_MLCP_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c)

  new_tests_collection(
    DRIVER mlcp_test_collection.c.in FORMULATION mlcp COLLECTION TEST_MLCP_COLLECTION_2
    EXTRA_SOURCES data_collection_2.c)

  new_tests_collection(
    DRIVER mlcp_test_collection.c.in FORMULATION mlcp COLLECTION TEST_MLCP_COLLECTION_3
    EXTRA_SOURCES data_collection_3.c)

  # new_tests_collection(
  #   DRIVER mlcp_test_collection.c.in FORMULATION mlcp COLLECTION TEST_MLCP_COLLECTION_4
  #   EXTRA_SOURCES data_collection_4.c)


  if(HAVE_SYS_TIMES_H AND WITH_CXX)
    new_test(NAME MLCPtest SOURCES main_mlcp.cpp)
  endif()
  new_test(SOURCES MixedLinearComplementarity_ReadWrite_test.c DEPS externals)

  # ----------- MCP solvers tests -----------
  begin_tests(src/MCP/test)
  new_test(SOURCES MCP_test.c)
  new_test(SOURCES MCP_test1.c)
  new_test(SOURCES MCP_test2.c)
  new_test(SOURCES MCP_2_test1.c)

  # ----------- NCP solvers tests -----------
  begin_tests(src/NCP/test)
  # Generated tests
  # -- List of data files used in NCP tests --
  #  -- List of solvers for NCPs --
  set(SICONOS_NCP_SOLVERS
    SICONOS_NCP_NEWTON_FB_FBLSA
    SICONOS_NCP_NEWTON_MIN_FBLSA
    SICONOS_NCP_PATHSEARCH
    )
  if(HAVE_PATHFERRIS)
    list(APPEND SICONOS_NCP_SOLVERS "SICONOS_NCP_PATH")
  endif()

  if(WITH_UNSTABLE_TEST)

    # -- Declare the tests --
    foreach(SOLVER IN LISTS SICONOS_NCP_SOLVERS)
      new_tests_collection(DRIVER NCP_ZI1.c.in FORMULATION NCP COLLECTION ${SOLVER})
      if(WARNINGS_LEVEL GREATER 0)
        new_tests_collection(DRIVER NCP_ZIT1.c.in FORMULATION NCP COLLECTION ${SOLVER} SUFFIX _UNSTABLE)
      endif()
    endforeach()

  endif()

  #===========================================
  # 3D Friction Contact tests
  #===========================================

  begin_tests(src/FrictionContact/test DEPS "SuiteSparse::CXSparse;externals")
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSGS_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c test_nsgs_1.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSGS_COLLECTION_2
    EXTRA_SOURCES data_collection_2.c test_nsgs_1.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSGS_COLLECTION_FREEZE_1
    EXTRA_SOURCES data_collection_2.c test_nsgs_freeze_1.c)

  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSGS_COLLECTION_3
    EXTRA_SOURCES data_collection_3.c test_nsgs_3.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSGS_COLLECTION_QUARTIC
    EXTRA_SOURCES rover_collection.c test_nsgs_quartic.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSGS_COLLECTION_5
    EXTRA_SOURCES data_collection_3.c test_nsgs_5.c)

  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_ADMM_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c test_admm_1.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_ADMM_COLLECTION_2
    EXTRA_SOURCES data_collection_2.c test_admm_2.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSN_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c test_nsn_1.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSN_COLLECTION_2
    EXTRA_SOURCES data_collection_3.c test_nsn_2.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSN_COLLECTION_3
    EXTRA_SOURCES data_collection_3.c test_nsn_3.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_VI_BASED_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c test_vi_based_1.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_DSFP_COLLECTION
    EXTRA_SOURCES data_collection_3.c test_dsfp.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_FP_COLLECTION_1
    EXTRA_SOURCES data_collection_3.c test_fp_1.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_FP_COLLECTION_2
    EXTRA_SOURCES data_collection_3.c test_fp_2.c)

  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_PROX_COLLECTION_1
    EXTRA_SOURCES data_collection_3.c test_prox_1.c)

  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_QUARTIC_COLLECTION_1
    EXTRA_SOURCES data_collection_5.c test_quartic_1.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_IPM_SNM_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c test_ipm_snm_fc3d_1.c)

  if (WITH_OPENMP AND WITH_PETSC)
    new_tests_collection(
      DRIVER fc_test_collection_parallel.c.in FORMULATION fc3d COLLECTION TEST_NSGS_PARALLEL_COLLECTION_1
      EXTRA_SOURCES data_collection_1.c test_nsgs_1_parallel.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")
    new_tests_collection(
      DRIVER fc_test_collection_parallel.c.in FORMULATION fc3d COLLECTION TEST_NSGS_PARALLEL_COLLECTION_2
      EXTRA_SOURCES data_collection_2.c test_nsgs_1_parallel.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")
    new_tests_collection(
      DRIVER fc_test_collection_parallel.c.in FORMULATION fc3d COLLECTION TEST_NSGS_PARALLEL_COLLECTION_FREEZE_2
      EXTRA_SOURCES data_collection_2.c test_nsgs_freeze_1_parallel.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")
    new_tests_collection(
      DRIVER fc_test_collection_parallel.c.in FORMULATION fc3d COLLECTION TEST_NSGS_PARALLEL_COLLECTION_3
      EXTRA_SOURCES data_collection_3.c test_nsgs_3_parallel.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")
    new_tests_collection(
      DRIVER fc_test_collection_parallel.c.in FORMULATION fc3d COLLECTION TEST_NSGS_PARALLEL_COLLECTION_QUARTIC
      EXTRA_SOURCES rover_collection.c test_nsgs_quartic_parallel.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")
    new_tests_collection(
      DRIVER fc_test_collection_parallel.c.in FORMULATION fc3d COLLECTION TEST_NSGS_PARALLEL_COLLECTION_5
      EXTRA_SOURCES data_collection_3.c test_nsgs_5_parallel.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")
  endif()

  # --- LMGC driver ---
  new_test(SOURCES fc3d_newFromFortranData.c)
  new_test(SOURCES fc3d_LmgcDriver_test1.c)
  new_test(SOURCES fc3d_LmgcDriver_test2.c)
  new_test(SOURCES fc3d_LmgcDriver_test3.c)
  new_test(SOURCES fc3d_LmgcDriver_test4.c)
  # NSN_AC: every LU factorization of the Newton matrix fails, no convergence in 500
  # iterations (reported since the Newton loop sets info = 1 when the iterations run out)
  set_tests_properties(fc3d_LmgcDriver_test4 PROPERTIES WILL_FAIL TRUE)
  new_test(SOURCES fc3d_LmgcDriver_test5.c)

  # --- NSGS standalone debug tests ---
  # These are simple debug tests that verify basic NSGS functionality
  new_test(SOURCES test_nsgs_debug.c)
  new_test(SOURCES test_nsgs_debug2.c)
  new_test(SOURCES test_nsgs_debug3.c)
  new_test(SOURCES test_nsgs_debug4.c)
  new_test(SOURCES test_simple_compare.c)
  # The following tests compare original and generic NSGS implementations
  # They are debugging/development tools, not production tests
  # To run them manually: cd build && make test_nsgs_compare && ./numerics/test_nsgs_compare
  # new_test(SOURCES test_nsgs_compare.c)
  # new_test(SOURCES test_nsgs_detailed_compare.c)
  # Performance test - requires specific data file (KaplasTower-i1061-4.hdf5.dat)
  # new_test(SOURCES test_nsgs_performance.c)
  # Profile test - requires instrumentation header
  # new_test(SOURCES test_nsgs_profile.c)

  # ---------------------------------------------------
  # --- Global friction contact problem formulation ---
  # ---------------------------------------------------
  begin_tests(src/FrictionContact/test DEPS "SuiteSparse::CXSparse;externals")
  new_tests_collection(
    DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_FIRST_ORDER_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc3d_1.c test_first_order_gfc3d_1.c)
  new_tests_collection(
    DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_WR_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc3d_1.c test_solvers_wr_gfc3d_1.c)
  new_tests_collection(
    DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_NSN_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc3d_1.c test_nsn_gfc3d_1.c)
  new_tests_collection(
    DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_IPM_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc3d_1.c test_ipm_gfc3d_1.c )
  new_tests_collection(
    DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d_semismooth COLLECTION TEST_IPM_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc3d_1.c test_ipm_snm_gfc3d_1.c )
  new_tests_collection(
    DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_ADMM_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc3d_1.c test_admm_gfc3d_1.c )

  # Comparison of old vs normalized complementarity error on a selection of
  # GFC3D problems solved with NSGS.
  new_test(NAME test_compare_gfc3d_error SOURCES test_compare_gfc3d_error.c)

  # GFC3D_NSGS (velocity update, W never formed) gives the iterates of GFC3D_NSGS_WR
  # (fc3d_nsgs on the assembled W) up to rounding, for several local solvers and variants.
  new_test(NAME test_gfc3d_nsgs_vs_wr SOURCES test_gfc3d_nsgs_vs_wr.c)

  # gfc3d_check_existence (existence condition of a global friction-contact problem) on
  # small problems with a known margin, strictly feasible or jammed (certificate checked).
  new_test(NAME test_gfc3d_existence SOURCES test_gfc3d_existence.c)

  # Closed-form academic FC3D regimes: compare all scaling options under
  # exact/perturbed, balanced/extreme-magnitude conditions.
  new_test(NAME test_scaling_regimes SOURCES test_scaling_regimes.c)

  # Consistency of the 2D/3D contact-status helpers against independent references.
  new_test(NAME test_contact_status_consistency SOURCES test_contact_status_consistency.c)

  # LDL^T solves (CSparse, MUMPS when built) of the fixed-pattern Newton matrix of GFC3D_IPM_FP
  # after in-place updates of its values (MUMPS was given stale values).
  new_test(NAME test_gfc3d_ipm_kkt_ldlt SOURCES test_gfc3d_ipm_kkt_ldlt.c)

  # The IPM solvers refuse frictionless contacts (mu = 0), with info = 1.
  new_test(NAME test_gfc3d_ipm_frictionless SOURCES test_gfc3d_ipm_frictionless.c)

  # Compare GFC2D_NSN_AC vs reduced FC2D_NSGS velocities on a large problem.
  new_test(NAME test_gfc2d_nsn_vs_fc2d_nsgs SOURCES test_gfc2d_nsn_vs_fc2d_nsgs.c)

  # LMA benchmark (Raous et al. 1988): contact states of Table 1 (NSN_AC, NSGS_WR).
  new_test(NAME test_gfc2d_lma_block SOURCES test_gfc2d_lma_block.c)

  # Compare NSN behavior with constant rho vs rho-from-diagonal warm start.
  new_test(NAME test_gfc2d_nsn_rho_from_diagonal SOURCES test_gfc2d_nsn_rho_from_diagonal.c)
  new_test(NAME test_gfc3d_nsn_rho_from_diagonal SOURCES test_gfc3d_nsn_rho_from_diagonal.c)

  new_tests_collection(
    DRIVER gfc2d_test_collection.c.in FORMULATION gfc2d COLLECTION TEST_FIRST_ORDER_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc2d_1.c test_first_order_gfc2d_1.c )
  new_tests_collection(
    DRIVER gfc2d_test_collection.c.in FORMULATION gfc2d COLLECTION TEST_NSN_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc2d_1.c test_nsn_gfc2d_1.c )
  new_tests_collection(
    DRIVER gfc2d_test_collection.c.in FORMULATION gfc2d COLLECTION TEST_NSGS_WR_COLLECTION_1
    EXTRA_SOURCES data_collection_gfc2d_1.c test_nsgs_wr_gfc2d_1.c )

  # Minimal sanity test for the 2D global nonsmooth Newton Alart-Curnier solver
  new_test(NAME test_nsn_gfc2d_single_particle SOURCES test_nsn_gfc2d_single_particle.c)

  # Comparison of Alart--Curnier vs Jean--Moreau formulations for GFC2D_NSN_AC
  new_test(NAME test_nsn_gfc2d_ac_vs_jm SOURCES test_nsn_gfc2d_ac_vs_jm.c)

  # Minimal sanity test for the 2D global VI fixed point projection solver
  new_test(NAME test_vi_fpp_gfc2d_single_particle SOURCES test_vi_fpp_gfc2d_single_particle.c)

  # Alart Curnier functions
  new_test(NAME AlartCurnierFunctions_test SOURCES fc3d_AlartCurnierFunctions_test.c)

  # Compute rho for Alart-Curnier formulations
  new_test(NAME fc3d_compute_rho_test SOURCES fc3d_compute_rho_test.c)

  # GFC3D NSN solver with user-provided rho vector
  new_test(NAME test_gfc3d_nsn_user_rho SOURCES test_gfc3d_nsn_user_rho.c)

  # Global friction contact reformulation for various 2D/3D matrix storage types
  new_test(NAME test_globalFrictionContact_reformulation
           SOURCES test_globalFrictionContact_reformulation.c)

  # Vectorized complementarity error vs scalar reference
  new_test(NAME test_compute_error_vectorized SOURCES test_compute_error_vectorized.c)

  # Vectorized 2D complementarity error vs scalar reference
  new_test(NAME test_compute_error_2d SOURCES test_compute_error_2d.c)

  # ---------------------------------------------------
  # --- Rolling friction contact problem formulation ---
  # ---------------------------------------------------

  begin_tests(src/RollingFrictionContact/test DEPS "SuiteSparse::CXSparse;externals")
  # 2D: the projection on the cone, one contact (known answers, random), NSGS
  new_test(NAME rfc2d_projection SOURCES test_rfc2d_projection.c)
  new_test(NAME rfc2d_onecontact SOURCES test_rfc2d_onecontact.c)
  new_test(NAME rfc2d_nsgs SOURCES test_rfc2d_nsgs.c)
  new_tests_collection(
    DRIVER rfc3d_test_collection.c.in  FORMULATION rolling_fc3d COLLECTION TEST_FIRST_ORDER_COLLECTION
    EXTRA_SOURCES data_collection_rfc3d.c test_first_order_rfc3d_1.c )
  new_tests_collection(
    DRIVER grfc3d_test_collection.c.in  FORMULATION grfc3d COLLECTION TEST_IPM_COLLECTION_1
    EXTRA_SOURCES data_collection_grfc3d.c test_ipm_grfc3d_1.c )

  if(WITH_FCLIB)

    begin_tests(src/FrictionContact/test DEPS "SuiteSparse::CXSparse;externals;fclib::fclib")
    new_test(NAME FCLIB_test1 SOURCES fc3d_writefclib_local_test.c DEPS fclib::fclib)

    if(WITH_HDF5)
        new_tests_collection(
          DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_NSGS_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_fc3d_fclib_1.c test_nsgs_1.c DEPS fclib::fclib
          HDF5 ON
          )

        new_tests_collection(
          DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_ADMM_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_fc3d_fclib_1.c test_admm_1.c DEPS fclib::fclib
          HDF5 ON
          )

        new_tests_collection(
          DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_IPM_SNM_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_fc3d_fclib_1.c test_ipm_snm_fc3d_1.c DEPS fclib::fclib
          HDF5 ON
          )

        # new_tests_collection(
        #   DRIVER fc_test_collection.c.in FORMULATION fc3d COLLECTION TEST_IPM_SNM_COLLECTION_FCLIB_FULL
        #   EXTRA_SOURCES data_collection_fc3d_fclib_full.c test_ipm_snm_fc3d_1.c DEPS fclib::fclib
        #   HDF5 ON
        #   )

        # new_tests_collection(
        #   DRIVER gfc3d_test_collection.c.in  FORMULATION gfc3d COLLECTION TEST_NSGS_WR_COLLECTION_FCLIB_FULL
        #   EXTRA_SOURCES data_collection_gfc3d_fclib_full.c test_nsgs_wr_gfc3d_1.c DEPS fclib::fclib
        #   HDF5 ON
        #   )

        begin_tests(src/FrictionContact/test DEPS "SuiteSparse::CXSparse;externals;fclib::fclib")
        new_tests_collection(
          DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_FIRST_ORDER_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_gfc3d_fclib.c test_first_order_gfc3d_1.c
          HDF5 ON
          )

        new_tests_collection(
          DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_ADMM_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_gfc3d_3.c test_admm_gfc3d_1.c
          HDF5 ON
          )
        new_tests_collection(
          DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_ADMM_COLLECTION_FCLIB_PA
          EXTRA_SOURCES data_collection_gfc3d_fclib.c test_admm_gfc3d_1.c
          HDF5 ON
          )

        # new_tests_collection(
        #   DRIVER gfc3d_test_collection.c.in FORMULATION gfc3d COLLECTION TEST_ADMM_COLLECTION_FCLIB_FULL
        #   EXTRA_SOURCES data_collection_gfc3d_fclib_full.c test_admm_gfc3d_1.c DEPS fclib::fclib
        #   HDF5 ON
        #   )

        new_tests_collection(
          DRIVER gfc3d_test_collection.c.in  FORMULATION gfc3d COLLECTION TEST_WR_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_gfc3d_fclib_1.c test_solvers_wr_gfc3d_fclib.c
          HDF5 ON
          )

        new_tests_collection(
          DRIVER gfc3d_test_collection.c.in  FORMULATION gfc3d COLLECTION TEST_NSN_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_gfc3d_fclib.c test_nsn_gfc3d_1.c
          HDF5 ON
          )

        new_tests_collection(
          DRIVER gfc3d_test_collection.c.in  FORMULATION gfc3d COLLECTION TEST_IPM_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_gfc3d_fclib.c test_ipm_gfc3d_1.c
          HDF5 ON
          )

        new_tests_collection(
          DRIVER gfc3d_test_collection.c.in  FORMULATION gfc3d COLLECTION TEST_IPM_SNM_COLLECTION_FCLIB
          EXTRA_SOURCES data_collection_gfc3d_fclib.c test_ipm_snm_gfc3d_1.c
          HDF5 ON
          )
    endif()

    # new_tests_collection(
    #   DRIVER gfc3d_test_collection.c.in  FORMULATION gfc3d COLLECTION TEST_IPM_SNM_COLLECTION_FCLIB_FULL
    #   EXTRA_SOURCES data_collection_gfc3d_fclib_full.c test_ipm_snm_gfc3d_1.c DEPS fclib::fclib
    #   HDF5 ON
    #   )

    # new_tests_collection(
    #   DRIVER gfc3d_test_collection.c.in  FORMULATION gfc3d COLLECTION TEST_IPM_SNM_WR_COLLECTION_FCLIB_FULL
    #   EXTRA_SOURCES data_collection_gfc3d_fclib_full.c test_ipm_snm_wr_gfc3d_1.c DEPS fclib::fclib
    #   HDF5 ON
    #   )

    # new_tests_collection(
    #   DRIVER gfc3d_test_collection.c.in  FORMULATION gfc3d COLLECTION TEST_IPM_COLLECTION_FCLIB_FULL
    #   EXTRA_SOURCES data_collection_gfc3d_fclib_full.c test_ipm_gfc3d_1.c DEPS fclib::fclib
    #   HDF5 ON
    #   )


    # ---------------------------------------------------
    # --- Rolling friction contact problem formulation ---
    # ---------------------------------------------------

    begin_tests(src/RollingFrictionContact/test DEPS "SuiteSparse::CXSparse;externals;fclib::fclib")
    new_tests_collection(
      DRIVER rfc3d_test_collection.c.in  FORMULATION rolling_fc3d COLLECTION TEST_FIRST_ORDER_COLLECTION_FCLIB
      EXTRA_SOURCES data_collection_rfc3d_fclib.c test_first_order_rfc3d_1.c)

    new_tests_collection(
      DRIVER grfc3d_test_collection.c.in  FORMULATION grfc3d COLLECTION TEST_IPM_COLLECTION_FCLIB
      EXTRA_SOURCES data_collection_grfc3d_fclib.c test_ipm_grfc3d_1.c
      HDF5 ON
      )

     # new_tests_collection(
     #  DRIVER grfc3d_test_collection.c.in  FORMULATION grfc3d COLLECTION TEST_IPM_COLLECTION_FCLIB_FULL
     #  EXTRA_SOURCES data_collection_grfc3d_fclib_full.c test_ipm_grfc3d_1.c DEPS fclib::fclib
     #  HDF5 ON
     #  )


  endif()

  #===========================================
  # Cohesive Friction Contact tests
  #===========================================
  begin_tests(src/CohesiveFrictionContact/test DEPS "SuiteSparse::CXSparse;externals")
  new_test(NAME cohesive_friction_3d_simple SOURCES test_cohesive_friction_3d_simple.c)
  new_test(NAME cohesive_friction_read_file SOURCES test_read_file.c)
  new_tests_collection(
    DRIVER cohesive_test_collection.c.in FORMULATION cohesive COLLECTION TEST_COHESIVE_NSGS_COLLECTION_1
    EXTRA_SOURCES data_collection_cohesive_1.c test_cohesive_nsgs_1.c)

  #===========================================
  # 2D Friction Contact tests
  #===========================================
  begin_tests(src/FrictionContact/test DEPS "SuiteSparse::CXSparse;externals")
  # test 2D dense, all solvers but enum
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc2d COLLECTION TEST_FC2D_COLLECTION_1
    EXTRA_SOURCES data_collection_fc2d_1.c test_fc2d_1.c)
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc2d COLLECTION TEST_FC2D_COLLECTION_2
    EXTRA_SOURCES data_collection_fc2d_2.c test_fc2d_2.c)

  if (WITH_OPENMP AND WITH_PETSC)

    new_tests_collection(
      DRIVER fc_test_collection_parallel.c.in FORMULATION fc2d COLLECTION TEST_FC2D_PARALLEL_COLLECTION_1
      EXTRA_SOURCES data_collection_fc2d_1.c test_fc2d_parallel.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")

  endif()

  if (WITH_CUDA AND WITH_PETSC)

    new_tests_collection(
      DRIVER fc_test_collection_parallel.c.in FORMULATION fc2d COLLECTION TEST_FC2D_GPU_COLLECTION_1
      EXTRA_SOURCES data_collection_fc2d_1.c test_fc2d_gpu.c DEPS "PkgConfig::PETSC" COMPILE_DEFINITIONS "SICONOS_OMP;SICONOS_PETSC")

  endif()

  # test fc2d dense, for enum solvers. Files from data_collection_fc2d_1.c lead to timeout.
  new_tests_collection(
    DRIVER fc_test_collection.c.in FORMULATION fc2d COLLECTION TEST_FC2D_COLLECTION_ENUM
    EXTRA_SOURCES data_collection_fc2d_enum.c test_fc2d_enum.c)

  #===========================================
  # Plasticity 2D (Mohr-Coulomb)
  #===========================================
  begin_tests(src/Plasticity/test DEPS "SuiteSparse::CXSparse;externals")
  new_test(SOURCES plasticity_2d_read_write_test.c)
  new_test(SOURCES plasticity_2d_simple_solve_test.c)
  new_test(SOURCES test_plasticity_2d_nsgs_generic.c)
  # Von Mises (J2) in cone coordinates: projection, exact local solver, NSGS solvers
  new_test(SOURCES plasticity_2d_vonmises_test.c)
  # Drucker-Prager with cohesion (translation of the problem in plasticity_2d_driver)
  new_test(SOURCES plasticity_2d_cohesion_test.c)
  # Cartesian stress coordinates (change of variables in plasticity_2d_driver)
  new_test(SOURCES plasticity_2d_cartesian_test.c)
  # plane stress Von Mises (ellipsoid rewritten as a ball by plasticity_2d_driver)
  new_test(SOURCES plasticity_2d_plane_stress_test.c)
  # Drucker-Prager one-cone return mapping and semi-smooth Newton
  new_test(SOURCES plasticity_2d_druckerprager_test.c)
  # scaling of the error (as in fc3d_compute_error)
  new_test(SOURCES plasticity_2d_compute_error_test.c)
  # NSGS on Von Mises problems dumped from the FEM strip with a hole (siconos-tutorials)
  new_test(SOURCES plasticity_2d_strip_test.c)
  # global semi-smooth Newton (PLASTICITY_2D_NSN) on the other data files
  new_test(SOURCES plasticity_2d_nsn_test.c)
  # global problem (W, H, q, b) condensed by globalPlasticity_driver: FEM dumps, both Newton
  # systems of PLASTICITY_2D_NSN, W_rr not diagonal, continuation on q
  new_test(SOURCES global_plasticity_test.c)

  # Collection tests using new infrastructure
  new_tests_collection(
    DRIVER plasticity_test_collection.c.in FORMULATION plasticity_2d COLLECTION TEST_NSGS_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c test_nsgs_1.c)

  new_tests_collection(
    DRIVER plasticity_test_collection.c.in FORMULATION plasticity_2d COLLECTION TEST_NSGS_COMPARE
    EXTRA_SOURCES data_collection_1.c test_nsgs_compare.c)

  #===========================================
  # MixedProblems tests
  #===========================================
  begin_tests(src/MixedProblems/test)
  new_test(SOURCES mixed_problem_simple_test.c)
  # Mohr-Coulomb blocks: analytic solutions, coupled non-symmetric problems, footing data
  # of the Plasticity tests compared with the Plasticity NSGS solver.
  new_test(SOURCES mixed_problem_mohr_coulomb_test.c
    COMPILE_DEFINITIONS "PLASTICITY_DATA_DIR=\"${CMAKE_CURRENT_SOURCE_DIR}/src/Plasticity/test/data\"")
  # Friction 2D/3D blocks with several contacts, rolling friction, blocks of different
  # dimensions, dense and sparse storage of M.
  new_test(SOURCES mixed_problem_friction_test.c)
  # Plasticity blocks in Cartesian coordinates (Mandel, Voigt) and plane stress Von Mises:
  # change of variables of mixedProblem_driver, compared with plasticity_2d_driver.
  new_test(SOURCES mixed_problem_plasticity_coordinates_test.c)
  # Global semi-smooth Newton (SICONOS_MIXED_NSN) vs the mixed NSGS and PLASTICITY_2D_NSN
  # Coupled contact + plasticity problems with manufactured solutions (NSGS and Newton)
  new_test(SOURCES mixed_problem_coupled_test.c)
  # Text files of MixedProblem (write / read, all the models)
  new_test(SOURCES mixed_problem_io_test.c)
  new_test(SOURCES mixed_problem_nsn_test.c
    COMPILE_DEFINITIONS "PLASTICITY_DATA_DIR=\"${CMAKE_CURRENT_SOURCE_DIR}/src/Plasticity/test/data\"")
  # Problems dumped from the FEM example BlockOnRoughFloor (siconos-tutorials): stick and
  # slip, collapse load (free mechanism), sticking platen. Collection: SICONOS_MIXED_NSN
  # variants (data_collection_1.c, test_nsn_1.c); solutions: equilibrium, limit load.
  new_tests_collection(
    DRIVER mixed_test_collection.c.in FORMULATION mixed COLLECTION TEST_NSN_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c test_nsn_1.c)
  new_test(SOURCES test_block_on_rough_floor_solutions.c)
  # global problem with frictional contacts and plasticity (GlobalMixedProblem) condensed by
  # globalMixedProblem_driver: FEM dumps with and without contacts, both Newton systems of
  # SICONOS_MIXED_NSN, write / read, continuation on q
  new_test(SOURCES global_mixed_test.c
    COMPILE_DEFINITIONS "PLASTICITY_DATA_DIR=\"${CMAKE_CURRENT_SOURCE_DIR}/src/Plasticity/test/data\"")

  #===========================================
  # Generic mechanical tests
  #===========================================
  begin_tests(src/GenericMechanical/test)

  new_tests_collection(
    DRIVER gmp_test_collection.c.in FORMULATION gmp COLLECTION TEST_NSGS_COLLECTION_1
    EXTRA_SOURCES data_collection_1.c test_solvers_1.c)

  # ----------- Variationnal inequalities solvers tests -----------
  begin_tests(src/VI/test)

  new_test(SOURCES VI_test_collection_1.c)
  new_test(SOURCES VI_fc3d_test_collection_1.c DEPS externals)

  set(SICONOS_VI_SOLVERS
    SICONOS_VI_BOX_QI
    SICONOS_VI_BOX_AVI_LSA
    )
  if(HAVE_PATHFERRIS)
    list(APPEND SICONOS_VI_SOLVERS "SICONOS_VI_BOX_PATH")
  endif()

  if(WARNINGS_LEVEL GREATER 0)
    foreach(SOLVER IN LISTS SICONOS_VI_SOLVERS)
      new_tests_collection(DRIVER VI_ZI1.c.in FORMULATION vi COLLECTION ${SOLVER} SUFFIX I1 )
      new_tests_collection(DRIVER VI_ZIT1.c.in FORMULATION vi COLLECTION ${SOLVER} SUFFIX IT1 )
    endforeach()
  endif()

  # ----------- QP solvers tests -----------
  begin_tests(src/QP/test)

  new_test(NAME ConvexQP_test_collection SOURCES ConvexQP_test.c)

  new_test(NAME ConvexQP_FC3D_test_collection SOURCES  ConvexQP_FC3D_test.c DEPS externals)


  # ----------- AVI solvers tests -----------
  begin_tests(src/AVI/test)

  if(HAS_ONE_LP_SOLVER)
    new_test(NAME AVI_twisting SOURCES implicit_twisting.c)
  endif()

  # ----------- SOCP solvers tests -----------
  begin_tests(src/SOCP/test)
  new_test(SOURCES soclcp_test1.c)
  new_test(SOURCES soclcp_test2.c)
  new_test(SOURCES soclcp_test3.c)
  # timeout on all machines, see
  # http://cdash-bipop.inrialpes.fr/testSummary.php?project=1&name=SOCLCP_test4&date=2015-09-03
  # Feel free to remove this once it is fixed --xhub
  #new_test(SOURCES soclcp_test4.c)
  #new_test(SOURCES soclcp_test5.c)
  new_test(SOURCES fc3d_to_soclcp.c)

  # ---- Extra conf for ${COMPONENT}-tests library ---
  if(TARGET numerics-tests)
    if(MSVC)
      # This part should be reviewed by a windows expert ...
      include(WindowsLibrarySetup)
      windows_library_extra_setup("numerics-tests" "numerics-tests")
    endif()
  endif()

endif()
