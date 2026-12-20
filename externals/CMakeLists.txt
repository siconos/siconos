# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.
#
#================================================================
# cmake utilities to build external component
#================================================================

# Component name (i.e. target name)
message("-- Set up for ${PROJECT_NAME}_externals library ...\n")

include(ComponentSetup)

# Fortran part: only the non-free n2qn1 (optim_misc/qnb.f, distance computations of
# mechanics/occ and mechanisms; license not open source). The Fortran ODE solvers (odepack
# LSODAR, Hairer's HEM5) were removed: the event-driven integrator is CvodeOSI (SUNDIALS).
if(WITH_FORTRAN AND WITH_NONFREE_EXTERNALS)
  create_siconos_component(externals_fortran)
  target_include_directories(externals_fortran INTERFACE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/tools>) # For SiconosFortran.h
  target_sources(externals_fortran PRIVATE optim_misc/qnb.f siconos_fortran2c_optim.f90)
  target_compile_definitions(externals_fortran INTERFACE HAS_N2QN1)
  set_property(TARGET externals_fortran PROPERTY LINKER_LANGUAGE Fortran)
  target_compile_options(externals_fortran PRIVATE "-w")
endif()

# Windows stuff --> should probably be reviewed and updated
#include(WindowsExternalsSetup)

# -- create/setup component target --
create_siconos_component(externals)
target_compile_options(externals PRIVATE "-w")
# - lumod part -
target_sources(externals PRIVATE
  SOL/lumod-c/commonlib.c SOL/lumod-c/lumod_dense.c)
# For numerics: 
target_include_directories(externals INTERFACE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/SOL/lumod-c>)

# - sort -
# --- Sort ---
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/sort/sort.h")
  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/sort/sort_common.h")
    set(HAVE_SORT TRUE CACHE INTERNAL "True if sort is available in externals.")
    target_include_directories(externals INTERFACE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/sort>)
    set_source_files_properties(${CMAKE_CURRENT_SOURCE_DIR}/sort/sort.h PROPERTIES COMPILE_OPTIONS "-Wno-unused-function")
    # Required by NumericsSparseMatrix
  endif()
endif()

# --- MA57  ---
# - Extra setup for the component -
if(WITH_MA57) 
  target_sources(externals PRIVATE
    lbl/src/lbl_lib.c
    lbl/src/lbl_mem.c
    lbl/src/ma27_lib.c
    lbl/src/ma57_lib.c)
  get_sources(metisMa57 DIRS lbl/metis4)
  # metis for ma57
  target_sources(externals PRIVATE ${metisMa57_SRCS})
  # find_package(Metis) Metis 5  is not compatible with MA57. We include metis4
  # if(METIS_FOUND)
  #   target_link_libraries(externals PUBLIC Metis::Metis)
  # endif()
  # --> todo: write Find metis for cmake
  target_include_directories(externals PRIVATE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/lbl/include>)
endif()
 
# - Extra setup for the component -
if(GAMSCAPI_FOUND AND CMAKE_DL_LIBS) # needed by GAMS (?). Here or in numerics ?
  target_link_libraries(externals PRIVATE ${CMAKE_DL_LIBS})
endif()


if(TARGET externals_fortran)
  target_link_libraries(externals PUBLIC externals_fortran)
  target_compile_definitions(externals_fortran INTERFACE HAS_FORTRAN)
endif()

set_target_properties(externals PROPERTIES LINKER_LANGUAGE C)
target_compile_features(externals PUBLIC c_std_11)

# externals lib and tests need blas and lapack
target_link_libraries(externals PUBLIC $<BUILD_INTERFACE:BLAS::BLAS>)
target_include_directories(externals PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/blas_lapack>)
if(HAS_MKL_CBLAS)
  target_compile_definitions(externals PRIVATE HAS_MKL_CBLAS) # For SiconosBlas.h only
endif()

# ---- Installation ----
if(TARGET externals_fortran)
  siconos_component_install_setup(externals_fortran NODOC)
endif()
siconos_component_install_setup(externals NODOC)
install(FILES tools/SiconosFortran.h DESTINATION include/siconos)

# - Optional OCE Renderer setup (install only) -
if(WITH_OpenCASCADE)
  include(occ_renderer)
endif()

if(WITH_SERIALIZATION AND INSTALL_EXTERNAL_HEADERS AND NOT WITH_SYSTEM_BOOST_SERIALIZATION)
  install(FILES
    ${CMAKE_CURRENT_SOURCE_DIR}/boost_serialization/boost/serialization/unordered_collections_load_imp.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/boost_serialization/boost/serialization/unordered_collections_save_imp.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/boost_serialization/boost/serialization/unordered_map.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/boost_serialization/boost/serialization/unordered_set.hpp
    DESTINATION include/siconos/boost/serialization)
endif()


# Blas/lapack: check blasint to handle conversions properly in numerics
include(CheckTypeSize)
set(CMAKE_EXTRA_INCLUDE_FILES ${BLAS_INCLUDE_DIR}/${BLAS_HEADER})
check_type_size(blasint SIZEOF_BLASINT LANGUAGE C)
if(NOT HAVE_SIZEOF_BLASINT)
  # reference cblas.h
  check_type_size(CBLAS_INT SIZEOF_BLASINT LANGUAGE C)
endif()

#message("HAVE_BLASINT: ${HAVE_SIZEOF_BLASINT}")
#message("SIZEOF_BLASINT: ${SIZEOF_BLASINT}")
#message("SIZEOF_BLASINT_CODE: ${SIZEOF_BLASINT_CODE}")

if(NOT SIZEOF_BLASINT)
  message(WARNING "Could not detect CBLAS_INT size, defaulting to 32-bit")
  set(SIZEOF_BLASINT 4)
endif()

target_compile_definitions(externals PUBLIC SIZEOF_BLASINT=${SIZEOF_BLASINT})

# --- tests ---
include(externals_tests.cmake)

