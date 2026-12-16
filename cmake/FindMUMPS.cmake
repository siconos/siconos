# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
#[=======================================================================[.rst:
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.
FindMUMPS
-----------

Find mumps libraries and headers

Usage :

find_package(MUMPS REQUIRED  COMPONENTS <name>)
target_link_libraries(yourlib PRIVATE MUMPS::MUMPS)

with name among :
- SEQ for sequential version of mumps
- PAR for paralle version

If COMPONENTS is not set, SEQ version is searched.
Warning : do not use several components in your build.

Notice that some extra libs are also searched for : ptscotch scotch metis pord.

Set MUMPS_ROOT=<where mumps is installed>
if it's not in a "classic" place or if you want a specific version

header : dmumps_c.h
libs : see MUMPS_NAME var below.

#]=======================================================================]

include(FindPackageHandleStandardArgs)

list(LENGTH MUMPS_FIND_COMPONENTS nb_comp)
if(nb_comp GREATER 1)
  message(FATAL_ERROR "Try to find several MUMPS conflicting components : ${MUMPS_FIND_COMPONENTS}.")
endif()
if(NOT MUMPS_FIND_COMPONENTS)
  set(MUMPS_FIND_COMPONENTS SEQ)
endif()

if(${MUMPS_FIND_COMPONENTS} STREQUAL SEQ)
  set(__MUMPS_NAMES dmumps_seq dmumps)
  set(__SUFFIX seq)
  # on debian systems one may have mumps+[pt]scotch packages also
  set(__MUMPS_COMMON_NAMES mumps_common_seq mumps_common)
elseif(${MUMPS_FIND_COMPONENTS} STREQUAL PAR)
  set(__MUMPS_NAMES dmumps_ptscotch dmumps_scotch dmumps)
  set(__MUMPS_COMMON_NAMES mumps_common_ptscotch mumps_common_scotch mumps_common)
else()
  message(FATAL_ERROR "Unknown MUMPS component ${MUMPS_FIND_COMPONENTS}. Search failed.")
endif()



if(NOT MUMPS_ROOT)
  set(MUMPS_ROOT $ENV{MUMPS_ROOT})
endif()

# Try to help find_package process (pkg-config ...)
set_find_package_hints(NAME MUMPS MODULE mumps)

find_path(MUMPS_INCLUDE_DIR NAMES dmumps_c.h
  PATH_SUFFIXES include mumps mumps${__SUFFIX}
  ${_MUMPS_INC_SEARCH_OPTS}
  )

if(NOT MUMPS_LIBRARIES)
  find_library(MUMPS_LIBRARY NAMES ${__MUMPS_NAMES}
    ${_MUMPS_SEARCH_OPTS}
    PATH_SUFFIXES lib lib64)
  if(MUMPS_LIBRARY)
    list(APPEND MUMPS_LIBRARIES ${MUMPS_LIBRARY})
  endif()
  find_library(MUMPS_COMMON_LIBRARY NAMES ${__MUMPS_COMMON_NAMES}
    ${_MUMPS_SEARCH_OPTS}
    PATH_SUFFIXES lib lib64)
  if(MUMPS_COMMON_LIBRARY)
    list(APPEND MUMPS_LIBRARIES ${MUMPS_COMMON_LIBRARY})
  endif()
endif()

# -- Library setup --
find_package_handle_standard_args(MUMPS
  REQUIRED_VARS MUMPS_LIBRARIES MUMPS_INCLUDE_DIR)

# Sequential MUMPS: its MPI stub (mpi.h of libseq) must be found before any real mpi.h of the
# same prefix (conda-forge mumps-seq: include/mumps_seq/mpi.h, next to OpenMPI's
# include/mpi.h). MUMPS_SEQ_MPI_INCLUDE_DIR, when found, is to be put first (-I, BEFORE) by
# the users of MUMPS::MUMPS.
if(${MUMPS_FIND_COMPONENTS} STREQUAL SEQ AND MUMPS_INCLUDE_DIR)
  find_path(MUMPS_SEQ_MPI_INCLUDE_DIR NAMES mpi.h
    HINTS ${MUMPS_INCLUDE_DIR}/mumps_seq ${MUMPS_INCLUDE_DIR}/libseq ${MUMPS_INCLUDE_DIR}/mpiseq
    NO_DEFAULT_PATH)
endif()

# Extras
set(extras_libs ptscotch scotch metis pord${__SUFFIX})
foreach(extra IN LISTS extras_libs)
  find_library(MUMPS_${extra}_LIBRARY NAMES ${extra}
    ${_MUMPS_SEARCH_OPTS}
    PATH_SUFFIXES lib lib64)
  if(MUMPS_${extra}_LIBRARY)
    list(APPEND ${MUMPS_LIBRARIES} ${MUMPS_${extra}_LIBRARY})
  endif()

endforeach()

if(MUMPS_FOUND)

  if(NOT TARGET MUMPS::MUMPS)
    add_library(MUMPS::MUMPS IMPORTED INTERFACE)
    set_property(TARGET MUMPS::MUMPS PROPERTY INTERFACE_LINK_LIBRARIES ${MUMPS_LIBRARIES})
    if(MUMPS_INCLUDE_DIR)
      set_target_properties(MUMPS::MUMPS PROPERTIES
        INTERFACE_INCLUDE_DIRECTORIES "${MUMPS_INCLUDE_DIR}")
    endif()
  endif()
endif()
