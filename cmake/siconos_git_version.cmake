# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Script mode (cmake -DSOURCE_DIR=... -DOUTPUT=... -P siconos_git_version.cmake), run at each
# build by the target siconos_git_version (python/CMakeLists.txt): writes OUTPUT, a python
# module with the git commit the sources were built from, read by siconos.git_version:
#   "<sha> <commit date> [<branch>] <subject>", followed by " + <n> modified files" when tracked
# files differ from the commit. Empty when SOURCE_DIR is not a git work tree. OUTPUT is
# rewritten only when its content changes.

find_package(Git QUIET)
set(git_version "")
if(GIT_FOUND)
  execute_process(
    COMMAND ${GIT_EXECUTABLE} log -1 --date=iso-strict "--format=%H %cd"
    WORKING_DIRECTORY ${SOURCE_DIR}
    OUTPUT_VARIABLE git_log
    RESULT_VARIABLE git_res
    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(git_res EQUAL 0 AND git_log)
    execute_process(
      COMMAND ${GIT_EXECUTABLE} log -1 "--format=%s"
      WORKING_DIRECTORY ${SOURCE_DIR}
      OUTPUT_VARIABLE git_subject
      OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    execute_process(
      COMMAND ${GIT_EXECUTABLE} rev-parse --abbrev-ref HEAD
      WORKING_DIRECTORY ${SOURCE_DIR}
      OUTPUT_VARIABLE git_branch
      OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    execute_process(
      COMMAND ${GIT_EXECUTABLE} status --porcelain --untracked-files=no
      WORKING_DIRECTORY ${SOURCE_DIR}
      OUTPUT_VARIABLE git_status
      OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    set(git_version "${git_log} [${git_branch}] ${git_subject}")
    if(git_status)
      string(REGEX MATCHALL "\n" newlines "${git_status}")
      list(LENGTH newlines n_modified)
      math(EXPR n_modified "${n_modified} + 1")
      string(APPEND git_version " + ${n_modified} modified files")
    endif()
  endif()
endif()

# python string literal: escape backslashes and double quotes
string(REPLACE "\\" "\\\\" git_version "${git_version}")
string(REPLACE "\"" "\\\"" git_version "${git_version}")
set(content "# Generated at build time by cmake/siconos_git_version.cmake: do not edit.\n")
string(APPEND content "git_version = \"${git_version}\"\n")
if(EXISTS ${OUTPUT})
  file(READ ${OUTPUT} old)
else()
  set(old "")
endif()
if(NOT old STREQUAL content)
  file(WRITE ${OUTPUT} "${content}")
endif()
