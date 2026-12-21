# run_source_link_check.cmake
#
# Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
#
# Copyright (C) 2026 Simon M. Mudd
# SPDX-License-Identifier: AGPL-3.0-or-later
# Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
# See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
#
# Runs a fetch CLI with run_source_link_check over every link it uses:
#   cmake -DEXE=<lsdtt-fetch-*> -DWORK_DIR=<dir> [-DSOURCE_KEY=dem_source]
#         -P run_source_link_check.cmake
# A source whose link is not fine is checked once more: on its own when
# SOURCE_KEY names the parameter that picks one source (lsdtt-fetch-raster:
# dem_source), else the whole check is run again; so one dropped request does
# not fail the test. Fails naming every
# source still not fine after its retry. Prints "LINK CHECK SKIPPED" (the test's
# SKIP_REGULAR_EXPRESSION) when no source answered at all: this machine is
# offline, which says nothing about the links.
foreach(_v EXE WORK_DIR)
    if(NOT DEFINED ${_v})
        message(FATAL_ERROR "run_source_link_check: ${_v} is required")
    endif()
endforeach()
file(MAKE_DIRECTORY "${WORK_DIR}")

# One run of the link check; sets <prefix>_rc and <prefix>_out.
function(_link_check prefix param_name param_text)
    file(WRITE "${WORK_DIR}/${param_name}.param" "${param_text}")
    execute_process(COMMAND "${EXE}" "${WORK_DIR}/" "${param_name}.param"
                    WORKING_DIRECTORY "${WORK_DIR}"
                    RESULT_VARIABLE _rc OUTPUT_VARIABLE _out ERROR_VARIABLE _err)
    set(${prefix}_rc "${_rc}" PARENT_SCOPE)
    set(${prefix}_out "${_out}${_err}" PARENT_SCOPE)
endfunction()

# The table rows: "<source> | <url> | <outcome> | <status> | <ms>".
set(_row_regex "([a-z0-9_]+) \\| [^|\n]+ \\| (fine|stale|offline|not_judged) \\| [0-9]+ \\| [0-9]+")

_link_check(all link_check_all "run_source_link_check: true\n")
message(STATUS "${all_out}")
if(all_rc EQUAL 0)
    return()
endif()

string(REGEX MATCHALL "${_row_regex}" _rows "${all_out}")
if(NOT _rows)
    message(FATAL_ERROR "run_source_link_check: exit ${all_rc} and no table rows")
endif()

set(_n_rows 0)
set(_n_offline 0)
set(_failed "")
foreach(_row IN LISTS _rows)
    string(REGEX MATCH "${_row_regex}" _m "${_row}")
    set(_source "${CMAKE_MATCH_1}")
    set(_outcome "${CMAKE_MATCH_2}")
    math(EXPR _n_rows "${_n_rows} + 1")
    if(_outcome STREQUAL "fine")
        continue()
    endif()
    if(_outcome STREQUAL "offline")
        math(EXPR _n_offline "${_n_offline} + 1")
    endif()
    # The retry: this source alone.
    if(DEFINED SOURCE_KEY AND NOT SOURCE_KEY STREQUAL "")
        _link_check(one "link_check_${_source}"
                    "run_source_link_check: true\n${SOURCE_KEY}: ${_source}\n")
    else()
        _link_check(one "link_check_${_source}" "run_source_link_check: true\n")
    endif()
    message(STATUS "retry ${_source} (was ${_outcome}):\n${one_out}")
    if(NOT one_rc EQUAL 0)
        string(REGEX MATCH "${_source} \\| [^|\n]+ \\| ([a-z_]+) \\| ([0-9]+)" _m "${one_out}")
        list(APPEND _failed "${_source}: ${CMAKE_MATCH_1}, HTTP ${CMAKE_MATCH_2} (first run ${_outcome})")
    endif()
endforeach()

if(_n_offline EQUAL _n_rows)
    message(STATUS "LINK CHECK SKIPPED: no source answered (this machine is offline)")
    return()
endif()
if(_failed)
    string(REPLACE ";" "\n  " _msg "${_failed}")
    message(FATAL_ERROR "run_source_link_check: not fine after one retry:\n  ${_msg}")
endif()
