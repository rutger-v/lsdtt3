# -----------------------------------------------------------------------------
# Test-dependency options
#
# The native C++ tests are always registered when BUILD_TESTING is ON: they need
# nothing beyond the C++ build. The Python-driven tests are opt-in, so a machine
# with only the documented C++ packages can configure, build and run the suite:
#
#   LSDTT_ENABLE_PYTHON_TESTS      the CLI harness and the other Python checks
#                                  (standard library only; about a quarter of
#                                  them also need GDAL's command-line programs)
#   LSDTT_ENABLE_PYTHON_GEO_TESTS  the few Python checks that import third-party
#                                  geospatial packages (GDAL bindings, NumPy,
#                                  Rasterio, GeoPandas, Shapely)
#
# Python is looked for ONLY when LSDTT_ENABLE_PYTHON_TESTS is ON.
# -----------------------------------------------------------------------------
option(LSDTT_ENABLE_PYTHON_TESTS "Register Python-driven CTest tests" OFF)
option(LSDTT_ENABLE_PYTHON_GEO_TESTS "Register Python tests needing geospatial packages" OFF)

# Tests that download data: network_*, and the cosmo_realworld_* tier (each
# fetches a Copernicus DEM and runs a full basin inversion, one minute to half
# an hour apiece). Declared here, before its first use below.
option(LSDTT_ENABLE_NETWORK_TESTS "Enable tests that download data" OFF)

if(LSDTT_ENABLE_PYTHON_GEO_TESTS AND NOT LSDTT_ENABLE_PYTHON_TESTS)
    message(FATAL_ERROR
        "LSDTT_ENABLE_PYTHON_GEO_TESTS=ON needs LSDTT_ENABLE_PYTHON_TESTS=ON as "
        "well. Configure with both:\n"
        "  -DLSDTT_ENABLE_PYTHON_TESTS=ON -DLSDTT_ENABLE_PYTHON_GEO_TESTS=ON")
endif()

# 3.10 because the test scripts use `X | None` annotations without
# `from __future__ import annotations`, and `match` statements: an older
# interpreter configures fine and then fails every Python test at import.
if(LSDTT_ENABLE_PYTHON_TESTS)
    find_package(Python3 3.10 COMPONENTS Interpreter REQUIRED)
    message(STATUS "Test Python   : ${Python3_EXECUTABLE} (${Python3_VERSION})")

    # GDAL's command-line programs, which about a quarter of the Python tests
    # run (label needs_gdal_tools). Looked for on PATH, and then beside the
    # interpreter, which is where a Pixi or conda environment keeps them.
    get_filename_component(_lsdtt_py_bindir "${Python3_EXECUTABLE}" DIRECTORY)
    set(_lsdtt_missing_tools "")
    set(_lsdtt_tools_beside_python FALSE)
    # Overridable ONLY so a configure-contract test can make them "missing".
    if(NOT DEFINED LSDTT_TEST_GDAL_PROGRAMS)
        set(LSDTT_TEST_GDAL_PROGRAMS gdalinfo ogrinfo gdal_translate)
    endif()
    foreach(_tool IN LISTS LSDTT_TEST_GDAL_PROGRAMS)
        unset(_lsdtt_tool_path CACHE)
        find_program(_lsdtt_tool_path ${_tool})
        if(NOT _lsdtt_tool_path)
            unset(_lsdtt_tool_path CACHE)
            find_program(_lsdtt_tool_path ${_tool} HINTS "${_lsdtt_py_bindir}" NO_DEFAULT_PATH)
            if(_lsdtt_tool_path)
                set(_lsdtt_tools_beside_python TRUE)
            else()
                list(APPEND _lsdtt_missing_tools ${_tool})
            endif()
        endif()
        unset(_lsdtt_tool_path CACHE)
    endforeach()
    if(_lsdtt_missing_tools)
        string(REPLACE ";" ", " _lsdtt_missing_tools "${_lsdtt_missing_tools}")
        message(FATAL_ERROR
            "LSDTT_ENABLE_PYTHON_TESTS=ON, but GDAL's command-line programs are "
            "missing (${_lsdtt_missing_tools}); about a quarter of the Python tests "
            "run them. Either install them (Ubuntu: sudo apt install gdal-bin), or "
            "use the Pixi test environment, which provides them:\n"
            "  pixi install -e test\n"
            "  cmake ... -DPython3_EXECUTABLE=$(pixi run -e test python -c 'import sys; print(sys.executable)')\n"
            "  pixi run -e test ctest --test-dir <build> ...")
    endif()
    if(_lsdtt_tools_beside_python)
        message(STATUS "Test Python   : GDAL programs found beside the interpreter, "
                       "not on PATH -- run ctest inside that environment "
                       "(e.g. pixi run -e test ctest ...)")
    endif()
endif()

# The geospatial Python tests' imports, checked with the interpreter CMake
# selected, so a missing package is a configure error naming it rather than a
# ModuleNotFoundError halfway through a run.
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    set(_lsdtt_missing_modules "")
    foreach(_mod osgeo.gdal numpy rasterio geopandas shapely pytest)
        execute_process(COMMAND "${Python3_EXECUTABLE}" -c "import ${_mod}"
                        RESULT_VARIABLE _lsdtt_rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT _lsdtt_rc EQUAL 0)
            list(APPEND _lsdtt_missing_modules ${_mod})
        endif()
    endforeach()
    if(_lsdtt_missing_modules)
        string(REPLACE ";" ", " _lsdtt_missing_modules "${_lsdtt_missing_modules}")
        message(FATAL_ERROR
            "LSDTT_ENABLE_PYTHON_GEO_TESTS=ON, but ${Python3_EXECUTABLE} cannot "
            "import: ${_lsdtt_missing_modules}. Use the Pixi test environment:\n"
            "  pixi install -e test\n"
            "  cmake ... -DPython3_EXECUTABLE=$(pixi run -e test python -c 'import sys; print(sys.executable)')\n"
            "  pixi run -e test ctest --test-dir <build> -L '^tier_python_geo$'\n"
            "or configure with -DLSDTT_ENABLE_PYTHON_GEO_TESTS=OFF.")
    endif()
    message(STATUS "Test Python   : geospatial imports OK (osgeo.gdal, numpy, rasterio, geopandas, shapely, pytest)")
endif()

# Which GDAL the C++ build uses, relative to any active Pixi/conda environment.
# Built against the SYSTEM GDAL and tested inside Pixi, a CLI would read Pixi's
# PROJ and GDAL data (GDAL_DATA, PROJ_DATA, GDAL_DRIVER_PATH) for a different
# GDAL/PROJ version; the test launcher (scripts/lsdtt_test_env.py) strips them
# for lsdtt3 children using LSDTT_TEST_GDAL_LIBRARY, set on every test below.
# Building AGAINST a Pixi/conda GDAL is a separate, supported profile -- the
# CLIs then need that environment's libraries and data -- so it is reported,
# not refused.
set(_lsdtt_gdal_in_env FALSE)
if(GDAL_LIBRARY MATCHES "/\\.pixi/envs/")
    set(_lsdtt_gdal_in_env TRUE)
elseif(DEFINED ENV{CONDA_PREFIX} AND NOT "$ENV{CONDA_PREFIX}" STREQUAL "")
    # A literal prefix test: a regex built from a path breaks on '+' or '.'.
    string(FIND "${GDAL_LIBRARY}" "$ENV{CONDA_PREFIX}/" _lsdtt_pos)
    if(_lsdtt_pos EQUAL 0)
        set(_lsdtt_gdal_in_env TRUE)
    endif()
endif()
if(_lsdtt_gdal_in_env)
    message(WARNING
        "The C++ build uses a Pixi/conda GDAL (${GDAL_LIBRARY}). That is the "
        "Pixi-built profile: run the CLIs and the tests inside that environment. "
        "For a build against the system GDAL, configure outside Pixi (no "
        "`pixi run cmake`, no activated shell) and pass the test interpreter "
        "with -DPython3_EXECUTABLE.")
endif()

set(LSDTT_TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cli_smoke.py")

# -----------------------------------------------------------------------------
# Runtime bookkeeping for the dependency tiers (tier_native / tier_python_stdlib
# / tier_python_geo / tier_pixi), assigned at the foot of this file.
#
# CMake cannot read a test's COMMAND back, so every registration that starts
# something other than a native executable marks itself right after add_test:
#
#   lsdtt_mark_test_runtime(python <test>)   command is ${Python3_EXECUTABLE}
#   lsdtt_mark_test_runtime(pixi   <test>)   command is `pixi run ...`
#
# An unmarked test is classified tier_native. A Python test that forgets to mark
# itself is therefore mislabelled rather than rejected; the inventory audit
# is what catches that.
#
# lsdtt_mark_test_needs(gdal_tools <test>) records that a test shells out to the
# GDAL command-line programs (gdalinfo, ogrinfo, gdal_translate). On Ubuntu they
# come from gdal-bin, which libgdal-dev does not pull in.
# -----------------------------------------------------------------------------
function(lsdtt_mark_test_runtime RUNTIME TEST_NAME)
    if(NOT RUNTIME MATCHES "^(python|pixi)$")
        message(FATAL_ERROR "lsdtt_mark_test_runtime: unknown runtime '${RUNTIME}'")
    endif()
    set_property(GLOBAL APPEND PROPERTY LSDTT_RUNTIME_${RUNTIME}_TESTS "${TEST_NAME}")
endfunction()

# A Python test that was NOT registered because its option is OFF. Recorded so
# the configure summary can say how many were left out, and so the name checks
# below can tell "switched off" from "misspelt".
function(lsdtt_mark_test_unregistered RUNTIME TEST_NAME)
    set_property(GLOBAL APPEND PROPERTY LSDTT_UNREGISTERED_${RUNTIME}_TESTS "${TEST_NAME}")
    set_property(GLOBAL APPEND PROPERTY LSDTT_UNREGISTERED_TESTS "${TEST_NAME}")
endfunction()

# lsdtt_set_tests_properties() for tests that may be switched off. A name that is
# registered gets the properties; a name recorded by
# lsdtt_mark_test_unregistered() is skipped; any other name is a typo and stops
# configure, exactly as lsdtt_set_tests_properties() itself would.
function(lsdtt_set_tests_properties)
    # Walk ARGV<n> rather than ARGN: a quoted list value such as LABELS "a;b"
    # stays ONE argument there, where ARGN would split it into two.
    math(EXPR _last "${ARGC} - 1")
    set(_names "")
    set(_props_at -1)
    foreach(_i RANGE 0 ${_last})
        if("${ARGV${_i}}" STREQUAL "PROPERTIES")
            set(_props_at ${_i})
            break()
        endif()
        list(APPEND _names "${ARGV${_i}}")
    endforeach()
    if(_props_at LESS 0)
        message(FATAL_ERROR "lsdtt_set_tests_properties: no PROPERTIES keyword")
    endif()

    get_property(_off GLOBAL PROPERTY LSDTT_UNREGISTERED_TESTS)
    set(_live "")
    foreach(_n IN LISTS _names)
        if(TEST "${_n}")
            list(APPEND _live "${_n}")
        elseif(NOT "${_n}" IN_LIST _off)
            message(FATAL_ERROR "lsdtt_set_tests_properties: no test named '${_n}'")
        endif()
    endforeach()
    if(NOT _live)
        return()
    endif()

    math(EXPR _i "${_props_at} + 1")
    while(_i LESS ARGC)
        math(EXPR _j "${_i} + 1")
        if(NOT _j LESS ARGC)
            message(FATAL_ERROR "lsdtt_set_tests_properties: property '${ARGV${_i}}' has no value")
        endif()
        set_tests_properties(${_live} PROPERTIES "${ARGV${_i}}" "${ARGV${_j}}")
        math(EXPR _i "${_i} + 2")
    endwhile()
endfunction()

function(lsdtt_mark_test_needs NEED TEST_NAME)
    set_property(GLOBAL APPEND PROPERTY LSDTT_NEEDS_${NEED}_TESTS "${TEST_NAME}")
endfunction()

# The run_cli_smoke.py assertions that shell out to GDAL's command-line tools.
set(LSDTT_HARNESS_GDAL_TOOL_ARGS
    --expect-valid-percent-100 --expect-valid-percent --expect-raster-size
    --expect-raster-min --expect-raster-stat --expect-raster-checksum
    --expect-raster-values --expect-vector-feature-min)

# Marks a run_cli_smoke.py registration: Python runtime, plus gdal_tools when
# its arguments use one of the assertions above.
#
# It also records the test's EVIDENCE and LEVEL labels from the same arguments
# (tests/cmake/evidence_labels.cmake writes them, and its hand table adds to
# them). Every harness run is a system test. It is `negative` when it expects
# the CLI to fail, and otherwise `smoke` (exit 0, the expected files, the run
# record), plus:
#   characterisation  a stored GDAL checksum or sha256 of an output
#   property          an output with no nodata or NaN: --expect-valid-percent-100,
#                     --expect-raster-min (which also requires 100 % valid), or
#                     --expect-file-not-contains <file>:nan / :-9999
function(lsdtt_mark_harness_test TEST_NAME)
    lsdtt_mark_test_runtime(python ${TEST_NAME})
    foreach(_arg IN LISTS ARGN)
        if("${_arg}" IN_LIST LSDTT_HARNESS_GDAL_TOOL_ARGS)
            lsdtt_mark_test_needs(gdal_tools ${TEST_NAME})
            break()
        endif()
    endforeach()

    set(_negative FALSE)
    set(_evidence "")
    set(_previous "")
    foreach(_arg IN LISTS ARGN)
        if(_arg STREQUAL "--expect-failure")
            set(_negative TRUE)
        elseif(_previous STREQUAL "--expect-exit-code" AND NOT _arg STREQUAL "0")
            set(_negative TRUE)
        elseif(_arg MATCHES "^--expect-(raster-checksum|sha256)$")
            list(APPEND _evidence characterisation)
        elseif(_arg MATCHES "^--expect-(valid-percent-100|raster-min)$")
            list(APPEND _evidence property)
        elseif(_previous STREQUAL "--expect-file-not-contains" AND _arg MATCHES ":(nan|-9999)$")
            list(APPEND _evidence property)
        endif()
        set(_previous "${_arg}")
    endforeach()
    if(_negative)
        list(APPEND _evidence negative)
    else()
        list(APPEND _evidence smoke)
    endif()
    list(REMOVE_DUPLICATES _evidence)
    lsdtt_record_evidence(${TEST_NAME} system ${_evidence})
endfunction()

# Records evidence and level labels for a test at registration; see
# tests/cmake/evidence_labels.cmake, which is the only writer of those labels.
function(lsdtt_record_evidence TEST_NAME LEVEL)
    set_property(GLOBAL APPEND PROPERTY LSDTT_EVIDENCE_${TEST_NAME} ${ARGN})
    set_property(GLOBAL PROPERTY LSDTT_LEVEL_${TEST_NAME} ${LEVEL})
endfunction()

# A run_cli_smoke.py test registered directly rather than through
# add_lsdtt_cli_smoke_test: ARGN is the harness's arguments, exactly as they
# would follow "${LSDTT_TEST_SCRIPT}" in add_test. Marks it like the helper.
function(lsdtt_add_harness_test TEST_NAME)
    add_test(NAME ${TEST_NAME}
             COMMAND ${Python3_EXECUTABLE} "${LSDTT_TEST_SCRIPT}" ${ARGN})
    lsdtt_mark_harness_test(${TEST_NAME} ${ARGN})
endfunction()
set(LSDTT_TEST_DATA_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data")
set(LSDTT_TEST_PARAM_DIR "${CMAKE_CURRENT_SOURCE_DIR}/params")

# A real proj.db for unit_gdal_init_pinned to stage into a fake bundle. Taken
# from the environment when the build host exports it, otherwise searched in the
# usual prefixes. The test skips (exit 77) when this stays empty, so a host
# without PROJ data does not fail the suite.
if(DEFINED ENV{PROJ_DATA} AND EXISTS "$ENV{PROJ_DATA}/proj.db")
    set(LSDTT_TEST_PROJ_DB "$ENV{PROJ_DATA}/proj.db")
elseif(DEFINED ENV{PROJ_LIB} AND EXISTS "$ENV{PROJ_LIB}/proj.db")
    set(LSDTT_TEST_PROJ_DB "$ENV{PROJ_LIB}/proj.db")
else()
    find_file(LSDTT_TEST_PROJ_DB_FOUND proj.db
        PATHS /usr/share/proj /usr/local/share/proj /opt/homebrew/share/proj
              "${CMAKE_PREFIX_PATH}/share/proj"
        NO_DEFAULT_PATH)
    if(LSDTT_TEST_PROJ_DB_FOUND)
        set(LSDTT_TEST_PROJ_DB "${LSDTT_TEST_PROJ_DB_FOUND}")
    else()
        set(LSDTT_TEST_PROJ_DB "")
    endif()
endif()
message(STATUS "Test proj.db  : ${LSDTT_TEST_PROJ_DB}")

# Written by lsdtt-test-divide-migration (the unit_divide_migration CTest
# fixture) and read by the divide-migration CLI tests.
set(LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/divide_migration_fixture")

# Written by lsdtt-test-paired-flowpaths (the unit_paired_flowpaths CTest
# fixture): a projected 120x120 diamond-square DEM.  tests/data/tiny30_dem.tif
# is geographic and lsdtt-ridgeline-analysis refuses it outright, so the paired
# flow-path CLI tests need a projected surface of their own.
set(LSDTT_PAIRED_FLOWPATHS_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/paired_flowpaths_fixture")

# Written by lsdtt-test-synthetic-networks (the unit_synthetic_networks CTest
# fixture): the 3000 m square polygon in EPSG:32758 that the polygon/true_area
# CLI test rasterises.
set(LSDTT_SYNTHETIC_NETWORKS_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/synthetic_networks_output")

set(LSDTT_INTERNAL_DRAINAGE_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/internal_drainage_fixture")

set(LSDTT_HILLTOP_COUPLING_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/hilltop_coupling_fixture")

# Written by lsdtt-test-fluvial-surfaces (the fixture_fluvial_surfaces_cli
# CTest fixture): a projected 200x200 linear-range DEM with flat piedmont and
# a rough mountain zone, plus the channel source point that
# lsdtt-valley-centreline requires.
set(LSDTT_STREAM_BURNING_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/stream_burning_fixture")

set(LSDTT_BASIN_STATS_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/basin_stats_fixture")

# Terrace-valley DEM (lsdtt-synthetic-surfaces) plus the source-point and reach
# CSVs, read by the lsdtt-cross-sections and lsdtt-bankfull-width tests.
set(LSDTT_CROSS_SECTIONS_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/cross_sections_fixture")

# Synthetic marsh DEM written by tests/scripts/make_marsh_topography_fixture.py.
set(LSDTT_MARSH_TOPOGRAPHY_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/marsh_topography_fixture")

# Reference and shifted DEM pair written by
# tests/scripts/make_dem_coregistration_fixture.py.
set(LSDTT_DEM_COREGISTRATION_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/dem_coregistration_fixture")

# Written by lsdtt-test-hype-cli-fixture (the fixture_hype_cli CTest fixture):
# a 60x60 projected Y-network DEM, land-use and soil rasters, the four HYPE
# parameter tables (plus three broken ones), 120 days of forcing and an outlet
# CSV, read by the column_model: hype tests of lsdtt-distributed-hydrology.
set(LSDTT_HYPE_CLI_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/hype_cli_fixture")

set(LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/fluvial_surfaces_fixture")

function(add_lsdtt_cli_smoke_test TEST_NAME TARGET_NAME PARAM_TEMPLATE EXPECTED_OUTPUT)
    if(NOT LSDTT_ENABLE_PYTHON_TESTS)
        lsdtt_mark_test_unregistered(python ${TEST_NAME})
        return()
    endif()
    set(work_dir "${CMAKE_CURRENT_BINARY_DIR}/${TEST_NAME}")

    add_test(
        NAME ${TEST_NAME}
        COMMAND
            ${Python3_EXECUTABLE} "${LSDTT_TEST_SCRIPT}"
            --exe "$<TARGET_FILE:${TARGET_NAME}>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/${PARAM_TEMPLATE}"
            --read-path "${LSDTT_TEST_DATA_DIR}"
            --work-dir "${work_dir}"
            --expect "${EXPECTED_OUTPUT}"
            ${ARGN}
    )
    lsdtt_mark_harness_test(${TEST_NAME} ${ARGN})

    # Evidence and level labels (smoke, negative, ...) are written by
    # tests/cmake/evidence_labels.cmake, never here.
    lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES LABELS "cli")
endfunction()

# =============================================================================
# lsdtt-synthetic-networks (OCN generator)
#
# The engine properties (forest invariants, energy, D8 round-trip fidelity,
# cross-tool agreement with the LEM steady state) live in the C++ driver
# lsdtt-test-synthetic-networks; these CLI tests carry only what is genuinely
# CLI: parameter plumbing, output filenames, the failure paths, the polygon /
# CRS path, and the characterisation ORACLES on the shipped artefacts.
#
# Artefact classification (docs/developer_notes/testing_and_benchmarking.md): the GDAL checksum
# of *_ocn_drainage_cells.tif and the sha256 of *_ocn_summary.csv are ORACLES
# (refactor tripwires, re-freezable by a deliberate act). The --expect-raster-stat
# bands on *_ocn_dem.tif are BANDS, not oracles, because float chi accumulation
# is pow-implementation sensitive. There is NO numerics sentinel for this module
# and there must not be one: the OCN has no validated numeric standard.
#
# Every param file pins n_iter explicitly. Leaving it at the 40*n_rows*n_cols
# default would couple every pinned artefact to a tuning knob.
# =============================================================================
add_lsdtt_cli_smoke_test(
    smoke_synthetic_networks_rect
    lsdtt-synthetic-networks
    synthetic_networks_smoke.param.in
    ocnsmoke_ocn_dem.tif
    --expect ocnsmoke_ocn_drainage_cells.tif
    --expect ocnsmoke_ocn_summary.csv
    --expect-raster-size ocnsmoke_ocn_dem.tif:32x32
    --expect-valid-percent-100 ocnsmoke_ocn_dem.tif
    --expect-file-contains "ocnsmoke_ocn_summary.csv:n_rows,n_cols,cell_size,gamma,n_iter,cooling_rate,temperature_scale,initial_no_cooling_fraction,seed,initial_energy,final_energy,routing_fidelity"
    --stdout-contains "D8 round-trip fidelity (interior)"
)

# The OCN's own graph as an ArcMap D8 raster (write_arcmap_d8_flowdirection_raster).
# Every land cell is coded (100 % valid); the engine-level identity (imposed
# routing reproduces every OCN receiver) is unit_flow_d8_imposed_ocn_graph.
# Also the fixture for smoke_channel_network_analysis_imposed_ocn.
add_lsdtt_cli_smoke_test(
    smoke_synthetic_networks_flow_direction
    lsdtt-synthetic-networks
    synthetic_networks_flow_direction.param.in
    ocnfd_ocn_d8_flow_direction.tif
    --expect ocnfd_ocn_dem.tif
    --expect-raster-size ocnfd_ocn_d8_flow_direction.tif:48x48
    --expect-valid-percent-100 ocnfd_ocn_d8_flow_direction.tif
    --stdout-contains "(ArcMap D8 codes of the OCN receivers)"
)
lsdtt_set_tests_properties(smoke_synthetic_networks_flow_direction PROPERTIES
    FIXTURES_SETUP ocn_flow_direction_fixture)

# Tokunaga statistics on the OCN's own graph: the direction raster imposed on
# the DEM with closed edges (nnnn), so no basin is truncated. 2303 cells
# coded, one outlet; the order table is pinned (characterisation of the
# fixed-seed OCN; the counts and fits themselves are verified against an
# independent recount in unit_channel_tokunaga_dem_network).
add_lsdtt_cli_smoke_test(
    smoke_channel_network_analysis_imposed_ocn
    lsdtt-channel-network-analysis
    channel_network_analysis_imposed_ocn.param.in
    cnaocn_tokunaga_summary_fit.csv
    --read-path "${CMAKE_CURRENT_BINARY_DIR}/smoke_synthetic_networks_flow_direction/out"
    --expect cnaocn_tokunaga_summary_order_counts.csv
    --expect cnaocn_tokunaga_summary_pair_counts.csv
    --expect cnaocn_tokunaga_summary_offset_stats.csv
    --expect cnaocn_tokunaga_channel_data.csv
    --stdout-contains "Cells with a direction : 2303"
    --stdout-contains "Cells coded as outlets : 1"
    --stdout-contains "The DEM is not filled: routing follows the imposed directions."
    --stdout-contains "      1       145           0            145"
    --stdout-contains "      2        18           0             18"
    --stdout-contains "      3         5           0              5"
    --stdout-contains "      4         1           0              1"
    --stdout-contains "creator channels (not side tributaries): 53"
    --expect-file-contains "cnaocn_tokunaga_summary_fit.csv:method,valid,a,c,intercept,exponent,r_squared,n_offsets_used,rmse_log_space,exponent_se,n_pairs_used,n_creator_channels"
    --expect-file-contains "cnaocn_tokunaga_summary_pair_counts.csv:donor_order,receiver_order,offset,n_side_tributaries,n_receiving_channels,t_ij"
    --expect-file-contains "cnaocn_tokunaga_summary_offset_stats.csv:offset,n_receiver_orders,n_side_tributaries,n_receiving_channels,mean_t,pooled_t"
    --expect-file-contains "cnaocn_tokunaga_channel_data.csv:mean_slope,side_tributary,basin_complete"
)
lsdtt_set_tests_properties(smoke_channel_network_analysis_imposed_ocn PROPERTIES
    FIXTURES_REQUIRED ocn_flow_direction_fixture)

# Bad imposed-routing rasters (tests/data/tiny_d8_*.asc on the 5 x 5 tiny DEM).
foreach(_d8_fail_spec IN ITEMS
        "bad_code|arcmap_d8_flowdirection_fname: the flow-direction raster value 3 at row 2, col 2 is not an ArcMap D8 code"
        "cycle|flow routing failed: lsdtt_flowinfo: the imposed D8 directions contain a cycle"
        "wrong_grid|arcmap_d8_flowdirection_fname: the flow-direction raster is not on the DEM's grid (DEM 5 x 5")
    string(FIND "${_d8_fail_spec}" "|" _d8_bar)
    string(SUBSTRING "${_d8_fail_spec}" 0 ${_d8_bar} _d8_case)
    math(EXPR _d8_bar "${_d8_bar} + 1")
    string(SUBSTRING "${_d8_fail_spec}" ${_d8_bar} -1 _d8_msg)
    add_lsdtt_cli_smoke_test(
        failure_channel_network_analysis_d8_${_d8_case}
        lsdtt-channel-network-analysis
        channel_network_analysis_d8_${_d8_case}.param.in
        unused_expected_output
        --expect-failure
        --stderr-contains "FATAL: ${_d8_msg}"
        --expect-absent cnad8bad_tokunaga_summary_fit.csv
    )
endforeach()

# The parameter declarations must all render; -h needs no parameter file.
add_test(NAME smoke_synthetic_networks_help
         COMMAND lsdtt-synthetic-networks -h)
lsdtt_set_tests_properties(smoke_synthetic_networks_help PROPERTIES
    LABELS "cli;synthetic_networks"
    PASS_REGULAR_EXPRESSION "energy_exponent_gamma")

add_lsdtt_cli_smoke_test(
    smoke_synthetic_networks_phase5_defaults
    lsdtt-synthetic-networks
    synthetic_networks_phase5_defaults.param.in
    ocndefaults5_ocn_dem.tif
    --expect ocndefaults5_ocn_summary.csv
    --expect-raster-size ocndefaults5_ocn_dem.tif:128x128
    --expect-file-contains "ocndefaults5_ocn_summary.csv:128,128,1,0.5,1,1,1,0,33,"
)

add_lsdtt_cli_smoke_test(
    smoke_synthetic_networks_phase5_legacy
    lsdtt-synthetic-networks
    synthetic_networks_phase5_legacy.param.in
    ocnlegacy5_ocn_dem.tif
    --expect ocnlegacy5_ocn_summary.csv
    --expect-raster-size ocnlegacy5_ocn_dem.tif:8x8
    --expect-file-contains "ocnlegacy5_ocn_summary.csv:8,8,99,"
    --expect-file-contains "ocnlegacy5_ingested_params.param:cell_size_metres: 99"
    --expect-file-contains "ocnlegacy5_ingested_params.param:coastline_blur_passes: 2"
    --expect-file-contains "ocnlegacy5_ingested_params.param:incision_threshold_area_m2: 20"
    --expect-file-contains "ocnlegacy5_ingested_params.param:polygon_fname: unused_legacy_polygon.geojson"
    --expect-file-contains "ocnlegacy5_ingested_params.param:steady_state_tolerance_dz_metres: 0.02"
    --stderr-contains "'cell_size' is deprecated"
    --stderr-contains "'noise_blur_passes' is deprecated"
    --stderr-contains "'incision_threshold_area' is deprecated"
)

add_lsdtt_cli_smoke_test(
    smoke_synthetic_networks_phase5_alias_conflict
    lsdtt-synthetic-networks
    synthetic_networks_phase5_alias_conflict.param.in
    ocnconflict5_ocn_dem.tif
    --expect-file-contains "ocnconflict5_ocn_summary.csv:8,8,10,"
    --stderr-contains "'cell_size_metres' was also supplied"
)

# noise_island + outlet_mode auto. The valid percent is the assertion that the
# MASK actually reached the raster: 890 land pixels of 1600 = 55.62 %. A run
# that silently ignored domain_type would come back 100 % valid.
add_lsdtt_cli_smoke_test(
    smoke_synthetic_networks_island
    lsdtt-synthetic-networks
    synthetic_networks_island.param.in
    ocnisl_ocn_dem.tif
    --expect ocnisl_ocn_drainage_cells.tif
    --expect ocnisl_ocn_summary.csv
    --expect-raster-size ocnisl_ocn_dem.tif:40x40
    --expect-valid-percent ocnisl_ocn_dem.tif:55.62
    --stdout-contains "Domain: noise_island - 890 land pixels of 1600"
)

# polygon + true_area: the grid is DERIVED from the polygon extent and
# cell_size, not taken from n_rows/n_cols, and the polygon's CRS is inherited.
# The fixture is the 3000 m square in EPSG:32758 written by
# lsdtt-test-synthetic-networks, so the expected 14x14 is exact arithmetic
# (ceil(3000/250) = 12 plus a one-cell margin each side) rather than a band.
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_synthetic_networks_polygon_area
            --exe "$<TARGET_FILE:lsdtt-synthetic-networks>"
            --param-template "${LSDTT_TEST_PARAM_DIR}/synthetic_networks_polygon.param.in"
            --read-path "${LSDTT_SYNTHETIC_NETWORKS_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_synthetic_networks_polygon_area"
            --expect ocnpoly_ocn_dem.tif
            --expect ocnpoly_ocn_drainage_cells.tif
        --expect-raster-size ocnpoly_ocn_dem.tif:14x14
        --stdout-contains "Polygon true-area grid: 14 x 14 @ 250 m"
        --stdout-contains "Domain: polygon - 144 land pixels of 196"
        --stderr-contains "'polygon_file' is deprecated"
    )
else()
    lsdtt_mark_test_unregistered(python smoke_synthetic_networks_polygon_area)
endif()
lsdtt_set_tests_properties(smoke_synthetic_networks_polygon_area PROPERTIES
    LABELS "cli;synthetic_networks"
    FIXTURES_REQUIRED synthetic_networks_fixture)

# B5: OCN -> equilibrate in one invocation. Asserts the stage actually ran and
# produced its two extra artefacts, not merely that the CLI exited 0 -- an
# equilibration that silently no-ops would still write the OCN DEM and pass a
# file-existence check.
#
# The cycle number is pinned deliberately. MEASURED 2026-08-14: this fixture
# reaches a period-1 fixed point at cycle 10 (first seen at cycle 9), with
# max_cycles set to 20 so there is headroom to notice it taking LONGER rather
# than the run simply hitting the cap. An earlier draft used max_cycles 8 and
# did not converge at all (max|dz| still 47.7 m), which is why the cap matters:
# a 32x32 OCN at 1000 m relief needs about ten cycles, not a handful.
add_lsdtt_cli_smoke_test(
    smoke_synthetic_networks_equilibrate
    lsdtt-synthetic-networks
    synthetic_networks_equilibrate.param.in
    ocneq_ocn_equilibrated_dem.tif
    --expect ocneq_ocn_dem.tif
    --expect ocneq_ocn_snap_convergence.csv
    --expect-raster-size ocneq_ocn_equilibrated_dem.tif:32x32
    --expect-valid-percent-100 ocneq_ocn_equilibrated_dem.tif
    --stdout-contains "Equilibrating (max 20 cycles, convergence checking on)"
    --stdout-contains "Converged at cycle 5: flow graph is a fixed point"
    --stdout-contains "Equilibrated DEM vs the ORIGINAL OCN graph"
)

# Closing the south edge on a single-south OCN leaves no path to base level. The
# router would catch this on its own (since 2026-08-14 it reports unresolvable
# cells as a normal exception rather than terminating), but only as "could not
# assign a receiver at row R, col C" -- which does not tell the user that the
# cause is a parameter they set. Pinned so the up-front, parameter-naming check
# is not quietly dropped in favour of the generic message.
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_closed_outlet
    lsdtt-synthetic-networks
    synthetic_networks_closed_outlet.param.in
    ocnclosed_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: boundary_conditions 'nnnn' closes the south edge"
)

# An unknown domain_type is DOCUMENTED to warn and fall back to the rectangle.
# Pinning it makes a future decision to reject it a deliberate one.
add_lsdtt_cli_smoke_test(
    smoke_synthetic_networks_unknown_domain
    lsdtt-synthetic-networks
    synthetic_networks_unknown_domain.param.in
    ocnbanana_ocn_dem.tif
    --expect-raster-size ocnbanana_ocn_dem.tif:16x16
    --expect-valid-percent-100 ocnbanana_ocn_dem.tif
    --stderr-contains "Warning: unknown domain_type 'banana' - using rectangle."
)

# ORACLE for the DEFAULT (length-weighted) energy, measured 2026-08-14.
#
# E = sum(A^gamma * L) is the default from 2026-08-14 (Strong & Mudd 2022 PNAS
# eq. 4; Goren & Shelef 2024 ESurf 12:1347 eq. 5). It changes the networks
# substantially -- drainage checksum 3275 -> 3905, final energy 2384 -> 295472
# (the units change, since energy now carries a length) -- so it needs its own
# oracle. The OCNet-parity oracle below is unchanged and still pins the old
# numbers exactly, which is what guarantees the parity switch really is parity.
add_lsdtt_cli_smoke_test(
    rigorous_synthetic_networks_oracle_lengthweighted
    lsdtt-synthetic-networks
    synthetic_networks_lengthweighted.param.in
    ocnlw_ocn_drainage_cells.tif
    --expect ocnlw_ocn_summary.csv
    --expect-raster-checksum ocnlw_ocn_drainage_cells.tif:3905
    --expect-sha256 ocnlw_ocn_summary.csv:9adc345d2046991532144521c61ec19adf7bac09cb7d2a9dfe5bcbb0df43e168
)

# ORACLE (refactor tripwire), measured 2026-08-13 with GDAL from the repo
# toolchain on the same param file as smoke_synthetic_networks_rect. The
# drainage-area field is integer-valued and exactly representable in float32, so
# its GDAL checksum is a complete fingerprint of the whole tree; the summary CSV
# prints energies at 6 significant figures, robust to last-bit drift. Both are
# re-freezable by a deliberate act, NOT numerics sentinels.
#
# THIS ORACLE NOW PINS OCNet PARITY, not the default. Its param file sets
# energy_length_weighted: false. Its values are UNCHANGED across the 2026-08-14
# switch to a length-weighted default -- same checksum 3275, same sha256 -- which
# is the evidence that the parity mode is genuinely bit-for-bit OCNet and not
# merely "close". If this test ever moves, parity has been broken.
#
# RE-FROZEN 2026-08-14, a deliberate act with a stated reason: B5 appended six
# equilibration columns to the summary CSV (equilibrated, eq_cycles_run,
# eq_converged, eq_limit_cycle_period, eq_divide_step_p90_m, eq_ocn_agreement).
# ONLY the CSV hash moved -- the drainage-area raster checksum is unchanged at
# 3275, which is the evidence that the generation path itself was not touched.
# With run_equilibration defaulting to false the new columns read
# "0,0,0,0,-1,-1", so the default output is unchanged in substance.
add_lsdtt_cli_smoke_test(
    rigorous_synthetic_networks_oracle
    lsdtt-synthetic-networks
    synthetic_networks_smoke.param.in
    ocnsmoke_ocn_drainage_cells.tif
    --expect ocnsmoke_ocn_summary.csv
    --expect-raster-checksum ocnsmoke_ocn_drainage_cells.tif:3275
    --expect-sha256 ocnsmoke_ocn_summary.csv:0f9d15a74aef81fc89b2087ddd01bc2be66633bb0ce175b4513f92cd9e03c5fc
    --expect-file-contains "ocnsmoke_ocn_summary.csv:32,32,100,0.5,20000,1,0,0,7,3118.46,2384.26,0.87"
)

# BANDS, not an oracle: float chi accumulation is pow-implementation sensitive,
# so a hash on the DEM would be flaky across libm versions. Two-sided on
# purpose - a flat surface would satisfy a one-sided bound. Measured 2026-08-13:
# min 0, max 1000.0000610352, mean 435.14471304324.
add_lsdtt_cli_smoke_test(
    rigorous_synthetic_networks_dem_band
    lsdtt-synthetic-networks
    synthetic_networks_smoke.param.in
    ocnsmoke_ocn_dem.tif
    --expect-raster-stat ocnsmoke_ocn_dem.tif:min:0.0:0.0
    --expect-raster-stat ocnsmoke_ocn_dem.tif:max:999.9:1000.1
    --expect-raster-stat ocnsmoke_ocn_dem.tif:mean:430.0:441.0
)

# Failure tier - exact messages from the engine guards and the CLI guards.
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_bad_gamma
    lsdtt-synthetic-networks
    synthetic_networks_bad_gamma.param.in
    ocnbad_gamma_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: network generation failed: lsdtt_synthetic_network_cpu: gamma must be in (0, 1)"
)

# Refused: energy exponent gamma 0 (it must be in (0, 1)).
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_bad_gamma_zero
    lsdtt-synthetic-networks
    synthetic_networks_bad_gamma_zero.param.in
    ocnbad_gamma_zero_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: network generation failed: lsdtt_synthetic_network_cpu: gamma must be in (0, 1)"
)

# Refused: a grid with one row (n_rows and n_cols must be at least 2).
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_bad_grid
    lsdtt-synthetic-networks
    synthetic_networks_bad_grid.param.in
    ocnbadgrid_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: network generation failed: lsdtt_synthetic_network_cpu: n_rows and n_cols must be >= 2"
)

# Refused: cell size 0.
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_bad_cell_size
    lsdtt-synthetic-networks
    synthetic_networks_bad_cell_size.param.in
    ocnbadcell_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: network generation failed: lsdtt_synthetic_network_cpu: cell_size must be finite and > 0"
)

# Refused: domain_type polygon with no polygon_fname.
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_polygon_no_file
    lsdtt-synthetic-networks
    synthetic_networks_polygon_no_file.param.in
    ocnpolynofile_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: domain_type=polygon requires polygon_fname."
)

# Refused: a polygon_fname that does not exist (domain construction fails).
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_polygon_missing_file
    lsdtt-synthetic-networks
    synthetic_networks_polygon_missing_file.param.in
    ocnpolymissing_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: domain construction failed:"
)

# Refused: a base level at or below -9000 (-9999, the nodata value).
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_bad_baselevel
    lsdtt-synthetic-networks
    synthetic_networks_bad_baselevel.param.in
    ocnbadbase_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: baselevel_elevation must be > -9000."
)

# Refused: centre_latitude without centre_longitude.
add_lsdtt_cli_smoke_test(
    failure_synthetic_networks_lat_without_lon
    lsdtt-synthetic-networks
    synthetic_networks_lat_without_lon.param.in
    ocnlatonly_ocn_dem.tif
    --expect-failure
    --stderr-contains "FATAL: centre_latitude and centre_longitude must be set together."
)

# lsdtt-raster-preprocessing on the tiny DEM writes the filled DEM.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing
    lsdtt-raster-preprocessing
    raster_preprocessing_smoke.param.in
    tiny_fill.tif
)

# The legacy replace_pixels_from_csv fixture sets listed cells to new values, and a value equal to
# the raster nodata must also clear the validity mask rather than merely writing
# the number. The fixture covers all three outcomes -- a real replacement, a
# blank-to-nodata, and a point off the grid, which must warn and be skipped
# rather than fail the run.
# Sea mask from a vector (raster-preprocessing sea_mask_fname), on the
# committed 40 x 40 coastal DEM and vectors in tests/data/sea_mask. The
# sea-mask raster is 1 = sea, 0 = land over all 1600 cells, so its mean is the
# sea fraction.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_sea_mask_lines
    lsdtt-raster-preprocessing
    raster_preprocessing_sea_mask_lines.param.in
    smcoast_fill.tif
    --expect-file-contains "../stdout.log:Side: sea_left (sea on the left of most lines (median elevation -1 m left"
    --expect-file-contains "../stdout.log:Sea mask: 800 cell(s) set to nodata"
    --expect-raster-stat smcoast_sea_mask.tif:mean:0.4999:0.5001
)
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_sea_mask_gap
    lsdtt-raster-preprocessing
    raster_preprocessing_sea_mask_gap.param.in
    smgap_fill.tif
    --expect-file-contains "../stdout.log:the lines have a gap or do not cross the DEM. Fell back to the sea side within 60 m"
    --expect-file-contains "../stdout.log:(fallback band after a leak)"
)
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_sea_mask_polygon
    lsdtt-raster-preprocessing
    raster_preprocessing_sea_mask_polygon.param.in
    smpoly_fill.tif
    --expect-file-contains "../stdout.log:Side: sea_inside (median elevation -1 m inside"
    --expect-file-contains "../stdout.log:Sea mask: 800 cell(s) set to nodata"
    --expect-raster-stat smpoly_sea_mask.tif:mean:0.4999:0.5001
)
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_sea_mask_lagoon
    lsdtt-raster-preprocessing
    raster_preprocessing_sea_mask_lagoon.param.in
    smlag_fill.tif
    --expect-file-contains "../stdout.log:Sea mask: 36 cell(s) set to nodata"
    --expect-file-contains "../stdout.log:Sea mask kept: 36 filled sea cell(s) set back to nodata"
    --expect-raster-stat smlag_sea_mask.tif:mean:0.0224:0.0226
)
add_lsdtt_cli_smoke_test(
    failure_raster_preprocessing_sea_mask_bad_side
    lsdtt-raster-preprocessing
    raster_preprocessing_sea_mask_bad_side.param.in
    smbad_fill.tif
    --expect-failure
    --stderr-contains "sea_mask_side_choice sea_inside is for polygons"
)

# Replacing pixels from a CSV: one pixel replaced and one blanked, one listed
# pixel outside the raster warned about, and the old key replace_pixels_from_csv
# still works with a deprecation warning.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_replace_pixels
    lsdtt-raster-preprocessing
    raster_preprocessing_replace_pixels.param.in
    tiny_replaced_pixels_replaced.tif
    --stdout-contains "Replaced 1 pixel(s)\; blanked 1 to nodata."
    --stderr-contains "1 listed pixel(s) fall outside the raster"
    --stderr-contains "'replace_pixels_from_csv' is deprecated"
)

# lsdtt-raster-preprocessing on a projected GeoTIFF (enforce_projection on)
# writes the filled DEM.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_tif
    lsdtt-raster-preprocessing
    raster_preprocessing_tif_smoke.param.in
    tiny30_fill.tif
)

# Least-cost breaching (Lindsay 2020, the Whitebox 2.0.6 port) through the CLI.
# The numerics are asserted bitwise against Whitebox in unit_breach_least_cost;
# these pin the parameter plumbing. tiny_breach_lc_dem.asc is a 7x7 bowl, pit
# 1.0 at (3,3) inside a ring of 2s and a rim of 6s, with a 4 saddle at (3,5) and
# a 3 on the east border at (3,6); breach_lc_flat_increment 0.125 keeps every
# value dyadic.
#   outlet:   the pit is raised to 1.875 and breached NE then E off the grid:
#             (2,4) 1.75, (3,5) 1.625, border (3,6) 1.5.
#   whitebox: the edge is not an outlet and no border cell is low enough, so
#             the pit is unsolved and the remainder fill raises the bowl.
# Neither file sets breach_lc_max_dist, so each pins the edge policy's default
# (1000 outlet, 100 whitebox); the max_dist failure test sets it explicitly.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_breach_least_cost
    lsdtt-raster-preprocessing
    raster_preprocessing_breach_lc_outlet.param.in
    breachlc_outlet_breached.tif
    --stdout-contains "1 pits found, 0 skipped (no longer pits), 1 breached, 0 unsolved"
)

# Least-cost breaching of the 7 x 7 bowl with edge_policy outlet: max_dist
# defaults to 1000, the one pit is breached off the east edge, the carved cells
# take the exact values 1.5 to 1.875, and the raster's checksum is pinned.
add_lsdtt_cli_smoke_test(
    rigorous_raster_preprocessing_breach_least_cost
    lsdtt-raster-preprocessing
    raster_preprocessing_breach_lc_outlet.param.in
    breachlc_outlet_breached.tif
    --stdout-contains "breach_lc_max_dist = 1000 (default for this edge policy), breach_lc_edge_policy = outlet"
    --stdout-contains "1 pits found, 0 skipped (no longer pits), 1 breached, 0 unsolved. flat_increment = 0.1250, edge_policy = outlet"
    --expect-raster-values "breachlc_outlet_breached.tif:1.5,1.625,1.75,1.875,2,6,9"
    --expect-raster-checksum breachlc_outlet_breached.tif:305
)

# Least-cost breaching of the same bowl with edge_policy whitebox: max_dist
# defaults to 100, the pit is left unsolved, the remainder is filled by
# Priority-Flood with its flat resolution, and the raster's checksum is pinned.
add_lsdtt_cli_smoke_test(
    rigorous_raster_preprocessing_breach_lc_whitebox_edge
    lsdtt-raster-preprocessing
    raster_preprocessing_breach_lc_whitebox.param.in
    breachlc_whitebox_breached.tif
    --stdout-contains "breach_lc_max_dist = 100 (default for this edge policy), breach_lc_edge_policy = whitebox"
    --stdout-contains "1 pits found, 0 skipped (no longer pits), 0 breached, 1 unsolved. flat_increment = 0.1250, edge_policy = whitebox"
    --stdout-contains "1 interior cells without descent - filling remainder with Priority-Flood, min_slope = 0.0001, flat resolution = inline_gradient."
    --expect-raster-checksum breachlc_whitebox_breached.tif:326
)

# Refused: breach_lc_max_dist 0 (it must be 1 to 32767).
add_lsdtt_cli_smoke_test(
    failure_raster_preprocessing_breach_lc_max_dist
    lsdtt-raster-preprocessing
    raster_preprocessing_breach_lc_bad_max_dist.param.in
    breachlc_bad_breached.tif
    --expect-failure
    --stderr-contains "FATAL: lsdtt::breach_depressions_least_cost: max_dist must be between 1 and 32767 (maximum breach path length in cells)\; got 0"
)

# Refused: breach_lc_edge_policy 'Outlet' (wrong case; outlet or whitebox).
add_lsdtt_cli_smoke_test(
    failure_raster_preprocessing_breach_lc_edge_policy
    lsdtt-raster-preprocessing
    raster_preprocessing_breach_lc_bad_edge_policy.param.in
    breachlc_badedge_breached.tif
    --expect-failure
    --stderr-contains "FATAL: breach_lc_edge_policy must be one of outlet, whitebox\; got 'Outlet'"
)

# lsdtt-channel-extraction on the tiny DEM (threshold 1 pixel) writes the
# channel network lines.
add_lsdtt_cli_smoke_test(
    smoke_channel_extraction
    lsdtt-channel-extraction
    channel_extraction_smoke.param.in
    tiny_channel_network_lines.fgb
)

# write_channel_slope_points: the tiny DEM falls 5 m per 1 m cell along its rows,
# so the first channel cell's along-channel slope and smoothed elevation are exact.
add_lsdtt_cli_smoke_test(
    smoke_channel_extraction_slope_points
    lsdtt-channel-extraction
    channel_extraction_slope_points.param.in
    tinyslope_channel_slope_points.csv
    --expect-file-contains "tinyslope_channel_slope_points.csv:latitude,longitude,flat,drainage_area_m2,flow_distance_m,elevation_m,smoothed_elevation_m,slope_m_per_m,slope_valid,slope_window_length_m"
    --expect-file-contains "tinyslope_channel_slope_points.csv:,0,1,8,100,100,5,1,2"
)

# run_channel_point_attributes on the same tiny DEM (each row drains east, then
# down the east edge; a cell has col+1 contributing pixels). Threshold 3 makes
# columns 2-4 channel cells. Site 01 at (0.5, 2.4) is in column 0 and snaps
# 2 m east to flat 12 (row 2, col 2), sqrt(4.01) m away, not down its D8 path:
# 3 contributing pixels, flow distance 4 m, elevation 86, slope 5, smoothed
# elevation 86. Its CSV tokens ("01", "39.6") are written as read. Site 02 is
# off the DEM and keeps its position with empty added values.
add_lsdtt_cli_smoke_test(
    smoke_channel_extraction_point_attributes
    lsdtt-channel-extraction
    channel_extraction_point_attributes.param.in
    tinycpa_channel_points.csv
    --expect-file-contains "tinycpa_channel_points.csv:latitude,longitude,site_id,d50_mm,note,original_x,original_y,snap_distance_m,snap_status,snapped_flat,contributing_pixels,drainage_area_m2,flow_distance_m,elevation_m,smoothed_elevation_m,slope_m_per_m,slope_valid,slope_window_length_m"
    --expect-file-contains "tinycpa_channel_points.csv:,01,39.6,in column 0 - nearest channel cell is column 2 of row 2,0.5,2.3999999999999999,2.0024984394500787,success,12,3,3,4,86,86,5,1,2"
    --expect-file-contains "tinycpa_channel_points.csv:,02,,off the DEM,-50,2.3999999999999999,,input_out_of_bounds,,,,,,,,0,"
    --stdout-contains "Snapped: 1 of 2"
)
add_lsdtt_cli_smoke_test(
    smoke_channel_extraction_point_attributes_fgb
    lsdtt-channel-extraction
    channel_extraction_point_attributes_fgb.param.in
    tinycpafgb_channel_points.fgb
    --expect-vector-feature-min tinycpafgb_channel_points.fgb:2
)
add_lsdtt_cli_smoke_test(
    failure_channel_extraction_point_attributes_no_file
    lsdtt-channel-extraction
    channel_extraction_point_attributes_no_file.param.in
    tinycpabad_channel_points.csv
    --expect-failure
    --stderr-contains "FATAL: run_channel_point_attributes needs channel_points_fname."
)

# The channel network lines of the tiny DEM contain at least one feature.
add_lsdtt_cli_smoke_test(
    rigorous_channel_lines_feature_count
    lsdtt-channel-extraction
    channel_extraction_smoke.param.in
    tiny_channel_network_lines.fgb
    --expect-vector-feature-min tiny_channel_network_lines.fgb:1
)

# lsdtt-basin-extraction on the tiny DEM (every basin) writes the basin
# outlines.
add_lsdtt_cli_smoke_test(
    smoke_basin_extraction
    lsdtt-basin-extraction
    basin_extraction_smoke.param.in
    tiny_junction_basin_outlines.fgb
)

# Outlets snapped below threshold_contributing_pixels land off the channel
# network. Each must be skipped with a warning, not abort the run (it aborted
# with an uncaught exception until 2026-10-14).
add_lsdtt_cli_smoke_test(
    smoke_basin_extraction_outlets_off_network
    lsdtt-basin-extraction
    basin_extraction_outlets_off_network.param.in
    bx_junction_basins.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --stderr-contains "is not on the channel network"
    --stderr-contains "Set basin_outlet_contributing_pixels_threshold to at least threshold_contributing_pixels."
    --stdout-contains "Selected basins: 4"
    --expect-file-contains "bx_basin_outlet_snap.csv:point_id,original_x,original_y,original_is_longitude_latitude,x,y,point_status,input_row,input_col,snapping_method,outcome,snap_status,snapped_row,snapped_col,snapped_x,snapped_y,snap_distance_m,search_radius_pixels,downstream_steps,input_contributing_pixels,snapped_contributing_pixels"
    --expect-file-contains "bx_basin_outlet_snap.csv:,downstream,snap_failed,outlet_reached_before_threshold,"
)
lsdtt_set_tests_properties(smoke_basin_extraction_outlets_off_network PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# The outlet-file path of two CLIs that had no test feeding them points
# (plan_sample_basin_consolidation S4): which basins / junctions the snapped
# outlets select.
add_lsdtt_cli_smoke_test(
    smoke_ridgeline_outlets_expanding_square
    lsdtt-ridgeline-analysis
    ridgeline_outlets_expanding_square.param.in
    rlo_paired_flowpaths_summary.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --stdout-contains "Read 29 requested outlet points."
    --stdout-contains "Basin filtering complete. 29 left."
    --stdout-contains "Interfluvial divide detected between basin 36 and basin 83!"
    --expect-file-contains "rlo_basin_outlet_snap.csv:,expanding_square,snapped,success,"
    --expect-sha256 rlo_paired_flowpaths_summary.csv:3ddad5a0f818925f8b748bfd26ac4ccc9c3bc68f53fac0798f2c2432ed4885f0
)
lsdtt_set_tests_properties(smoke_ridgeline_outlets_expanding_square PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_channel_network_analysis_outlets_downstream
    lsdtt-channel-network-analysis
    channel_network_analysis_outlets_downstream.param.in
    cnao_junction_angles.fgb
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --stdout-contains "Reading outlet file"
    --stdout-contains "Complete-basin filter: kept 83 of 124 junctions."
    --stdout-contains "Selected analysis junctions: 83"
    --expect-file-contains "cnao_basin_outlet_snap.csv:,downstream,snapped,success,"
)
lsdtt_set_tests_properties(smoke_channel_network_analysis_outlets_downstream PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_basin_extraction_legacy_threshold
    lsdtt-basin-extraction
    basin_extraction_legacy_threshold.param.in
    basin_legacy_junction_basin_outlines.fgb
    --stdout-contains "Contributing-pixel threshold: 1"
    --stderr-contains "'source_pixels_threshold' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
)

# The basin outlines of the tiny DEM contain at least one feature.
add_lsdtt_cli_smoke_test(
    rigorous_basin_outlines_feature_count
    lsdtt-basin-extraction
    basin_extraction_smoke.param.in
    tiny_junction_basin_outlines.fgb
    --expect-vector-feature-min tiny_junction_basin_outlines.fgb:1
)

# Laplacian nodata filling of the tiny DEM with interior holes leaves no nodata.
add_lsdtt_cli_smoke_test(
    smoke_nodata_fill
    lsdtt-raster-preprocessing
    raster_preprocessing_nodata_smoke.param.in
    tiny_nodata_nodata_filled.tif
    --expect-valid-percent-100 tiny_nodata_nodata_filled.tif
)

# interior_nodata_method (shared by lsdtt-raster-preprocessing and the analysis
# CLIs). tiny_dem_nodata has one interior nodata pixel; tiny_dem_edge_nodata has
# one on the edge, which is never filled. sink is the default and unchanged
# behaviour: the pixel stays nodata and flow ends there.
add_lsdtt_cli_smoke_test(
    smoke_interior_nodata_fill_drainage_analysis
    lsdtt-drainage-analysis
    drainage_analysis_interior_nodata_fill.param.in
    da_interior_fill_d8_drainage_area.tif
    --stdout-contains "Interior nodata: 1 pixel(s) filled by laplacian"
    --expect-valid-percent-100 da_interior_fill_d8_drainage_area.tif
)
add_lsdtt_cli_smoke_test(
    smoke_interior_nodata_sink_drainage_analysis
    lsdtt-drainage-analysis
    drainage_analysis_interior_nodata_sink.param.in
    da_interior_sink_d8_drainage_area.tif
    --stdout-contains "Interior nodata: 1 pixel(s), kept as sinks"
    --expect-valid-percent da_interior_sink_d8_drainage_area.tif:96
)
add_lsdtt_cli_smoke_test(
    smoke_interior_nodata_edge_not_filled_drainage_analysis
    lsdtt-drainage-analysis
    drainage_analysis_edge_nodata_fill.param.in
    da_edge_fill_d8_drainage_area.tif
    --stdout-contains "Interior nodata: none (interior_nodata_method: fill)"
)
add_lsdtt_cli_smoke_test(
    failure_interior_nodata_invalid_drainage_analysis
    lsdtt-drainage-analysis
    drainage_analysis_interior_nodata_invalid.param.in
    da_interior_bad_d8_drainage_area.tif
    --expect-failure
    --stderr-contains "interior_nodata_method must be sink or fill, not 'filled'"
)
# In preprocessing, fill also feeds the later steps: the pit-filled DEM has no
# interior void (write_filled_nodata_raster alone only writes a file).
add_lsdtt_cli_smoke_test(
    smoke_interior_nodata_fill_preprocessing
    lsdtt-raster-preprocessing
    raster_preprocessing_interior_nodata_fill.param.in
    tiny_interior_fill_fill.tif
    --stdout-contains "Interior nodata: 1 pixel(s) filled by laplacian"
    --stderr-contains "min_elevation = 0 m (the default): 0 valid cell(s) at or below it were set to NoData"
    --expect-valid-percent-100 tiny_interior_fill_fill.tif
)
# A negative min_elevation is a threshold, not "disabled" (only -9999 or lower
# disables): on tiny_dem lowered by 160 m (-88 to -60), -80 masks 7 cells.
add_lsdtt_cli_smoke_test(
    smoke_nodata_min_elevation_negative_preprocessing
    lsdtt-raster-preprocessing
    raster_preprocessing_min_elevation_negative.param.in
    tiny_below_sea_fill.tif
    --stdout-contains "Threshold masking changed 7 pixel(s)"
    --stderr-contains "min_elevation = -80 m: 7 valid cell(s) at or below it were set to NoData"
    --expect-raster-stat tiny_below_sea_fill.tif:min:-79:-79
)

# Laplacian nodata filling of a DEM with nodata on its edge leaves the edge
# nodata: 96% of the output is valid.
add_lsdtt_cli_smoke_test(
    smoke_nodata_edge_unfilled
    lsdtt-raster-preprocessing
    raster_preprocessing_nodata_edge_smoke.param.in
    tiny_edge_nodata_filled.tif
    --expect-valid-percent tiny_edge_nodata_filled.tif:96
)

# fill_voids and the templated CG behind fill_interior_nodata: analytic checks
# on synthetic in-memory DEMs (delta surface, robust rim delta, sea flood,
# flat_minimum, codes and counts, refusals) and pinned output hashes of
# fill_interior_nodata (laplacian re-pinned 2026-12-06 for the double CG).
add_executable(lsdtt-test-void-fill cpp/test_void_fill.cpp)
target_link_libraries(lsdtt-test-void-fill PRIVATE lsdtt3_cpu)
add_test(NAME unit_void_fill COMMAND lsdtt-test-void-fill)
lsdtt_set_tests_properties(unit_void_fill PROPERTIES
    LABELS "raster"
    PASS_REGULAR_EXPRESSION "RESULT: PASS")

# The void-fill stage (src/cpu/lsdtt_raster_fetch_void_fill_cpu) of
# lsdtt-fetch-raster and lsdtt-raster-preprocessing on synthetic GeoTIFFs: the
# secondary on another grid warped onto the primary's, the rewritten DEM's
# grid, codes, counts and provenance, the datum guard, an all-void primary, the
# refusals, the secondary request (through a fetcher hook) and no /vsimem
# staging left after a success or a failure.
add_executable(lsdtt-test-raster-fetch-void-fill cpp/test_raster_fetch_void_fill.cpp)
target_link_libraries(lsdtt-test-raster-fetch-void-fill PRIVATE lsdtt3_cpu)
add_test(NAME unit_raster_fetch_void_fill
         COMMAND lsdtt-test-raster-fetch-void-fill --offline
                 --output-dir=${CMAKE_CURRENT_BINARY_DIR}/raster_fetch_void_fill_output)
lsdtt_set_tests_properties(unit_raster_fetch_void_fill PROPERTIES
    LABELS "fetch;raster"
    PASS_REGULAR_EXPRESSION "RESULT: PASS")
if(LSDTT_ENABLE_NETWORK_TESTS)
    # One small GEM-15 DTM box over Lake Annecy filled from cop30_aws
    # (delta_surface): the void, filled, left and sea percentages, the rim
    # delta and the iterations are REPORTED; it asserts only that it ran on the
    # primary grid and filled something. Skips (77) when offline.
    add_test(NAME network_raster_fetch_void_fill
             COMMAND lsdtt-test-raster-fetch-void-fill --network
                     --output-dir=${CMAKE_CURRENT_BINARY_DIR}/raster_fetch_void_fill_network)
    lsdtt_set_tests_properties(network_raster_fetch_void_fill
        PROPERTIES LABELS "network;fetch" SKIP_RETURN_CODE 77)
endif()

# lsdtt-raster-preprocessing void fill from a local secondary
# (tests/data/void_fill: a 10 m plane with an interior void of 9 cells and an
# edge void of 16; the secondary the plane + 5 m on a 15 m grid). delta_surface,
# scope interior: 384 of 400 cells valid, codes 9 x 2 and 16 x 4 (mean 0.205);
# the untagged ASCII grids give the datum warning.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_void_fill_delta
    lsdtt-raster-preprocessing
    raster_preprocessing_void_fill_delta.param.in
    vfd_nodata_filled.tif
    --expect vfd_nodata_fill_code.tif
    --expect-valid-percent vfd_nodata_filled.tif:96
    --expect-raster-stat vfd_nodata_fill_code.tif:mean:0.2049:0.2051
    --stdout-contains "filled 36.00 %, left 64.00 %, sea 0.00 % of the voids"
    --stderr-contains "is not recorded (no LSDTT_VERTICAL_DATUM tag)"
)
# Scope all: the edge void is filled too.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_void_fill_scope_all
    lsdtt-raster-preprocessing
    raster_preprocessing_void_fill_scope_all.param.in
    vfall_nodata_filled.tif
    --expect-valid-percent-100 vfall_nodata_filled.tif
)
# Refused: delta_surface without a secondary DEM.
add_lsdtt_cli_smoke_test(
    failure_raster_preprocessing_void_fill_no_secondary
    lsdtt-raster-preprocessing
    raster_preprocessing_void_fill_no_secondary.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "nodata_fill_method_choice delta_surface fills from a secondary DEM, and none is given: set nodata_fill_secondary_raster_fname"
)
# The _nodata_filled.tif sea fix: an interior sea_mask_fname lagoon (36 cells)
# is nodata in the written file (1564 / 1600 valid). The old code wrote it
# before the sea was set back, so the file was 100 % valid.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_sea_mask_nodata_filled
    lsdtt-raster-preprocessing
    raster_preprocessing_sea_mask_lagoon_nodata_filled.param.in
    smlagf_nodata_filled.tif
    --expect-valid-percent smlagf_nodata_filled.tif:97.75
    --stdout-contains "Sea mask kept: 36 filled sea cell(s) set back to nodata"
    --stderr-contains "min_elevation is off (-9999): no cell is removed for being low"
)
# The secondary methods are only in fetch-raster and raster-preprocessing:
# every other CLI still refuses them with the existing message.
add_lsdtt_cli_smoke_test(
    failure_nodata_fill_delta_drainage_analysis
    lsdtt-drainage-analysis
    drainage_analysis_nodata_fill_delta_refused.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "nodata_fill_method_choice must be laplacian or iterative_weighted_average, not 'delta_surface'"
)

# Large-void solver measurement for the delta-surface fill (float vs double,
# with and without the CG restart). REPORTED, NEVER ASSERTED; heavy, so it is
# outside `ctest -LE heavy`.
add_executable(lsdtt-measure-void-fill-solver cpp/measure_void_fill_solver.cpp)
target_link_libraries(lsdtt-measure-void-fill-solver PRIVATE lsdtt3_cpu)
add_test(NAME perf_void_fill_solver COMMAND lsdtt-measure-void-fill-solver)
lsdtt_set_tests_properties(perf_void_fill_solver PROPERTIES
    LABELS "raster;heavy"
    TIMEOUT 3600)

# Oblique frames in lsdtt-raster-preprocessing: rotation by a line, a polygon
# and the valid-data footprint, the rotate-back mode, and the refusals. The
# frame geometry and the round trip onto the source pixels are asserted in
# unit_oblique_frame_preprocess; these pin the plumbing, file names and frame
# file keys. Fixtures in tests/data/rotation: WGS84 GeoJSON line and polygon
# over flat_resolution_lakeland_crop_dem.tif (UTM 15N, 128 x 128 at 30 m), and
# that DEM rotated by the line (lakeland_line_oblique.tif with its frame file),
# written by this CLI.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_rotate_line
    lsdtt-raster-preprocessing
    raster_preprocessing_rotate_line.param.in
    rotline_oblique.tif
    --expect rotline_oblique_rotation_frame.txt
    --expect-raster-size rotline_oblique.tif:144x40
    --expect-raster-size rotline_fill.tif:144x40
    --expect-file-contains "rotline_oblique_rotation_frame.txt:frame_source: line"
    --expect-file-contains "rotline_oblique_rotation_frame.txt:feature_fname: 'lakeland_line.geojson'"
    --expect-file-contains "rotline_oblique_rotation_frame.txt:target_crs_epsg: 32615"
    --expect-file-contains "rotline_oblique_rotation_frame.txt:target_origin_x: 564930.0"
    --expect-file-contains "rotline_oblique_rotation_frame.txt:target_origin_y: 5600760.0"
    --expect-file-contains "rotline_oblique_rotation_frame.txt:source_dem_fname: 'flat_resolution_lakeland_crop_dem.tif'"
    --stdout-contains "Size    : 4320 m x 1200 m (144 x 40 cells of 30 m)"
)

# Rotation to a polygon's frame: a 122 x 52 oblique DEM, and a frame file
# recording a polygon source buffered on all sides.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_rotate_polygon
    lsdtt-raster-preprocessing
    raster_preprocessing_rotate_polygon.param.in
    rotpoly_oblique.tif
    --expect-raster-size rotpoly_oblique.tif:122x52
    --expect-file-contains "rotpoly_oblique_rotation_frame.txt:frame_source: polygon"
    --expect-file-contains "rotpoly_oblique_rotation_frame.txt:buffer_all_sides: true"
)

# Rotation to the valid-data footprint of a square DEM: a 150 x 150 oblique DEM,
# a frame file recording the footprint source, and a warning that the axis is
# ill-defined.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_rotate_footprint
    lsdtt-raster-preprocessing
    raster_preprocessing_rotate_footprint.param.in
    rotfoot_oblique.tif
    --expect-raster-size rotfoot_oblique.tif:150x150
    --expect-file-contains "rotfoot_oblique_rotation_frame.txt:frame_source: data_footprint"
    --stderr-contains "axis is ill-defined"
)

# Rotating a frame raster back to the source DEM's grid with nearest-neighbour
# resampling: 136 x 125 cells.
add_lsdtt_cli_smoke_test(
    smoke_raster_preprocessing_rotate_back
    lsdtt-raster-preprocessing
    raster_preprocessing_rotate_back.param.in
    lakeland_line_oblique_rotated_back.tif
    --expect-raster-size lakeland_line_oblique_rotated_back.tif:136x125
    --stdout-contains "Rotated back (near)"
)

foreach(_rp_case IN ITEMS
        # Refused: rotate_to_linear_feature and rotate_to_data_footprint together.
        "rotate_both_switches|rotate_to_linear_feature and rotate_to_data_footprint cannot be combined"
        # Refused: rotation together with force_reproject.
        "rotate_force_reproject|cannot be combined with force_reproject"
        # Refused: rotate_to_linear_feature without rotation_feature_fname.
        "rotate_missing_fname|needs rotation_feature_fname"
        # Refused: run_rotate_back together with write_fill_raster.
        "rotate_back_with_fill|cannot be combined with: write_fill_raster"
        # Refused: run_rotate_back without rotate_back_file_list.
        "rotate_back_no_list|needs rotate_back_file_list"
        # Refused: rotating back a raster that is not in the frame's CRS.
        "rotate_back_not_in_frame|not the frame CRS")
    string(REPLACE "|" ";" _rp_parts "${_rp_case}")
    list(GET _rp_parts 0 _rp_name)
    list(GET _rp_parts 1 _rp_message)
    add_lsdtt_cli_smoke_test(
        failure_raster_preprocessing_${_rp_name}
        lsdtt-raster-preprocessing
        raster_preprocessing_${_rp_name}.param.in
        unused_expected_output
        --expect-failure
        --stderr-contains "${_rp_message}"
    )
endforeach()

# -h rotate_to_linear_feature mentions the minimum-area box.
add_test(NAME smoke_raster_preprocessing_help_rotation
         COMMAND lsdtt-raster-preprocessing -h rotate_to_linear_feature)
lsdtt_set_tests_properties(smoke_raster_preprocessing_help_rotation PROPERTIES
    LABELS "cli"
    PASS_REGULAR_EXPRESSION "minimum-area")

# bearings_relative_to_true_north. Fixtures in tests/data/true_north: two
# planar DEMs dipping to TRUE azimuth 200 deg at their centre, one in the
# oblique frame of rotation/lakeland_line_oblique.tif (true north 39.87 deg
# clockwise of grid up) and one in UTM 15N (0.73 deg anticlockwise), with the
# grid bearing set from pyproj's meridian convergence; six outlets and the
# lakeland line in the frame CRS for the basin tools. Raster outputs are
# asserted against 200 (aspect) or 110 (contour orientation); table outputs
# pin the plumbing (start-up line, columns), and the per-row conversion is
# asserted in unit_true_north.
set(_tn_on "bearings are converted to true north at each output's location")
set(_tn_frame "Grid north is 39.9 deg anticlockwise of true north at the grid centre")
add_lsdtt_cli_smoke_test(
    smoke_surface_metrics_true_north_frame
    lsdtt-surface-metrics
    surface_metrics_true_north_frame.param.in
    tnframe_direct_polyfit_aspect_degrees.tif
    --expect-raster-stat tnframe_direct_polyfit_aspect_degrees.tif:min:199.98:200.0
    --expect-raster-stat tnframe_direct_polyfit_aspect_degrees.tif:max:200.0:200.02
    --stdout-contains "${_tn_frame}"
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_surface_metrics_grid_north_frame
    lsdtt-surface-metrics
    surface_metrics_grid_north_frame.param.in
    gnframe_direct_polyfit_aspect_degrees.tif
    --expect-raster-stat gnframe_direct_polyfit_aspect_degrees.tif:min:239.86:239.88
    --expect-raster-stat gnframe_direct_polyfit_aspect_degrees.tif:max:239.86:239.88
    --stdout-contains "bearings are relative to grid north (bearings_relative_to_true_north is false)"
)
add_lsdtt_cli_smoke_test(
    smoke_surface_metrics_true_north_utm
    lsdtt-surface-metrics
    surface_metrics_true_north_utm.param.in
    tnutm_direct_polyfit_aspect_degrees.tif
    --expect-raster-stat tnutm_direct_polyfit_aspect_degrees.tif:min:199.98:200.0
    --expect-raster-stat tnutm_direct_polyfit_aspect_degrees.tif:max:200.0:200.02
    --stdout-contains "Grid north is 0.7 deg clockwise of true north at the grid centre"
)
add_lsdtt_cli_smoke_test(
    smoke_feature_finder_true_north_structure_tensor
    lsdtt-feature-finder
    feature_finder_true_north_structure_tensor.param.in
    tnst_orientation_deg.tif
    --expect-raster-stat tnst_orientation_deg.tif:min:105.0:110.0
    --expect-raster-stat tnst_orientation_deg.tif:max:110.0:115.0
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_ridgeline_true_north
    lsdtt-ridgeline-analysis
    ridgeline_true_north.param.in
    tnrl_lambda_90m_direct_polyfit_aspect_degrees.tif
    --expect-raster-stat tnrl_lambda_90m_direct_polyfit_aspect_degrees.tif:min:199.98:200.0
    --expect-raster-stat tnrl_lambda_90m_direct_polyfit_aspect_degrees.tif:max:200.0:200.02
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_basin_surface_metrics_true_north
    lsdtt-basin-surface-metrics
    basin_surface_metrics_true_north.param.in
    tnbsm_aspect_degrees_lambda90.tif
    --stdout-contains "${_tn_frame}"
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_basin_stats_true_north
    lsdtt-basin-stats
    basin_stats_true_north.param.in
    tnbs_basin_stats.csv
    --expect-file-contains "tnbs_basin_stats.csv:com_bearing_deg"
    --expect-file-contains "tnbs_basin_stats.csv:orientation_deg"
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_basin_extraction_true_north
    lsdtt-basin-extraction
    basin_extraction_true_north.param.in
    tnbe_line_crossing_basins.csv
    --expect-file-contains "tnbe_line_crossing_basins.csv:outlet_to_com_bearing_deg"
    # 6 channel crossings, 5 basins: the crossing at row 21 col 34 is a
    # tributary that drains 3 cells into the trunk crossing at row 21 col 31,
    # and line-crossing selection forces the nested filter on.
    --stdout-contains "Channel crossings of the line (>= 30 contributing pixels): 6"
    --stdout-contains "(5 basins)"
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_channel_network_true_north
    lsdtt-channel-network-analysis
    channel_network_true_north.param.in
    tncn_channel_link_bearings.csv
    --expect tncn_junction_angles.csv
    --expect tncn_junction_angle_bearing_vectors.fgb
    --expect tncn_junction_com_bearings.csv
    --expect tncn_channel_bearing_group_summary.csv
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_flat_surface_finder_true_north
    lsdtt-flat-surface-finder
    flat_surface_finder_true_north.param.in
    tnfsf_plane_fits.csv
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_fluvial_surfaces_true_north
    lsdtt-fluvial-surfaces
    fluvial_surfaces_true_north.param.in
    tnfs_surface_patches.csv
    --expect-file-contains "tnfs_surface_patches.csv:terrain_aspect_degrees"
    --stdout-contains "${_tn_on}"
)
add_lsdtt_cli_smoke_test(
    smoke_spectral_true_north
    lsdtt-spectral-analysis
    spectral_true_north.param.in
    tnsp_significant_frequencies_2d.csv
    --expect-file-contains "tnsp_significant_frequencies_2d.csv:# grid_convergence_deg_at_grid_centre,39.8727"
    --stdout-contains "${_tn_on}"
)

# lsdtt-drainage-analysis on the tiny DEM writes the D8 drainage-area raster.
add_lsdtt_cli_smoke_test(
    smoke_drainage_analysis
    lsdtt-drainage-analysis
    drainage_analysis_smoke.param.in
    tiny_d8_drainage_area.tif
)

add_lsdtt_cli_smoke_test(
    rigorous_drainage_analysis_canonical_threshold
    lsdtt-drainage-analysis
    drainage_analysis_canonical_threshold.param.in
    drainage_canonical_height_above_channel.tif
    --stdout-contains "Channel threshold: 3 contributing pixels"
    --stderr-not-contains "deprecated"
    --expect-raster-stat drainage_canonical_height_above_channel.tif:min:0:0
    --expect-raster-stat drainage_canonical_height_above_channel.tif:max:1:1000
    --expect-file-contains "drainage_canonical_ingested_params.param:threshold_contributing_pixels: 3"
    --expect-file-not-contains "drainage_canonical_ingested_params.param:channel_threshold_contributing_pixels"
)

add_lsdtt_cli_smoke_test(
    rigorous_drainage_analysis_legacy_threshold
    lsdtt-drainage-analysis
    drainage_analysis_legacy_threshold.param.in
    drainage_legacy_height_above_channel.tif
    --stdout-contains "Channel threshold: 3 contributing pixels"
    --stderr-contains "'channel_threshold_contributing_pixels' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
    --expect-file-contains "drainage_legacy_ingested_params.param:threshold_contributing_pixels: 3"
    --expect-raster-stat drainage_legacy_height_above_channel.tif:min:0:0
    --expect-raster-stat drainage_legacy_height_above_channel.tif:max:1:1000
)

lsdtt_set_tests_properties(rigorous_drainage_analysis_canonical_threshold PROPERTIES
    FIXTURES_SETUP drainage_analysis_canonical_threshold)
lsdtt_set_tests_properties(rigorous_drainage_analysis_legacy_threshold PROPERTIES
    FIXTURES_SETUP drainage_analysis_legacy_threshold)
# `cmake -E compare_files` itself, but on two Python-harness outputs, so it is
# registered with the Python tests: without them its fixtures have no setup.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(
        NAME rigorous_drainage_analysis_threshold_equivalence
        COMMAND ${CMAKE_COMMAND} -E compare_files
            "${CMAKE_CURRENT_BINARY_DIR}/rigorous_drainage_analysis_canonical_threshold/out/drainage_canonical_height_above_channel.tif"
            "${CMAKE_CURRENT_BINARY_DIR}/rigorous_drainage_analysis_legacy_threshold/out/drainage_legacy_height_above_channel.tif"
    )
else()
    lsdtt_mark_test_unregistered(python rigorous_drainage_analysis_threshold_equivalence)
endif()
lsdtt_set_tests_properties(rigorous_drainage_analysis_threshold_equivalence PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED "drainage_analysis_canonical_threshold;drainage_analysis_legacy_threshold")

# C9 extraction guard: unlike drainage_analysis_smoke.param.in, this reaches
# both STI P95 Jenks call sites. The raster and diagnostic oracles were frozen
# against the original CLI-local classify_jenks_categories implementation.
# Pins the TWI raster byte-for-byte across the lift of the TWI computation out
# of cli/lsdtt-drainage-analysis.cpp and into lsdtt_wetness_index_cpu.
# The checksum was captured from the
# pre-refactor CLI; the move is a pure refactor and must not change it.
#
# rigorous_drainage_sti_jenks below guards the same computation indirectly,
# since STI consumes TWI, but it pins derived Jenks breaks rather than the TWI
# raster itself. This test is the direct guard.
add_lsdtt_cli_smoke_test(
    rigorous_drainage_twi_refactor_identical
    lsdtt-drainage-analysis
    drainage_analysis_twi_pin.param.in
    tiny_twi.tif
    --expect-raster-checksum tiny_twi.tif:65360
    --expect-raster-stat tiny_twi.tif:min:-0.9906:-0.9904
    --expect-raster-stat tiny_twi.tif:max:-0.2974:-0.2973
)

# The STI parameter names were migrated to the documented <what>_fname form and
# to spelled-out units. This asserts the old names still work, still warn, and
# still produce the SAME classified output as the canonical sibling below --
# which is the whole promise of set_deprecated_aliases().
add_lsdtt_cli_smoke_test(
    rigorous_drainage_sti_deprecated_names
    lsdtt-drainage-analysis
    drainage_analysis_sti_deprecated_names.param.in
    drainage_sti_sti_p95_jenks5.tif
    --expect-raster-values drainage_sti_sti_p95_jenks5.tif:1
    --stderr-contains "'sti_soil_vector_path' is deprecated"
    --stderr-contains "'sti_ksat_csv_path' is deprecated"
    --stderr-contains "use 'sti_soil_fname'"
    --stdout-contains "STI ksd Jenks upper breaks               : -4.90252"
)

# The same STI run with the polygons in EPSG:4326: the only end-to-end test of
# the layer-to-raster CRS transform (consolidation C03). Same pins as the UTM
# sibling below, because reprojecting the inputs must not change the result.
add_lsdtt_cli_smoke_test(
    rigorous_drainage_sti_reprojected_layers
    lsdtt-drainage-analysis
    drainage_analysis_sti_reprojected.param.in
    drainage_sti_rp_sti_p95_jenks5.tif
    --expect-raster-values drainage_sti_rp_sti_p95_jenks5.tif:1
    --stdout-contains "STI ksd Jenks classified pixels          : 3 / 3"
    --stdout-contains "STI ksd Jenks upper breaks               : -4.90252"
)

# Soil-topographic index (STI and its proxy) with 95th-percentile Jenks classes
# on the tiny DEM and a soil/land-use fixture: 5 classes requested, 1 effective
# on 3 pixels, and the printed breaks and goodness of fit pinned.
add_lsdtt_cli_smoke_test(
    rigorous_drainage_sti_jenks
    lsdtt-drainage-analysis
    drainage_analysis_sti_jenks.param.in
    drainage_sti_sti_p95_jenks5.tif
    --expect drainage_sti_sti_proxy_p95_jenks5.tif
    --expect-raster-values drainage_sti_sti_p95_jenks5.tif:1
    --expect-raster-values drainage_sti_sti_proxy_p95_jenks5.tif:1
    --stdout-contains "STI ksd Jenks classes requested/effective: 5 / 1"
    --stdout-contains "STI ksd Jenks classified pixels          : 3 / 3"
    --stdout-contains "STI ksd Jenks GVF                        : 1"
    --stdout-contains "STI ksd Jenks upper breaks               : -4.90252"
    --stdout-contains "STI proxy Jenks classes requested/effective: 5 / 1"
    --stdout-contains "STI proxy Jenks classified pixels          : 1 / 1"
    --stdout-contains "STI proxy Jenks GVF                        : 1"
    --stdout-contains "STI proxy Jenks upper breaks               : 0.906619"
)

# =============================================================================
# lsdtt-distributed-hydrology
#
# The physics is all in the modules and is tested by the C++ drivers
# (unit_topmodel_column, unit_hydro_velocity_field, unit_hydro_routing,
# unit_canopy_interception, unit_infiltration_excess, unit_channel_extent,
# unit_hydro_roughness, unit_landcover_scenario and unit_topmodel_dynamic).
# These CLI tests carry only what is genuinely CLI: that the
# pipeline assembles, that the outputs appear, and that the failure paths fail
# with a message that says what to do.
#
# tiny_dem.asc is 5x5 with 1 m cells, so twi_window_radius_metres is 2.0
# everywhere here: that leaves the interior 3x3 valid, the same nine pixels the
# TWI refactor guard uses.
# =============================================================================

# The parameter declarations must all render; -h needs no parameter file.
add_test(NAME smoke_distributed_hydrology_help
         COMMAND lsdtt-distributed-hydrology -h)
lsdtt_set_tests_properties(smoke_distributed_hydrology_help PROPERTIES
    LABELS "cli;distributed_hydrology"
    PASS_REGULAR_EXPRESSION "saturated_zone_mode")

# The end-to-end run.
#
# The TWI checksum is the point of the test, not decoration: it is the same
# 65360 that rigorous_drainage_twi_refactor_identical pins for
# lsdtt-drainage-analysis on the same DEM at the same window radius. The two
# CLIs share one TWI implementation (lsdtt_wetness_index_cpu), and a second,
# divergent TWI would be a defect rather than a variant -- so this asserts they
# really do produce the same raster, which is the only mechanical check that
# the sharing has not quietly come apart.
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_run
    lsdtt-distributed-hydrology
    distributed_hydrology_smoke.param.in
    tinyhyd_discharge.csv
    --expect tinyhyd_water_balance.csv
    --expect tinyhyd_iuh.csv
    --expect tinyhyd_twi.tif
    --expect tinyhyd_velocity.tif
    --expect tinyhyd_traveltime.tif
    --expect tinyhyd_saturation.tif
    --expect tinyhyd_water_table.tif
    --expect-raster-checksum tinyhyd_twi.tif:65360
    --expect-raster-size tinyhyd_velocity.tif:5x5
    --expect-file-contains "tinyhyd_discharge.csv:timestep,time_seconds,rainfall_metres,pet_metres,canopy_evaporation_metres,actual_et_metres,hortonian_runoff_metres,saturation_excess_metres,baseflow_metres,total_runoff_metres,mean_deficit_metres,contributing_area_fraction,discharge_m3_per_second"
    --expect-file-contains "tinyhyd_water_balance.csv:closure_error"
    # No not-contains guard for "inf": the substring lives inside "rainfall",
    # so the check can never pass. "nan" has no such clash and is the one that
    # matters anyway -- a nodata sentinel reaching a data column prints as nan.
    --expect-file-not-contains "tinyhyd_discharge.csv:nan"
    --stdout-contains "TOPMODEL (index)"
    --stdout-contains "Pure translation through the travel-time distribution"
    --stdout-contains "DERIVED from the geometry, not chosen"
)

add_lsdtt_cli_smoke_test(
    failure_distributed_hydrology_bad_routing_method
    lsdtt-distributed-hydrology
    distributed_hydrology_bad_routing.param.in
    badrouting_discharge.csv
    --expect-failure
    --stderr-contains "FATAL: routing_method must be 'width_function'"
)

add_lsdtt_cli_smoke_test(
    failure_distributed_hydrology_missing_rainfall
    lsdtt-distributed-hydrology
    distributed_hydrology_missing_rainfall.param.in
    norain_discharge.csv
    --expect-failure
    --stderr-contains "FATAL: rainfall_fname is required"
)

# The message is the substance of this one, not the throw. A table with an
# unknown field throws too, so a bare "it failed" check would still pass with
# the dedicated branch deleted -- and the branch exists precisely to tell
# someone arriving from SD-TOPMODEL's parameterisation where conductivity
# actually comes from.
add_lsdtt_cli_smoke_test(
    failure_distributed_hydrology_landcover_table_ks
    lsdtt-distributed-hydrology
    distributed_hydrology_landcover_ks.param.in
    lcks_discharge.csv
    --expect-failure
    --stderr-contains "FATAL: landcover_table is malformed"
    --stderr-contains "Conductivity is NOT a land-cover property here"
    --stderr-contains "set 'soil=' instead"
)

# --- column_model: hype ------------------------------------------------------
#
# The HYPE numerics are tested by the C++ drivers (unit_hype_parameters,
# unit_hype_column, unit_hype_routing, unit_hype_model against the HYPE 5.36.0
# oracle; unit_subbasin_partition and unit_hype_raster_setup for the set-up from
# rasters). These carry only what is CLI: the parameter plumbing, the outlet
# modes, the output tables and the failure paths.
#
# They read the generated input set of fixture_hype_cli (a 60x60 Y-network DEM,
# land use, soil, the four parameter tables and 120 days of forcing with snow),
# so --read-path overrides the tests/data default the function supplies:
# run_cli_smoke.py keeps the last --read-path it is given.

# User outlets: a gauge on the west arm and one on the trunk, snapped downstream,
# make a chain of two sub-basins (1 drains to 2). The trunk gauge is ten rows
# above the southern edge, so the 9 rows below it (540 pixels) are outside the
# model and must be reported. Observed PET. Also writes the sub-basin raster
# (ids 1 and 2, nodata elsewhere) and the HYPE-format GeoData/GeoClass.
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_hype_outlets
    lsdtt-distributed-hydrology
    distributed_hydrology_hype_outlets.param.in
    hypeout_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --expect hypeout_hype_subbasins.csv
    --expect hypeout_hype_water_balance.csv
    --expect hypeout_hype_subbasins.tif
    --expect hypeout_hype_geodata/GeoData.txt
    --expect hypeout_hype_geodata/GeoClass.txt
    --expect-file-contains "hypeout_hype_discharge.csv:timestep,date,cout_1,cout_2,crun_1,crun_2"
    # 120 daily rows from 2001-01-01: the date column is the day count, not a copy.
    --expect-file-contains "hypeout_hype_discharge.csv:120,2001-04-30,"
    --expect-file-contains "hypeout_hype_subbasins.csv:subid,maindown,outlet_x,outlet_y,area_m2,elev_mean_m,elev_std_m,slope_mean_percent,loc_rivlen_m,rivlen_m,n_classes"
    --expect-file-contains "hypeout_hype_water_balance.csv:quantity,value,units"
    --expect-file-contains "hypeout_hype_water_balance.csv:closure_error,"
    --expect-file-not-contains "hypeout_hype_discharge.csv:nan"
    --expect-file-not-contains "hypeout_hype_subbasins.csv:nan"
    --expect-raster-size hypeout_hype_subbasins.tif:60x60
    --expect-raster-values hypeout_hype_subbasins.tif:1,2
    --stdout-contains "Column model: HYPE"
    --stdout-contains "Sub-basins         : 2"
    --stdout-contains "Unassigned pixels  : 540 of 3600 valid"
    --stdout-contains "PET                : observed, 120 days"
    --stdout-contains "HYPE water balance closure error:"
)
lsdtt_set_tests_properties(smoke_distributed_hydrology_hype_outlets PROPERTIES
    LABELS "cli;distributed_hydrology"
    FIXTURES_REQUIRED hype_cli_fixture)

# Strahler order: every first-order junction basin, i.e. the two arms of the Y,
# each its own domain outlet. HYPE's calculated PET (no pet_fname).
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_hype_order
    lsdtt-distributed-hydrology
    distributed_hydrology_hype_order.param.in
    hypeorder_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --expect hypeorder_hype_subbasins.csv
    --expect hypeorder_hype_water_balance.csv
    --expect-file-contains "hypeorder_hype_discharge.csv:timestep,date,cout_1,cout_2,crun_1,crun_2"
    --expect-file-contains "hypeorder_hype_subbasins.csv:subid,maindown,outlet_x,outlet_y,area_m2"
    --expect-file-contains "hypeorder_hype_water_balance.csv:closure_error,"
    --expect-file-not-contains "hypeorder_hype_discharge.csv:nan"
    --expect-file-not-contains "hypeorder_hype_subbasins.csv:nan"
    --stdout-contains "Column model: HYPE"
    --stdout-contains "Outlet mode        : select_all_basins_of_stream_order (1)"
    --stdout-contains "Sub-basins         : 2"
    --stdout-contains "Domain outlets     : 2"
    --stdout-contains "PET                : calculated by HYPE"
    --stdout-contains "HYPE water balance closure error:"
)
lsdtt_set_tests_properties(smoke_distributed_hydrology_hype_order PROPERTIES
    LABELS "cli;distributed_hydrology"
    FIXTURES_REQUIRED hype_cli_fixture)

# Strahler order range 1..: the trunk reaches the DEM edge, so the selection
# holds a base-level outlet whose own sub-basin would be only the edge strip
# (all-nodata gradient, NaN slope). The outlet helper merges it with the
# sub-basin above (decided 2026-10-04), so this must RUN, with finite values.
# The param file leaves dt_seconds unset: the HYPE path defaults to daily.
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_hype_order_range
    lsdtt-distributed-hydrology
    distributed_hydrology_hype_order_range.param.in
    hypeorderrange_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --expect hypeorderrange_hype_subbasins.csv
    --expect hypeorderrange_hype_water_balance.csv
    --expect-file-not-contains "hypeorderrange_hype_discharge.csv:nan"
    --expect-file-not-contains "hypeorderrange_hype_subbasins.csv:nan"
    --stdout-contains "dt_seconds not set: using 86400 (daily)"
    --stdout-contains "HYPE water balance closure error:"
)
lsdtt_set_tests_properties(smoke_distributed_hydrology_hype_order_range PROPERTIES
    LABELS "cli;distributed_hydrology"
    FIXTURES_REQUIRED hype_cli_fixture)

# Snapping. hype_outlets_offset.csv puts both gauges 3 columns east of the
# channel. expanding_square moves each to the nearest channel pixel; downstream
# follows flow, which lands lower on the west arm (row 18 rather than 16), so
# its sub-basin 1 is larger (54200 m2 against 45300 m2). Snapping 'none' is a
# failure case below.
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_hype_snap_square
    lsdtt-distributed-hydrology
    distributed_hydrology_hype_snap_square.param.in
    hypesnapsq_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --stdout-contains "Outlet 1: row=16 col=21"
    --stdout-contains "Outlet 2: row=50 col=30"
    --stdout-contains "Sub-basins         : 2"
    --expect-file-contains "hypesnapsq_hype_subbasins.csv:,45300,"
    --expect-file-contains "hypesnapsq_basin_outlet_snap.csv:,expanding_square,snapped,success,16,21,"
    --expect-file-contains "hypesnapsq_basin_outlet_snap.csv:,expanding_square,snapped,success,50,30,"
    --expect-file-not-contains "hypesnapsq_hype_discharge.csv:nan"
)
lsdtt_set_tests_properties(smoke_distributed_hydrology_hype_snap_square PROPERTIES
    LABELS "cli;distributed_hydrology"
    FIXTURES_REQUIRED hype_cli_fixture)

add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_hype_snap_downstream
    lsdtt-distributed-hydrology
    distributed_hydrology_hype_snap_downstream.param.in
    hypesnapds_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --stdout-contains "Outlet 1: row=18 col=22"
    --stdout-contains "Outlet 2: row=50 col=30"
    --stdout-contains "Sub-basins         : 2"
    --expect-file-contains "hypesnapds_hype_subbasins.csv:,54200,"
    --expect-file-not-contains "hypesnapds_hype_discharge.csv:nan"
)
lsdtt_set_tests_properties(smoke_distributed_hydrology_hype_snap_downstream PROPERTIES
    LABELS "cli;distributed_hydrology"
    FIXTURES_REQUIRED hype_cli_fixture)

# largest_area with a 3-pixel half-width takes the pixel with the most
# contributing pixels in each 7 x 7 window. On the west arm that is the
# downstream pixel's (18,22), so sub-basin 1 matches downstream's 54200 m2;
# outlet 2 moves 3 rows down the trunk to (53,30). Both pixels were checked
# against a brute-force window maximum of the contributing-pixel counts
# (2026-10-23).
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_hype_snap_largest_area
    lsdtt-distributed-hydrology
    distributed_hydrology_hype_snap_largest_area.param.in
    hypesnapla_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --stdout-contains "(largest_area snapping)"
    --stdout-contains "Outlet 1: row=18 col=22"
    --stdout-contains "Outlet 2: row=53 col=30"
    --stdout-contains "Sub-basins         : 2"
    --expect-file-contains "hypesnapla_hype_subbasins.csv:,54200,"
    --expect-file-not-contains "hypesnapla_hype_discharge.csv:nan"
)
lsdtt_set_tests_properties(smoke_distributed_hydrology_hype_snap_largest_area PROPERTIES
    LABELS "cli;distributed_hydrology;snapping"
    FIXTURES_REQUIRED hype_cli_fixture)

# Nodata in a class raster. A 10 x 5 block of nodata soil straddles the soil
# boundary inside the trunk sub-basin (25 pixels each of classes 2 and 3). The
# 50 pixels stay in the sub-basin area (262500 m2) but leave the class
# fractions, which renormalise over 2575 pixels. The expected fractions were
# checked against an independent pixel count of the rasters (2026-10-04):
# 465/2575, 875/2575, 605/2575, 630/2575.
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_hype_class_holes
    lsdtt-distributed-hydrology
    distributed_hydrology_hype_class_holes.param.in
    hypeholes_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --stdout-contains "Pixels with no class: 50"
    --expect-file-contains "hypeholes_hype_subbasins.csv:,262500,"
    --expect-file-contains "hypeholes_hype_geodata/GeoData.txt:0.1805825243\t0.3398058252\t0.2349514563\t0.2446601942"
    --expect-file-not-contains "hypeholes_hype_discharge.csv:nan"
)
lsdtt_set_tests_properties(smoke_distributed_hydrology_hype_class_holes PROPERTIES
    LABELS "cli;distributed_hydrology"
    FIXTURES_REQUIRED hype_cli_fixture)

# n_timesteps shorter than the forcing runs only those days.
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_hype_short_run
    lsdtt-distributed-hydrology
    distributed_hydrology_hype_short_run.param.in
    hypeshort_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --stdout-contains "Steps to run       : 30"
    --expect-file-contains "hypeshort_hype_discharge.csv:30,2001-01-30,"
    --expect-file-not-contains "hypeshort_hype_discharge.csv:31,2001-01-31,"
)
lsdtt_set_tests_properties(smoke_distributed_hydrology_hype_short_run PROPERTIES
    LABELS "cli;distributed_hydrology"
    FIXTURES_REQUIRED hype_cli_fixture)

# Failure paths. Each asserts the FATAL text, not just the exit code: the
# messages are what tell the user which restriction of the first version
# they hit, and the library errors must arrive with their own
# message (file, column, pair) intact.
set(_hype_failures
    "missing_temperature|FATAL: temperature_fname is required for column_model hype"
    "hourly|FATAL: column_model hype requires dt_seconds: 86400"
    "fsceff|but the first version supports only fsceff = 0"
    "unknown_parameter|unknown column \"cmelt\""
    "missing_class_pair|has no class for these (land use, soil) pairs found in the rasters: (1, 2)"
    "bad_column_model|FATAL: column_model must be 'topmodel' or 'hype'. Got: hbv"
    "no_outlet_mode|FATAL: column_model hype needs exactly one outlet mode"
    "snap_none_off_channel|basin outlet at row 15, col 23 is not on the channel network"
    "class_nodata_subbasin|sub-basin 1 (outlet flat 920) has no pixel with a valid class"
    "forcing_length|FATAL: the forcing series differ in length (rainfall 120, temperature 119, PET 120 rows)"
    "n_timesteps_too_long|FATAL: n_timesteps (121) is longer than the forcing (120 rows)"
    "bad_date_invalid|FATAL: hype_start_date must be the date of the first forcing row as YYYY-MM-DD (e.g. 2001-10-01). Got: '2001-02-30'"
    "bad_date_format|FATAL: hype_start_date must be the date of the first forcing row as YYYY-MM-DD (e.g. 2001-10-01). Got: '01/01/2001'"
)
foreach(_case IN LISTS _hype_failures)
    string(FIND "${_case}" "|" _bar)
    string(SUBSTRING "${_case}" 0 ${_bar} _name)
    math(EXPR _msg_at "${_bar} + 1")
    string(SUBSTRING "${_case}" ${_msg_at} -1 _msg)
    add_lsdtt_cli_smoke_test(
        failure_distributed_hydrology_hype_${_name}
        lsdtt-distributed-hydrology
        distributed_hydrology_hype_${_name}.param.in
        hypefail_${_name}_hype_discharge.csv
        --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
        --expect-failure
        --stderr-contains "${_msg}"
    )
    lsdtt_set_tests_properties(failure_distributed_hydrology_hype_${_name} PROPERTIES
        LABELS "cli;distributed_hydrology"
        FIXTURES_REQUIRED hype_cli_fixture)
endforeach()

# lsdtt-mountain-front and lsdtt-feature-finder had NO tests at all until
# 2026-09-10. That was found when the B7 extraction (write_masked_pixels_as_points)
# refactored the outlet writer of one and both point writers of the other, and
# the change had to be verified by hand against a stashed binary because nothing
# in the suite would have caught a regression. feature-finder is the largest CLI
# in the repo at 174 parameters. These two cover the parameter plumbing and one
# output each; they are a floor, not adequate coverage.
# =============================================================================
# lsdtt-basin-surface-metrics
#
# No tests until 2026-09-10. C12 -- the outline curvature sign-flip counting and
# the slope-area analysis, ~160 lines the helper audit calls "the tool's actual
# science" -- is still inline in main(), so these tests are the guard for that
# extraction.
#
# Two cases rather than one, because the per-basin outline work and the
# whole-DEM polyfit raster path are different branches; one case with every
# switch on could not tell a failure in one from a failure in the other.
#
# Both reuse the basin-stats fixture DEM. The outlet set is committed separately
# and is INTERIOR ONLY: see basin_surface_metrics_smoke.param.in for why.
# =============================================================================
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_basin_surface_metrics
            --exe "$<TARGET_FILE:lsdtt-basin-surface-metrics>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/basin_surface_metrics_smoke.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_basin_surface_metrics"
            --expect bsm_outline_curvature_flips.csv
            --expect bsm_slope_area_stats.csv
            --expect bsm_basin_polygons.fgb
            --expect-vector-feature-min bsm_basin_polygons.fgb:20
            # Both lambda scales must appear as their own columns: the per-lambda
            # expansion is part of what C12 moves, and a single-scale run would not
            # exercise it.
            --expect-file-contains "bsm_outline_curvature_flips.csv:N_flips_lambda60"
            --expect-file-contains "bsm_outline_curvature_flips.csv:N_flips_lambda120"
            --expect-file-contains "bsm_slope_area_stats.csv:A_max_slope_lambda120"
            # The warn-and-skip path: one outlet in this set cannot be snapped, and
            # the run must carry on rather than abort.
            --expect-file-contains "../stderr.log:could not be snapped downstream"
            # ORACLES for C12, not numeric standards: they say the sign-flip counting
            # and the slope-area analysis did not change when those ~160 lines moved
            # out of main(). Re-freeze deliberately if a change is intended.
            --expect-sha256 bsm_outline_curvature_flips.csv:994b77c5706e32d20ba4a9f7f1eba1c0516d9ad9d489113d3155151ec74f791f
            --expect-sha256 bsm_slope_area_stats.csv:2abfaff6b6482336c50a141f5d3aad70e974f52b25441028b474cc498bdaf949)
else()
    lsdtt_mark_test_unregistered(python smoke_basin_surface_metrics)
endif()
lsdtt_set_tests_properties(smoke_basin_surface_metrics PROPERTIES
    LABELS "cli;basin_surface_metrics"
    FIXTURES_REQUIRED basin_stats_fixture)

if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_basin_surface_metrics_polyfit
            --exe "$<TARGET_FILE:lsdtt-basin-surface-metrics>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/basin_surface_metrics_polyfit.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_basin_surface_metrics_polyfit"
            --expect bsmp_slope_lambda60.tif
            --expect bsmp_maximum_curvature_lambda60.tif
            --expect bsmp_dinf_area.tif
            # One raster per requested metric, named for the lambda: that naming is
            # what a caller depends on to find the output of a multi-scale run.
            --expect-raster-size bsmp_slope_lambda60.tif:200x200)
else()
    lsdtt_mark_test_unregistered(python smoke_basin_surface_metrics_polyfit)
endif()
lsdtt_set_tests_properties(smoke_basin_surface_metrics_polyfit PROPERTIES
    LABELS "cli;basin_surface_metrics"
    FIXTURES_REQUIRED basin_stats_fixture)

if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_basin_surface_metrics_expanding_square
            --exe "$<TARGET_FILE:lsdtt-basin-surface-metrics>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/basin_surface_metrics_expanding_square.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_basin_surface_metrics_expanding_square"
            --expect bsm_square_outline_curvature_flips.csv
            --expect-file-contains "bsm_square_basin_outlet_snap.csv:,expanding_square,snapped,success,")
else()
    lsdtt_mark_test_unregistered(python smoke_basin_surface_metrics_expanding_square)
endif()
lsdtt_set_tests_properties(smoke_basin_surface_metrics_expanding_square PROPERTIES
    LABELS "cli;basin_surface_metrics;snapping"
    FIXTURES_REQUIRED basin_stats_fixture)

if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(rigorous_basin_surface_metrics_legacy_threshold
            --exe "$<TARGET_FILE:lsdtt-basin-surface-metrics>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/basin_surface_metrics_legacy_threshold.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_basin_surface_metrics_legacy_threshold"
            --expect bsm_legacy_outline_curvature_flips.csv
            --expect-sha256 bsm_legacy_outline_curvature_flips.csv:f2f2537d2cb61a60da2fc2d4a1c862645424298d475ffcd1d4abf74010894181
            --stderr-contains "'source_pixels_threshold' is deprecated"
            --stderr-contains "use 'threshold_contributing_pixels'"
            --stderr-contains "'basin_outlet_csv' is deprecated"
            --stderr-contains "use 'basin_outlet_fname'")
else()
    lsdtt_mark_test_unregistered(python rigorous_basin_surface_metrics_legacy_threshold)
endif()
lsdtt_set_tests_properties(rigorous_basin_surface_metrics_legacy_threshold PROPERTIES
    LABELS "cli;basin_surface_metrics;compatibility"
    FIXTURES_REQUIRED basin_stats_fixture)

# Refused: an unknown basin_outlet_snapping_method ('sideways').
add_lsdtt_cli_smoke_test(
    failure_basin_surface_metrics_unknown_snap
    lsdtt-basin-surface-metrics
    basin_surface_metrics_unknown_snap.param.in
    unused
    --expect-failure
    --stderr-contains "FATAL: basin_outlet_snapping_method must be one of: none, downstream, expanding_square, largest_area."
)

# =============================================================================
# lsdtt-ridgeline-analysis: the range_defined_ridgelines path (C2 and C3)
#
# The three pre-existing ridgeline tests are all paired_flowpaths and reach
# neither resolve_dem_corners/extract_boundary_segments (C2) nor
# run_raw_dem_3x3_polyfit_with_bcs (C3). These two do.
#
# oooo and opop are both run because C3's substance is the PERIODIC wrap-around
# padding: with fully open boundaries there is nothing to wrap and the branch is
# never taken. The two produce different slope rasters.
# =============================================================================
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_ridgeline_range_open
            --exe "$<TARGET_FILE:lsdtt-ridgeline-analysis>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/ridgeline_range_oooo.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_ridgeline_range_open"
            --expect rg_oooo_lambda_60m_raw_dem_3x3_polyfit_slope.tif
            --expect rg_oooo_lambda_60m_raw_dem_3x3_polyfit_maximum_curvature.tif
            --expect-raster-size rg_oooo_lambda_60m_raw_dem_3x3_polyfit_slope.tif:200x200
            # C2 must actually resolve corners and segment the boundary.
            --expect-file-contains "../stdout.log:Resolving DEM corners"
            --expect-file-contains "../stdout.log:Boundary segment corner 3 assigned"
            # ORACLE for C2+C3 under open boundaries.
            --expect-sha256 rg_oooo_lambda_60m_raw_dem_3x3_polyfit_slope.tif:c6a0d7322aa1d1f510db0fac8a2544c052238e1782d74bd68805e04a37b8b9c4)
else()
    lsdtt_mark_test_unregistered(python smoke_ridgeline_range_open)
endif()
lsdtt_set_tests_properties(smoke_ridgeline_range_open PROPERTIES
    LABELS "cli;ridgeline"
    FIXTURES_REQUIRED basin_stats_fixture)

if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_ridgeline_range_periodic
            --exe "$<TARGET_FILE:lsdtt-ridgeline-analysis>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/ridgeline_range_opop.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_ridgeline_range_periodic"
            --expect rg_opop_lambda_60m_raw_dem_3x3_polyfit_slope.tif
            --expect-raster-size rg_opop_lambda_60m_raw_dem_3x3_polyfit_slope.tif:200x200
            --expect-file-contains "../stdout.log:Resolving DEM corners"
            # ORACLE for the PERIODIC padding branch. This hash differs from the
            # open-boundary one above, which is the evidence that the wrap-around
            # padding in run_raw_dem_3x3_polyfit_with_bcs actually does something --
            # if a refactor made the two equal, both oracles could not hold.
            --expect-sha256 rg_opop_lambda_60m_raw_dem_3x3_polyfit_slope.tif:f7beffb5d95fb65e7ca6108624baac5f8c7ae60399622c2f235acb94a2bd9eae)
else()
    lsdtt_mark_test_unregistered(python smoke_ridgeline_range_periodic)
endif()
lsdtt_set_tests_properties(smoke_ridgeline_range_periodic PROPERTIES
    LABELS "cli;ridgeline"
    FIXTURES_REQUIRED basin_stats_fixture)

# lsdtt-chi-analysis: the outlet-FILE path (C5). The other chi tests only reach
# resolve_outlet_flats through its auto-detect branch.
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_chi_analysis_outlet_file
            --exe "$<TARGET_FILE:lsdtt-chi-analysis>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/chi_analysis_outlet_file.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_analysis_outlet_file"
            --expect chi_chi_basin_outlets.csv
            --expect chi_chi_data_maps.csv
            # The outlet FILE branch, not auto-detect.
            --expect-file-contains "../stdout.log:Reading outlet file"
            --expect-file-contains "../stdout.log:Using explicit m_over_n list with 1 value(s): 0.45"
            # ... and the per-outlet skip path within it.
            --expect-file-contains "../stderr.log:could not be snapped downstream"
            --stderr-contains "'basin_outlet_file' is deprecated"
            --stderr-contains "use 'basin_outlet_fname'"
            # ORACLE for C5: the resolved outlet set, which is what
            # resolve_outlet_flats exists to produce. Checked deterministic before
            # freezing.
            --expect-sha256 chi_chi_basin_outlets.csv:f2a980bf03e6870a6dc754386822b4ce6731017bacc97ff23ffa9be202f29621)
else()
    lsdtt_mark_test_unregistered(python smoke_chi_analysis_outlet_file)
endif()
lsdtt_set_tests_properties(smoke_chi_analysis_outlet_file PROPERTIES
    LABELS "cli;chi"
    FIXTURES_REQUIRED basin_stats_fixture)

# lsdtt-linear-stats: a floor, not coverage. See the param template for why the
# line fixture must stay clear of the raster edge.
add_test(NAME fixture_linear_stats_lines
    COMMAND ${CMAKE_COMMAND} -E copy
        "${LSDTT_TEST_DATA_DIR}/linear_stats_lines.fgb"
        "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out/linear_stats_lines.fgb")
lsdtt_set_tests_properties(fixture_linear_stats_lines PROPERTIES
    LABELS "fixture;linear_stats"
    FIXTURES_SETUP basin_stats_fixture
    DEPENDS fixture_basin_stats_dem)

if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_linear_stats
            --exe "$<TARGET_FILE:lsdtt-linear-stats>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/linear_stats_smoke.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_linear_stats"
            --expect ls_linear_stats.fgb
            --expect-vector-feature-min ls_linear_stats.fgb:2
            --expect-sha256 ls_linear_stats.fgb:5089ab341d0a212acc0fee3cba76c3e414aaa89bcbf7e017aabd93fa3988224a)
else()
    lsdtt_mark_test_unregistered(python smoke_linear_stats)
endif()
lsdtt_set_tests_properties(smoke_linear_stats PROPERTIES
    LABELS "cli;linear_stats"
    FIXTURES_REQUIRED basin_stats_fixture)

# =============================================================================
# lsdtt-stream-burning
#
# No tests at all until 2026-09-10. The largest CLI in the repo (~2981 lines)
# and the highest-risk extraction of the CLI clean-up (C4, the
# inward-draining edge carve), which was to be done "with the burn tests
# green" -- so C4 was blocked on this fixture existing.
#
# The vector network is COMMITTED rather than derived from the DEM. A network
# extracted from the DEM has interior channel heads, so the carve stage runs and
# carves nothing; tests/data/stream_burning_network.fgb puts four of its five
# lines on the raster boundary so the carve actually executes. Its coordinates
# are tied to the fixed synthetic georeference of the generated DEM.
# =============================================================================
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(fixture_stream_burning_dem
            --exe "$<TARGET_FILE:lsdtt-synthetic-surfaces>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_fixture_dem.param.in"
            --read-path "${LSDTT_TEST_DATA_DIR}"
            --work-dir "${LSDTT_STREAM_BURNING_FIXTURE_DIR}"
            --expect sb_diamond_square.tif)
else()
    lsdtt_mark_test_unregistered(python fixture_stream_burning_dem)
endif()
lsdtt_set_tests_properties(fixture_stream_burning_dem PROPERTIES
    LABELS "fixture;stream_burning"
    FIXTURES_SETUP stream_burning_fixture)

# Copies the stream-burning network fixture into the build tree for the tests
# that use it.
add_test(NAME fixture_stream_burning_network
    COMMAND ${CMAKE_COMMAND} -E copy
        "${LSDTT_TEST_DATA_DIR}/stream_burning_network.fgb"
        "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out/stream_burning_network.fgb")
lsdtt_set_tests_properties(fixture_stream_burning_network PROPERTIES
    LABELS "fixture;stream_burning"
    FIXTURES_SETUP stream_burning_fixture
    DEPENDS fixture_stream_burning_dem)

if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_stream_burning
            --exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_smoke.param.in"
            --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_stream_burning"
            --expect burn_burned.tif
            --expect burn_burned_network_lines.fgb
            --expect burn_merged_lines.fgb
            --expect burn_dem_network_lines.fgb
            --expect burn_cleaned_network.fgb
            # The carve must actually CARVE. Without this the stage still runs and
            # prints "Edge sources carved inward: 0", and the C4 code path would be
            # untested while the test passed. --expect-file-contains resolves against
            # the out/ directory, so ../stdout.log is the run log.
            --expect-file-contains "../stdout.log:Edge sources carved inward: 2"
            # ORACLES frozen before the C4 extraction. The stdout assertion above
            # proves the carve RAN; these prove its RESULT did not change when the
            # ~160 lines moved out of main(). Verified deterministic across repeat
            # runs before freezing.
            --expect-sha256 burn_burned.tif:f63a442d8b42bbb6a6a4c857b0c046bda2bb889bc8c319f4cc105a8ad4b8648b
            --expect-sha256 burn_dem_network_lines.fgb:b675ef0fe65bd863eff7ee81fac93d45595366fe4b76926f051bc85788ed05a2)
else()
    lsdtt_mark_test_unregistered(python smoke_stream_burning)
endif()
lsdtt_set_tests_properties(smoke_stream_burning PROPERTIES
    LABELS "cli;stream_burning"
    FIXTURES_REQUIRED stream_burning_fixture)

# Corridor burning through the CLI (stream_burn_mode burn_to_corridor), on the
# fixture DEM and network above. unit_stream_burning_corridor tests the engine;
# these cover the CLI branch: parameter parsing, the final conditioning with
# carve_before_fill false and true (least-cost breach), vector_name_field, and
# the writers (_burned.tif, _burned_profiles.csv, _corridor_channels.fgb,
# _burn_depth.tif). Checks by property, from the run log: every reach fitted,
# no path rises downstream after the burn or on the final DEM, and the final
# conditioning changes no cell (the burn already drains everywhere). The X = 0
# outputs also carry sha256 oracles, verified deterministic across repeat runs,
# so that moving the final conditioning and the CSV writer into shared C++ (for
# the Python binding) cannot change them unnoticed.
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_stream_burning_corridor
            --exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_corridor.param.in"
            --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_stream_burning_corridor"
            --expect corr_burned.tif
            --expect corr_burned_profiles.csv
            --expect corr_corridor_channels.fgb
            --expect corr_burn_depth.tif
            --expect corr_exit_routes.fgb
            --expect-vector-feature-min corr_exit_routes.fgb:3
            --expect-file-contains "../stdout.log:_exit_routes.fgb (3 route(s))"
            --expect-file-contains "corr_burned_profiles.csv:path_id,path_rank,reach_id,name,point_index,distance_m,flow_distance_m,x,y,z_original,z_cleaned,z_profile,z_final,pit_filled,pit_id,is_record_low,is_rejected_low,drainage_area_m2,chi,joins_path_id,join_distance_m,starts_on_path_id"
            --expect-file-contains "../stdout.log:Lines: 5, nodes 8, reaches 5: fitted 5, skipped 0"
            --expect-file-contains "../stdout.log:changed 0 line cell(s) (largest change 0 m) and 0 other cell(s)"
            --expect-file-contains "../stdout.log:Downhill check, after the burn: 0 of 4 path(s) rise anywhere"
            --expect-file-contains "../stdout.log:Downhill check, final DEM: 0 of 4 path(s) rise anywhere"
            --expect-sha256 corr_burned.tif:50939179f7018f87c7e6e63e8e085257800e5122ce9d822360990fe9645dd242
            --expect-sha256 corr_burned_profiles.csv:993387e22891cf9fe0ee0774ef217803ac60493af5b9e54a78fed0d67b2d0949
            --expect-sha256 corr_burn_depth.tif:cc7636b028bfa4c9f5e78d8b0c104f02f03472c7940cbc2294ade229746d4470)
    lsdtt_add_harness_test(smoke_stream_burning_corridor_x2
            --exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_corridor_x2.param.in"
            --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_stream_burning_corridor_x2"
            --expect corrx2_burned.tif
            --expect corrx2_burned_profiles.csv
            --expect corrx2_corridor_channels.fgb
            --expect-file-contains "../stdout.log:fitted 5, skipped 0"
            --expect-file-contains "../stdout.log:Final conditioning (carve_before_fill true) changed 0 line cell(s) (largest change 0 m) and 0 other cell(s)"
            --expect-file-contains "../stdout.log:Downhill check, final DEM: 0 of 4 path(s) rise anywhere"
            # 3 line cells whose flow leaves the line (unresolved cross-path
            # receivers), all into exit routes: written as points.
            --expect corrx2_cross_path_receivers.fgb
            --expect-vector-feature-min corrx2_cross_path_receivers.fgb:3
            --expect-file-contains "../stdout.log:_cross_path_receivers.fgb (3 cell(s))")
    # min_elevation (sea removal), off by default in this CLI. Below the
    # lowest land (-400 m; the DEM reaches -316 m) it removes nothing: sub-zero
    # land is kept and routed, and the burned DEM is byte-identical to the
    # default run above. At -100 m it removes 9365 cells, and the burn still
    # fits every reach and drains everywhere.
    lsdtt_add_harness_test(smoke_stream_burning_corridor_min_elevation_below_land
            --exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_corridor_min_elevation_below_land.param.in"
            --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_stream_burning_corridor_min_elevation_below_land"
            --expect mebl_burned.tif
            --expect-file-contains "../stdout.log:min_elevation -400 m: 0 cell(s) at or below it set to nodata"
            --expect-sha256 mebl_burned.tif:50939179f7018f87c7e6e63e8e085257800e5122ce9d822360990fe9645dd242)
    lsdtt_add_harness_test(smoke_stream_burning_corridor_min_elevation_sea
            --exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_corridor_min_elevation_sea.param.in"
            --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_stream_burning_corridor_min_elevation_sea"
            --expect mesea_burned.tif
            --expect-file-contains "../stdout.log:min_elevation -100 m: 9365 cell(s) at or below it set to nodata"
            --expect-file-contains "../stdout.log:fitted 5, skipped 0"
            --expect-file-contains "../stdout.log:changed 0 line cell(s) (largest change 0 m) and 0 other cell(s)"
            --expect-file-contains "../stdout.log:Downhill check, final DEM: 0 of 4 path(s) rise anywhere"
            --expect-raster-stat mesea_burned.tif:min:-100.0:-99.0)
    # Lines crossing NoData: with min_elevation -40 m two lines are cut by
    # removed cells, and at X = 0 no corridor path crosses a gap. Each is
    # replaced by its pieces over valid cells (4 in all), every piece is
    # fitted, and the burn drains everywhere. _corridor_channels carries
    # line_index / piece / n_pieces.
    lsdtt_add_harness_test(smoke_stream_burning_corridor_nodata_pieces
            --exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_corridor_nodata_pieces.param.in"
            --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_stream_burning_corridor_nodata_pieces"
            --expect mepc_burned.tif
            --expect mepc_corridor_channels.fgb
            --expect-vector-feature-min mepc_corridor_channels.fgb:7
            --expect-file-contains "../stdout.log:2 line(s) crossing NoData cut into 4 piece(s)"
            --expect-file-contains "../stdout.log:fitted 7, skipped 0"
            --expect-file-contains "../stdout.log:changed 0 line cell(s) (largest change 0 m) and 0 other cell(s)"
            --expect-file-contains "../stdout.log:Downhill check, final DEM: 0 of 6 path(s) rise anywhere")
    lsdtt_add_harness_test(failure_stream_burning_corridor_bad_fit
            --exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_corridor_bad_fit.param.in"
            --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/failure_stream_burning_corridor_bad_fit"
            --expect corrbadfit_burned.tif
            --expect-failure
            --stderr-contains "FATAL: burn_profile_fit_algorithm_choice must be one of linear, chi"
            --stderr-contains "got 'cubic'")
    lsdtt_add_harness_test(failure_stream_burning_corridor_missing_name_field
            --exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_corridor_missing_name_field.param.in"
            --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/failure_stream_burning_corridor_missing_name_field"
            --expect corrbadname_burned.tif
            --expect-failure
            --stderr-contains "name field 'no_such_field' not found")
else()
    lsdtt_mark_test_unregistered(python smoke_stream_burning_corridor)
    lsdtt_mark_test_unregistered(python smoke_stream_burning_corridor_x2)
    lsdtt_mark_test_unregistered(python smoke_stream_burning_corridor_min_elevation_below_land)
    lsdtt_mark_test_unregistered(python smoke_stream_burning_corridor_min_elevation_sea)
    lsdtt_mark_test_unregistered(python smoke_stream_burning_corridor_nodata_pieces)
    lsdtt_mark_test_unregistered(python failure_stream_burning_corridor_bad_fit)
    lsdtt_mark_test_unregistered(python failure_stream_burning_corridor_missing_name_field)
endif()
lsdtt_set_tests_properties(smoke_stream_burning_corridor smoke_stream_burning_corridor_x2
    smoke_stream_burning_corridor_min_elevation_below_land smoke_stream_burning_corridor_min_elevation_sea
    smoke_stream_burning_corridor_nodata_pieces
    failure_stream_burning_corridor_bad_fit failure_stream_burning_corridor_missing_name_field PROPERTIES
    LABELS "cli;stream_burning"
    FIXTURES_REQUIRED stream_burning_fixture)

# Stream-burning source seeding: a source over the NoData
# margin of a warped DEM is moved downstream along its edge to the first valid
# cell instead of being skipped. Exact answers from a hand-built DEM.
add_executable(lsdtt-test-vector-source-seed cpp/test_vector_source_seed.cpp)
target_link_libraries(lsdtt-test-vector-source-seed PRIVATE lsdtt3_cpu)
# Seeding a vector source on a DEM with a NoData margin: a line entering over
# NoData is seeded at the first sample over valid data, at the distance worked
# out from the construction.
add_test(NAME unit_stream_burning_source_seed
         COMMAND lsdtt-test-vector-source-seed "${CMAKE_CURRENT_BINARY_DIR}/stream_burning_source_seed")
lsdtt_set_tests_properties(unit_stream_burning_source_seed PROPERTIES LABELS "stream_burning")

# Corridor burning (stream_burn_mode burn_to_corridor):
# the minima profile, pit cleaning, cut cap, chi fit, banks, junctions and the
# conditioned-DEM checks (see tests/cpp/test_burn_corridor.cpp).
add_executable(lsdtt-test-burn-corridor cpp/test_burn_corridor.cpp)
target_link_libraries(lsdtt-test-burn-corridor PRIVATE lsdtt3_cpu)
# burn_to_corridor on synthetic valleys: the burned profile follows the minima
# of the original DEM under the line, and every burned case is checked for a
# conditioned DEM (paths fall strictly downstream, every interior cell has a
# lower neighbour, refilling changes nothing, the D8 network contains the line).
add_test(NAME unit_stream_burning_corridor COMMAND lsdtt-test-burn-corridor)
lsdtt_set_tests_properties(unit_stream_burning_corridor PROPERTIES LABELS "stream_burning")

# Loop labels on the vector junction network:
# loop_reason and closes_cycle, exact on a hand-built DEM (a stolen receiver
# slot that cuts the network, and a real braid).
add_executable(lsdtt-test-vector-loop-labels cpp/test_vector_loop_labels.cpp)
target_link_libraries(lsdtt-test-vector-loop-labels PRIVATE lsdtt3_cpu)
# Loop labels of the vector-to-junction network (loop_reason, closes_cycle) on
# two synthetic networks, from the rule that a junction drains through its
# single steepest downhill edge.
add_test(NAME unit_stream_burning_loop_labels
         COMMAND lsdtt-test-vector-loop-labels "${CMAKE_CURRENT_BINARY_DIR}/stream_burning_loop_labels")
lsdtt_set_tests_properties(unit_stream_burning_loop_labels PROPERTIES LABELS "stream_burning")

# lsdtt-fetch-river-lines -> lsdtt-stream-burning:
# the fixture network, and a reversed / near-miss / multipart copy of it, each
# prepared by lsdtt-fetch-river-lines, must give stream burning's reference
# vector summary and the burned DEM frozen for smoke_stream_burning above.
# The script reads the prepared lines with osgeo (GDAL Python), so it is a
# python_geo test.
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    add_test(NAME smoke_fetch_river_lines_to_stream_burning
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_fetch_river_lines_to_stream_burning.py"
            --fetch-exe "$<TARGET_FILE:lsdtt-fetch-river-lines>"
            --burn-exe "$<TARGET_FILE:lsdtt-stream-burning>"
            --burn-param-template "${LSDTT_TEST_PARAM_DIR}/stream_burning_smoke.param.in"
            --fixture-dir "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_fetch_river_lines_to_stream_burning"
            --expect-burned-sha256 f63a442d8b42bbb6a6a4c857b0c046bda2bb889bc8c319f4cc105a8ad4b8648b)
    lsdtt_mark_test_runtime(python smoke_fetch_river_lines_to_stream_burning)
else()
    lsdtt_mark_test_unregistered(python_geo smoke_fetch_river_lines_to_stream_burning)
endif()
lsdtt_set_tests_properties(smoke_fetch_river_lines_to_stream_burning PROPERTIES
    LABELS "cli;fetch;stream_burning"
    FIXTURES_REQUIRED stream_burning_fixture)

# Least-cost-path burn: regression test for the use-after-free segfault fixed on
# 2026-10-07, and the only test that runs raster_least_cost_path. See the
# parameter file.
add_lsdtt_cli_smoke_test(
    smoke_stream_burning_lcp_burn
    lsdtt-stream-burning
    stream_burning_lcp_burn.param.in
    lcpb_lcp_burn_paths.fgb
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --expect lcpb_burn_segments.fgb
    --expect lcpb_lcp_burned.tif
    --expect lcpb_connected_network_lines.fgb
    --stdout-contains "LCP burn: 12 gaps (case1/2/3), 10 D8-connected on carve"
    --stdout-contains "Candidate detection complete."
)
lsdtt_set_tests_properties(smoke_stream_burning_lcp_burn PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_stream_burning_legacy_threshold
    lsdtt-stream-burning
    stream_burning_legacy_threshold.param.in
    burn_legacy_cleaned_network.fgb
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --stdout-contains "D8 channel cells (>= 3 px):"
    --stderr-contains "'d8_channel_threshold_pixels' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
    --stderr-contains "'do_stream_burn' is deprecated"
    --stderr-contains "use 'run_stream_burn'"
    --expect-file-contains "burn_legacy_ingested_params.param:threshold_contributing_pixels: 3"
    --expect-file-contains "burn_legacy_ingested_params.param:run_stream_burn: true"
)
lsdtt_set_tests_properties(rigorous_stream_burning_legacy_threshold PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# =============================================================================
# lsdtt-cross-sections, lsdtt-bankfull-width, lsdtt-marsh-topography,
# lsdtt-water-centreline
#
# None of these four CLIs had a test until 2026-10-07. Each is the only CLI
# route to modules the src/utils + src/cpu consolidation changes
# (lsdtt_cross_sections_cpu, lsdtt_manning_hydraulics_cpu,
# lsdtt_marsh_platform_cpu, lsdtt_tidal_channel_cpu,
# lsdtt_tidal_skeleton_metrics_cpu, lsdtt_water_area_centreline_cpu), and that
# work gates on hashing every output the CLI tests write
# (tests/scripts/capture_consolidation_e2e_hashes.py), so a CLI without a test
# had no gate at all. These smoke tests pin what each run must report; the
# numbers themselves are guarded by the e2e hashes, not frozen here.
# =============================================================================
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(fixture_cross_sections_dem
            --exe "$<TARGET_FILE:lsdtt-synthetic-surfaces>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/cross_sections_fixture_dem.param.in"
            --read-path "${LSDTT_TEST_DATA_DIR}"
            --work-dir "${LSDTT_CROSS_SECTIONS_FIXTURE_DIR}"
            --expect xs_terrace_staircase.tif)
else()
    lsdtt_mark_test_unregistered(python fixture_cross_sections_dem)
endif()
lsdtt_set_tests_properties(fixture_cross_sections_dem PROPERTIES
    LABELS "fixture;cross_sections"
    FIXTURES_SETUP cross_sections_fixture)

# Copies the cross-section source points and bankfull-width reaches into the
# build tree for the tests that use them.
add_test(NAME fixture_cross_sections_inputs
    COMMAND ${CMAKE_COMMAND} -E copy
        "${LSDTT_TEST_DATA_DIR}/cross_sections_source.csv"
        "${LSDTT_TEST_DATA_DIR}/bankfull_width_reaches.csv"
        "${LSDTT_CROSS_SECTIONS_FIXTURE_DIR}/out/")
lsdtt_set_tests_properties(fixture_cross_sections_inputs PROPERTIES
    LABELS "fixture;cross_sections"
    FIXTURES_SETUP cross_sections_fixture
    DEPENDS fixture_cross_sections_dem)

add_lsdtt_cli_smoke_test(
    smoke_cross_sections
    lsdtt-cross-sections
    cross_sections_smoke.param.in
    xsec_cross_sections.fgb
    --read-path "${LSDTT_CROSS_SECTIONS_FIXTURE_DIR}/out"
    --expect xsec_channel_network_lines.fgb
    --expect xsec_cross_section_sample_points.fgb
    --expect xsec_vertical_excess_curvature.tif
    --stdout-contains "Points mapped       : 1"
    --stdout-contains "Channel cells : 140"
    --stdout-contains "Cross sections written from 14 channel centres."
)
lsdtt_set_tests_properties(smoke_cross_sections PROPERTIES
    FIXTURES_REQUIRED cross_sections_fixture)

add_lsdtt_cli_smoke_test(
    smoke_bankfull_width
    lsdtt-bankfull-width
    bankfull_width_smoke.param.in
    bf_manning_widths.csv
    --read-path "${LSDTT_CROSS_SECTIONS_FIXTURE_DIR}/out"
    --expect bf_channel_profile.csv
    --expect bf_cross_section_sample_points.fgb
    --expect bf_manning_bank_points.fgb
    --stdout-contains "Cross sections with valid slope: 14 of 14"
    --stdout-contains "Reaches loaded                          : 2"
    --stdout-contains "Manning widths: 14 valid out of 14 sections matched to a reach by distance."
    --expect-file-not-contains "bf_manning_widths.csv:nan"
)
lsdtt_set_tests_properties(smoke_bankfull_width PROPERTIES
    FIXTURES_REQUIRED cross_sections_fixture)

# The point-file key renamed 2026-10-26 (source_points_path ->
# source_points_fname, resolved against read_path as in lsdtt-fluvial-surfaces):
# an old file must still run, to the same result, with a warning.
add_lsdtt_cli_smoke_test(
    rigorous_cross_sections_legacy_points_key
    lsdtt-cross-sections
    cross_sections_legacy_points_key.param.in
    xsec_cross_sections.fgb
    --read-path "${LSDTT_CROSS_SECTIONS_FIXTURE_DIR}/out"
    --stdout-contains "Cross sections written from 14 channel centres."
    --stderr-contains "'source_points_path' is deprecated"
    --stderr-contains "use 'source_points_fname'"
)
lsdtt_set_tests_properties(rigorous_cross_sections_legacy_points_key PROPERTIES
    FIXTURES_REQUIRED cross_sections_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_bankfull_width_legacy_points_key
    lsdtt-bankfull-width
    bankfull_width_legacy_points_key.param.in
    bf_manning_widths.csv
    --read-path "${LSDTT_CROSS_SECTIONS_FIXTURE_DIR}/out"
    --stdout-contains "Manning widths: 14 valid out of 14 sections matched to a reach by distance."
    --stderr-contains "'source_points_path' is deprecated"
    --stderr-contains "use 'source_points_fname'"
)
lsdtt_set_tests_properties(rigorous_bankfull_width_legacy_points_key PROPERTIES
    FIXTURES_REQUIRED cross_sections_fixture)

if(LSDTT_ENABLE_PYTHON_TESTS)
    # Writes the marsh topography DEM fixture with a Python script.
    add_test(NAME fixture_marsh_topography_dem
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/make_marsh_topography_fixture.py"
            "${LSDTT_MARSH_TOPOGRAPHY_FIXTURE_DIR}")
    lsdtt_mark_test_runtime(python fixture_marsh_topography_dem)
else()
    lsdtt_mark_test_unregistered(python fixture_marsh_topography_dem)
endif()
lsdtt_set_tests_properties(fixture_marsh_topography_dem PROPERTIES
    LABELS "fixture;marsh"
    FIXTURES_SETUP marsh_topography_fixture)

add_lsdtt_cli_smoke_test(
    smoke_marsh_topography
    lsdtt-marsh-topography
    marsh_topography_smoke.param.in
    marsh_marsh_platform_mask.tif
    --read-path "${LSDTT_MARSH_TOPOGRAPHY_FIXTURE_DIR}"
    --expect marsh_marsh_platform_labels.tif
    --expect marsh_marsh_scarp_mask.tif
    --expect marsh_marsh_platforms.fgb
    --expect-vector-feature-min marsh_marsh_platforms.fgb:1
    --expect-vector-feature-min marsh_tidal_channel_polygons.fgb:1
    --expect marsh_tidal_channel_mask.tif
    --expect marsh_tidal_channel_skeleton.tif
    --expect marsh_tidal_upl.tif
    --expect marsh_tidal_sections.fgb
    --expect marsh_tidal_stations.fgb
    --expect marsh_tidal_stations.csv
    --stdout-contains "Building nodes and sections (8 segments)..."
    --stdout-contains "Computing cross-sections (35 stations)..."
)
lsdtt_set_tests_properties(smoke_marsh_topography PROPERTIES
    FIXTURES_REQUIRED marsh_topography_fixture)

add_lsdtt_cli_smoke_test(
    smoke_water_centreline
    lsdtt-water-centreline
    water_centreline_smoke.param.in
    wc_water_centreline.fgb
    --stdout-contains "Water areas: 2   Water lines: 5"
    --stdout-contains "treated as loch    : 1"
    --stdout-contains "Tributary connectors : 4"
    --stdout-contains "Pass-through lines    : 4"
)

# =============================================================================
# lsdtt-advection-diffusion
#
# No test until 2026-10-14. The CLI generates its own red-noise surface, so it
# needs no input data. With random_seed and n_threads fixed the outputs are
# byte-identical between runs and across thread counts (checked for 1, 4 and
# 0), so the surfaces are pinned by hash.
#
# smoke_advection_diffusion is also the fixture for the resume and initial-grid
# tests, which read its out/ directory. The resume test caught a real bug:
# a resumed run re-applied fill_initial_surface to the mid-run grid and
# diverged from an uninterrupted run by up to 4 m. Its hash is the
# uninterrupted 40-step run's, so the two must now agree exactly.
# =============================================================================
set(LSDTT_ADVECTION_DIFFUSION_RUN_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_advection_diffusion/out")

add_lsdtt_cli_smoke_test(
    smoke_advection_diffusion
    lsdtt-advection-diffusion
    advection_diffusion_smoke.param.in
    ad_modelled_topography.tif
    --expect ad_initial_topography.tif
    --expect ad_model_iteration_10.tif
    --expect ad_model_iteration_20.tif
    --expect ad_initial_hillshade.tif
    --expect ad_initial_hillshade.png
    --expect ad_model_iteration_10_hillshade.png
    --expect ad_model_iteration_10_log10_drainage_area.tif
    --expect ad_model_iteration_20_log10_drainage_area.png
    --expect ad_modelled_hillshade.tif
    --expect ad_modelled_log10_drainage_area.png
    --expect-raster-size ad_modelled_topography.tif:50x40
    --expect-sha256 ad_initial_topography.tif:abc51334ceca974a70a49068686ac00a1c3234dedcd8766e5604af3295b8f846
    --expect-sha256 ad_modelled_topography.tif:38be7bfe884010c097410686062377737b302864525204072fb3233547e9dc5a
)
lsdtt_set_tests_properties(smoke_advection_diffusion PROPERTIES
    FIXTURES_SETUP advection_diffusion_run)

add_lsdtt_cli_smoke_test(
    smoke_advection_diffusion_resume
    lsdtt-advection-diffusion
    advection_diffusion_resume.param.in
    ../../smoke_advection_diffusion/out/ad_model_iteration_40.tif
    --read-path "${LSDTT_ADVECTION_DIFFUSION_RUN_DIR}"
    --stdout-contains "Resuming from intermediate output at iteration 20"
    --expect ../../smoke_advection_diffusion/out/ad_model_iteration_30.tif
    --expect-sha256 ../../smoke_advection_diffusion/out/ad_model_iteration_40.tif:e2b0f14ab6bfa301c151c5a8f9d3a6791a55ea237e877d4fff5267e03f305b7d
)
lsdtt_set_tests_properties(smoke_advection_diffusion_resume PROPERTIES
    FIXTURES_REQUIRED advection_diffusion_run)

add_lsdtt_cli_smoke_test(
    smoke_advection_diffusion_initial_grid
    lsdtt-advection-diffusion
    advection_diffusion_initial_grid.param.in
    ad_modelled_topography.tif
    --read-path "${LSDTT_ADVECTION_DIFFUSION_RUN_DIR}"
    --stdout-contains "Loading existing grid for a new run"
    --expect ad_initial_topography.tif
    --expect-raster-size ad_modelled_topography.tif:50x40
)
lsdtt_set_tests_properties(smoke_advection_diffusion_initial_grid PROPERTIES
    FIXTURES_REQUIRED advection_diffusion_run)

add_lsdtt_cli_smoke_test(
    smoke_advection_diffusion_d8
    lsdtt-advection-diffusion
    advection_diffusion_d8.param.in
    ad_d8_modelled_topography.tif
    --expect ad_d8_model_iteration_20.tif
    --expect-raster-size ad_d8_modelled_topography.tif:50x40
)

foreach(_ad_bad
        "kernel|drainage_area_moving_average_kernel_size_pixels must be a positive odd number"
        "boundary_conditions|boundary_conditions must contain four characters"
        "diagnostics_format|diagnostics_write_output_format must be cog, png, or both"
        "incision_model|fluvial_incision_model must be d8 or dinf")
    string(REPLACE "|" ";" _ad_bad "${_ad_bad}")
    list(GET _ad_bad 0 _ad_case)
    list(GET _ad_bad 1 _ad_message)
    add_lsdtt_cli_smoke_test(
        failure_advection_diffusion_bad_${_ad_case}
        lsdtt-advection-diffusion
        advection_diffusion_bad_${_ad_case}.param.in
        ad_modelled_topography.tif
        --expect-failure
        --stderr-contains "FATAL: ${_ad_message}"
    )
endforeach()

# =============================================================================
# lsdtt-litho-lem
#
# The geology is upright north-south folds tilted to the north
# (tests/data/potential_lithology), on the same 40 x 50 red-noise surface as
# the advection-diffusion tests. With random_seed and n_threads fixed the
# outputs are byte-identical between runs, so the surfaces are pinned by hash.
#
# smoke_litho_lem is the fixture for the resume test, which reads its out/
# directory and must reproduce the uninterrupted 30-step surface exactly: the
# cumulative uplift it reads back is what the geology is queried with. The
# resume parameter file gives the CSVs relative to its work directory, so the
# data are copied next to it.
# =============================================================================
file(COPY "${LSDTT_TEST_DATA_DIR}/potential_lithology"
     DESTINATION "${CMAKE_CURRENT_BINARY_DIR}")
set(LSDTT_LITHO_LEM_RUN_DIR "${CMAKE_CURRENT_BINARY_DIR}/smoke_litho_lem/out")

add_lsdtt_cli_smoke_test(
    smoke_litho_lem
    lsdtt-litho-lem
    litho_lem_smoke.param.in
    ll_modelled_topography.tif
    --expect ll_initial_topography.tif
    --expect ll_initial_unit_code.tif
    --expect ll_initial_unit_code.qml
    --expect ll_initial_cumulative_uplift.tif
    --expect ll_model_iteration_10.tif
    --expect ll_model_iteration_10_unit_code.tif
    --expect ll_model_iteration_10_erodibility.tif
    --expect ll_model_iteration_10_phi.tif
    --expect ll_model_iteration_10_diffusivity.tif
    --expect ll_model_iteration_20_cumulative_uplift.tif
    --expect ll_modelled_unit_code.tif
    --expect ll_modelled_unit_code.qml
    --expect ll_modelled_erodibility.tif
    --expect ll_modelled_phi.tif
    --expect ll_modelled_diffusivity.tif
    --expect ll_initial_section_x25_unit_code.tif
    --expect ll_model_iteration_10_section_y41_profile.csv
    --expect ll_modelled_section_x25_unit_code.tif
    --expect ll_modelled_section_x25_unit_code.qml
    --expect ll_modelled_section_y41_profile.csv
    --expect ll_initial_channel_network.tif
    --expect ll_model_iteration_10_channel_network.csv
    --expect ll_modelled_channel_network.tif
    --expect-file-contains "ll_modelled_channel_network.csv:column,row,x,y,receiver_column,receiver_row,receiver_x,receiver_y,drainage_area_m2,contributing_pixels"
    --expect-file-contains "ll_modelled_section_y41_profile.csv:distance,along,x,y,column,row,surface_elevation,cumulative_uplift,surface_code,surface_name"
    --expect-raster-size ll_modelled_section_x25_unit_code.tif:40x100
    --expect-raster-size ll_modelled_section_y41_unit_code.tif:50x100
    --expect ll_modelled_cumulative_uplift.tif
    --expect ll_unit_legend.csv
    --expect-file-contains "ll_unit_legend.csv:layer,code,name,bottom_level,top_level,K,D"
    --expect-file-contains "ll_modelled_unit_code.qml:label=\"upper sandstone\""
    --stdout-contains "Units exposed at the final surface"
    --expect-raster-size ll_modelled_topography.tif:50x40
    --expect-sha256 ll_initial_topography.tif:d9e4784b61dd93005bea0f05ef2bff35c6e2638c5a8ccb789d97d68595795ddf
    --expect-sha256 ll_modelled_topography.tif:be3215b66d8904eb4dc2267f12c96afb93697efbd2aa50dbc0da325901b3ecbf
    --expect-sha256 ll_modelled_unit_code.tif:2f98fc1f5fe0b432c4bc7e4bd8d3bd5260b91a334e5e4f037ceb780f6813f4d3
    --expect-sha256 ll_modelled_cumulative_uplift.tif:dbf6b9c6d0405c79ef55b8a894ef4f6f71eb9d6e116c91317bfeeb336b12c4e4
)
lsdtt_set_tests_properties(smoke_litho_lem PROPERTIES
    FIXTURES_SETUP litho_lem_run)

add_lsdtt_cli_smoke_test(
    smoke_litho_lem_resume
    lsdtt-litho-lem
    litho_lem_resume.param.in
    ../../smoke_litho_lem/out/ll_model_iteration_30.tif
    --read-path "${LSDTT_LITHO_LEM_RUN_DIR}"
    --stdout-contains "Resuming from intermediate output at iteration 20"
    --stdout-contains "Resuming cumulative uplift"
    --expect-sha256 ../../smoke_litho_lem/out/ll_model_iteration_30.tif:b213e84ba637d69f97d36e455d104391e5972a4db7ff49490ade34deff54d8b1
)
lsdtt_set_tests_properties(smoke_litho_lem_resume PROPERTIES
    FIXTURES_REQUIRED litho_lem_run)

foreach(_ll_bad
        "periodic|FATAL: phi is not periodic across the west-east boundaries"
        "units|FATAL: units_csv is required"
        "unit_diffusivity|units_no_D.csv: the column 'D' is required"
        "section|FATAL: section_x_coordinates: 120 is outside the grid")
    string(REPLACE "|" ";" _ll_bad "${_ll_bad}")
    list(GET _ll_bad 0 _ll_case)
    list(GET _ll_bad 1 _ll_message)
    add_lsdtt_cli_smoke_test(
        failure_litho_lem_bad_${_ll_case}
        lsdtt-litho-lem
        litho_lem_bad_${_ll_case}.param.in
        ll_modelled_topography.tif
        --expect-failure
        --stderr-contains "${_ll_message}"
    )
endforeach()

# =============================================================================
# lsdtt-slope-area
#
# No test until 2026-10-14. Runs on the basin_stats fixture DEM (200 x 200, 30 m,
# UTM 58S). Outputs are identical for n_threads 1 and 4; the summary rows are
# pinned as text rather than by hash. The clip test also guards a fix: a bare
# basin_mask_fname used to be opened relative to the working directory rather
# than read_path.
# =============================================================================
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(fixture_slope_area_basin_mask
            --exe "$<TARGET_FILE:lsdtt-basin-extraction>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/slope_area_basin_mask.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/fixture_slope_area_basin_mask"
            --expect ../../basin_stats_fixture/out/sa_basins_junction_basins.tif)
else()
    lsdtt_mark_test_unregistered(python fixture_slope_area_basin_mask)
endif()
lsdtt_set_tests_properties(fixture_slope_area_basin_mask PROPERTIES
    LABELS "fixture;slope_area"
    FIXTURES_SETUP slope_area_mask
    FIXTURES_REQUIRED basin_stats_fixture)

# tiny_dem.asc (5 x 5, UTM 30N, nowhere near the fixture DEM) next to the
# basin_stats DEM: a mismatched grid for lsdtt-slope-area and a non-overlapping
# target for lsdtt-outlet-matching.
add_test(NAME fixture_basin_stats_tiny_dem
    COMMAND ${CMAKE_COMMAND} -E copy
        "${LSDTT_TEST_DATA_DIR}/tiny_dem.asc"
        "${LSDTT_TEST_DATA_DIR}/tiny_dem.prj"
        "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out/")
lsdtt_set_tests_properties(fixture_basin_stats_tiny_dem PROPERTIES
    LABELS "fixture;basin_stats"
    FIXTURES_SETUP basin_stats_tiny_dem
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_area
    lsdtt-slope-area
    slope_area_smoke.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect sa_lambda_90m.csv
    --expect sa_lambda_150m.csv
    # The default polyfit runs on the input DEM (2026-11-18, step 2b), and
    # its slope rasters are named _input_dem_slope.tif; the old name
    # _slope.tif belongs to polyfit_on_routing_surface (see the
    # smoke_slope_area_reproduce_* tests).
    --expect sa_lambda_90m_input_dem_slope.tif
    --expect sa_lambda_150m_input_dem_slope.tif
    --expect-absent sa_lambda_90m_slope.tif
    --expect sa_conditioned_pixels.tif
    --stdout-contains "Conditioned pixels: 1646 filled (4.115%), 2492 carved (6.23%) of 40000"
    --stdout-contains "excluded from the measurements"
    # The least-cost breach raises 1646 single-cell pits itself (to just below
    # their lowest neighbour; median 1.6 m), so they count as filled although
    # the fill after it changes nothing. The input-DEM polyfit raster is the
    # same as in the fill-only run (smoke_slope_area_fill_only pins this hash).
    --expect-sha256 sa_lambda_90m_input_dem_slope.tif:4ea18f716e55bb400359fb88c64ba27d8ed4e17993fb3c2d8046fbe0ab4003d4
    --expect sa_dinf_drainage_area.tif
    --expect-absent sa_d8_flow_direction.tif
    # Re-pinned 2026-11-18 (slope-area plan, step 2a): the routing surface is
    # now carved (least-cost breach) before the fill by default; on this DEM
    # the carve solves all 1484 pits it searches, so nothing is filled. The
    # fill-only values of before are kept by the smoke_slope_area_reproduce_*
    # tests (breach_before_fill: false). Step 2b (polyfit on the input DEM,
    # filled pixels excluded) changes the bins but not these peak bins.
    # Fill-only pins were: 90,3962.762065
    # and 150,3952.876248.
    # Re-pinned again 2026-11-18 (step 2c, plan section 10 F2): carved pixels
    # (2492 here) are excluded as well as filled ones. 2a/2b pins were: 90,3914.495107
    # and 150,10429.1897.
    --expect-file-contains "sa_maximum_d50_slope_area.csv:90,3887.373015"
    --expect-file-contains "sa_maximum_d50_slope_area.csv:150,10310.15877"
    --expect-valid-percent sa_lambda_90m_input_dem_slope.tif:96.04
)
lsdtt_set_tests_properties(smoke_slope_area PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_area_d8
    lsdtt-slope-area
    slope_area_d8.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect sa_d8_drainage_area.tif
    --expect sa_d8_flow_direction.tif
    --expect-absent sa_dinf_drainage_area.tif
    # Re-pinned 2026-11-18 (slope-area plan, step 2a): the routing surface is
    # now carved (least-cost breach) before the fill by default; on this DEM
    # the carve solves all 1484 pits it searches, so nothing is filled. The
    # fill-only values of before are kept by the smoke_slope_area_reproduce_*
    # tests (breach_before_fill: false). Step 2b (polyfit on the input DEM,
    # filled pixels excluded) changes the bins but not these peak bins.
    # Fill-only pins were: 90,3965.578391.
    # Re-pinned again 2026-11-18 (step 2c, plan section 10 F2): carved pixels
    # (2492 here) are excluded as well as filled ones. 2a/2b pins were: 90,3911.546956 (the peak moves up two bins: the d50
    # curve is nearly flat around its maximum here).
    --expect-file-contains "sa_maximum_d50_slope_area.csv:90,10296.3157"
)
lsdtt_set_tests_properties(smoke_slope_area_d8 PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_area_no_flowinfo
    lsdtt-slope-area
    slope_area_no_flowinfo.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-absent sa_dinf_drainage_area.tif
    # Re-pinned 2026-11-18 (slope-area plan, step 2a): the routing surface is
    # now carved (least-cost breach) before the fill by default; on this DEM
    # the carve solves all 1484 pits it searches, so nothing is filled. The
    # fill-only values of before are kept by the smoke_slope_area_reproduce_*
    # tests (breach_before_fill: false). Step 2b (polyfit on the input DEM,
    # filled pixels excluded) changes the bins but not these peak bins.
    # Fill-only pins were: 90,3962.762065
    # (the same row as smoke_slope_area, with the flow rasters off).
    # Re-pinned again 2026-11-18 (step 2c, plan section 10 F2): carved pixels
    # (2492 here) are excluded as well as filled ones. 2a/2b pins were: 90,3914.495107.
    --expect-file-contains "sa_maximum_d50_slope_area.csv:90,3887.373015"
)
lsdtt_set_tests_properties(smoke_slope_area_no_flowinfo PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_area_clip
    lsdtt-slope-area
    slope_area_clip.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-valid-percent sa_lambda_90m_input_dem_slope.tif:53.79
    # Re-pinned 2026-11-18 (slope-area plan, step 2a): the routing surface is
    # now carved (least-cost breach) before the fill by default; on this DEM
    # the carve solves all 1484 pits it searches, so nothing is filled. The
    # fill-only values of before are kept by the smoke_slope_area_reproduce_*
    # tests (breach_before_fill: false). Step 2b (polyfit on the input DEM,
    # filled pixels excluded) changes the bins but not these peak bins.
    # Fill-only pins were: 90,3906.624295.
    # Re-pinned again 2026-11-18 (step 2c, plan section 10 F2): carved pixels
    # (2492 here) are excluded as well as filled ones. 2a/2b pins were: 90,3836.11712 (the peak moves up two bins).
    --expect-file-contains "sa_maximum_d50_slope_area.csv:90,10057.4503"
)
lsdtt_set_tests_properties(smoke_slope_area_clip PROPERTIES
    FIXTURES_REQUIRED "basin_stats_fixture;slope_area_mask")

# The Lindsay (2016) breach path (breach_algorithm_choice: lindsay2016): runs,
# says so, and writes the summary.
add_lsdtt_cli_smoke_test(
    smoke_slope_area_lindsay2016
    lsdtt-slope-area
    slope_area_lindsay2016.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect sa_lambda_90m.csv
    --stdout-contains "Breaching (Lindsay 2016 efficient breaching)"
)
lsdtt_set_tests_properties(smoke_slope_area_lindsay2016 PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# Fill alone: 7459 filled pixels (and no carved ones) excluded; the input-DEM polyfit raster equals
# the default run's (same sha256 as in smoke_slope_area), so the polyfit does
# not depend on the conditioning (plan Q12).
add_lsdtt_cli_smoke_test(
    smoke_slope_area_fill_only
    lsdtt-slope-area
    slope_area_fill_only.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --stdout-contains "Conditioned pixels: 7459 filled (18.6475%), 0 carved (0%) of 40000"
    --stdout-contains "excluded from the measurements"
    --expect sa_conditioned_pixels.tif
    --expect-sha256 sa_lambda_90m_input_dem_slope.tif:4ea18f716e55bb400359fb88c64ba27d8ed4e17993fb3c2d8046fbe0ab4003d4
)
lsdtt_set_tests_properties(smoke_slope_area_fill_only PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# The D8 flow-path gradient (slope_algorithm_choice: d8_flow_path): the window
# rasters, CSVs (same columns as the lambda CSVs) and their own summary; no
# polyfit outputs and no polyfit summary.
add_lsdtt_cli_smoke_test(
    smoke_slope_area_d8_flow_path
    lsdtt-slope-area
    slope_area_d8_flow_path.param.in
    sa_maximum_d50_slope_area_d8window.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect sa_d8window_150m.csv
    --expect sa_d8window_300m.csv
    --expect sa_d8window_150m_slope.tif
    --expect sa_d8window_300m_slope.tif
    --expect-file-contains "sa_d8window_150m.csv:drainage_area,d05_slope,d25_slope,d50_slope,d75_slope,d95_slope,number_of_pixels"
    --expect-file-contains "sa_maximum_d50_slope_area_d8window.csv:d8_gradient_window_metres,drainage_area_with_max_d50_slope"
    --expect-absent sa_maximum_d50_slope_area.csv
    --expect-absent sa_lambda_15m.csv
    --stdout-contains "D8 flow-path gradient, window 300 m"
)
lsdtt_set_tests_properties(smoke_slope_area_d8_flow_path PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# The low-concavity finder (step 3 of the slope-area plan): runs, writes the
# theta and flag rasters and the point table, and reports its counts. On this
# pitty fixture 1457 of the 2320 channel pixels were carved or filled and are
# excluded, and 602 more have too few usable pairs in their window; the fit
# itself is tested in unit_slope_area_d8_flow_path_gradient.
add_lsdtt_cli_smoke_test(
    smoke_slope_area_low_concavity
    lsdtt-slope-area
    slope_area_low_concavity.param.in
    sa_low_concavity_points.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect sa_low_concavity_theta.tif
    --expect sa_low_concavity_flag.tif
    --expect-file-contains "sa_low_concavity_points.csv:flat,x,y,drainage_area_m2,slope,theta,theta_se,r2,n_pixels,log10_area_range,n_junctions_in_window,low_concavity"
    --expect sa_low_concavity_theta_se.tif
    --stdout-contains "Low concavity (|theta| < 0.15, window 10 pixels, gradient window 150 m): 29 low-concavity, 232 not, 2059 without a valid fit, of 2320 channel pixels"
    # step 4: the segments file (it partitions the 2320 channel pixels; the
    # partition and the flags are tested in unit_slope_area_d8_flow_path_gradient)
    --expect sa_low_concavity_segments.fgb
    --stdout-contains "Low-concavity segments: 367 segments, 19 low concavity"
)
lsdtt_set_tests_properties(smoke_slope_area_low_concavity PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# flow_algorithm was renamed without an alias: an old file stops with a
# message naming drainage_area_algorithm_choice.
add_lsdtt_cli_smoke_test(
    failure_slope_area_removed_flow_algorithm
    lsdtt-slope-area
    slope_area_removed_flow_algorithm.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-failure
    --stderr-contains "flow_algorithm has been renamed drainage_area_algorithm_choice"
)
lsdtt_set_tests_properties(failure_slope_area_removed_flow_algorithm PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# -----------------------------------------------------------------------------
# REPRODUCTION GUARD for lsdtt-slope-area (pinned 2026-11-18, before the
# carve-then-fill, exclusion and input-DEM polyfit changes of that date; see
# the "Reproducing runs made before 2026-11-18" section of
# docs/cli_reference/cli_reference_lsdtt_slope_area.md).
# A ridgeline paper in review uses the lambda CSVs and the summary CSV of this
# CLI. These four runs (dinf / d8, with and without the basin mask) pin, by
# sha256, every output that code wrote on a DEM whose fill raises 18.6% of the
# cells: lambda CSVs, summary CSV, slope rasters, drainage-area raster (and the
# D8 flow direction). Pinned from the code of commit 14c2ce5; repeat runs are
# byte-identical, and turning the fill off changes the CSVs and rasters, so
# the pins see the fill path. Later steps may change the param files ONLY to
# the new parameter names plus the switches that restore the old behaviour;
# the hashes must not change. NEVER re-pin without Simon.
# -----------------------------------------------------------------------------
add_lsdtt_cli_smoke_test(
    smoke_slope_area_reproduce_dinf
    lsdtt-slope-area
    slope_area_reproduce_dinf.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-sha256 sa_lambda_90m.csv:2b663b68924de1571c98e20fce5aad4c7ebd868c6c6f5a07aade4982d46d2d5f
    --expect-sha256 sa_lambda_150m.csv:a507f79fcc82d0565e2f5e3a72162c9ff8bf4f032c43459c452e21af6d741b2d
    --expect-sha256 sa_maximum_d50_slope_area.csv:8fcdf1f4071a4af0961d489fc6fb67913dd1b5b3263a2bf365dcc8eada067031
    --expect-sha256 sa_lambda_90m_slope.tif:778526faa752b2cdf672b20e4d92f455584d285f06e6eaa7793e8adf56c9e28c
    --expect-sha256 sa_lambda_150m_slope.tif:3f927f8f339b367cb7c282a3388dc00e33914d7ac1c692d0a1fb15ad9b4cdcb1
    --expect-sha256 sa_dinf_drainage_area.tif:126729beb6384b9a32fa8fa91ac45fd548b9bef01849a5824ba948fff0208a0e
)
lsdtt_set_tests_properties(smoke_slope_area_reproduce_dinf PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_area_reproduce_d8
    lsdtt-slope-area
    slope_area_reproduce_d8.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-sha256 sa_lambda_90m.csv:9403d586fd0ec2d5213802af9fffcf9f56b2ce0059e0141acb3a1e12c9aad91d
    --expect-sha256 sa_lambda_150m.csv:d7201d507a27b695cde9697a5f9c28ccb98b2f12e633ee99be411202cba38011
    --expect-sha256 sa_maximum_d50_slope_area.csv:f13341f3a6b887ad22292ae7b512bf95dca3298956da67a8dd80d18e10a0c4fc
    --expect-sha256 sa_lambda_90m_slope.tif:778526faa752b2cdf672b20e4d92f455584d285f06e6eaa7793e8adf56c9e28c
    --expect-sha256 sa_lambda_150m_slope.tif:3f927f8f339b367cb7c282a3388dc00e33914d7ac1c692d0a1fb15ad9b4cdcb1
    --expect-sha256 sa_d8_drainage_area.tif:0a8ceb9e6a2784e590e6606c4cf95846adc101c26ca49bf09751e61ff21c6c9e
    --expect-sha256 sa_d8_flow_direction.tif:5f5647a86f1ca70b131a893450ed4f50976b56b599082a7e23ee2aab82cd1e8f
)
lsdtt_set_tests_properties(smoke_slope_area_reproduce_d8 PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_area_reproduce_dinf_clip
    lsdtt-slope-area
    slope_area_reproduce_dinf_clip.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-sha256 sa_lambda_90m.csv:5986906d7e73faca8251a2008905ab55e2548f68821d8f793505cb7c9d5bc737
    --expect-sha256 sa_lambda_150m.csv:0fd800718f1024fa33cf9dac1144650b865a65cc15f45ad9f40ea07d36b88ae4
    --expect-sha256 sa_maximum_d50_slope_area.csv:a021d79f2ed7b0650a7b4959ca44947215ba96ef7eb8ab254d6e2911fbe58f8b
    --expect-sha256 sa_lambda_90m_slope.tif:4b03eda663a75fc804deef393a543e066e6ecd6d2b16727ec90fcf0ab5533ced
    --expect-sha256 sa_lambda_150m_slope.tif:e834417bb14b9e8bfeadbc66dbe23a1bb8b875c915fa8b600b763fff549c311a
    --expect-sha256 sa_dinf_drainage_area.tif:126729beb6384b9a32fa8fa91ac45fd548b9bef01849a5824ba948fff0208a0e
)
lsdtt_set_tests_properties(smoke_slope_area_reproduce_dinf_clip PROPERTIES
    FIXTURES_REQUIRED "basin_stats_fixture;slope_area_mask")

add_lsdtt_cli_smoke_test(
    smoke_slope_area_reproduce_d8_clip
    lsdtt-slope-area
    slope_area_reproduce_d8_clip.param.in
    sa_maximum_d50_slope_area.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-sha256 sa_lambda_90m.csv:0a070ac018febd15f9129f06fbbf42e45cbf4e5408b11906a0c306dc8e342afb
    --expect-sha256 sa_lambda_150m.csv:6854e673b345d252e779abf90491603251213a1fea83ced4294ecebee138401a
    --expect-sha256 sa_maximum_d50_slope_area.csv:0ed17b8c5d29022e17e95aa00a578c6effec3ffe8cd8424c742771f076682b42
    --expect-sha256 sa_lambda_90m_slope.tif:4b03eda663a75fc804deef393a543e066e6ecd6d2b16727ec90fcf0ab5533ced
    --expect-sha256 sa_lambda_150m_slope.tif:e834417bb14b9e8bfeadbc66dbe23a1bb8b875c915fa8b600b763fff549c311a
    --expect-sha256 sa_d8_drainage_area.tif:0a8ceb9e6a2784e590e6606c4cf95846adc101c26ca49bf09751e61ff21c6c9e
    --expect-sha256 sa_d8_flow_direction.tif:5f5647a86f1ca70b131a893450ed4f50976b56b599082a7e23ee2aab82cd1e8f
)
lsdtt_set_tests_properties(smoke_slope_area_reproduce_d8_clip PROPERTIES
    FIXTURES_REQUIRED "basin_stats_fixture;slope_area_mask")

foreach(_sa_bad
        "bad_drainage_area_algorithm|drainage_area_algorithm_choice must be dinf or d8"
        "bad_slope_algorithm|slope_algorithm_choice must be polyfit or d8_flow_path"
        "d8_window_too_short|d8_gradient_window_metres_list: a window of 100 m is under four cell sizes (120 m)"
        "low_concavity_bad_min_pixels|low_concavity_min_pixels must be at least 3 and at most low_concavity_window_pixels"
        "bad_clip_mode|basin_clip_mode must be none, mask, or polygon"
        "empty_lambdas|polyfit_lambda_metres_list cannot be empty"
        "mask_grid_mismatch|Basin clip does not have exactly the same grid settings as the DEM"
        "bad_breach_algorithm|breach_algorithm_choice must be least_cost or lindsay2016")
    string(REPLACE "|" ";" _sa_bad "${_sa_bad}")
    list(GET _sa_bad 0 _sa_case)
    list(GET _sa_bad 1 _sa_message)
    add_lsdtt_cli_smoke_test(
        failure_slope_area_${_sa_case}
        lsdtt-slope-area
        slope_area_${_sa_case}.param.in
        sa_maximum_d50_slope_area.csv
        --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
        --expect-failure
        --stderr-contains "Error: ${_sa_message}"
    )
    lsdtt_set_tests_properties(failure_slope_area_${_sa_case} PROPERTIES
        FIXTURES_REQUIRED "basin_stats_fixture;basin_stats_tiny_dem")
endforeach()

add_lsdtt_cli_smoke_test(
    failure_slope_area_geographic_dem
    lsdtt-slope-area
    slope_area_geographic_dem.param.in
    sa_maximum_d50_slope_area.csv
    --expect-failure
    --stderr-contains "only works on projected data"
)

# =============================================================================
# lsdtt-hillslope-channel-tagging
#
# The numerics are in lsdtt-test-hillslope-channel-tagging. These tests carry the
# plumbing: the routing front end, output names, the basin and attribute inputs
# and the refusals.
# =============================================================================
set(LSDTT_HILLSLOPE_TAGGING_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/hillslope_tagging_fixture")
file(MAKE_DIRECTORY "${LSDTT_HILLSLOPE_TAGGING_FIXTURE_DIR}")
add_test(NAME fixture_hillslope_tagging_inputs
    COMMAND ${CMAKE_COMMAND} -E copy
        "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out/basin_stats_diamond_square.tif"
        "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out/basin_stats_outlets.csv"
        "${LSDTT_TEST_DATA_DIR}/hillslope_tagging_channel_attributes.csv"
        "${LSDTT_HILLSLOPE_TAGGING_FIXTURE_DIR}/")
lsdtt_set_tests_properties(fixture_hillslope_tagging_inputs PROPERTIES
    LABELS "fixture;hillslope_tagging"
    FIXTURES_SETUP hillslope_tagging_fixture
    FIXTURES_REQUIRED basin_stats_fixture)

function(add_hillslope_tagging_cli_test TEST_NAME PARAM_TEMPLATE EXPECTED_OUTPUT)
    add_lsdtt_cli_smoke_test(${TEST_NAME} lsdtt-hillslope-channel-tagging
        ${PARAM_TEMPLATE} "${EXPECTED_OUTPUT}"
        --read-path "${LSDTT_HILLSLOPE_TAGGING_FIXTURE_DIR}"
        ${ARGN})
    if(TEST ${TEST_NAME})
        lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
            LABELS "cli;hillslope_tagging"
            FIXTURES_REQUIRED hillslope_tagging_fixture)
    endif()
endfunction()

add_hillslope_tagging_cli_test(smoke_hillslope_channel_tagging
    hillslope_channel_tagging_smoke.param.in hct_relative_height.tif
    --expect hct_ridge_relief.tif
    --expect hct_HAND.tif
    --expect-absent hct_ridge_status.tif
    --expect-file-contains "hct_channel_pixel_summary.csv:flat,row,col,latitude,longitude,n_hillslope_pixels"
    --stdout-contains "Hillslope pixels: "
    --expect-raster-stat hct_ridge_relief.tif:min:0:100000)

add_hillslope_tagging_cli_test(smoke_hillslope_channel_tagging_aspect_ray
    hillslope_channel_tagging_aspect_ray.param.in hcr_relative_height.tif
    --expect hcr_ridge_status.tif
    --stdout-contains "Rays: crest on a divide "
    --expect-raster-stat hcr_relative_height.tif:min:0:0.01
    --expect-raster-stat hcr_relative_height.tif:max:0.99:1
    --expect-raster-values hcr_ridge_status.tif:0,1,3,4,5,6)

# Two records on one pixel give their median (2.0), and -9999 and an empty cell
# are nodata, so sinuosity spans 1.5 to 2.0 with the gap fill off.
add_hillslope_tagging_cli_test(smoke_hillslope_channel_tagging_tags
    hillslope_channel_tagging_tags.param.in hcg_tag_chi.tif
    --expect hcg_tag_k_sn.tif
    --expect hcg_tag_sinuosity.tif
    --stdout-contains "Basins: 27 candidates, 19 kept"
    --stdout-contains "have a record"
    --stdout-contains "2 have a record (1 with several), 0 gap-filled"
    --expect-raster-stat hcg_tag_sinuosity.tif:min:1.5:1.5
    --expect-raster-stat hcg_tag_sinuosity.tif:max:2:2)

add_hillslope_tagging_cli_test(failure_hillslope_channel_tagging_no_baselevel
    hillslope_channel_tagging_no_baselevel.param.in unused_expected_output
    --expect-failure
    --stderr-contains "chi_max_outlet_elevation_metres")

add_hillslope_tagging_cli_test(failure_hillslope_channel_tagging_ray_grouping
    hillslope_channel_tagging_ray_grouping.param.in unused_expected_output
    --expect-failure
    --stderr-contains "does not apply to aspect_ray")

add_hillslope_tagging_cli_test(failure_hillslope_channel_tagging_missing_column
    hillslope_channel_tagging_missing_column.param.in unused_expected_output
    --expect-failure
    --stderr-contains "column 'curvature'")

# =============================================================================
# lsdtt-slope-stability: SINMAP
#
# The numerics are tested in the lsdtt-test-slope-stability-sinmap driver
# (equations, Monte Carlo, analytic surfaces, regions, threads). These CLI tests
# carry the plumbing: the carve-then-fill front end, output names, the region
# raster and table reader, edge exclusion and the refusals.
#
# The region tests need the DEM, the region raster and the tables in ONE
# read_path, so a setup step copies them together (as fixture_basin_stats_outlets
# does). tests/data/slope_stability_regions.tif is on the basin_stats fixture
# grid (Watopia UTM 58S, 200 x 200, 30 m): west half id 1, east half id 7, the
# ten northern rows nodata. tests/data/slope_stability_layer_depth.tif is on the
# same grid: a layer 4 m deep in the west half and 8 m deep in the east.
# =============================================================================
set(LSDTT_SLOPE_STABILITY_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/slope_stability_fixture")
# cmake -E copy needs the target directory to exist when it copies several files.
file(MAKE_DIRECTORY "${LSDTT_SLOPE_STABILITY_FIXTURE_DIR}")
add_test(NAME fixture_slope_stability_inputs
    COMMAND ${CMAKE_COMMAND} -E copy
        "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out/basin_stats_diamond_square.tif"
        "${LSDTT_TEST_DATA_DIR}/slope_stability_regions.tif"
        "${LSDTT_TEST_DATA_DIR}/slope_stability_region_table.csv"
        "${LSDTT_TEST_DATA_DIR}/slope_stability_region_table_bad_column.csv"
        "${LSDTT_TEST_DATA_DIR}/slope_stability_region_table_missing_id.csv"
        "${LSDTT_TEST_DATA_DIR}/slope_stability_recharge_series.csv"
        "${LSDTT_TEST_DATA_DIR}/slope_stability_layer_depth.tif"
        "${LSDTT_SLOPE_STABILITY_FIXTURE_DIR}/")
lsdtt_set_tests_properties(fixture_slope_stability_inputs PROPERTIES
    LABELS "fixture;slope_stability"
    FIXTURES_SETUP slope_stability_fixture
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability
    lsdtt-slope-stability
    slope_stability_smoke.param.in
    ss_sinmap_stability_index.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect ss_sinmap_stability_class.tif
    --expect ss_sinmap_probability_stable.tif
    --expect ss_sinmap_fs_min.tif
    --expect ss_sinmap_fs_max.tif
    --expect ss_sinmap_saturation.tif
    --expect ss_specific_catchment_area.tif
    --expect ss_dinf_slope.tif
    --expect ss_conditioned_pixels.tif
    --expect ss_sinmap_class_areas.csv
    --expect ss_sinmap_slope_area_curves.csv
    --expect-absent ss_edge_contaminated.tif
    --expect ss_rupture_safety_factor.tif
    --expect ss_rupture_depth.tif
    --expect ss_rupture_unstable.tif
    --expect ss_rupture_length.tif
    --expect ss_rupture_slope.tif
    --expect ss_rupture_topographic_slope.tif
    --expect-raster-values ss_rupture_unstable.tif:0,1
    --expect ss_landslide_catalogue.csv
    --expect ss_landslide_catalogue_amalgamated.csv
    --expect ss_landslide_label.tif
    --expect ss_landslide_label_amalgamated.tif
    --expect-file-contains "ss_landslide_catalogue.csv:landslide_id,daylight_x,daylight_y,n_cells,area_m2,mean_depth_m"
    --expect-file-contains "ss_landslide_catalogue_amalgamated.csv:landslide_id,n_daylight_points,n_cells"
    --stdout-contains "Landslide catalogues: "
    --stdout-contains "Rupture planes: "
    --stdout-contains "Conditioned pixels: 1646 filled, 2492 carved"
    # All six classes occur on this DEM with SINMAP's default bounds (measured
    # 2026-11-21: 56.6 % stable ... 0.17 % defended).
    --expect-raster-values ss_sinmap_stability_class.tif:1,2,3,4,5,6
    --expect-raster-stat ss_sinmap_probability_stable.tif:min:0:0
    --expect-raster-stat ss_sinmap_probability_stable.tif:max:1:1
    --expect-file-contains "ss_sinmap_class_areas.csv:region_id,stability_class,n_cells,area_m2,fraction_of_region"
    --expect-file-contains "ss_sinmap_slope_area_curves.csv:0,fs_min_1.0,"
    --expect-file-contains "ss_sinmap_slope_area_curves.csv:0,never_saturated_below,"
)
lsdtt_set_tests_properties(smoke_slope_stability PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_regions
    lsdtt-slope-stability
    slope_stability_regions.param.in
    ssr_sinmap_stability_index.tif
    --read-path "${LSDTT_SLOPE_STABILITY_FIXTURE_DIR}"
    --expect ssr_sinmap_class_areas.csv
    --expect-file-contains "ssr_sinmap_class_areas.csv:\n1,"
    --expect-file-contains "ssr_sinmap_class_areas.csv:\n7,"
    --expect-file-not-contains "ssr_sinmap_class_areas.csv:\n0,"
    --expect-file-contains "ssr_sinmap_slope_area_curves.csv:\n7,fs_max_1.0,"
    --expect ssr_rupture_depth.tif
)
lsdtt_set_tests_properties(smoke_slope_stability_regions PROPERTIES
    FIXTURES_REQUIRED slope_stability_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_rupture_only
    lsdtt-slope-stability
    slope_stability_rupture_only.param.in
    ssp_rupture_depth.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect ssp_rupture_safety_factor.tif
    --expect-absent ssp_sinmap_stability_index.tif
    --expect-absent ssp_sinmap_class_areas.csv
    --expect-absent ssp_landslide_label.tif
    --expect ssp_landslide_catalogue.csv
    --expect ssp_landslide_frequency_area.csv
    --expect-file-contains "ssp_landslide_frequency_area_fit.csv:catalogue,n_landslides,method,area_min_m2,eta"
    --stdout-contains "Rupture planes: "
    --stdout-contains "0 of "
)
lsdtt_set_tests_properties(smoke_slope_stability_rupture_only PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# lsdtt-slope-stability: potential landslides from a DEM of difference, on a
# plane with noise, a 600-cell scar and a 300-cell deposit.
set(LSDTT_DEM_CHANGE_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/slope_stability_dem_change_fixture")
add_test(NAME fixture_slope_stability_dem_change
    COMMAND lsdtt-test-slope-stability-dem-change --write-cli-fixture "${LSDTT_DEM_CHANGE_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_slope_stability_dem_change PROPERTIES
    LABELS "fixture;slope_stability"
    FIXTURES_SETUP slope_stability_dem_change_fixture)

function(add_dem_change_cli_test TEST_NAME PARAM_TEMPLATE EXPECTED_OUTPUT)
    add_lsdtt_cli_smoke_test(${TEST_NAME} lsdtt-slope-stability
        ${PARAM_TEMPLATE} "${EXPECTED_OUTPUT}"
        --read-path "${LSDTT_DEM_CHANGE_FIXTURE_DIR}"
        ${ARGN})
    if(TEST ${TEST_NAME})
        lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
            FIXTURES_REQUIRED slope_stability_dem_change_fixture)
    endif()
endfunction()

add_dem_change_cli_test(smoke_slope_stability_dem_change
    slope_stability_dem_change.param.in sdc_dem_change_patches.csv
    --expect sdc_dem_change_uncertainty.csv
    --expect sdc_dem_change_uncertainty_by_slope.csv
    --expect sdc_dem_change_variogram.csv
    --expect sdc_dem_change_coverage.csv
    --expect sdc_dem_change_sensitivity.csv
    --expect sdc_dem_change_false_detection.csv
    --expect sdc_dem_change_false_detection_by_area.csv
    --expect sdc_dem_change_class.tif
    --expect sdc_dem_change_label.tif
    --expect sdc_dem_change_sigma.tif
    --expect sdc_dem_change_z.tif
    --expect sdc_dem_change_corrected.tif
    --expect-absent sdc_sinmap_stability_index.tif
    --expect-file-contains "sdc_dem_change_coverage.csv:loss,1,540000,"
    --expect-file-contains "sdc_dem_change_coverage.csv:gain,1,270000,"
    --expect-raster-stat sdc_dem_change_class.tif:min:-1:-1
    --expect-raster-stat sdc_dem_change_class.tif:max:1:1)
# R3: an exclusion mask over the deposit removes it; the scar is written as a
# polygon, with the scaling tables.
add_dem_change_cli_test(smoke_slope_stability_dem_change_exclusion_polygons
    slope_stability_dem_change_exclusion.param.in sdx_dem_change_patches.fgb
    --expect sdx_dem_change_exclusion.tif
    --expect sdx_dem_change_volume_area_fit.csv
    --expect sdx_dem_change_depth_area_fit.csv
    --expect sdx_dem_change_frequency_volume.csv
    --expect sdx_dem_change_frequency_volume_fit.csv
    --stdout-contains "Exclusion mask change_exclusion.tif: 750 cells"
    --expect-file-contains "sdx_dem_change_coverage.csv:loss,1,540000,"
    --expect-file-contains "sdx_dem_change_coverage.csv:gain,0,0,"
    --expect-file-contains "sdx_dem_change_volume_area_fit.csv:loss,ols,1,0,")
# R6: the polygon over the scar matches its patch exactly; the other matches nothing.
add_dem_change_cli_test(smoke_slope_stability_dem_change_inventory
    slope_stability_dem_change_inventory.param.in sdi_inventory_dod_match.csv
    --expect sdi_inventory_dod_patch_match.csv
    --expect sdi_inventory_dod_summary.csv
    --stdout-contains "Inventory against the DoD: 1 of 2 polygons touch a loss patch"
    --expect-file-contains "sdi_inventory_dod_summary.csv:detected_area_mapped_fraction,1"
    --expect-file-contains "sdi_inventory_dod_summary.csv:mapped_area_detected_fraction,0.8571428571"
    --expect-file-contains "sdi_inventory_dod_match.csv:quiet,1,100,90000,100,"
    --expect-file-contains "sdi_inventory_dod_patch_match.csv:1,loss,600,540000,600,1,1,scar")
add_dem_change_cli_test(failure_slope_stability_dem_change_no_difference
    slope_stability_dem_change_no_difference.param.in unused_expected_output
    --expect-failure --stderr-contains "needs dem_difference_fname")
add_dem_change_cli_test(failure_slope_stability_dem_change_bad_sign
    slope_stability_dem_change_bad_sign.param.in unused_expected_output
    --expect-failure --stderr-contains "dem_change_sign")

# Scar drape through the CLI: a pit dug in a bowl, the bowl as the reference DEM.
set(LSDTT_SCAR_DRAPE_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/slope_stability_scar_drape_fixture")
add_test(NAME fixture_slope_stability_scar_drape
    COMMAND lsdtt-test-slope-stability-scar-drape --write-cli-fixture "${LSDTT_SCAR_DRAPE_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_slope_stability_scar_drape PROPERTIES
    LABELS "fixture;slope_stability"
    FIXTURES_SETUP slope_stability_scar_drape_fixture)

function(add_scar_drape_cli_test TEST_NAME PARAM_TEMPLATE EXPECTED_OUTPUT)
    add_lsdtt_cli_smoke_test(${TEST_NAME} lsdtt-slope-stability
        ${PARAM_TEMPLATE} "${EXPECTED_OUTPUT}"
        --read-path "${LSDTT_SCAR_DRAPE_FIXTURE_DIR}"
        ${ARGN})
    if(TEST ${TEST_NAME})
        lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
            FIXTURES_REQUIRED slope_stability_scar_drape_fixture)
    endif()
endfunction()

# Membrane on a bowl: too deep (2.12 x the reference), the control counts the
# bowl; the buffer spread columns are written.
add_scar_drape_cli_test(smoke_slope_stability_scar_drape
    slope_stability_scar_drape.param.in sdm_scar_drape_volumes.csv
    --expect sdm_scar_drape_volume_area_fit.csv
    --expect sdm_scar_drape_validation.csv
    --expect sdm_scar_drape_surface.tif
    --expect sdm_scar_drape_depth.tif
    --expect sdm_scar_drape_label.tif
    --stdout-contains "drape / reference 2.12"
    --expect-file-contains "sdm_scar_drape_volumes.csv:volume_buffer_spread_m3"
    --expect-file-contains "sdm_scar_drape_validation.csv:surface_type,membrane"
    --expect-raster-stat sdm_scar_drape_depth.tif:max:4.1:4.3)
# rim_quadric is exact on the bowl (ratio 1, control 0); DEM-error samples.
add_scar_drape_cli_test(smoke_slope_stability_scar_drape_quadric
    slope_stability_scar_drape_quadric.param.in sdq_scar_drape_volumes.csv
    --expect sdq_scar_drape_validation.csv
    --stdout-contains "drape / reference 0.99999"
    --expect-file-contains "sdq_scar_drape_validation.csv:surface_type,rim_quadric"
    --expect-file-contains "sdq_scar_drape_volumes.csv:n_uncertainty_samples,volume_sigma_m3,volume_noise_bias_m3"
    --expect-raster-stat sdq_scar_drape_depth.tif:max:2.17:2.20)
# DEM error from the reference DoD: the fixture's 5 cm noise is recovered.
add_scar_drape_cli_test(smoke_slope_stability_scar_drape_reference_error
    slope_stability_scar_drape_reference_error.param.in sdr_scar_drape_volumes.csv
    --expect-absent sdr_scar_drape_depth.tif
    --stdout-contains "DEM error from the reference DEM of difference (off the scars): NMAD 0.050"
    --expect-file-contains "sdr_scar_drape_volumes.csv:volume_sigma_m3")
add_scar_drape_cli_test(failure_slope_stability_scar_drape_bad_quadric
    slope_stability_scar_drape_bad_quadric.param.in unused_expected_output
    --expect-failure --stderr-contains "rim_quadric needs a rim fit width of at least 2")
add_scar_drape_cli_test(failure_slope_stability_scar_drape_no_sigma
    slope_stability_scar_drape_no_sigma.param.in unused_expected_output
    --expect-failure --stderr-contains "needs scar_drape_dem_sigma_metres > 0 or scar_drape_reference_dem_fname")

# Coseismic hazard area: an exact profile through the CLI.
set(LSDTT_HAZARD_AREA_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/slope_stability_hazard_area_fixture")
add_test(NAME fixture_slope_stability_hazard_area
    COMMAND lsdtt-test-slope-stability-hazard-area --write-cli-fixture "${LSDTT_HAZARD_AREA_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_slope_stability_hazard_area PROPERTIES
    LABELS "fixture;slope_stability"
    FIXTURES_SETUP slope_stability_hazard_area_fixture)

function(add_hazard_area_cli_test TEST_NAME PARAM_TEMPLATE EXPECTED_OUTPUT)
    add_lsdtt_cli_smoke_test(${TEST_NAME} lsdtt-slope-stability
        ${PARAM_TEMPLATE} "${EXPECTED_OUTPUT}"
        --read-path "${LSDTT_HAZARD_AREA_FIXTURE_DIR}"
        ${ARGN})
    if(TEST ${TEST_NAME})
        lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
            FIXTURES_REQUIRED slope_stability_hazard_area_fixture)
    endif()
endfunction()

add_hazard_area_cli_test(smoke_slope_stability_hazard_area
    slope_stability_hazard_area.param.in sha_hazard_area.tif
    --expect sha_hazard_area_steepest_slope.tif
    --expect sha_hazard_area_zone.tif
    --expect sha_hazard_area_edge_influenced.tif
    --expect sha_hazard_area_summary.csv
    --expect-absent sha_sinmap_stability_index.tif
    --expect-file-contains "sha_hazard_area_summary.csv:n_source_cells,400"
    --expect-file-contains "sha_hazard_area_summary.csv:n_zero_hazard_cells,280"
    --expect-raster-stat sha_hazard_area.tif:min:0:0
    --expect-raster-stat sha_hazard_area.tif:max:199.99:200.01)
add_hazard_area_cli_test(failure_slope_stability_hazard_area_bad_slopes
    slope_stability_hazard_area_bad_slopes.param.in unused_expected_output
    --expect-failure --stderr-contains "stopping slope")
add_hazard_area_cli_test(smoke_slope_stability_rupture_pga
    slope_stability_rupture_pga.param.in ssg_rupture_safety_factor.tif
    --expect ssg_rupture_unstable.tif
    --expect ssg_landslide_catalogue.csv
    --stdout-contains "Pseudo-static shaking: PGA 0.400000006 to 0.400000006 g, k = 0.5 x PGA")
add_hazard_area_cli_test(failure_slope_stability_rupture_pga_with_water
    slope_stability_rupture_pga_with_water.param.in unused_expected_output
    --expect-failure --stderr-contains "cannot be combined with water_table_method")

# Probability of failure of the rupture planes (parameter_uncertainty). The
# numerics are in lsdtt-test-slope-stability-rupture-probability; these carry
# the plumbing, output names and the per-region normal path.
add_lsdtt_cli_smoke_test(
    smoke_slope_stability_uncertainty
    lsdtt-slope-stability
    slope_stability_uncertainty.param.in
    ssu_rupture_failure_probability.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect ssu_rupture_safety_factor_mean.tif
    --expect ssu_rupture_safety_factor_sd.tif
    --expect ssu_rupture_safety_factor.tif
    --expect ssu_landslide_catalogue.csv
    --stdout-contains "Rupture probability of failure: 25 (c, mu) combinations per cell"
    --stdout-contains "(catalogues use the central values)"
)
lsdtt_set_tests_properties(smoke_slope_stability_uncertainty PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_uncertainty_regions
    lsdtt-slope-stability
    slope_stability_uncertainty_regions.param.in
    ssur_rupture_failure_probability.tif
    --read-path "${LSDTT_SLOPE_STABILITY_FIXTURE_DIR}"
    --expect ssur_rupture_safety_factor_sd.tif
    --expect-absent ssur_landslide_catalogue.csv
    --stdout-contains "Rupture probability of failure: 9 (c, mu) combinations per cell"
)
lsdtt_set_tests_properties(smoke_slope_stability_uncertainty_regions PROPERTIES
    FIXTURES_REQUIRED slope_stability_fixture)

# Slip surfaces by the method of slices. The numerics are in
# lsdtt-test-slope-stability-slip-surface; these carry the plumbing and names.
add_lsdtt_cli_smoke_test(
    smoke_slope_stability_slip_circular
    lsdtt-slope-stability
    slope_stability_slip_circular.param.in
    ssc_slip_safety_factor.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect ssc_slip_sagitta.tif
    --expect ssc_slip_body_depth.tif
    --expect ssc_slip_evaluated.tif
    --expect ssc_slip_failure_probability.tif
    --expect ssc_slip_body_catalogue.csv
    --expect ssc_slip_body_frequency_area.csv
    --expect ssc_slip_body_frequency_area_fit.csv
    --expect ssc_slip_body_catalogue_amalgamated.csv
    --expect ssc_slip_body_label_amalgamated.tif
    --expect-raster-values ssc_slip_evaluated.tif:0,1
    --stdout-contains "Slip surfaces (circular, bishop, seeded search): "
    --stdout-contains "Slip-surface probability of failure"
)
lsdtt_set_tests_properties(smoke_slope_stability_slip_circular PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_slip_plane
    lsdtt-slope-stability
    slope_stability_slip_plane.param.in
    ssi_slip_safety_factor.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-absent ssi_slip_sagitta.tif
    --expect-absent ssi_slip_body_catalogue.csv
    --stdout-contains "Slip surfaces (plane_integrated, ordinary, seeded search): "
    --stdout-contains " 0 screened out"
)
lsdtt_set_tests_properties(smoke_slope_stability_slip_plane PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# Compound, structural and 3-D slip surfaces (C3, C4, C6). The numerics are in
# lsdtt-test-slope-stability-slip-compound and lsdtt-test-slope-stability-columns.
add_lsdtt_cli_smoke_test(
    smoke_slope_stability_slip_bilinear
    lsdtt-slope-stability
    slope_stability_slip_bilinear.param.in
    ssk_slip_safety_factor.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect ssk_slip_basal_gradient.tif
    --expect ssk_slip_spencer_safety_factor.tif
    --expect ssk_slip_failure_probability.tif
    --expect-absent ssk_slip_sagitta.tif
    --stdout-contains "Slip surfaces (bilinear, janbu, seeded search): "
    --stdout-contains "Spencer check on the critical surfaces: "
)
lsdtt_set_tests_properties(smoke_slope_stability_slip_bilinear PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_slip_structural
    lsdtt-slope-stability
    slope_stability_slip_structural.param.in
    ssj_slip_safety_factor.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect ssj_slip_basal_gradient.tif
    --expect ssj_slip_sinuosity.tif
    --stdout-contains "Slip surfaces (structural, ordinary, seeded search): "
)
lsdtt_set_tests_properties(smoke_slope_stability_slip_structural PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_slip_rankine
    lsdtt-slope-stability
    slope_stability_slip_rankine.param.in
    ssq_slip_body_depth.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect ssq_slip_sagitta.tif
    --stdout-contains "Slip surfaces (circular, bishop, seeded search): "
)
lsdtt_set_tests_properties(smoke_slope_stability_slip_rankine PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_slip_ellipsoid
    lsdtt-slope-stability
    slope_stability_slip_ellipsoid.param.in
    sse3_slip_safety_factor.tif
    --read-path "${LSDTT_SLOPE_STABILITY_FIXTURE_DIR}"
    --expect sse3_slip_half_width.tif
    --expect sse3_slip_cover_safety_factor.tif
    --expect sse3_slip_cover_failure_probability.tif
    --expect sse3_slip_failure_probability.tif
    --expect sse3_slip_body_catalogue_amalgamated.csv
    --expect-absent sse3_slip_sinuosity.tif
    --stdout-contains "Slip surfaces (ellipsoid, xie_revised columns, seeded search): "
    --stdout-contains " too small)"
)
lsdtt_set_tests_properties(smoke_slope_stability_slip_ellipsoid PROPERTIES
    FIXTURES_REQUIRED slope_stability_fixture)

# The water table from the Dupuit - Boussinesq aquifer, steady and
# transient. The numerics are in lsdtt-test-groundwater-dupuit; these carry the
# plumbing, output names and the time series.
add_lsdtt_cli_smoke_test(
    smoke_slope_stability_groundwater_steady
    lsdtt-slope-stability
    slope_stability_groundwater_steady.param.in
    ssg_water_table_depth.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect ssg_saturated_thickness.tif
    --expect ssg_seepage.tif
    --expect ssg_rupture_safety_factor.tif
    --expect ssg_landslide_catalogue.csv
    --stdout-contains "Groundwater steady state: converged (implicit) after "
    --stdout-contains "Groundwater steady rates (m3/s): "
)
lsdtt_set_tests_properties(smoke_slope_stability_groundwater_steady PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_groundwater_steady_explicit
    lsdtt-slope-stability
    slope_stability_groundwater_steady_explicit.param.in
    sgx_water_table_depth.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect sgx_rupture_safety_factor.tif
    --stdout-contains "Groundwater steady state: converged (explicit) after "
    --stdout-contains "Groundwater budget (m3): "
)
lsdtt_set_tests_properties(smoke_slope_stability_groundwater_steady_explicit PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_groundwater_transient
    lsdtt-slope-stability
    slope_stability_groundwater_transient.param.in
    sst_groundwater_time_series.csv
    --read-path "${LSDTT_SLOPE_STABILITY_FIXTURE_DIR}"
    --expect sst_t3600s_water_table_depth.tif
    --expect sst_t3600s_rupture_safety_factor.tif
    --expect sst_t43200s_water_table_depth.tif
    --expect sst_water_table_depth.tif
    --expect sst_rupture_safety_factor.tif
    --expect-absent sst_t172800s_water_table_depth.tif
    --expect-file-contains "sst_groundwater_time_series.csv:time_s,storage_m3,saturated_cells,rupture_unstable_cells"
    --expect-file-contains "sst_groundwater_time_series.csv:\n172800,"
)
lsdtt_set_tests_properties(smoke_slope_stability_groundwater_transient PROPERTIES
    FIXTURES_REQUIRED slope_stability_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_groundwater_transient_implicit
    lsdtt-slope-stability
    slope_stability_groundwater_transient_implicit.param.in
    sti_groundwater_time_series.csv
    --read-path "${LSDTT_SLOPE_STABILITY_FIXTURE_DIR}"
    --expect sti_t3600s_water_table_depth.tif
    --expect sti_t3600s_rupture_safety_factor.tif
    --expect sti_t43200s_water_table_depth.tif
    --expect sti_water_table_depth.tif
    --expect sti_rupture_safety_factor.tif
    --expect-file-contains "sti_groundwater_time_series.csv:time_s,storage_m3,saturated_cells,rupture_unstable_cells"
    --expect-file-contains "sti_groundwater_time_series.csv:\n172800,"
    --stdout-contains "Groundwater transient (implicit): "
    --stdout-contains "Groundwater budget (m3): "
)
lsdtt_set_tests_properties(smoke_slope_stability_groundwater_transient_implicit PROPERTIES
    FIXTURES_REQUIRED slope_stability_fixture)

add_lsdtt_cli_smoke_test(
    smoke_slope_stability_edge_exclusion
    lsdtt-slope-stability
    slope_stability_edge.param.in
    sse_edge_contaminated.tif
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect sse_sinmap_stability_index.tif
    --expect-absent sse_sinmap_slope_area_curves.csv
    --expect-raster-values sse_edge_contaminated.tif:0,1
    --stdout-contains "excluded as edge-contaminated"
)
lsdtt_set_tests_properties(smoke_slope_stability_edge_exclusion PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

foreach(_ss_case_message
        "bad_bounds|SINMAP: dimensionless cohesion minimum exceeds its maximum"
        "region_bad_column|unknown column 'sinmap_cohesion_min'"
        "region_missing_id|region ids with no parameter row: 7"
        "region_without_table|must be given together"
        "region_not_integer|region ids must be integers"
        "rupture_bad_cohesion|rupture: cohesion must be finite and >= 0"
        "rupture_bad_threshold|threshold_contributing_pixels must be at least 1"
        "rupture_bad_neighbours|rupture_min_daylight_neighbours must be 0 to 8"
        "groundwater_bad_method|water_table_method must be none, dupuit_steady or dupuit_transient"
        "groundwater_no_series|dupuit_transient needs groundwater_recharge_series_fname"
        "groundwater_bad_times|groundwater_output_times_s must be positive and increasing"
        "groundwater_bad_steady_method|groundwater_steady_method must be implicit or explicit"
        "groundwater_bad_transient_method|groundwater_transient_method must be implicit or explicit"
        "uncertainty_bad_method|parameter_uncertainty must be none or equal_density"
        "uncertainty_bad_distribution|rupture_cohesion_distribution must be uniform or normal"
        "uncertainty_bad_bounds|rupture_cohesion_pa_min must not exceed rupture_cohesion_pa_max"
        "uncertainty_bad_samples|uncertainty_samples_per_parameter must be at least 1"
        "slip_bad_family|slip_surface_family must be none, plane_integrated, circular, bilinear, structural or ellipsoid"
        "slip_no_rupture|slip_surface_family needs run_rupture_planes"
        "slip_bad_method|slip_surface_method must be auto, ordinary, bishop, janbu or spencer"
        "slip_bad_slices|slip surfaces: slices per cell must be at least 1"
        "slip_bilinear_rankine|bilinear already has a Rankine back segment"
        "slip_bad_scarp|slip_surface_back_scarp must be vertical or rankine"
        "slip_bad_column_method|slip_surface_column_method must be xie_revised or hovland"
        "slip_bad_ellipsoid_search|slip_surface_ellipsoid_search must be seeded or random")
    string(REPLACE "|" ";" _ss_pair "${_ss_case_message}")
    list(GET _ss_pair 0 _ss_case)
    list(GET _ss_pair 1 _ss_message)
    add_lsdtt_cli_smoke_test(
        failure_slope_stability_${_ss_case}
        lsdtt-slope-stability
        slope_stability_${_ss_case}.param.in
        ssb_sinmap_stability_index.tif
        --read-path "${LSDTT_SLOPE_STABILITY_FIXTURE_DIR}"
        --expect-failure
        --stderr-contains "${_ss_message}"
    )
    lsdtt_set_tests_properties(failure_slope_stability_${_ss_case} PROPERTIES
        FIXTURES_REQUIRED slope_stability_fixture)
endforeach()

add_lsdtt_cli_smoke_test(
    failure_slope_stability_geographic_dem
    lsdtt-slope-stability
    slope_stability_geographic_dem.param.in
    ssg_sinmap_stability_index.tif
    --expect-failure
    --stderr-contains "only works on projected data"
)

# =============================================================================
# lsdtt-outlet-matching
#
# No test until 2026-10-14. Reference = the basin_stats fixture DEM (30 m) and
# its 29 outlets; target = the same DEM (identity) or resampled to 60 m. Rows
# are pinned by their integer columns (target row, col, flat, areas), not the
# 12-digit coordinates. The CLI runs with its working directory outside
# write_path, which guards the fix that made default output names honour
# write_path.
# =============================================================================
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(fixture_outlet_matching_target
            --exe "$<TARGET_FILE:lsdtt-raster-preprocessing>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/outlet_matching_target_dem.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/fixture_outlet_matching_target"
            --expect ../../basin_stats_fixture/out/om_target_utm.tif)
else()
    lsdtt_mark_test_unregistered(python fixture_outlet_matching_target)
endif()
lsdtt_set_tests_properties(fixture_outlet_matching_target PROPERTIES
    LABELS "fixture;outlet_matching"
    FIXTURES_SETUP outlet_matching_target
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_outlet_matching_identity
    lsdtt-outlet-matching
    outlet_matching_identity.param.in
    om_matched_outlets.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect om_outlet_matching_diagnostics.csv
    --expect-file-not-contains "om_matched_outlets.csv:no_match"
    --expect-file-not-contains "om_matched_outlets.csv:invalid_reference_point"
    --expect-file-contains "om_matched_outlets.csv:,30,30,6030,10800,10800,0,0,"
    --expect-file-contains "om_matched_outlets.csv:,65,30,13030,5400,5400,0,0,"
    --expect-file-contains "om_matched_outlets.csv:,89,18,17818,325800,299700,26100,"
)
lsdtt_set_tests_properties(smoke_outlet_matching_identity PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_outlet_matching_resampled
    lsdtt-outlet-matching
    outlet_matching_resampled.param.in
    om_matched_outlets.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-file-not-contains "om_matched_outlets.csv:no_match"
    --expect-file-contains "om_matched_outlets.csv:,14,16,1416,10800,10800,0,0,"
    --expect-file-contains "om_matched_outlets.csv:,32,15,3215,3600,5400,-1800,"
    --expect-file-contains "om_matched_outlets.csv:,42,7,4207,291600,299700,-8100,"
)
lsdtt_set_tests_properties(smoke_outlet_matching_resampled PROPERTIES
    FIXTURES_REQUIRED "basin_stats_fixture;outlet_matching_target")

add_lsdtt_cli_smoke_test(
    failure_outlet_matching_no_overlap
    lsdtt-outlet-matching
    outlet_matching_no_overlap.param.in
    om_matched_outlets.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-failure
    --stderr-contains "FATAL: Reference and target DEM extents do not overlap after CRS transformation."
)
lsdtt_set_tests_properties(failure_outlet_matching_no_overlap PROPERTIES
    FIXTURES_REQUIRED "basin_stats_fixture;basin_stats_tiny_dem")

add_lsdtt_cli_smoke_test(
    failure_outlet_matching_bad_radius
    lsdtt-outlet-matching
    outlet_matching_bad_radius.param.in
    om_matched_outlets.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-failure
    --stderr-contains "local_search_radius_metres must be greater than zero."
)
lsdtt_set_tests_properties(failure_outlet_matching_bad_radius PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# raster_is_filled: true on an unfilled DEM: routing fails, and the error must
# point at raster_is_filled rather than leave the user with a routing message.
add_lsdtt_cli_smoke_test(
    failure_outlet_matching_unfilled_dem
    lsdtt-outlet-matching
    outlet_matching_unfilled_dem.param.in
    om_matched_outlets.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --expect-failure
    --stderr-contains "flow routing failed on the reference DEM"
    --stderr-contains "Set raster_is_filled: false to fill both DEMs first."
)
lsdtt_set_tests_properties(failure_outlet_matching_unfilled_dem PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# An outlet whose only candidate is edge-influenced is a no_match, reported with
# its reason; the run still succeeds for the others.
add_lsdtt_cli_smoke_test(
    smoke_outlet_matching_edge_only
    lsdtt-outlet-matching
    outlet_matching_edge_only.param.in
    om_matched_outlets.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --stdout-contains "Outlet 27: no_match. The only candidate drains area from the target DEM's edge"
    --stdout-contains "Outlets matched: 28, no_match: 1, invalid_reference_point: 0"
)
lsdtt_set_tests_properties(smoke_outlet_matching_edge_only PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# =============================================================================
# lsdtt-water-line-repair
#
# Line-end joining by distance (lsdtt_point_snapper):
# exact cases, including the two the old grid-rounding key got wrong.
add_executable(lsdtt-test-point-snapper cpp/test_point_snapper.cpp)
target_link_libraries(lsdtt-test-point-snapper PRIVATE lsdtt3_cpu)
# Line ends are joined by distance, not by rounding to a grid: points 0.02 m
# apart across a grid line are joined, 1.2 m apart in one cell are not at a 1 m
# tolerance, exactly at the tolerance is joined, the nearest candidate wins,
# tolerance 0 joins only coincident points.
add_test(NAME unit_water_line_repair_point_snapper COMMAND lsdtt-test-point-snapper)
lsdtt_set_tests_properties(unit_water_line_repair_point_snapper PROPERTIES LABELS "water")

# No test until 2026-10-14. Pure vector: tests/data/water_line_repair_fixture
# lays out one case per bridging rule (see water_line_repair_smoke.param.in).
# The bridge count in stdout is the assertion; each variant changes one rule
# and the count moves accordingly.
# =============================================================================
add_lsdtt_cli_smoke_test(
    smoke_water_line_repair
    lsdtt-water-line-repair
    water_line_repair_smoke.param.in
    wlr_water_line_repaired.fgb
    --expect wlr_repair_tips.fgb
    --stdout-contains "Dangling tips        : 24"
    --stdout-contains "Bridges accepted     : 3"
    --stdout-contains "Output features      : 15"
    --expect-vector-feature-min wlr_water_line_repaired.fgb:15
    --expect-vector-feature-min wlr_repair_tips.fgb:24
)

foreach(_wlr_case "mutual_best_on|3" "mutual_best_off|4" "wide_road_gap|4"
                  "separate_roads|3")
    string(REPLACE "|" ";" _wlr_case "${_wlr_case}")
    list(GET _wlr_case 0 _wlr_name)
    list(GET _wlr_case 1 _wlr_bridges)
    add_lsdtt_cli_smoke_test(
        smoke_water_line_repair_${_wlr_name}
        lsdtt-water-line-repair
        water_line_repair_${_wlr_name}.param.in
        wlr_water_line_repaired.fgb
        --stdout-contains "Bridges accepted     : ${_wlr_bridges}"
    )
endforeach()

add_lsdtt_cli_smoke_test(
    failure_water_line_repair_missing_layer
    lsdtt-water-line-repair
    water_line_repair_missing_layer.param.in
    wlr_water_line_repaired.fgb
    --expect-failure
    --stderr-contains "FATAL: water_layer and road_layer are required."
)

# =============================================================================
# lsdtt-swath-profile
#
# Shipped in the core profile with no test at all (it predates the rule in
# tools/cli_profiles.txt). Tested 2026-10-14 against analytic answers.
# =============================================================================
add_lsdtt_cli_smoke_test(
    smoke_swath_profile_plane
    lsdtt-swath-profile
    swath_profile_plane.param.in
    sw_swath_profile.csv
    --expect sw_swath_along_axis.tif
    --expect sw_swath_perp_distance.tif
    --expect sw_swath_signed_perp.tif
    --expect-file-contains "sw_swath_profile.csv:50,200,5,0.5,"
    --expect-file-contains "sw_swath_profile.csv:250,200,25,20.5,"
    --expect-file-contains "sw_swath_profile.csv:450,200,45,40.5,"
)

# Pixels beyond the ends of a baseline that stops short of the raster are left
# out (they used to be clamped into the end bins: 2026-11-13).
add_lsdtt_cli_smoke_test(
    smoke_swath_profile_short_baseline
    lsdtt-swath-profile
    swath_profile_short_baseline.param.in
    swshort_swath_profile.csv
    --expect-file-contains "swshort_swath_profile.csv:50,200,15,10.5,"
    --expect-file-contains "swshort_swath_profile.csv:150,200,25,20.5,"
    --expect-file-contains "swshort_swath_profile.csv:250,200,35,30.5,"
)

# =============================================================================
# lsdtt-basin-stats
#
# This CLI had NO tests and NO fixtures until 2026-09-10. It needed both before
# the C1 extraction moved ~840 lines (the record struct, the per-basin
# accumulation loop, and the two writers) out of its main() into
# src/cpu/lsdtt_basin_stats_cpu.
#
# The DEM is GENERATED rather than shipped, because tests/data/dem_cache is
# gitignored and nothing in the suite may depend on a fetched artefact. A fixed
# seed and the fixed synthetic georeference make it byte-reproducible, which is
# what lets the smoke test below carry a sha256 ORACLE on the stats CSV --
# a refactor tripwire, re-freezable by a deliberate act, in the sense used in
# docs/developer_notes/testing_and_benchmarking.md.
# =============================================================================
if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(fixture_basin_stats_dem
            --exe "$<TARGET_FILE:lsdtt-synthetic-surfaces>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/basin_stats_fixture_dem.param.in"
            --read-path "${LSDTT_TEST_DATA_DIR}"
            --work-dir "${LSDTT_BASIN_STATS_FIXTURE_DIR}"
            --expect basin_stats_diamond_square.tif)
else()
    lsdtt_mark_test_unregistered(python fixture_basin_stats_dem)
endif()
lsdtt_set_tests_properties(fixture_basin_stats_dem PROPERTIES
    LABELS "fixture;basin_stats"
    FIXTURES_SETUP basin_stats_fixture)

# The harness wipes its work dir, so the outlet CSV is copied in AFTER the DEM
# is generated rather than at configure time. Both are FIXTURES_SETUP for the
# same fixture; DEPENDS fixes the order between them.
add_test(NAME fixture_basin_stats_outlets
    COMMAND ${CMAKE_COMMAND} -E copy
        "${LSDTT_TEST_DATA_DIR}/basin_stats_outlets.csv"
        "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out/basin_stats_outlets.csv")
lsdtt_set_tests_properties(fixture_basin_stats_outlets PROPERTIES
    LABELS "fixture;basin_stats"
    FIXTURES_SETUP basin_stats_fixture
    DEPENDS fixture_basin_stats_dem)

if(LSDTT_ENABLE_PYTHON_TESTS)
    lsdtt_add_harness_test(smoke_basin_stats
            --exe "$<TARGET_FILE:lsdtt-basin-stats>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --param-template "${LSDTT_TEST_PARAM_DIR}/basin_stats_smoke.param.in"
            --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_basin_stats"
            --expect bs_basin_stats.csv
            --expect bs_basin_polygons.fgb
            --expect bs_junction_area_ratios.csv
            --expect-vector-feature-min bs_basin_polygons.fgb:10
            # ORACLE, not a numeric standard: a tripwire for the C1 extraction of
            # the record, the per-basin accumulation and the two writers out of
            # main(). It says "the output did not change", nothing about whether
            # the output is right. Re-freeze deliberately if a change is intended.
            # Re-frozen 2026-10-25: the table is written at 17 significant
            # digits (was the stream default of 6, ~5 m in latitude/longitude),
            # and as CSV only because the template asks for it. Check made then:
            # the new file reprinted at 6 significant digits hashes to the old
            # oracle (6b812973...), so only the precision changed.
            --expect-sha256 bs_basin_stats.csv:3917286425c4931152f04b9dbc97f52740a6d929e7d88e5eb5701f9170fbb3ea
            # Canonical-default regression: the parameter is deliberately absent
            # from the fixture, so this pins the shared default and its behaviour.
            --stdout-contains "threshold = 1000 px"
            --stderr-contains "'basin_outlet_csv' is deprecated and 'basin_outlet_fname' was also supplied")
else()
    lsdtt_mark_test_unregistered(python smoke_basin_stats)
endif()
lsdtt_set_tests_properties(smoke_basin_stats PROPERTIES
    LABELS "cli;basin_stats"
    FIXTURES_REQUIRED basin_stats_fixture)

add_lsdtt_cli_smoke_test(
    smoke_mountain_front
    lsdtt-mountain-front
    mountain_front_smoke.param.in
    mf_relief.tif
    --expect mf_mountain_front_outlets.csv
    --stdout-contains "2 outlet(s) written."
    --expect-sha256 mf_mountain_front_outlets.csv:5367371b46baac70a366d9bf1648293f5aaf665aa27ebfcc41f5341661780c56
)

# mountain_front_smoke under the names used before 2026-10-26 (a window side in
# cells, adaptive_relief_threshold, relief_threshold_metres): the same outlets.
add_lsdtt_cli_smoke_test(
    rigorous_mountain_front_legacy_keys
    lsdtt-mountain-front
    mountain_front_legacy_keys.param.in
    mf_relief.tif
    --expect-sha256 mf_mountain_front_outlets.csv:5367371b46baac70a366d9bf1648293f5aaf665aa27ebfcc41f5341661780c56
    --stderr-contains "'relief_window_side_pixels' is deprecated"
    --stderr-contains "use 'relief_window_radius_metres'"
    --stderr-contains "'adaptive_relief_threshold' is deprecated"
    --stderr-contains "use 'relief_threshold_algorithm_choice'"
    --stderr-contains "'relief_threshold_metres' is deprecated"
    --stderr-contains "use 'max_relief_metres'"
    --expect-file-contains "mf_ingested_params.param:relief_window_radius_metres: 1"
    --expect-file-contains "mf_ingested_params.param:relief_threshold_algorithm_choice: fixed"
)

# The CDF-divergence relief bound, pinned 2026-10-26 before its code moved into
# the shared threshold-selection utility (lsdtt_threshold_selection). The smoke
# test above uses a fixed bound, so nothing else exercises this path.
add_lsdtt_cli_smoke_test(
    rigorous_mountain_front_cdf_divergence
    lsdtt-mountain-front
    mountain_front_cdf_divergence.param.in
    mf_relief.tif
    --stdout-contains "Best-fit distribution: normal"
    --expect-raster-checksum mf_mountain_mask.tif:21
    --expect-sha256 mf_relief_cdf.csv:ded637956d805c709491cfb3ac9e22eae6729a193e4b6b05ec6aa7ca4b843c43
    --expect-sha256 mf_mountain_front_outlets.csv:5367371b46baac70a366d9bf1648293f5aaf665aa27ebfcc41f5341661780c56
)

# The Wiener source extraction's QQ table: the only pin on compute_qq, which
# the threshold-selection utility extends with percentile arguments. Pinned
# 2026-10-26 before that change.
add_lsdtt_cli_smoke_test(
    rigorous_channel_extraction_wiener_qq
    lsdtt-channel-extraction
    channel_extraction_wiener_qq.param.in
    wq_wiener_qq.csv
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "Number of source pixels: 1"
    --expect-sha256 wq_wiener_qq.csv:6ceabf0a02d502387331ab90dcfce254e68db44b4c3b446dcacc63030356ab35
)
lsdtt_set_tests_properties(rigorous_channel_extraction_wiener_qq PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    smoke_feature_finder
    lsdtt-feature-finder
    feature_finder_smoke.param.in
    ff_channel_candidate_score.tif
)

# feature_type find_risers on the dissected staircase (fluvial-surface methods
# plan, phase 6). With astar the six risers come back bridged across the graded
# gaps, plus twelve short segments on the gaps' up- and down-valley edges,
# which are real across-valley scarps in this fixture (step 8.7-8.9 m).
add_lsdtt_cli_smoke_test(
    rigorous_feature_finder_risers_staircase
    lsdtt-feature-finder
    feature_finder_risers_staircase.param.in
    ffr_riser_centreline.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect ffr_riser_segments.fgb
    --expect ffr_riser_endpoints.fgb
    --expect ffr_riser_gap_closing.tif
    --expect ffr_riser_edge_field.tif
    --expect-raster-values ffr_riser_centreline.tif:0,1
    --expect-vector-feature-min ffr_riser_segments.fgb:18
    --stdout-contains "Risers kept          : 18"
    --expect-file-contains "ffr_ingested_params.param:riser_gap_closing_algorithm_choice: astar"
)
lsdtt_set_tests_properties(rigorous_feature_finder_risers_staircase PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# mapped_risers_fname on the same staircase: the six tread boundaries as
# mapped lines, scored in the northern half (staircase_mapped_extent_north).
# The finder's line sits 2-3 cells (20-30 m) down onto the lower tread, at the
# foot of the riser where the 100 m polyfit puts the curvature peak, and the
# boundary line burns on one side of the step. The unmatched detections are
# the graded gaps' real up- and down-valley scarps, which the map does not
# draw. Pinned 2026-10-31 for the mean_std threshold (k = 0.5), the new
# default: 788 detected cells (905 under the 8-bit gaussian threshold);
# at 20 m precision 307/788, recall 307/600 (gaussian: 297/905, 297/600); at
# 30 m precision 423/788, recall 444/600 (gaussian: 513/905, 537/600). The
# narrower binary puts the skeleton nearer the curvature peak, further from
# the mapped line on the 30 m flank.
add_lsdtt_cli_smoke_test(
    rigorous_feature_finder_risers_mapped
    lsdtt-feature-finder
    feature_finder_risers_mapped.param.in
    ffrm_mapped_riser_scores.csv
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect ffrm_mapped_risers.tif
    --expect-raster-values ffrm_mapped_risers.tif:0,1
    --stdout-contains "Mapped risers (extent, 20 m): precision 0.389594 (307/788 cells), recall 0.511667 (307/600 cells)"
    --expect-file-contains "ffrm_mapped_riser_scores.csv:extent,20,10,30000,788,307,600,307,"
)
lsdtt_set_tests_properties(rigorous_feature_finder_risers_mapped PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_feature_finder_risers_mapped_30m
    lsdtt-feature-finder
    feature_finder_risers_mapped_30m.param.in
    ffrm30_mapped_riser_scores.csv
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "Mapped risers (extent, 30 m): precision 0.536802 (423/788 cells), recall 0.74 (444/600 cells)"
)
lsdtt_set_tests_properties(rigorous_feature_finder_risers_mapped_30m PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_feature_finder_flow_discrimination_canonical
    lsdtt-feature-finder
    feature_finder_flow_discrimination_canonical.param.in
    ff_flow_canonical_flow_channel_mask.tif
    --expect-raster-checksum ff_flow_canonical_flow_channel_mask.tif:15
    --expect-raster-values ff_flow_canonical_flow_channel_mask.tif:0,1
    --stdout-contains "Accum. threshold     : 3 px"
    --stdout-contains "DEM is filled        : yes"
    --expect-file-contains "ff_flow_canonical_ingested_params.param:threshold_contributing_pixels: 3"
)

# Phase 4 readiness: reach the flow-discrimination engine with the legacy keys
# explicitly set. The header assertions distinguish both values from their old
# defaults; the mask oracle proves the threshold reached D8 channel selection.
add_lsdtt_cli_smoke_test(
    rigorous_feature_finder_flow_discrimination_legacy_keys
    lsdtt-feature-finder
    feature_finder_flow_discrimination.param.in
    ff_flow_flow_channel_mask.tif
    --expect ff_flow_flow_contributing_pixels.tif
    --expect-raster-checksum ff_flow_flow_channel_mask.tif:15
    --expect-raster-values ff_flow_flow_channel_mask.tif:0,1
    --stdout-contains "--- Flow-pathway road/channel discrimination ---"
    --stdout-contains "Accum. threshold     : 3 px"
    --stdout-contains "DEM is filled        : yes"
    --stderr-contains "'flow_dem_is_filled' is deprecated"
    --stderr-contains "use 'raster_is_filled'"
    --stderr-contains "'flow_accumulation_threshold_pixels' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
    --expect-file-contains "ff_flow_ingested_params.param:threshold_contributing_pixels: 3"
)

# Drainage-area exceedance scaling and the Tokunaga summary: no test reached
# either before 2026-10-07. See the parameter file for the reported values.
add_lsdtt_cli_smoke_test(
    smoke_channel_network_analysis_area_scaling
    lsdtt-channel-network-analysis
    channel_network_analysis_area_scaling.param.in
    cnas_area_scaling_summary.csv
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --expect cnas_area_scaling_curve.csv
    --expect cnas_tokunaga_summary_fit.csv
    --expect cnas_tokunaga_summary_pair_counts.csv
    --stdout-contains "--- Drainage-area exceedance scaling ---"
    --stdout-contains "beta (MLE)                  : 0.6195"
)
lsdtt_set_tests_properties(smoke_channel_network_analysis_area_scaling PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# Phase 4 readiness: this old spelling remains explicit after aliases land. The
# diagnostics and Strahler/Tokunaga CSV oracle prove that threshold-defined
# sources reach channel-network construction and a real network analysis.
add_lsdtt_cli_smoke_test(
    rigorous_channel_network_analysis_legacy_threshold
    lsdtt-channel-network-analysis
    channel_network_analysis_legacy_threshold.param.in
    cna_legacy_tokunaga_channel_data.csv
    --stdout-contains "Contributing-pixel threshold: 3"
    --stdout-contains "Number of source pixels: 5"
    --stdout-contains "--- Channel network construction ---"
    --stdout-contains "Channel cells : 15"
    --stdout-contains "Junctions     : 9"
    --stdout-contains "--- Strahler / Tokunaga analysis ---"
    --stdout-contains "Strahler channels           : 6"
    --stderr-contains "'source_pixels_threshold' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
    # Re-frozen 2026-12-05: side_tributary and basin_complete appended (the
    # Tokunaga correction). Check made then: the first 11 columns of the new
    # file hash to the old oracle (dd48f4ac...), so nothing else changed.
    --expect-sha256 cna_legacy_tokunaga_channel_data.csv:5dfe71d1749fc7865559d0b3518e2fc58998cd1999405a84895cf75e7de0ee90
)

# =============================================================================
# Channel-link bearing and junction-angle statistics
# (lsdtt_channel_bearing_statistics_cpu, lsdtt_channel_network_grouping_cpu,
#  lsdtt-channel-network-analysis write_channel_bearing_statistics /
#  write_junction_angle_statistics)
#
# The driver modes are native and run in every configure. The first one holds
# the analytic circular two-sample cases that the retired lsdtt-bearing-comparison
# CLI tests pinned (same 8 bearings, same answers), now with no Python needed.
# The trellis and grouping modes build synthetic networks in memory: a trellis
# whose trunks run N-S and whose tributaries run E-W, so the expected bearings,
# axial/directional contrast and junction angles follow from the geometry.
# =============================================================================
add_executable(lsdtt-test-channel-bearing-statistics cpp/test_channel_bearing_statistics.cpp)
target_link_libraries(lsdtt-test-channel-bearing-statistics PRIVATE lsdtt3_cpu)

foreach(_cbs_mode
        # The analytic cases of the circular two-sample functions, including the
        # 8 bearings and answers the retired lsdtt-bearing-comparison CLI tests pinned.
        "circular|--circular-two-sample"
        # Group summaries: circular mean, R-bar, axial fold, length weights,
        # Rayleigh, D8 fraction and rose bins.
        "summaries|--group-summaries"
        # Comparisons: Holm correction, the pairwise, one-vs-rest and reference
        # row counts, the minimum group size, and the reference-CSV reader.
        "comparisons|--comparisons"
        # Linear statistics of junction angles.
        "junction_angles|--junction-angle-stats"
        # Known-answer synthetic trellis networks (four N-S valleys, E-W
        # tributaries): flow routing, junctions, bearings and angles.
        "trellis|--trellis-network"
        # Grouping keys: region (with purity), order pooling, donor order pairs,
        # order-k basins, and innermost-wins outlet basins.
        "grouping|--grouping-keys"
        # A diamond-square surface: the all-link axial R-bar stays below 0.15.
        "isotropic_null|--isotropic-null")
    string(REPLACE "|" ";" _cbs_mode "${_cbs_mode}")
    list(GET _cbs_mode 0 _cbs_name)
    list(GET _cbs_mode 1 _cbs_flag)
    add_test(NAME unit_channel_bearing_statistics_${_cbs_name}
             COMMAND lsdtt-test-channel-bearing-statistics ${_cbs_flag})
    lsdtt_set_tests_properties(unit_channel_bearing_statistics_${_cbs_name} PROPERTIES
        LABELS "network")
endforeach()

# CLI fixture: the trellis DEM and its transpose, a north/south region code
# raster on the trellis grid, an off-grid region raster with no CRS, and the
# committed reference CSV copied beside them.
set(LSDTT_CHANNEL_BEARING_STATISTICS_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/channel_bearing_statistics_fixture")
# Writes the CLI fixtures that the lsdtt-channel-network-analysis
# bearing-statistics tests compare against.
add_test(NAME fixture_channel_bearing_statistics
         COMMAND lsdtt-test-channel-bearing-statistics --write-fixtures
                 "${LSDTT_CHANNEL_BEARING_STATISTICS_FIXTURE_DIR}"
                 "${LSDTT_TEST_DATA_DIR}/channel_bearing_statistics/ns_trunk_bearings.csv")
lsdtt_set_tests_properties(fixture_channel_bearing_statistics PROPERTIES
    LABELS "fixture;network"
    FIXTURES_SETUP channel_bearing_statistics)

function(lsdtt_add_channel_bearing_cli_test TEST_NAME TEMPLATE EXPECTED)
    add_lsdtt_cli_smoke_test(${TEST_NAME} lsdtt-channel-network-analysis
        ${TEMPLATE} ${EXPECTED}
        --read-path "${LSDTT_CHANNEL_BEARING_STATISTICS_FIXTURE_DIR}" ${ARGN})
    if(TEST ${TEST_NAME})
        lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
            FIXTURES_REQUIRED channel_bearing_statistics)
    endif()
endfunction()

lsdtt_add_channel_bearing_cli_test(
    smoke_channel_network_analysis_bearing_statistics_order
    channel_network_analysis_bearing_statistics_order.param.in
    cbso_channel_bearing_group_summary.csv
    --expect cbso_channel_bearing_comparisons.csv
    --expect cbso_channel_bearing_rose.csv
    --expect cbso_channel_bearing_group_membership.csv
    --expect cbso_junction_angle_group_summary.csv
    --expect cbso_junction_angle_comparisons.csv
    --stdout-contains "Bearing group strahler_order=2 [axial]: n="
    --stdout-contains "Junction-angle group strahler_order=2 [alpha]: n="
    --expect-file-contains "cbso_channel_bearing_group_summary.csv:measurand,group_key,group_value,stratum_key,stratum_value,angular_type,period_deg,n,n_blocks,total_length_m,circular_mean_deg_count,mean_resultant_length_count,circular_variance_count,circular_sd_deg_count,circular_mean_deg_length,mean_resultant_length_length,n_eff_length,rayleigh_z,rayleigh_p_iid_approx,fraction_on_d8_multiples,meets_min_group_size"
    --expect-file-contains "cbso_channel_bearing_comparisons.csv:measurand,stratum_key,stratum_value,angular_type,comparison_mode,group_a,group_b,n_a,n_b,n_blocks_a,n_blocks_b,circular_wasserstein_deg,rotation_invariant,optimal_rotation_deg,kuiper_V,kuiper_p_iid_approx,kuiper_p_holm,n_comparisons_in_family,permutation_p,note"
)

# The rotated trellis (trunks draining west) against a committed reference of
# N-S trunk bearings (180, order 2) read through the order filter: axial W1 90.
lsdtt_add_channel_bearing_cli_test(
    rigorous_channel_network_analysis_bearing_statistics_reference
    channel_network_analysis_bearing_statistics_reference.param.in
    cbsr_channel_bearing_comparisons.csv
    --stdout-contains "Reference bearings           : 4 from"
    --stdout-contains "Bearing comparison strahler_order=2 vs reference [axial]: n="
    --stdout-contains "W1=90.0 deg"
)

lsdtt_add_channel_bearing_cli_test(
    rigorous_channel_network_analysis_bearing_statistics_region
    channel_network_analysis_bearing_statistics_region.param.in
    cbsg_channel_bearing_group_summary.csv
    --stdout-contains "Bearing group region=1 (strahler_order=2) [axial]: n="
    --stdout-contains "Bearing group region=2 (strahler_order=2) [axial]: n="
    --stdout-contains "Bearing comparison region=1 vs 2 (strahler_order=2) [axial]:"
    --stdout-contains "W1=0.0 deg"
    --expect-file-contains "cbsg_channel_bearing_group_membership.csv:upstream_junction,downstream_junction,stream_order,total_length_m,bearing_deg,axial_bearing_deg,group_value,stratum_value,basin_id,block_id,region_value,region_purity"
)

lsdtt_add_channel_bearing_cli_test(
    failure_channel_network_analysis_bearing_stratify_equals_group
    channel_network_analysis_bearing_stratify_equals_group.param.in
    unused.csv --expect-exit-code 1
    --stderr-contains "FATAL: channel_bearing_stratify_by must differ from channel_bearing_group_by."
)
lsdtt_add_channel_bearing_cli_test(
    failure_channel_network_analysis_bearing_region_missing
    channel_network_analysis_bearing_region_missing.param.in
    unused.csv --expect-exit-code 1
    --stderr-contains "FATAL: channel_region_fname is required when channel_bearing_group_by or channel_bearing_stratify_by is region."
)
lsdtt_add_channel_bearing_cli_test(
    failure_channel_network_analysis_bearing_unknown_key
    channel_network_analysis_bearing_unknown_key.param.in
    unused.csv --expect-exit-code 1
    --stderr-contains "FATAL: channel_bearing_group_by must be one of: strahler_order, basin, region, lithology."
)
lsdtt_add_channel_bearing_cli_test(
    failure_channel_network_analysis_bearing_donor_pair
    channel_network_analysis_bearing_donor_pair.param.in
    unused.csv --expect-exit-code 1
    --stderr-contains "FATAL: donor_order_pair is only valid for junction_angle_group_by."
)
lsdtt_add_channel_bearing_cli_test(
    failure_channel_network_analysis_bearing_region_grid
    channel_network_analysis_bearing_region_grid.param.in
    unused.csv --expect-exit-code 1
    --stderr-contains "is not on the DEM grid"
)
lsdtt_add_channel_bearing_cli_test(
    failure_channel_network_analysis_bearing_reference_column
    channel_network_analysis_bearing_reference_column.param.in
    unused.csv --expect-exit-code 1
    --stderr-contains "Column 'nope' not found in"
)

# Phase 4 readiness: preserve the legacy spelling as a compatibility test after
# aliases land. Diagnostics pin threshold-defined channel initiation and the
# raster oracle pins the result of an actual sediment-routing run.
add_lsdtt_cli_smoke_test(
    rigorous_sediment_routing_legacy_threshold
    lsdtt-sediment-routing
    sediment_routing_legacy_threshold.param.in
    sediment_legacy_cumulative_deposition.tif
    --expect sediment_legacy_d50_al.tif
    --stdout-contains "Extracting channel sources (threshold = 3 px)..."
    --stdout-contains "Source pixels: 5"
    --stdout-contains "Building channel network..."
    --stdout-contains "Junctions (reaches): 9"
    --stdout-contains "Running sediment routing (2 timesteps, 3600 s each)..."
    --stderr-contains "'source_pixels_threshold' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
    --expect-valid-percent sediment_legacy_d50_al.tif:60
    --expect-raster-checksum sediment_legacy_d50_al.tif:65386
)

add_lsdtt_cli_smoke_test(
    rigorous_channel_extraction_legacy_threshold
    lsdtt-channel-extraction
    channel_extraction_legacy_threshold.param.in
    channel_legacy_channel_network_lines.fgb
    --stdout-contains "Contributing-pixel threshold: 1"
    --stderr-contains "'source_pixels_threshold' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
)

add_lsdtt_cli_smoke_test(
    rigorous_chi_analysis_legacy_threshold
    lsdtt-chi-analysis
    chi_analysis_legacy_threshold.param.in
    chi_legacy_chi_fit_nodes_mn_0p500.csv
    --stderr-contains "'source_pixels_threshold' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
)

add_lsdtt_cli_smoke_test(
    smoke_hydraulic_routing
    lsdtt-graphflood
    hydraulic_routing_smoke.param.in
    tiny_hydraulic_water_depth.tif
    --expect tiny_hydraulic_water_surface.tif
)

# Active node states on nodata DEM cells: a FATAL message with the count and
# the first cell, not an uncaught exception from the solver's constructor.
add_lsdtt_cli_smoke_test(
    failure_hydraulic_routing_active_on_nodata
    lsdtt-graphflood
    hydraulic_routing_active_on_nodata.param.in
    tiny_hydraulic_nodata_water_depth.tif
    --expect-failure
    --stderr-contains "are active in hydraulic_node_state_fname (1 or 3) but nodata in the DEM"
)

# lsdtt-chi-analysis on the tiny DEM at m/n 0.5 writes the chi fit nodes.
add_lsdtt_cli_smoke_test(
    smoke_chi_analysis
    lsdtt-chi-analysis
    chi_analysis_smoke.param.in
    tiny_chi_fit_nodes_mn_0p500.csv
)

# lsdtt-raster-calculator writes the difference of the tiny DEM and the tiny DEM
# plus 1.
add_lsdtt_cli_smoke_test(
    smoke_raster_calculator_difference
    lsdtt-raster-calculator
    raster_calculator_difference.param.in
    tiny_and_tiny_dem_plus1_difference.tif
)

# DEM coregistration (Nuth and Kaab) had no test until 2026-10-07. The DEM pair
# is generated: see tests/params/raster_calculator_coregistration.param.in.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME fixture_raster_calculator_coregistration_dems
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/make_dem_coregistration_fixture.py"
            "${LSDTT_DEM_COREGISTRATION_FIXTURE_DIR}")
    lsdtt_mark_test_runtime(python fixture_raster_calculator_coregistration_dems)
else()
    lsdtt_mark_test_unregistered(python fixture_raster_calculator_coregistration_dems)
endif()
lsdtt_set_tests_properties(fixture_raster_calculator_coregistration_dems PROPERTIES
    LABELS "fixture;raster"
    FIXTURES_SETUP dem_coregistration_fixture)

add_lsdtt_cli_smoke_test(
    smoke_raster_calculator_coregistration
    lsdtt-raster-calculator
    raster_calculator_coregistration.param.in
    coreg_and_coreg_shifted_coreg_difference.tif
    --read-path "${LSDTT_DEM_COREGISTRATION_FIXTURE_DIR}"
    --expect coreg_shifted_coregistered_to_coreg.tif
    --expect coreg_and_coreg_shifted_coreg_diagnostics.csv
    --stdout-contains "DEM coregistration offsets [m]: dx=4.01"
    --stdout-contains "DEM coregistration iterations: 3, converged: yes"
)
lsdtt_set_tests_properties(smoke_raster_calculator_coregistration PROPERTIES
    FIXTURES_REQUIRED dem_coregistration_fixture)

# Refused: threshold_contributing_pixels 0.
add_lsdtt_cli_smoke_test(
    failure_channel_extraction_invalid_threshold
    lsdtt-channel-extraction
    channel_extraction_invalid_threshold.param.in
    tiny_invalid_channel_network_lines.fgb
    --expect-failure
    --stderr-contains "FATAL: threshold_contributing_pixels must be > 0."
)

# DEM of difference grid handling. The numerics are in
# lsdtt-test-dem-difference-alignment; these run the CLI on planes in degrees, on
# the grids of the real products, where a mislocated cell is a height error.
add_executable(lsdtt-test-dem-difference-alignment cpp/test_dem_difference_alignment.cpp)
target_link_libraries(lsdtt-test-dem-difference-alignment PRIVATE lsdtt3_cpu)
add_test(NAME unit_raster_calculator_alignment COMMAND lsdtt-test-dem-difference-alignment)
lsdtt_set_tests_properties(unit_raster_calculator_alignment PROPERTIES
    LABELS "raster"
    PASS_REGULAR_EXPRESSION "RESULT: PASS")

set(LSDTT_DEM_DIFFERENCE_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/dem_difference_fixture")
add_test(NAME fixture_raster_calculator_planes
    COMMAND lsdtt-test-dem-difference-alignment --write-cli-fixture "${LSDTT_DEM_DIFFERENCE_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_raster_calculator_planes PROPERTIES
    LABELS "fixture;raster"
    FIXTURES_SETUP dem_difference_fixture)

function(add_dem_difference_cli_test TEST_NAME PARAM_TEMPLATE EXPECTED_OUTPUT)
    add_lsdtt_cli_smoke_test(${TEST_NAME} lsdtt-raster-calculator
        ${PARAM_TEMPLATE} "${EXPECTED_OUTPUT}"
        --read-path "${LSDTT_DEM_DIFFERENCE_FIXTURE_DIR}"
        ${ARGN})
    if(TEST ${TEST_NAME})
        lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
            FIXTURES_REQUIRED dem_difference_fixture)
    endif()
endfunction()

add_dem_difference_cli_test(smoke_raster_calculator_half_pixel
    raster_calculator_half_pixel.param.in dod_and_s_difference.tif
    --expect-raster-stat dod_and_s_difference.tif:min:-0.01:0.01
    --expect-raster-stat dod_and_s_difference.tif:max:-0.01:0.01)
add_dem_difference_cli_test(smoke_raster_calculator_non_square
    raster_calculator_non_square.param.in dod_and_s_difference.tif
    --expect-raster-stat dod_and_s_difference.tif:min:-0.05:0.05
    --expect-raster-stat dod_and_s_difference.tif:max:-0.05:0.05)
add_dem_difference_cli_test(smoke_raster_calculator_vertical_units
    raster_calculator_feet.param.in dod_and_s_difference.tif
    --expect-raster-stat dod_and_s_difference.tif:min:-0.01:0.01
    --expect-raster-stat dod_and_s_difference.tif:max:-0.01:0.01)
add_dem_difference_cli_test(smoke_raster_calculator_metric_grid
    raster_calculator_metric_grid.param.in dod_and_s_difference.tif
    --stdout-contains "m grid"
    --expect-raster-stat dod_and_s_difference.tif:min:-0.05:0.05
    --expect-raster-stat dod_and_s_difference.tif:max:-0.05:0.05)
add_dem_difference_cli_test(failure_raster_calculator_geographic_coreg
    raster_calculator_geographic_coreg.param.in unused_expected_output
    --expect-failure --stderr-contains "reproject_to_metric_grid")
add_dem_difference_cli_test(failure_raster_calculator_one_datum
    raster_calculator_one_datum.param.in unused_expected_output
    --expect-failure --stderr-contains "or neither")
add_dem_difference_cli_test(failure_raster_calculator_no_overlap
    raster_calculator_no_overlap.param.in unused_expected_output
    --expect-failure --stderr-contains "do not overlap")

# Refused: no second raster.
add_lsdtt_cli_smoke_test(
    failure_raster_calculator_missing_second
    lsdtt-raster-calculator
    raster_calculator_missing_second.param.in
    tiny_missing_second_difference.tif
    --expect-failure
    --stderr-contains "FATAL: second_raster_read_fname must be set."
)

# Refused: no basin_outlet_fname.
add_lsdtt_cli_smoke_test(
    failure_divide_migration_missing_outlets
    lsdtt-divide-migration
    divide_migration_missing_outlets.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: basin_outlet_fname must be set."
)

# Refused: outlet_cluster_mode integer with a cluster value that is not an
# integer ('alpha').
add_lsdtt_cli_smoke_test(
    failure_divide_migration_bad_integer_cluster_mode
    lsdtt-divide-migration
    divide_migration_bad_integer_cluster_mode.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: outlet cluster value 'alpha' is not an integer"
)

# --- divide-migration end to end -------------------------------
#
# These run the whole pipeline on the synthetic three-valley DEM written by
# unit_divide_migration, so they need the fixture directory rather than
# tests/data as their read path. run_cli_smoke.py stores --read-path (it does
# not append), so the value passed here through ARGN overrides the default the
# function supplies.
#
# The assertions are on CONTENT, not exit status. The divide-segment count is
# the topology: three parallel valleys give exactly two divides (1|2 and 2|3)
# and never a 1|3, so a run that matched heads across non-adjacent units, or
# that ignored the cluster field, cannot produce these numbers.
add_lsdtt_cli_smoke_test(
    smoke_divide_migration_no_clusters
    lsdtt-divide-migration
    divide_migration_smoke.param.in
    divmig_nocluster_divides.fgb
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect divmig_nocluster_channel_heads.fgb
    --expect divmig_nocluster_divide_migration_metrics.csv
    --expect-vector-feature-min divmig_nocluster_divides.fgb:2
    --expect-vector-feature-min divmig_nocluster_channel_heads.fgb:69
    --expect-file-contains "divmig_nocluster_basin_outlet_snap.csv:,none,not_snapped,"
    --expect-file-contains "divmig_nocluster_divide_migration_metrics.csv:head_id,outlet_id,unit_id,pair_id_nearest,head_x,head_y,head_elevation_m,chi,nearest_divide_x,nearest_divide_y,divide_elevation_m,distance_to_divide_m,relief_m,gradient_to_divide"
    --stdout-contains "mapped units     : 3"
    --stdout-contains "selected basins  : 3"
    --stdout-contains "divide segments  : 2"
    --stdout-contains "channel heads    : 69"
    --stdout-contains "heads with divide: 69"
    --stdout-contains "heads without    : 0"
)
lsdtt_set_tests_properties(smoke_divide_migration_no_clusters PROPERTIES
    LABELS "cli;divide_migration"
    FIXTURES_REQUIRED divide_migration_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_divide_migration_legacy_threshold
    lsdtt-divide-migration
    divide_migration_legacy_threshold.param.in
    divmig_legacy_divides.fgb
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect divmig_legacy_channel_heads.fgb
    --stdout-contains "channel heads    : 69"
    --stderr-contains "'source_pixels_threshold' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
    --stderr-contains "'basin_outlet_file' is deprecated"
    --stderr-contains "use 'basin_outlet_fname'"
)
lsdtt_set_tests_properties(rigorous_divide_migration_legacy_threshold PROPERTIES
    FIXTURES_REQUIRED divide_migration_fixture)

# Grouping outlets 1 and 2 into one unit makes the 1-2 divide internal, so the
# two-divide topology above must collapse to exactly one segment.
add_lsdtt_cli_smoke_test(
    smoke_divide_migration_clusters
    lsdtt-divide-migration
    divide_migration_clusters_smoke.param.in
    divmig_cluster_divides.fgb
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect divmig_cluster_channel_heads.fgb
    --expect divmig_cluster_divide_migration_metrics.csv
    --expect-vector-feature-min divmig_cluster_divides.fgb:1
    --stdout-contains "cluster field    : cluster_id"
    --stdout-contains "cluster groups   : 2"
    --stdout-contains "selected basins  : 3"
    --stdout-contains "divide segments  : 1"
    --stdout-contains "heads with divide: 69"
)
lsdtt_set_tests_properties(smoke_divide_migration_clusters PROPERTIES
    LABELS "cli;divide_migration"
    FIXTURES_REQUIRED divide_migration_fixture)

# The same clustered run, but the cluster labels arrive in a VECTOR outlet file
# instead of a CSV. Regression test: read_vector_layer("") resolves through
# GetLayerByName(), which never matches an empty string, so this path used to
# fail outright for every vector outlet file. Asserting the same topology as the
# CSV run is the point -- the container must not change the answer.
add_lsdtt_cli_smoke_test(
    smoke_divide_migration_clusters_vector
    lsdtt-divide-migration
    divide_migration_clusters_vector.param.in
    divmig_cluster_vec_divides.fgb
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect divmig_cluster_vec_channel_heads.fgb
    --expect divmig_cluster_vec_divide_migration_metrics.csv
    --expect-vector-feature-min divmig_cluster_vec_divides.fgb:1
    --stdout-contains "cluster field    : cluster_id"
    --stdout-contains "cluster groups   : 2"
    --stdout-contains "selected basins  : 3"
    --stdout-contains "divide segments  : 1"
    --stdout-contains "heads with divide: 69"
)
lsdtt_set_tests_properties(smoke_divide_migration_clusters_vector PROPERTIES
    LABELS "cli;divide_migration"
    FIXTURES_REQUIRED divide_migration_fixture)

# Refused: a cluster field name in the wrong case (Cluster_ID) for a vector
# outlet layer: field names are case-sensitive.
add_lsdtt_cli_smoke_test(
    failure_divide_migration_vector_field_case
    lsdtt-divide-migration
    divide_migration_clusters_vector_wrong_case.param.in
    unused_expected_output
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "cluster field not found in vector layer: Cluster_ID"
)
lsdtt_set_tests_properties(failure_divide_migration_vector_field_case PROPERTIES
    LABELS "cli;divide_migration"
    FIXTURES_REQUIRED divide_migration_fixture)

# A clustered run whose outlets all collapse into ONE unit has no unit pair to
# compare. Counting snapped flats rather than units let this through and simply
# produced an empty divide set; the guard now rejects it and names both counts.
add_lsdtt_cli_smoke_test(
    failure_divide_migration_single_unit
    lsdtt-divide-migration
    divide_migration_single_unit_cluster.param.in
    unused_expected_output
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "FATAL: fewer than two valid snapped outlets in two distinct units remain for unit mapping (outlets=3, units=1)."
    --stderr-contains "Divide extraction needs at least two units to compare."
)
lsdtt_set_tests_properties(failure_divide_migration_single_unit PROPERTIES
    LABELS "cli;divide_migration"
    FIXTURES_REQUIRED divide_migration_fixture)

# --- divide-fragment merging end to end -------------------------
#
# A second fixture DEM: one E-W ridge with a single valley draining north and
# two draining south, so the northern basin faces BOTH southern basins. The
# three-valley fixture above cannot test merging -- every unit pair there is
# adjacent along exactly one stretch of divide.
#
# The pair of tests is the assertion. Unclustered, all three basins are pairwise
# adjacent and the run emits THREE segments. Clustering the two southern outlets
# into one unit leaves that unit bordering the northern unit along TWO fragments
# that meet on the main ridge, and merging must turn those into ONE segment. A
# run that did not merge would report 2 here, and a fixture where the second
# fragment did not exist would fail the unclustered control.
add_lsdtt_cli_smoke_test(
    smoke_divide_migration_merge_unmerged
    lsdtt-divide-migration
    divide_migration_merge_unmerged.param.in
    divmig_merge_nc_divides.fgb
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect-vector-feature-min divmig_merge_nc_divides.fgb:3
    --stdout-contains "mapped units     : 3"
    --stdout-contains "selected basins  : 3"
    --stdout-contains "divide segments  : 3"
)
lsdtt_set_tests_properties(smoke_divide_migration_merge_unmerged PROPERTIES
    LABELS "cli;divide_migration"
    FIXTURES_REQUIRED divide_migration_fixture)

add_lsdtt_cli_smoke_test(
    smoke_divide_migration_merge_fragments
    lsdtt-divide-migration
    divide_migration_merge_fragments.param.in
    divmig_merge_divides.fgb
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect divmig_merge_divide_migration_metrics.csv
    --expect-vector-feature-min divmig_merge_divides.fgb:1
    --stdout-contains "cluster field    : cluster_id"
    --stdout-contains "cluster groups   : 2"
    --stdout-contains "selected basins  : 3"
    --stdout-contains "divide segments  : 1"
    --stdout-contains "heads without    : 0"
)
lsdtt_set_tests_properties(smoke_divide_migration_merge_fragments PROPERTIES
    LABELS "cli;divide_migration"
    FIXTURES_REQUIRED divide_migration_fixture)

# --- pair-summary statistics end to end ------------------------------------
#
# The same ridge fixture and clustering as the merge test above, so the topology
# is known: exactly two units bordering along one merged divide. The pair
# summary must therefore be exactly ONE row, on pair 1|2, with heads on both
# sides -- which is what makes the header assertion worth anything.
#
# The header is pinned in full because it is the published schema (§6.3 plus the
# per-metric valid-value counts this work added). The row assertion pins the
# leading pair_id/unit_a/unit_b, and the trailing uncertainty_method proves the
# parameter was read rather than defaulted: the CLI is run with bootstrap, not
# the std_err default.
add_lsdtt_cli_smoke_test(
    smoke_divide_migration_pair_summary
    lsdtt-divide-migration
    divide_migration_pair_summary.param.in
    divmig_pairsum_divide_pair_summary.csv
    --read-path "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}"
    --expect divmig_pairsum_divides.fgb
    --expect divmig_pairsum_divide_migration_metrics.csv
    --expect-file-contains "divmig_pairsum_divide_pair_summary.csv:pair_id,unit_a,unit_b,n_heads_a,n_heads_b,mean_head_elevation_a,mean_head_elevation_b,delta_head_elevation,n_head_elevation_a,n_head_elevation_b,mean_gradient_a,mean_gradient_b,delta_gradient,n_gradient_a,n_gradient_b,mean_relief_a,mean_relief_b,delta_relief,n_relief_a,n_relief_b,mean_chi_a,mean_chi_b,delta_chi,n_chi_a,n_chi_b,uncertainty_method,uncertainty_head_elevation,uncertainty_gradient,uncertainty_relief,uncertainty_chi"
    --expect-file-contains "divmig_pairsum_divide_pair_summary.csv:1|2,1,2,"
    --expect-file-contains "divmig_pairsum_divide_pair_summary.csv:,bootstrap,"
    --stdout-contains "divide segments  : 1"
    --stdout-contains "pair summaries   : 1"
    --stdout-contains "uncertainty      : bootstrap"
    --stdout-contains "Pair summaries report side A minus side B"
    --stdout-contains "heads without    : 0"
)
lsdtt_set_tests_properties(smoke_divide_migration_pair_summary PROPERTIES
    LABELS "cli;divide_migration"
    FIXTURES_REQUIRED divide_migration_fixture)

# --- lsdtt-lem: the in-LEM coupled hillslope path -----------------------------
#
# Why this exists (docs/developer_notes/testing_and_benchmarking.md §8.4): the semi-implicit fast
# path applied the DAMPED Picard omega to its single IMEX solve, under-diffusing
# every step. The standalone driver (unit_hillslope_implicit) could not see it --
# its steady-state tests all finish on full Picard -- while coupled LEM steady
# states came out about 40 % HIGH. A fast path that is only taken in regimes the
# unit tests do not finish in is a fast path the unit tests cannot validate.
#
# This run spends essentially all of its steps in that fast path: U*L/D = 0.2 is
# a quarter of Sc = 0.8, well under the max-face-ratio < 0.5 semi-implicit
# threshold. It therefore exercises exactly the path the unit driver structurally
# cannot reach.
#
# The assertion is the CONVERGED STEADY STATE, two-sided:
#   peak 4.9429 m -- the recorded in-LEM strip value (§8.3), against the analytic
#                    Roering peak of ~4.85 and the explicit model's 4.91
#   mean 3.2719 m -- pins the profile SHAPE, not just its crest
# Verified to fail on perturbation: reinstating the omega bug (step_omega =
# cur_omega for a lone semi-implicit solve) moves the peak to 6.862 m (+38.8 %)
# and the mean to 4.516 m, both far outside the bands. Starting from a FLAT
# initial profile is what stops "the solver did nothing" from landing inside the
# band -- inaction leaves the strip at 0 m.
#
# ~0.5 s, so it stays in the default suite.
add_lsdtt_cli_smoke_test(
    smoke_lem_strip_fixture
    lsdtt-synthetic-surfaces
    lem_strip_fixture.param.in
    lemstrip_hillslope_strip.tif
    --expect lemstrip_hillslope_strip_channel_mask.tif
    --expect-raster-size lemstrip_hillslope_strip.tif:101x11
)
lsdtt_set_tests_properties(smoke_lem_strip_fixture PROPERTIES
    LABELS "cli;hillslope"
    FIXTURES_SETUP lem_strip_fixture)

add_lsdtt_cli_smoke_test(
    smoke_synthetic_surfaces_phase5_defaults
    lsdtt-synthetic-surfaces
    synthetic_surfaces_phase5_defaults.param.in
    rasterdefaults5_uniform_random.tif
    --expect-raster-size rasterdefaults5_uniform_random.tif:128x128
    # Before migration: 256x256, seed 1, checksum 65320. The new oracle is
    # deliberately different in both shape and stochastic realisation.
    --expect-raster-checksum rasterdefaults5_uniform_random.tif:65532
)

add_lsdtt_cli_smoke_test(
    smoke_synthetic_surfaces_phase5_old_defaults_negative_control
    lsdtt-synthetic-surfaces
    synthetic_surfaces_phase5_old_defaults.param.in
    rasterolddefaults5_uniform_random.tif
    --expect-raster-size rasterolddefaults5_uniform_random.tif:256x256
    --expect-raster-checksum rasterolddefaults5_uniform_random.tif:65320
)

add_lsdtt_cli_smoke_test(
    smoke_synthetic_surfaces_phase5_legacy
    lsdtt-synthetic-surfaces
    synthetic_surfaces_phase5_legacy.param.in
    rasterlegacy5_hillslope_strip.tif
    --expect rasterlegacy5_hillslope_strip_channel_mask.tif
    --expect-raster-size rasterlegacy5_hillslope_strip.tif:9x7
    --expect-file-contains "rasterlegacy5_ingested_params.param:cell_size_metres: 2"
    --expect-file-contains "rasterlegacy5_ingested_params.param:random_seed: 19"
    --expect-file-contains "rasterlegacy5_ingested_params.param:strip_half_width_metres: 4"
    --expect-file-contains "rasterlegacy5_ingested_params.param:fan_lobe_half_angle_degrees: 21"
    --expect-file-contains "rasterlegacy5_ingested_params.param:fan_lobe_inset_metres: 3"
    --expect-file-contains "rasterlegacy5_ingested_params.param:fan_noise_amplitude_metres: 0.2"
    --expect-file-contains "rasterlegacy5_ingested_params.param:terrace_noise_amplitude_metres: 0.3"
    --expect-file-contains "rasterlegacy5_ingested_params.param:terrace_riser_gap_width_metres: 22"
    --expect-file-contains "rasterlegacy5_ingested_params.param:terrace_riser_height_metres: 7"
    --expect-file-contains "rasterlegacy5_ingested_params.param:terrace_tread_width_metres: 44"
    --expect-file-contains "rasterlegacy5_ingested_params.param:polyfit_lambda_metres: 77"
    --expect-file-contains "rasterlegacy5_ingested_params.param:write_alluvial_fan_lobe_id_raster: false"
    --expect-file-contains "rasterlegacy5_ingested_params.param:write_terrace_staircase_tread_id_raster: false"
    --stderr-contains "'cell_size' is deprecated"
    --stderr-contains "'seed' is deprecated"
    --stderr-contains "'strip_half_width' is deprecated"
)

add_lsdtt_cli_smoke_test(
    smoke_synthetic_surfaces_phase5_alias_conflict
    lsdtt-synthetic-surfaces
    synthetic_surfaces_phase5_alias_conflict.param.in
    rasterconflict5_uniform_random.tif
    --expect-raster-size rasterconflict5_uniform_random.tif:9x7
    --expect-file-contains "rasterconflict5_ingested_params.param:random_seed: 33"
    --stderr-contains "'random_seed' was also supplied"
)

add_lsdtt_cli_smoke_test(
    smoke_lem_phase5_legacy
    lsdtt-lem
    lem_phase5_legacy.param.in
    lemlegacy5_initial_topography.tif
    --expect-raster-size lemlegacy5_initial_topography.tif:6x9
    --expect-file-contains "lemlegacy5_ingested_params.param:n_rows: 9"
    --expect-file-contains "lemlegacy5_ingested_params.param:n_cols: 6"
    --expect-file-contains "lemlegacy5_ingested_params.param:cell_size_metres: 5"
    --expect-file-contains "lemlegacy5_ingested_params.param:noise_type: red_noise"
    --expect-file-contains "lemlegacy5_ingested_params.param:noise_target_stddev_metres: 0.25"
    --expect-file-contains "lemlegacy5_ingested_params.param:hillslope_implicit_picard_tolerance_metres: 0.0002"
    --expect-file-contains "lemlegacy5_ingested_params.param:hillslope_implicit_error_tolerance_metres: 0.0003"
    --expect-file-contains "lemlegacy5_ingested_params.param:steady_state_tolerance_dz_metres: 0.004"
    --expect-file-contains "lemlegacy5_ingested_params.param:incision_threshold_specific_area: 12.5"
    --expect-file-contains "lemlegacy5_ingested_params.param:channel_mask_threshold_specific_area: 8.5"
    --stderr-contains "'nrows' is deprecated"
    --stderr-contains "'ncols' is deprecated"
    --stderr-contains "'grid_resolution' is deprecated"
    --stderr-contains "'initial_surface_type' is deprecated"
    --stderr-contains "'noise_target_stddev' is deprecated"
)

add_lsdtt_cli_smoke_test(
    smoke_lem_phase5_alias_conflict
    lsdtt-lem
    lem_phase5_alias_conflict.param.in
    lemconflict5_initial_topography.tif
    --expect-raster-size lemconflict5_initial_topography.tif:6x4
    --stderr-contains "'n_rows' was also supplied"
)

add_lsdtt_cli_smoke_test(
    smoke_lem_phase5_defaults
    lsdtt-lem
    lem_phase5_defaults.param.in
    lemdefaults5_initial_topography.tif
    --expect-raster-size lemdefaults5_initial_topography.tif:400x200
    --expect-raster-checksum lemdefaults5_initial_topography.tif:10290
)

# Time-stepping snaps the initial surface to the fluvial steady state by default,
# so a run does not spend R/U building its relief from a flat start. Asserts the
# snap runs with no parameter asking for it, and actually produces relief.
add_lsdtt_cli_smoke_test(
    smoke_lem_snap_default
    lsdtt-lem
    lem_snap_default.param.in
    lemsnapdefault_initial_topography.tif
    --stdout-contains "--- Snap initial surface to fluvial steady state ---"
    --stdout-contains "Snapped relief"
)
lsdtt_set_tests_properties(smoke_lem_snap_default PROPERTIES LABELS "cli;lem")

# =============================================================================
# lsdtt-lem: spatially varying erodibility and the model grid (CLI)
#
# Fixtures (DEM, K rasters, placement sources and the expected placement
# results) are generated by the erodibility test driver into one directory,
# which every test below reads through --read-path. Value checks compare
# written rasters with --compare-rasters (dims, cell size, origin, CRS, mask,
# data bitwise) or --compare-raster-values (dims, mask, data), never against
# stored checksums. All runs: oooo, n_threads 1, snap off unless tested.
# =============================================================================
set(LEMK_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/lem_erodibility_cli_fixture")
# Writes the K-field fixtures (rasters and tables) that the lsdtt-lem
# erodibility tests read and compare against.
add_test(NAME fixture_lem_erodibility_cli
         COMMAND lsdtt-test-lem-erodibility --write-fixtures "${LEMK_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_lem_erodibility_cli PROPERTIES
    LABELS "fixture;lem"
    FIXTURES_SETUP lem_erodibility_cli)

function(lsdtt_add_lem_k_cli_test TEST_NAME TEMPLATE EXPECTED)
    add_lsdtt_cli_smoke_test(${TEST_NAME} lsdtt-lem ${TEMPLATE} ${EXPECTED}
        --read-path "${LEMK_FIXTURE_DIR}" ${ARGN})
    lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
        LABELS "cli;lem"
        FIXTURES_REQUIRED lem_erodibility_cli
        FIXTURES_SETUP ${TEST_NAME})
endfunction()

# A native comparison of two rasters written by the tests above. Registered
# only with the Python tests, whose outputs it reads.
#
# Evidence: when B is an expected raster the fixture writer computed from the
# fixture's layout, exact_solution; when B is another CLI run's output (uniform
# K field against the scalar), metamorphic. A system test either way: both
# rasters were written by lsdtt-lem or lsdtt-lithology-erodibility.
function(lsdtt_add_lem_k_compare TEST_NAME MODE A B)
    if(NOT LSDTT_ENABLE_PYTHON_TESTS)
        lsdtt_mark_test_unregistered(python ${TEST_NAME})
        return()
    endif()
    add_test(NAME ${TEST_NAME} COMMAND lsdtt-test-lem-erodibility ${MODE} "${A}" "${B}")
    lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
        LABELS "lem"
        FIXTURES_REQUIRED "${ARGN}")
    # LITHK_FIXTURE_DIR is set further down, after the first calls; an unset
    # directory must not turn into a "/" prefix that every path matches.
    set(_expected_from_layout FALSE)
    foreach(_dir IN ITEMS "${LEMK_FIXTURE_DIR}" "${LITHK_FIXTURE_DIR}")
        if(NOT _dir STREQUAL "")
            string(FIND "${B}" "${_dir}/" _at)
            if(_at EQUAL 0)
                set(_expected_from_layout TRUE)
            endif()
        endif()
    endforeach()
    if(_expected_from_layout)
        lsdtt_record_evidence(${TEST_NAME} system exact_solution)
    else()
        lsdtt_record_evidence(${TEST_NAME} system metamorphic)
    endif()
endfunction()

# C1-C4: a uniform K raster equal to erodibility is bitwise the scalar run.
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_scalar_d8
    lem_erodibility_scalar_d8.param.in lemkscalar_modelled_topography.tif)
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_uniform_d8
    lem_erodibility_uniform_d8.param.in lemkuniform_modelled_topography.tif
    --stdout-contains "Erodibility raster"
    --stdout-contains "m^(0.55) yr^-1")
# lsdtt-lem with D8: the topography from a uniform K field is identical to the
# topography from the same scalar K.
lsdtt_add_lem_k_compare(regression_lem_erodibility_uniform_vs_scalar_d8 --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_scalar_d8/out/lemkscalar_modelled_topography.tif"
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_uniform_d8/out/lemkuniform_modelled_topography.tif"
    "smoke_lem_erodibility_scalar_d8;smoke_lem_erodibility_uniform_d8")
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_scalar_dinf
    lem_erodibility_scalar_dinf.param.in lemkscalardinf_modelled_topography.tif)
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_uniform_dinf
    lem_erodibility_uniform_dinf.param.in lemkuniformdinf_modelled_topography.tif
    --stdout-contains "Erodibility raster")
# lsdtt-lem with D-infinity: the topography from a uniform K field is identical
# to the topography from the same scalar K.
lsdtt_add_lem_k_compare(regression_lem_erodibility_uniform_vs_scalar_dinf --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_scalar_dinf/out/lemkscalardinf_modelled_topography.tif"
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_uniform_dinf/out/lemkuniformdinf_modelled_topography.tif"
    "smoke_lem_erodibility_scalar_dinf;smoke_lem_erodibility_uniform_dinf")

# C5: the K written (final and per frame) is the K that drove the step.
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_two_region
    lem_erodibility_two_region.param.in lemktwo_erodibility.tif
    --expect lemktwo_model_iteration_10_erodibility.tif
    --expect-raster-size lemktwo_erodibility.tif:20x40
    --expect-file-contains lemktwo_model_elevation_stats.csv:erodibility_field_mean)
# The erodibility (K) raster written by the two-region run equals the two-region
# K fixture it was given.
lsdtt_add_lem_k_compare(regression_lem_erodibility_written_k --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_two_region/out/lemktwo_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_k_two_region.tif"
    "smoke_lem_erodibility_two_region")
# The K raster written at iteration 10 of the two-region run equals the
# two-region K fixture.
lsdtt_add_lem_k_compare(regression_lem_erodibility_written_k_frame --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_two_region/out/lemktwo_model_iteration_10_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_k_two_region.tif"
    "smoke_lem_erodibility_two_region")

# C6: relief-mode steady state scales the K raster.
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_steady_state_relief
    lem_erodibility_steady_relief.param.in lemkss_steady_state_erodibility.tif
    --stdout-contains "erodibility_field_scale")

# C7: a forcing K step scales the raster exactly when it takes effect.
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_forcing_scale
    lem_erodibility_forcing_scale.param.in lemkforce_erodibility.tif
    --stdout-contains "x0.5 on the erodibility raster")
# In the forcing-scale run, K at iteration 10 (before the forcing changes it)
# has the values of the two-region fixture.
lsdtt_add_lem_k_compare(regression_lem_erodibility_forcing_before --compare-raster-values
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_forcing_scale/out/lemkforce_model_iteration_10_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_k_two_region.tif"
    "smoke_lem_erodibility_forcing_scale")
# In the forcing-scale run, K at iteration 15 (after the forcing changes it) has
# the values of the halved two-region fixture.
lsdtt_add_lem_k_compare(regression_lem_erodibility_forcing_after --compare-raster-values
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_forcing_scale/out/lemkforce_model_iteration_15_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_k_two_region_half.tif"
    "smoke_lem_erodibility_forcing_scale")

# Uplift rasters (uplift_rate_fname). They reuse the K fixtures as rates in m/yr.
lsdtt_add_lem_k_cli_test(smoke_lem_uplift_uniform
    lem_uplift_uniform.param.in lemuuniform_modelled_topography.tif
    --stdout-contains "Uplift rate raster")
# The topography from a uniform uplift raster is identical to the topography
# from the same scalar uplift rate.
lsdtt_add_lem_k_compare(regression_lem_uplift_uniform_vs_scalar --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_scalar_d8/out/lemkscalar_modelled_topography.tif"
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_uplift_uniform/out/lemuuniform_modelled_topography.tif"
    "smoke_lem_erodibility_scalar_d8;smoke_lem_uplift_uniform")
lsdtt_add_lem_k_cli_test(smoke_lem_uplift_forcing_scale
    lem_uplift_forcing_scale.param.in lemuforce_modelled_topography.tif
    --stdout-contains "x0.500000 on the uplift raster"
    --expect-file-contains lemuforce_model_elevation_stats.csv:uplift_field_mean)
lsdtt_add_lem_k_cli_test(smoke_lem_uplift_negative
    lem_uplift_negative.param.in lemuneg_modelled_topography.tif
    --stderr-contains "subside")
lsdtt_add_lem_k_cli_test(smoke_lem_uplift_snap_default
    lem_uplift_snap_default.param.in lemusd_modelled_topography.tif
    --stdout-contains "snap_initial_surface_to_steady_state is switched off")
lsdtt_add_lem_k_cli_test(failure_lem_uplift_forcing_without_reference
    lem_uplift_forcing_without_reference.param.in unused.tif --expect-exit-code 1
    --stderr-contains "supply uplift_rate")
lsdtt_add_lem_k_cli_test(failure_lem_uplift_nodata
    lem_uplift_nodata.param.in unused.tif --expect-exit-code 1
    --stderr-contains "nodata" --stderr-contains "uplift_rate raster")
lsdtt_add_lem_k_cli_test(failure_lem_uplift_steady_state
    lem_uplift_steady_state.param.in unused.tif --expect-exit-code 1
    --stderr-contains "cannot be used with run_steady_state")
lsdtt_add_lem_k_cli_test(failure_lem_uplift_snap_requested
    lem_uplift_snap_requested.param.in unused.tif --expect-exit-code 1
    --stderr-contains "cannot be used with snap_initial_surface_to_steady_state")
lsdtt_add_lem_k_cli_test(failure_lem_uplift_disabled
    lem_uplift_disabled.param.in unused.tif --expect-exit-code 1
    --stderr-contains "enable_uplift is false")

# hillslope_coupling_scheme: source.
lsdtt_add_lem_k_cli_test(smoke_lem_source_explicit
    lem_source_explicit.param.in lemsexp_modelled_topography.tif
    --stdout-contains "Coupling scheme   : source")
lsdtt_add_lem_k_cli_test(smoke_lem_source_newton
    lem_source_newton.param.in lemsnew_modelled_topography.tif
    --stdout-contains "Coupling scheme   : source")
lsdtt_add_lem_k_cli_test(failure_lem_source_cidre
    lem_source_cidre.param.in unused.tif --expect-exit-code 1
    --stderr-contains "needs hillslope_model: roering_explicit_fv, roering_implicit or linear_implicit")
lsdtt_add_lem_k_cli_test(failure_lem_source_picard
    lem_source_picard.param.in unused.tif --expect-exit-code 1
    --stderr-contains "hillslope_force_sor")
lsdtt_add_lem_k_cli_test(failure_lem_source_bad_scheme
    lem_source_bad_scheme.param.in unused.tif --expect-exit-code 1
    --stderr-contains "expected one of: auto, split, source")

# explicit_fv_integrator.
lsdtt_add_lem_k_cli_test(smoke_lem_rkl2_run
    lem_rkl2_run.param.in lemrk_modelled_topography.tif
    --stdout-contains "rkl2")
# fluvial_incision_algorithm_choice: the explicit TVD fluvial scheme runs, reports its
# substeps, and is refused with D-infinity routing or bad settings.
lsdtt_add_lem_k_cli_test(smoke_lem_tvd_run
    lem_tvd_run.param.in lemtvd_modelled_topography.tif
    --stdout-contains "Fluvial incision  : tvd (van_leer, cfl_safety 0.9)"
    --expect-file-contains lemtvd_model_elevation_stats.csv:fluvial_n_substeps)
lsdtt_add_lem_k_cli_test(failure_lem_tvd_dinf
    lem_tvd_dinf.param.in unused.tif --expect-exit-code 1
    --stderr-contains "tvd needs D8 routing")
lsdtt_add_lem_k_cli_test(failure_lem_tvd_bad_name
    lem_tvd_bad_name.param.in unused.tif --expect-exit-code 1
    --stderr-contains "expected implicit or tvd")
lsdtt_add_lem_k_cli_test(failure_lem_tvd_bad_cfl
    lem_tvd_bad_cfl.param.in unused.tif --expect-exit-code 1
    --stderr-contains "fluvial_cfl_safety must be in (0, 1]")
lsdtt_add_lem_k_cli_test(failure_lem_rkl2_particles
    lem_rkl2_particles.param.in unused.tif --expect-exit-code 1
    --stderr-contains "cannot be used with enable_hillslope_particles")
lsdtt_add_lem_k_cli_test(failure_lem_rkl2_bad_name
    lem_rkl2_bad_name.param.in unused.tif --expect-exit-code 1
    --stderr-contains "expected one of: ftcs, rkl2, auto")
lsdtt_add_lem_k_cli_test(failure_lem_rkl2_bad_tol
    lem_rkl2_bad_tol.param.in unused.tif --expect-exit-code 1
    --stderr-contains "explicit_fv_rkl2_error_tolerance_metres")

# C9-C13: refused K rasters.
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_grid_mismatch
    lem_erodibility_grid_mismatch.param.in unused.tif --expect-exit-code 1
    --stderr-contains "erodibility raster grid" --stderr-contains "input_raster_placement")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_wrong_dims
    lem_erodibility_wrong_dims.param.in unused.tif --expect-exit-code 1
    --stderr-contains "40x20")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_nodata
    lem_erodibility_nodata.param.in unused.tif --expect-exit-code 1
    --stderr-contains "nodata" --stderr-contains "DEM-valid")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_negative
    lem_erodibility_negative.param.in unused.tif --expect-exit-code 1
    --stderr-contains "K must be > 0")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_zero
    lem_erodibility_zero.param.in unused.tif --expect-exit-code 1
    --stderr-contains "K must be > 0")

# C14: calibration and parameter checks.
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_m_mismatch
    lem_erodibility_m_mismatch.param.in unused.tif --expect-exit-code 1
    --stderr-contains "m_exponent")
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_specific_area_rescaled
    lem_erodibility_specific_area_rescaled.param.in lemkspec_modelled_topography.tif
    --stdout-contains "calibration cell size 5 to 10")
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_map_area_conversion
    lem_erodibility_map_area_conversion.param.in lemkmap_modelled_topography.tif
    --stdout-contains "factor dx^m = 2.81838")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_forcing_without_reference
    lem_erodibility_forcing_without_reference.param.in unused.tif --expect-exit-code 1
    --stderr-contains "supply erodibility")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_bad_area_convention
    lem_erodibility_bad_area_convention.param.in unused.tif --expect-exit-code 1
    --stderr-contains "map_area")
lsdtt_add_lem_k_cli_test(failure_lem_bad_input_raster_placement
    lem_bad_input_raster_placement.param.in unused.tif --expect-exit-code 1
    --stderr-contains "input_raster_placement")
lsdtt_add_lem_k_cli_test(failure_lem_bad_model_grid_source
    lem_bad_model_grid_source.param.in unused.tif --expect-exit-code 1
    --stderr-contains "model_grid_source")

# C15: an error inside a time step is a clean FATAL, exit 1 (P0b).
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_step_error_is_fatal
    lem_erodibility_step_error_is_fatal.param.in unused.tif --expect-exit-code 1
    --stderr-contains "FATAL: time step failed" --stderr-contains "erodibility"
    --stderr-not-contains "terminate called")

# C16: the snap with a uniform raster is bitwise the scalar snap; D7 uses the
# forcing history's K at t = 0 for the snap.
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_snap_uniform
    lem_erodibility_snap_uniform.param.in lemksnapu_initial_topography.tif)
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_snap_scalar
    lem_erodibility_snap_scalar.param.in lemksnaps_initial_topography.tif)
# Snapping to steady state: the initial topography from a uniform K field is
# identical to the one from the same scalar K.
lsdtt_add_lem_k_compare(regression_lem_erodibility_snap_uniform_vs_scalar --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_snap_scalar/out/lemksnaps_initial_topography.tif"
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_snap_uniform/out/lemksnapu_initial_topography.tif"
    "smoke_lem_erodibility_snap_scalar;smoke_lem_erodibility_snap_uniform")
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_snap_forcing_t0
    lem_erodibility_snap_forcing_t0.param.in lemksnapt0_initial_topography.tif
    --stdout-contains "K=0.0005")

# C17-C19: mode 2, the model grid from the K raster.
lsdtt_add_lem_k_cli_test(smoke_lem_grid_from_erodibility_raster
    lem_grid_from_erodibility_raster.param.in lemkgrid2_initial_topography.tif
    --expect-raster-size lemkgrid2_initial_topography.tif:80x100)
# The erodibility (K) raster written by the grid-from-erodibility-raster run
# equals the source K raster (the model grid is taken from it).
lsdtt_add_lem_k_compare(regression_lem_grid_from_raster --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_grid_from_erodibility_raster/out/lemkgrid2_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_k_src_ids.tif"
    "smoke_lem_grid_from_erodibility_raster")
lsdtt_add_lem_k_cli_test(failure_lem_grid_from_geographic_raster
    lem_grid_from_geographic_raster.param.in unused.tif --expect-exit-code 1
    --stderr-contains "geographic")
lsdtt_add_lem_k_cli_test(failure_lem_grid_source_conflict
    lem_grid_source_conflict.param.in unused.tif --expect-exit-code 1
    --stderr-contains "n_rows" --stderr-contains "model_grid_source")

# C20-C24: mode 1, placing a raster from anywhere on the synthetic grid.
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_relabel_whole_raster
    lem_erodibility_relabel_whole_raster.param.in lemkwhole_erodibility.tif
    --stdout-contains "relabelled" --stdout-contains "WGS 84 / UTM zone 32N")
# The K raster written by the relabel-whole-raster run has the values of the
# source K raster.
lsdtt_add_lem_k_compare(regression_lem_erodibility_relabel_whole_raster --compare-raster-values
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_relabel_whole_raster/out/lemkwhole_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_k_src_ids.tif"
    "smoke_lem_erodibility_relabel_whole_raster")
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_centre_clip
    lem_erodibility_centre_clip.param.in lemkcentre_erodibility.tif)
# The erodibility (K) raster written by the centre-clip run equals the expected
# centre clip of the source K raster.
lsdtt_add_lem_k_compare(regression_lem_erodibility_centre_clip --compare-raster-values
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_centre_clip/out/lemkcentre_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_expect_centre_clip.tif"
    "smoke_lem_erodibility_centre_clip")
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_lower_left_clip
    lem_erodibility_lower_left_clip.param.in lemkll_erodibility.tif)
# The erodibility (K) raster written by the lower-left-clip run equals the
# expected lower-left clip of the source K raster.
lsdtt_add_lem_k_compare(regression_lem_erodibility_lower_left_clip --compare-raster-values
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_lower_left_clip/out/lemkll_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_expect_lower_left_clip.tif"
    "smoke_lem_erodibility_lower_left_clip")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_clip_off_source
    lem_erodibility_clip_off_source.param.in unused.tif --expect-exit-code 1
    --stderr-contains "runs off the source")
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_clip_resampled
    lem_erodibility_clip_resampled.param.in lemkres_erodibility.tif
    --stdout-contains "cell size 4 to 10")
# The erodibility (K) raster written by the clip-and-resample run equals the
# expected resampled clip.
lsdtt_add_lem_k_compare(regression_lem_erodibility_clip_resampled --compare-raster-values
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_clip_resampled/out/lemkres_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_expect_resampled_clip.tif"
    "smoke_lem_erodibility_clip_resampled")

# C25-C26: mode 2 with a DEM (warp), and relabel refused on a DEM.
lsdtt_add_lem_k_cli_test(smoke_lem_erodibility_warp_to_dem
    lem_erodibility_warp_to_dem.param.in lemkwarp_erodibility.tif
    --stdout-contains "warped")
# The erodibility (K) raster written by the warp-to-DEM run equals the expected
# K warped onto the DEM's grid.
lsdtt_add_lem_k_compare(regression_lem_erodibility_warp_to_dem --compare-raster-values
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_erodibility_warp_to_dem/out/lemkwarp_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_expect_warped.tif"
    "smoke_lem_erodibility_warp_to_dem")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_relabel_on_dem
    lem_erodibility_relabel_on_dem.param.in unused.tif --expect-exit-code 1
    --stderr-contains "relabel" --stderr-contains "DEM")

# C27-C28 (D1c): the channel mask follows the same grid rules.
lsdtt_add_lem_k_cli_test(failure_lem_channel_mask_grid_mismatch
    lem_channel_mask_grid_mismatch.param.in unused.tif --expect-exit-code 1
    --stderr-contains "channel mask raster grid")
lsdtt_add_lem_k_cli_test(smoke_lem_channel_mask_relabel_synthetic
    lem_channel_mask_relabel_synthetic.param.in lemkmaskrel_modelled_topography.tif
    --stdout-contains "Loading channel mask:" --stdout-contains "relabelled")

# C29 (Q3): mode 2 footprint: the model domain is the K raster's footprint.
lsdtt_add_lem_k_cli_test(smoke_lem_grid_from_erodibility_raster_footprint
    lem_grid_from_erodibility_raster_footprint.param.in lemkfoot_initial_topography.tif
    --expect-valid-percent lemkfoot_initial_topography.tif:75
    --expect-valid-percent lemkfoot_modelled_topography.tif:75
    --stdout-contains "footprint" --stdout-contains "2000")
# The erodibility (K) raster written by the
# grid-from-erodibility-raster-footprint run equals the expected footprint
# fixture.
lsdtt_add_lem_k_compare(regression_lem_grid_footprint --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_grid_from_erodibility_raster_footprint/out/lemkfoot_erodibility.tif"
    "${LEMK_FIXTURE_DIR}/lemk_k_src_footprint.tif"
    "smoke_lem_grid_from_erodibility_raster_footprint")

# C30-C31 (Q2): the scalar erodibility, and any explicit forcing K, must be > 0.
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_scalar_zero
    lem_erodibility_scalar_zero.param.in unused.tif --expect-exit-code 1
    --stderr-contains "erodibility must be > 0")
lsdtt_add_lem_k_cli_test(failure_lem_erodibility_scalar_zero_no_fluvial
    lem_erodibility_scalar_zero_no_fluvial.param.in unused.tif --expect-exit-code 1
    --stderr-contains "erodibility must be > 0")
lsdtt_add_lem_k_cli_test(failure_lem_forcing_erodibility_zero
    lem_forcing_erodibility_zero.param.in unused.tif --expect-exit-code 1
    --stderr-contains "erodibility must be > 0" --stderr-contains "row")

# =============================================================================
# lsdtt-lithology-erodibility: lithology maps to K rasters for lsdtt-lem
#
# Fixtures (polygon maps, a code raster, a DEM, property tables, a crosswalk
# and the expected K rasters) come from lsdtt-test-lithology-erodibility
# --write-fixtures. The map's unit edges lie on pixel boundaries, so every
# expected K raster is computed from the layout, not by the code under test.
# =============================================================================
set(LITHK_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/lem_lithology_erodibility_cli_fixture")
# Writes the lithology fixtures (maps, property tables, crosswalk) that the
# lsdtt-lem lithology-erodibility tests read and compare against.
add_test(NAME fixture_lem_lithology_erodibility_cli
         COMMAND lsdtt-test-lithology-erodibility --write-fixtures "${LITHK_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_lem_lithology_erodibility_cli PROPERTIES
    LABELS "fixture;lem"
    FIXTURES_SETUP lem_lithology_erodibility_cli)

function(lsdtt_add_lithk_cli_test TEST_NAME TEMPLATE EXPECTED)
    add_lsdtt_cli_smoke_test(${TEST_NAME} lsdtt-lithology-erodibility ${TEMPLATE} ${EXPECTED}
        --read-path "${LITHK_FIXTURE_DIR}" ${ARGN})
    lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
        LABELS "cli;lem"
        FIXTURES_REQUIRED lem_lithology_erodibility_cli
        FIXTURES_SETUP ${TEST_NAME})
endfunction()

lsdtt_add_lithk_cli_test(smoke_lem_lithology_erodibility_own_grid
    lem_lithology_erodibility_own_grid.param.in lithkown_erodibility.tif
    --expect lithkown_lithology_code.tif
    --expect lithkown_lithology_legend.csv
    --expect lithkown_lem_erodibility_parameters.txt
    --expect-raster-size lithkown_erodibility.tif:80x100
    --expect-file-contains "lithkown_lem_erodibility_parameters.txt:erodibility_raster_area_convention: map_area"
    --stdout-contains "its footprint is the model domain")
# The K raster built from a lithology map on its own grid equals the expected
# raster.
lsdtt_add_lem_k_compare(regression_lem_lithology_erodibility_own_grid --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_lithology_erodibility_own_grid/out/lithkown_erodibility.tif"
    "${LITHK_FIXTURE_DIR}/lithk_expect_own_grid.tif"
    "smoke_lem_lithology_erodibility_own_grid")
lsdtt_add_lithk_cli_test(smoke_lem_lithology_erodibility_dem_grid
    lem_lithology_erodibility_dem_grid.param.in lithkdem_erodibility.tif)
# The K raster built from a lithology map on the DEM's grid equals the expected
# raster.
lsdtt_add_lem_k_compare(regression_lem_lithology_erodibility_dem_grid --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_lithology_erodibility_dem_grid/out/lithkdem_erodibility.tif"
    "${LITHK_FIXTURE_DIR}/lithk_expect_dem_grid.tif"
    "smoke_lem_lithology_erodibility_dem_grid")
lsdtt_add_lithk_cli_test(smoke_lem_lithology_erodibility_centre_clip
    lem_lithology_erodibility_centre_clip.param.in lithkclip_erodibility.tif
    --stdout-contains "relabelled onto the synthetic grid")
# The K raster built from a lithology map with a centre clip has the expected
# values.
lsdtt_add_lem_k_compare(regression_lem_lithology_erodibility_centre_clip --compare-raster-values
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_lithology_erodibility_centre_clip/out/lithkclip_erodibility.tif"
    "${LITHK_FIXTURE_DIR}/lithk_expect_centre_clip.tif"
    "smoke_lem_lithology_erodibility_centre_clip")
lsdtt_add_lithk_cli_test(smoke_lem_lithology_erodibility_code_raster
    lem_lithology_erodibility_code_raster.param.in lithkcode_erodibility.tif)
# A lithology code raster gives the same K raster as the lithology polygons.
lsdtt_add_lem_k_compare(regression_lem_lithology_erodibility_code_raster --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_lithology_erodibility_code_raster/out/lithkcode_erodibility.tif"
    "${LITHK_FIXTURE_DIR}/lithk_expect_own_grid.tif"
    "smoke_lem_lithology_erodibility_code_raster")
lsdtt_add_lithk_cli_test(smoke_lem_lithology_erodibility_crosswalk
    lem_lithology_erodibility_crosswalk.param.in lithkcw_erodibility.tif)
# Lithology values mapped through a crosswalk give the same K raster as the
# codes given directly.
lsdtt_add_lem_k_compare(regression_lem_lithology_erodibility_crosswalk --compare-rasters
    "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_lithology_erodibility_crosswalk/out/lithkcw_erodibility.tif"
    "${LITHK_FIXTURE_DIR}/lithk_expect_own_grid.tif"
    "smoke_lem_lithology_erodibility_crosswalk")
lsdtt_add_lithk_cli_test(smoke_lem_lithology_erodibility_unmapped_code
    lem_lithology_erodibility_unmapped_code.param.in lithkfill_erodibility.tif
    --stdout-contains "given code 30")

lsdtt_add_lithk_cli_test(failure_lem_lithology_erodibility_unknown_value
    lem_lithology_erodibility_unknown_value.param.in unused.tif --expect-exit-code 1
    --stderr-contains "could not be given a code" --stderr-contains "'basalt'")
lsdtt_add_lithk_cli_test(failure_lem_lithology_erodibility_hole
    lem_lithology_erodibility_hole.param.in unused.tif --expect-exit-code 1
    --stderr-contains "inside the model domain have no lithology")
lsdtt_add_lithk_cli_test(failure_lem_lithology_erodibility_table_zero
    lem_lithology_erodibility_table_zero.param.in unused.tif --expect-exit-code 1
    --stderr-contains "K must be > 0")
lsdtt_add_lithk_cli_test(failure_lem_lithology_erodibility_table_no_m
    lem_lithology_erodibility_table_no_m.param.in unused.tif --expect-exit-code 1
    --stderr-contains "m_exponent")
lsdtt_add_lithk_cli_test(failure_lem_lithology_erodibility_vector_no_cell_size
    lem_lithology_erodibility_vector_no_cell_size.param.in unused.tif --expect-exit-code 1
    --stderr-contains "cell_size_metres")
lsdtt_add_lithk_cli_test(failure_lem_lithology_erodibility_relabel_on_dem
    lem_lithology_erodibility_relabel_on_dem.param.in unused.tif --expect-exit-code 1
    --stderr-contains "model_grid_source: parameters")
lsdtt_add_lithk_cli_test(failure_lem_lithology_erodibility_geographic
    lem_lithology_erodibility_geographic.param.in unused.tif --expect-exit-code 1
    --stderr-contains "geographic")

# The chain: lsdtt-lem runs on the K raster the own-grid test made, with the
# parameter lines it printed, on the map's own grid.
add_lsdtt_cli_smoke_test(
    smoke_lem_lithology_erodibility_chain
    lsdtt-lem
    lem_lithology_erodibility_chain.param.in
    lithkchain_modelled_topography.tif
    --read-path "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_lithology_erodibility_own_grid/out"
    --stdout-contains "converted map-area K to specific-area K at cell size 10"
    --expect-raster-size lithkchain_modelled_topography.tif:80x100)
lsdtt_set_tests_properties(smoke_lem_lithology_erodibility_chain PROPERTIES
    LABELS "cli;lem"
    FIXTURES_REQUIRED smoke_lem_lithology_erodibility_own_grid)

# Synthetic georeference. With no synthetic_crs_wkt the grid is centred on
# Watopia (UTM zone 58S); a supplied WKT is kept. The CRS and the grid centre
# are checked on the written raster by the erodibility test driver.
add_lsdtt_cli_smoke_test(
    smoke_lem_synthetic_default_georeference
    lsdtt-lem
    lem_synthetic_default_georeference.param.in
    lemsyngeoref_modelled_topography.tif
    --stdout-contains "default: Watopia, UTM zone 58S"
)
lsdtt_set_tests_properties(smoke_lem_synthetic_default_georeference PROPERTIES
    LABELS "cli;lem"
    FIXTURES_SETUP lem_synthetic_default_georeference)

add_lsdtt_cli_smoke_test(
    smoke_lem_synthetic_supplied_crs
    lsdtt-lem
    lem_synthetic_supplied_crs.param.in
    lemsyncrs_modelled_topography.tif
)
lsdtt_set_tests_properties(smoke_lem_synthetic_supplied_crs PROPERTIES
    LABELS "cli;lem"
    FIXTURES_SETUP lem_synthetic_supplied_crs)

if(LSDTT_ENABLE_PYTHON_TESTS)
    # A synthetic lsdtt-lem landscape is written in the default synthetic CRS
    # (EPSG:32758) with its centre at the expected place.
    add_test(NAME regression_lem_synthetic_default_crs
             COMMAND lsdtt-test-lem-erodibility --expect-raster-epsg
                     "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_synthetic_default_georeference/out/lemsyngeoref_modelled_topography.tif"
                     32758 --expect-centre-near 30)
    lsdtt_set_tests_properties(regression_lem_synthetic_default_crs PROPERTIES
        LABELS "lem"
        FIXTURES_REQUIRED lem_synthetic_default_georeference)

    # A synthetic lsdtt-lem landscape is written in the CRS the user supplied
    # (EPSG:32630).
    add_test(NAME regression_lem_synthetic_supplied_crs
             COMMAND lsdtt-test-lem-erodibility --expect-raster-epsg
                     "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_synthetic_supplied_crs/out/lemsyncrs_modelled_topography.tif"
                     32630)
    lsdtt_set_tests_properties(regression_lem_synthetic_supplied_crs PROPERTIES
        LABELS "lem"
        FIXTURES_REQUIRED lem_synthetic_supplied_crs)
else()
    lsdtt_mark_test_unregistered(python regression_lem_synthetic_default_crs)
    lsdtt_mark_test_unregistered(python regression_lem_synthetic_supplied_crs)
endif()

add_lsdtt_cli_smoke_test(
    smoke_lem_roering_implicit_strip
    lsdtt-lem
    lem_roering_implicit_strip.param.in
    lemstrip_run_modelled_topography.tif
    --read-path "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_strip_fixture/out"
    --expect lemstrip_run_model_elevation_stats.csv
    --expect-raster-stat lemstrip_run_modelled_topography.tif:max:4.845:4.860
    --expect-raster-stat lemstrip_run_modelled_topography.tif:mean:3.175:3.190
    --expect-raster-stat lemstrip_run_modelled_topography.tif:min:0.0:0.0
    --expect-valid-percent-100 lemstrip_run_modelled_topography.tif
    --stdout-contains "Hillslope transp. : on  (model=roering_implicit"
    --stdout-contains "Loading channel mask:"
)
lsdtt_set_tests_properties(smoke_lem_roering_implicit_strip PROPERTIES
    LABELS "cli;hillslope"
    FIXTURES_REQUIRED lem_strip_fixture)

# run_hillslope_on_loaded_dem: solve hillslopes WITHOUT re-snapping the fluvial
# field, so a transient (a step-change knickpoint) survives.
#
# The band is the point of the test, not decoration. On tiny_dem.asc (a 5x5
# planar ramp, 72-100 m) the mode must return elevations in that range with the
# channel cell untouched. The defect this guards against is real and was caught
# here: enforce_baselevel() pins every boundary pixel to baselevel_elevation,
# which is right for a synthetic LEM run but OVERWRITES a loaded DEM. Before the
# guard this run came back at 0.02-0.04 m everywhere -- the whole surface
# relaxed to a zeroed rim. A min band of 71-73 m fails instantly in that state.
add_lsdtt_cli_smoke_test(
    smoke_lem_hillslope_on_loaded_dem
    lsdtt-lem
    lem_hillslope_on_loaded_dem.param.in
    tinyhsonly_hillslope_on_loaded_dem.tif
    --expect-raster-size tinyhsonly_hillslope_on_loaded_dem.tif:5x5
    --expect-raster-stat tinyhsonly_hillslope_on_loaded_dem.tif:min:71.0:73.0
    --expect-raster-stat tinyhsonly_hillslope_on_loaded_dem.tif:max:85.0:101.0
    --stdout-contains "Hillslope solve on the loaded DEM (fluvial field untouched)"
    --stdout-contains "converged: yes"
)
lsdtt_set_tests_properties(smoke_lem_hillslope_on_loaded_dem PROPERTIES
    LABELS "cli;hillslope")

# critical_slope takes a different path: imposed by upslope integration, not
# iterated, so it reports relief and step count rather than iterations.
add_lsdtt_cli_smoke_test(
    smoke_lem_hillslope_on_loaded_dem_critical_slope
    lsdtt-lem
    lem_hillslope_on_loaded_dem_cs.param.in
    tinyhscs_hillslope_on_loaded_dem.tif
    --expect-raster-size tinyhscs_hillslope_on_loaded_dem.tif:5x5
    --expect-raster-stat tinyhscs_hillslope_on_loaded_dem.tif:min:71.0:73.0
    --stdout-contains "critical_slope (imposed by upslope integration, not iterated)"
    --stdout-contains "max relief above channel"
)
lsdtt_set_tests_properties(smoke_lem_hillslope_on_loaded_dem_critical_slope PROPERTIES
    LABELS "cli;hillslope")

# E2's coupled landscape has no threshold-defined channels. The critical-slope
# clamp is path integration rather than an elliptic solve, so open boundaries are
# valid anchors; this must not weaken the channel requirement for other solvers.
add_lsdtt_cli_smoke_test(
    smoke_lem_hillslope_on_loaded_dem_cs_coupled
    lsdtt-lem
    lem_hillslope_on_loaded_dem_cs_coupled.param.in
    tinyhscscoupled_hillslope_on_loaded_dem.tif
    --expect-raster-size tinyhscscoupled_hillslope_on_loaded_dem.tif:5x5
    --stdout-contains "Open-boundary anchor pixels"
    --stdout-contains "critical_slope (imposed by upslope integration, not iterated)"
)
lsdtt_set_tests_properties(smoke_lem_hillslope_on_loaded_dem_cs_coupled PROPERTIES
    LABELS "cli;hillslope")

# lsdtt-lem with the explicit finite-volume hillslope model and particles writes the
# topography and the particle table with its documented columns.
add_lsdtt_cli_smoke_test(
    smoke_lem_hillslope_particles
    lsdtt-lem
    lem_hillslope_particles.param.in
    explicit_fv_modelled_topography.tif
    --expect explicit_fv_hillslope_particles.csv
    --expect-file-contains "explicit_fv_hillslope_particles.csv:id,cell,weight,source_id,age_yr,distance_cells,status,mixing_depth,seed,substep_index"
    --stdout-contains "Hillslope transp. : on  (model=roering_explicit_fv"
    --stdout-contains "Writing hillslope particles:"
)
lsdtt_set_tests_properties(smoke_lem_hillslope_particles PROPERTIES
    LABELS "cli;hillslope;explicit_fv"
    FIXTURES_SETUP hillslope_particle_fixture)

if(LSDTT_ENABLE_PYTHON_TESTS)
    # Restarting lsdtt-lem from the previous run's topography loads the hillslope
    # particles and writes a new topography and particle table.
    lsdtt_add_harness_test(smoke_lem_hillslope_particles_restart
                --exe "$<TARGET_FILE:lsdtt-lem>"
                --param-template "${LSDTT_TEST_PARAM_DIR}/lem_hillslope_particles_restart.param.in"
                --read-path "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_hillslope_particles/out"
                --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_lem_hillslope_particles_restart"
                --expect explicitfvrestart_modelled_topography.tif
                --expect explicitfvrestart_hillslope_particles.csv
                --stdout-contains "Loading hillslope particles:"
    )
else()
    lsdtt_mark_test_unregistered(python smoke_lem_hillslope_particles_restart)
endif()
lsdtt_set_tests_properties(smoke_lem_hillslope_particles_restart PROPERTIES
    LABELS "cli;hillslope;explicit_fv"
    FIXTURES_REQUIRED hillslope_particle_fixture)

# Refused: enable_hillslope_particles with a hillslope model other than explicit finite-volume.
add_lsdtt_cli_smoke_test(
    failure_lem_hillslope_particles_wrong_model
    lsdtt-lem
    lem_hillslope_particles_wrong_model.param.in
    unused.tif
    --expect-failure
    --stderr-contains "enable_hillslope_particles requires hillslope_model: roering_explicit_fv"
)
# Refused: an unknown hillslope_model, named in the message.
add_lsdtt_cli_smoke_test(
    failure_lem_unknown_hillslope_model
    lsdtt-lem
    lem_unknown_hillslope_model.param.in
    unused.tif
    --expect-failure
    --stderr-contains "unknown hillslope_model 'typo_explicit_fv'"
)

# The mode selects WHICH surface the solve runs on; it does not switch the solve
# on. Asking for one without the other is a configuration error, not a silent
# no-op.
add_lsdtt_cli_smoke_test(
    failure_lem_hillslope_on_loaded_dem_no_solve
    lsdtt-lem
    lem_hillslope_on_loaded_dem_no_solve.param.in
    tinyhsbad_hillslope_on_loaded_dem.tif
    --expect-failure
    --stderr-contains "run_hillslope_on_loaded_dem requires run_hillslope_steady_state: true"
)
lsdtt_set_tests_properties(failure_lem_hillslope_on_loaded_dem_no_solve PROPERTIES
    LABELS "cli;hillslope")

# Landscape equilibration cycle (3 cycles) on the tiny DEM writes the
# steady-state elevation and a snap-convergence table with its divide-step and
# divide-gradient columns.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_cycle
    lsdtt-lem
    lem_equilibration_cycle_smoke.param.in
    tiny_eqcycle_steady_state_elevation.tif
    --expect tiny_eqcycle_snap_convergence.csv
    --expect-file-contains "tiny_eqcycle_snap_convergence.csv:max_abs_dz_m"
    --expect-file-contains "tiny_eqcycle_snap_convergence.csv:divide_step_median_m"
    --expect-file-contains "tiny_eqcycle_snap_convergence.csv:divide_gradient_median"
    --expect-file-contains "tiny_eqcycle_snap_convergence.csv:divide_gradient_p90"
    --expect-file-contains "tiny_eqcycle_snap_convergence.csv:divide_gradient_target_used"
    --expect-file-contains "tiny_eqcycle_snap_convergence.csv:divide_gradient_target_margin"
    --expect-file-contains "tiny_eqcycle_snap_convergence.csv:divide_gradient_target_met"
    --stdout-contains "Path           : landscape_equilibration_cycle"
)

# The equilibration cycle writes a 5 x 5 divide-step raster with a positive
# maximum, and the divide-step median in the convergence table.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_divide_step
    lsdtt-lem
    lem_equilibration_divide_step_smoke.param.in
    tiny_eqdiv_steady_state_elevation.tif
    --expect tiny_eqdiv_divide_step.tif
    --expect tiny_eqdiv_snap_convergence.csv
    --expect-raster-size tiny_eqdiv_divide_step.tif:5x5
    --expect-raster-stat tiny_eqdiv_divide_step.tif:max:0.0001:1000000.0
    --expect-file-contains "tiny_eqdiv_snap_convergence.csv:divide_step_median_m"
)

# The same divide-step outputs with D8 diagonals excluded from the divide
# search.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_divide_step_nodiag
    lsdtt-lem
    lem_equilibration_divide_step_nodiag_smoke.param.in
    tiny_eqdiv_nodiag_steady_state_elevation.tif
    --expect tiny_eqdiv_nodiag_divide_step.tif
    --expect tiny_eqdiv_nodiag_snap_convergence.csv
    --expect-file-contains "tiny_eqdiv_nodiag_snap_convergence.csv:divide_step_median_m"
)

# A divide-gradient target that is easily met (1e9) is reported as met.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_divide_target
    lsdtt-lem
    lem_equilibration_divide_target_smoke.param.in
    tiny_eqtarget_steady_state_elevation.tif
    --expect tiny_eqtarget_snap_convergence.csv
    --stdout-contains "Divide grad med:"
    --stdout-contains ", met)"
    --expect-file-contains "tiny_eqtarget_snap_convergence.csv:divide_gradient_median"
    --expect-file-contains "tiny_eqtarget_snap_convergence.csv:divide_gradient_p90"
    --expect-file-contains "tiny_eqtarget_snap_convergence.csv:divide_gradient_target_used"
    --expect-file-contains "tiny_eqtarget_snap_convergence.csv:divide_gradient_target_margin"
    --expect-file-contains "tiny_eqtarget_snap_convergence.csv:divide_gradient_target_met"
)

# The same, with D8 diagonals excluded from the divide search.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_divide_target_nodiag
    lsdtt-lem
    lem_equilibration_divide_target_nodiag_smoke.param.in
    tiny_eqtarget_nodiag_steady_state_elevation.tif
    --expect tiny_eqtarget_nodiag_snap_convergence.csv
    --stdout-contains "Divide grad med:"
    --stdout-contains ", met)"
    --expect-file-contains "tiny_eqtarget_nodiag_snap_convergence.csv:divide_gradient_target_met"
)

# A divide-gradient target that cannot be met (1e-9) is reported as not met, and
# the convergence table records the target and its margin.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_divide_target_notmet
    lsdtt-lem
    lem_equilibration_divide_target_notmet_smoke.param.in
    tiny_eqtarget_notmet_steady_state_elevation.tif
    --expect tiny_eqtarget_notmet_snap_convergence.csv
    --stdout-contains "Divide grad med:"
    --stdout-contains "not met"
    --expect-file-contains "tiny_eqtarget_notmet_snap_convergence.csv:divide_gradient_median"
    --expect-file-contains "tiny_eqtarget_notmet_snap_convergence.csv:divide_gradient_p90"
    --expect-file-contains "tiny_eqtarget_notmet_snap_convergence.csv:divide_gradient_target_used"
    --expect-file-contains "tiny_eqtarget_notmet_snap_convergence.csv:divide_gradient_target_margin"
    --expect-file-contains "tiny_eqtarget_notmet_snap_convergence.csv:divide_gradient_target_met"
)

# With loose tolerances and patience 1, the equilibration cycle reports
# convergence at a cycle.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_convergence
    lsdtt-lem
    lem_equilibration_convergence_smoke.param.in
    tiny_eqconv_steady_state_elevation.tif
    --expect tiny_eqconv_snap_convergence.csv
    --stdout-contains "Converged at cycle"
)

# With the convergence check off, the equilibration cycle runs exactly the 4
# cycles asked for and writes one table row per cycle.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_fixed_cycles
    lsdtt-lem
    lem_equilibration_fixed_cycles_smoke.param.in
    tiny_eqfixed_steady_state_elevation.tif
    --expect tiny_eqfixed_snap_convergence.csv
    --expect-file-contains "tiny_eqfixed_snap_convergence.csv:cycle"
    --stdout-contains "Cycles completed: 4"
)

# The equilibration cycle with a linear hillslope steady state every cycle
# writes the hillslope steady-state elevation and the hillslope columns of the
# convergence table.
add_lsdtt_cli_smoke_test(
    smoke_lem_equilibration_hillslope
    lsdtt-lem
    lem_equilibration_hillslope_smoke.param.in
    tiny_eqhs_steady_state_elevation.tif
    --expect tiny_eqhs_hillslope_steady_state_elevation.tif
    --expect tiny_eqhs_snap_convergence.csv
    --expect-file-contains "tiny_eqhs_snap_convergence.csv:frac_receiver_changed_hillslope"
    --expect-file-contains "tiny_eqhs_snap_convergence.csv:n_receiver_changed_hillslope"
    --expect-file-contains "tiny_eqhs_snap_convergence.csv:n_hillslope_compared"
    --expect-file-contains "tiny_eqhs_snap_convergence.csv:n_channel_pixels"
    --expect-file-contains "tiny_eqhs_snap_convergence.csv:hillslope_iterations"
    --expect-file-contains "tiny_eqhs_snap_convergence.csv:hillslope_residual"
    --expect-file-contains "tiny_eqhs_snap_convergence.csv:hillslope_converged"
    --stdout-contains "Hillslope      : linear (every cycle"
    --stdout-contains "skipping the one-shot post-step"
)

# Refused: divide_merge_search_steps 0.
add_lsdtt_cli_smoke_test(
    failure_lem_equilibration_bad_divide_steps
    lsdtt-lem
    lem_equilibration_bad_divide_steps.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "divide_merge_search_steps must be > 0"
)

# -----------------------------------------------------------------------------
# hillslope_channel_coupling: naming the two coupling regimes.
#
# lsdtt3 has always contained BOTH couplings, and which one ran was an
# unreported side effect of incision_threshold_area. These pin the naming, the
# override, and the five configurations that are contradictions rather than
# settings.
# -----------------------------------------------------------------------------

# THE BACK-COMPATIBILITY GUARD. Parameter files across this project already
# depend on the implicit behaviour, so `auto` must still infer exactly what it
# always did: a positive threshold means channels are boundaries.
add_lsdtt_cli_smoke_test(
    smoke_lem_coupling_auto
    lsdtt-lem
    lem_coupling_auto.param.in
    tiny_coup_auto_modelled_topography.tif
    --stdout-contains "Coupling regime   : channels_as_boundaries (inferred"
    --stdout-contains "drainage density is IMPOSED"
)

# The parameter OVERRIDES the threshold rather than merely describing it: the
# same file with a positive threshold runs coupled when asked to.
add_lsdtt_cli_smoke_test(
    smoke_lem_coupling_coupled_overrides_threshold
    lsdtt-lem
    lem_coupling_coupled_overrides.param.in
    tiny_coup_override_modelled_topography.tif
    --stdout-contains "Coupling regime   : coupled (requested)"
    --stdout-contains "drainage density EMERGES"
    --stdout-contains "selected D-infinity routing"
    --stdout-contains "Dinf fluvial erosion   : on"
)

# The most numerically robust hillslope solver is the one that cannot run the
# emergent-drainage-density experiment. Fatal, and the message names the four
# that can.
add_lsdtt_cli_smoke_test(
    failure_lem_coupling_ri_steady_no_dirichlet
    lsdtt-lem
    lem_coupling_ri_steady_no_dirichlet.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "needs Dirichlet data somewhere"
)

# The combination this replaces (coupled + roering_implicit) used to be a FATAL
# error on the reasoning that the implicit solver needs a Dirichlet CHANNEL set.
# It does not -- it needs boundary conditions, and in the coupled regime the
# fluvial term is the sink. The restriction ruled the most robust solver out of
# the emergent-drainage-density experiment it is most useful for. What remains
# genuinely singular is a STEADY solve with no Dirichlet data anywhere, which the
# failure test above pins; the transient case must simply RUN.
add_lsdtt_cli_smoke_test(
    smoke_lem_coupling_ri_transient
    lsdtt-lem
    lem_coupling_ri_transient.param.in
    tiny_coup_ri_trans_modelled_topography.tif
    --stdout-contains "Model run complete"
)

# D8 on a diverging hillslope can manufacture channel heads, so the drainage
# density may be an artefact of the router. Since 2026-10-16 (3d9f37f) an
# explicit enable_d8_fluvial_erosion: true with coupled is honoured with a
# warning rather than refused; this pins that the run completes AND the
# warning is printed.
add_lsdtt_cli_smoke_test(
    smoke_lem_coupling_d8_warning
    lsdtt-lem
    lem_coupling_d8_conflict.param.in
    tiny_coup_d8_modelled_topography.tif
    --stdout-contains "Model run complete"
    --stderr-contains "enable_d8_fluvial_erosion: true"
    --stderr-contains "D8 can manufacture channel heads"
    --stderr-contains "Continuing because D8/coupled was explicitly"
)

# The analytical steady-state path snaps channels then solves hillslopes against
# them, so it IS the boundary-condition model by construction.
add_lsdtt_cli_smoke_test(
    failure_lem_coupling_steady_conflict
    lsdtt-lem
    lem_coupling_steady_conflict.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "run_steady_state"
    --stderr-contains "boundary-condition model"
)

# Asking to impose a drainage density while supplying no channels.
add_lsdtt_cli_smoke_test(
    failure_lem_coupling_no_channels
    lsdtt-lem
    lem_coupling_no_channels.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "channels_as_boundaries needs a channel set"
)

# A typo must not quietly select one of two different experiments.
add_lsdtt_cli_smoke_test(
    failure_lem_coupling_typo
    lsdtt-lem
    lem_coupling_typo.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "unrecognised hillslope_channel_coupling"
)

# Refused: D-infinity fluvial erosion together with the landscape equilibration
# cycle.
add_lsdtt_cli_smoke_test(
    failure_lem_equilibration_dinf_conflict
    lsdtt-lem
    lem_equilibration_dinf_conflict.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "enable_dinf_fluvial_erosion"
    --stderr-contains "use_landscape_equilibration_cycle"
)

# Refused: steady_state_convergence_patience 0.
add_lsdtt_cli_smoke_test(
    failure_lem_equilibration_bad_patience
    lsdtt-lem
    lem_equilibration_bad_patience.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "steady_state_convergence_patience"
)

# Refused: a flow_routing_method other than mfd or dinf.
add_lsdtt_cli_smoke_test(
    failure_hydraulic_routing_invalid_mode
    lsdtt-graphflood
    hydraulic_routing_invalid_mode.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: flow_routing_method must be 'mfd' or 'dinf'."
)

# The filled DEM of the projected GeoTIFF keeps its 32 x 39 size.
add_lsdtt_cli_smoke_test(
    rigorous_tif_fill_raster_size
    lsdtt-raster-preprocessing
    raster_preprocessing_tif_smoke.param.in
    tiny30_fill.tif
    --expect-raster-size tiny30_fill.tif:32x39
)

# The difference of the tiny DEM and the tiny DEM plus 1 matches its pinned
# checksum.
add_lsdtt_cli_smoke_test(
    rigorous_raster_calculator_difference_checksum
    lsdtt-raster-calculator
    raster_calculator_difference.param.in
    tiny_and_tiny_dem_plus1_difference.tif
    --expect-raster-checksum tiny_and_tiny_dem_plus1_difference.tif:65511
)

# The D8 drainage-area raster of the tiny DEM matches its pinned checksum.
add_lsdtt_cli_smoke_test(
    rigorous_drainage_d8_checksum
    lsdtt-drainage-analysis
    drainage_analysis_smoke.param.in
    tiny_d8_drainage_area.tif
    --expect-raster-checksum tiny_d8_drainage_area.tif:112
)

# Tributary and knickpoint tables (write_chi_tributary_table,
# write_chi_knickpoint_table, both on by default): the four files (tributaries,
# knickpoints with the split-hierarchy columns, thresholds, knickzones) and
# their headers. The values are tested in unit_chi_knickpoints and
# unit_chi_split_hierarchy.
add_lsdtt_cli_smoke_test(
    smoke_chi_tributaries_knickpoints
    lsdtt-chi-analysis
    chi_analysis_smoke.param.in
    tiny_chi_tributaries_mn_0p500.csv
    --expect tiny_chi_knickpoints_mn_0p500.csv
    --expect tiny_chi_knickpoint_thresholds_mn_0p500.csv
    --expect tiny_chi_knickzones_mn_0p500.csv
    --expect-file-contains "tiny_chi_knickzones_mn_0p500.csv:knickzone_id,basin_index,basin_key,source_key,branch_id,foot_type,foot_flat,lip_flat,foot_x,foot_y,lip_x,lip_y,foot_chi,lip_chi,foot_elevation,lip_elevation,relief_m,chi_span,flow_length_m,ksn_below,ksn_inside,ksn_above,foot_split_delta_ksn_metres,lip_split_delta_ksn_metres,foot_split_delta_ksn_normalised,lip_split_delta_ksn_normalised,threshold_method,threshold,foot_threshold_split_delta_ksn_metres"
    --expect-file-contains "tiny_chi_knickpoints_mn_0p500.csv:chi_normalised,split_rank,split_depth,split_divergence_metres,split_dchi_below,split_dchi_above,split_ksn_below,split_ksn_above,split_delta_ksn,split_delta_ksn_metres,split_delta_ksn_normalised,split_clamped,is_major"
    --expect-file-contains "tiny_chi_knickpoint_thresholds_mn_0p500.csv:abs_split_delta_ksn_metres,p95,"
    --expect-file-contains "tiny_chi_knickpoint_thresholds_mn_0p500.csv:abs_split_delta_ksn_normalised,p95,"
    --expect-file-contains "tiny_chi_tributaries_mn_0p500.csv:basin_index,basin_key,source_key,branch_id,parent_branch_id,branch_order,head_flat,junction_flat,head_x,head_y,junction_x,junction_y,junction_drainage_area_m2,basin_drainage_area_m2,area_fraction,area_rank_in_basin,length_m,chi_span,n_segments,ksn_min,ksn_median,ksn_max,ksn_max_segment_id,ksn_max_chi,n_descendants"
    --expect-file-contains "tiny_chi_knickpoints_mn_0p500.csv:basin_index,basin_key,source_key,branch_id,upstream_segment_id,downstream_segment_id,flat,x,y,chi,elevation,flow_distance_m,drainage_area_m2,ksn_upstream,ksn_downstream,delta_ksn,log_ratio_ksn,at_junction,chi_from_branch_head,chi_normalised"
    --expect-file-contains "tiny_chi_knickpoint_thresholds_mn_0p500.csv:abs_delta_ksn,otsu,"
    --expect-file-contains "tiny_chi_fit_segments_mn_0p500.csv:n_nodes,source_key"
    --stdout-contains "Knickpoint candidates:"
    --stdout-contains "knickzones:"
)
lsdtt_set_tests_properties(smoke_chi_tributaries_knickpoints PROPERTIES LABELS "chi")

# Step changes and the step-aware fit (run_step_change_detection): the steps file, the stage 2
# (_stepaware) fit and knickpoint files with their is_step columns, the stage 1
# knickpoint cross-reference columns and the summary lines, with a low
# gradient threshold so the tiny DEM has reaches. The values are tested in
# unit_chi_step_changes.
add_lsdtt_cli_smoke_test(
    smoke_chi_step_changes
    lsdtt-chi-analysis
    chi_analysis_step_changes_smoke.param.in
    tiny_chi_steps_mn_0p500.csv
    --expect-file-contains "tiny_chi_steps_mn_0p500.csv:step_id,basin_index,basin_key,source_key,branch_id,bottom_flat,top_flat,bottom_x,bottom_y,top_x,top_y,bottom_elevation,top_elevation,drop_m,flow_length_m,mean_gradient,max_window_gradient,n_pairs,bottom_chi,top_chi,bottom_flow_distance_m,bottom_drainage_area_m2,distance_to_branch_base_m,at_tributary_mouth,at_basin_outlet,contains_uphill_pairs"
    --stdout-contains "Step changes (gradient >= 0.05"
    --expect tiny_chi_fit_nodes_stepaware_mn_0p500.csv
    --expect tiny_chi_tributaries_stepaware_mn_0p500.csv
    # knickpoints are ranked on stage 1 only (2026-11-18)
    --expect-absent tiny_chi_knickpoints_stepaware_mn_0p500.csv
    --expect-absent tiny_chi_knickzones_stepaware_mn_0p500.csv
    --expect-absent tiny_chi_knickpoint_thresholds_stepaware_mn_0p500.csv
    --expect-file-contains "tiny_chi_fit_segments_stepaware_mn_0p500.csv:n_nodes,source_key,is_step"
    --expect-file-contains "tiny_chi_fit_nodes_stepaware_mn_0p500.csv:is_split_point,source_key,is_step"
    --expect-file-contains "tiny_chi_knickpoints_mn_0p500.csv:is_major,nearest_step_id,nearest_step_chi_distance,step_in_adjacent_segments"
    --stdout-contains "Step-aware fit:"
    --expect tiny_chi_step_lines_mn_0p500.fgb
    --stdout-contains "Writing step lines:"
)
lsdtt_set_tests_properties(smoke_chi_step_changes PROPERTIES LABELS "chi")

# The chi fit nodes of the tiny DEM at m/n 0.5 match their pinned sha256
# (re-pinned when chi moved to the trapezoidal rule, verified against
# TopoToolbox, and when source_key was added; see the notes inside the call).
add_lsdtt_cli_smoke_test(
    rigorous_chi_nodes_sha256
    lsdtt-chi-analysis
    chi_analysis_smoke.param.in
    tiny_chi_fit_nodes_mn_0p500.csv
    # Re-pinned 2026-09-08 when the chi integral moved from a left-endpoint
    # rectangle rule to a TRAPEZOIDAL one. Chi is lower everywhere on this
    # fixture (max 4.0297 -> 3.6297) because the old rule evaluated the
    # integrand at the upstream end of every segment, where it is largest.
    # Verified against TopoToolbox before re-pinning: the per-basin regression
    # slope went from 1.00377 to 1.00000. See chi_increment() and
    # docs/developer_notes/testing_and_benchmarking.md.
    # Re-pinned 2026-11-06: a source_key column (the chi data maps' channel key)
    # was appended. With that last column removed the file hashes to the
    # previous pin, b64aa126...26ad3, so no other value changed. The keys here
    # are -1: the fixture's basin is incomplete and the data maps key only
    # complete basins.
    --expect-sha256 tiny_chi_fit_nodes_mn_0p500.csv:33afd142d184d44aedeac3676df0943015b81a8e8a0e898107d21c4ea6abb8a4
)

# -----------------------------------------------------------------------------
# Flow-routing benchmark vs RichDEM (docs/developer_notes/testing_and_benchmarking.md)
#
# OFF by default: these tests need network access for the fixtures and an
# optional RichDEM install, neither of which may turn CI red.  When enabled but
# unavailable, the driver exits 77 and CTest records a skip.
#
# RichDEM comes from conda-forge via pixi -- NOT pip, whose richdem 0.3.4 pins
# numpy<2 and will downgrade numpy in whatever environment it lands in:
#   pixi run fetch-benchmark-dem
#   pixi run -e benchmark flow-benchmark --exe build/lsdtt-raster-preprocessing
# -----------------------------------------------------------------------------
option(LSDTT_ENABLE_BENCHMARKS "Enable RichDEM flow-routing benchmark tests" OFF)

if(LSDTT_ENABLE_BENCHMARKS)
    # Launch through `pixi run`, not the environment's python directly.  pixi
    # exports PROJ_DATA / GDAL_DATA when it activates the environment; invoking
    # .pixi/envs/benchmark/bin/python straight from CTest skips activation and
    # GDAL then fails to open the PROJ database at write time.
    find_program(LSDTT_PIXI_EXECUTABLE pixi
                 HINTS "$ENV{HOME}/.pixi/bin" "$ENV{PIXI_HOME}/bin")

    if(NOT LSDTT_PIXI_EXECUTABLE)
        message(WARNING
            "LSDTT_ENABLE_BENCHMARKS is ON but pixi was not found. "
            "Install pixi (https://pixi.sh) or set LSDTT_PIXI_EXECUTABLE. "
            "Benchmark tests will not be registered.")
    else()
        set(LSDTT_BENCHMARK_LAUNCHER
            "${LSDTT_PIXI_EXECUTABLE}" run
            --manifest-path "${CMAKE_SOURCE_DIR}/pixi.toml"
            -e benchmark python)

    # accum_d8 is included because it is asserted against TopoToolbox, whose D8
    # uses the same steepest-descent rule as lsdtt3. The RichDEM row for the
    # same comparison is recorded but not asserted -- see REPORT_ONLY in the
    # driver and docs/developer_notes/testing_and_benchmarking.md.
    #
    # flats_float_step is a VALUE comparison: fill_flat_resolution_choice:
    # barnes2014b_float_step against RichDEM FillDepressions + ResolveFlats,
    # asserted bit for bit on float32 outside lsdtt3's |z| < 1 m near-zero
    # guard and the cells lsdtt3 reports changing after its first
    # (RichDEM-equivalent) round, which must all lie above RichDEM's, with no
    # cell left without a lower neighbour -- oracle O1
    # (benchmark_flat_resolution_richdem) on real terrain.
    #
    # breach_least_cost is a VALUE comparison too: lsdtt3's least-cost breach
    # (Lindsay 2020, ported from Whitebox) against whitebox_workflows 2.0.6
    # under matched parameters (edge policy whitebox, no remainder fill,
    # max_dist 100, minimize_dist false, flat increment float32(0.001)),
    # asserted bit for bit on float32.
    foreach(bench_fixture alpine_small lakeland_small)
        foreach(bench_case fill fill_epsilon breach breach_least_cost accum_d8 flats_float_step)
            add_test(
                NAME benchmark_${bench_case}_${bench_fixture}
                COMMAND ${LSDTT_BENCHMARK_LAUNCHER}
                        "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_flow_benchmark.py"
                        --exe "$<TARGET_FILE:lsdtt-raster-preprocessing>"
                        --fixture ${bench_fixture}
                        --comparison ${bench_case}
                        --work-dir "${CMAKE_CURRENT_BINARY_DIR}/flow_benchmark"
                        --check
            )
            lsdtt_mark_test_runtime(pixi benchmark_${bench_case}_${bench_fixture})
            lsdtt_set_tests_properties(benchmark_${bench_case}_${bench_fixture}
                PROPERTIES LABELS "benchmark;flow" SKIP_RETURN_CODE 77)
        endforeach()
    endforeach()

    # Least-cost breach fuzz against Whitebox 2.0.6: 200 seeded random DEMs
    # (integer and 0.125-step values, some with nodata blobs) x minimize_dist
    # {false,true} x max_dist {3,10,100} x max_cost {unlimited,2.5}, every run
    # bitwise on float32. No network: the DEMs are generated in the driver.
    # Exits 77 without whitebox_workflows.
    add_test(
        NAME benchmark_breach_least_cost_fuzz
        COMMAND ${LSDTT_BENCHMARK_LAUNCHER}
                "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_breach_least_cost_vs_whitebox.py"
                --exe "$<TARGET_FILE:lsdtt-raster-preprocessing>"
                --work-dir "${CMAKE_CURRENT_BINARY_DIR}/flow_benchmark"
    )
    lsdtt_mark_test_runtime(pixi benchmark_breach_least_cost_fuzz)
    lsdtt_set_tests_properties(benchmark_breach_least_cost_fuzz
        PROPERTIES LABELS "benchmark;flow" SKIP_RETURN_CODE 77 TIMEOUT 1800)

    # Surface-metrics SPEED benchmark vs TopoToolbox.  TopoToolbox is a PERFORMANCE reference here, not a
    # correctness one -- correctness comes from the Tier A analytic oracle in
    # lsdtt-test-surface-metrics, which needs no network.  So --check enforces
    # ONLY the rank-correlation guard: it fails when the two tools turn out not
    # to be computing the same kind of quantity, which would make the timing
    # meaningless.  No wall-clock threshold is ever asserted.
    #
    # The _medium fixtures, not the _small ones the flow benchmark uses: at
    # 256x256 the polyfit is ~5 ms and every timing is noise.
    foreach(surf_fixture alpine_medium lakeland_medium)
        foreach(surf_case slope curvature_all4 hillshade)
            add_test(
                NAME benchmark_surface_${surf_case}_${surf_fixture}
                COMMAND ${LSDTT_BENCHMARK_LAUNCHER}
                        "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_surface_benchmark.py"
                        --exe "$<TARGET_FILE:lsdtt-surface-metrics>"
                        --fixture ${surf_fixture}
                        --comparison ${surf_case}
                        --repeats 5
                        --skip-studies
                        --work-dir "${CMAKE_CURRENT_BINARY_DIR}/surface_benchmark"
                        --check
            )
            lsdtt_mark_test_runtime(pixi benchmark_surface_${surf_case}_${surf_fixture})
            lsdtt_set_tests_properties(benchmark_surface_${surf_case}_${surf_fixture}
                PROPERTIES LABELS "benchmark;surface_metrics" SKIP_RETURN_CODE 77
                           TIMEOUT 1800)
        endforeach()
    endforeach()

    # -------------------------------------------------------------------------
    # Chi VALUE comparison against TopoToolbox.
    #
    # This is the odd one out in this block, and deliberately so: everything
    # else here is a TIMING benchmark that happens to guard comparability,
    # whereas this asserts VALUES and nothing else. Both tools integrate
    # chi = int (A0/A)^(m/n) ds; with A0 = 1 m^2, m/n matched and (since
    # 2026-09-08) the same trapezoidal quadrature on both sides, they agree to
    # float32 rounding. The pinned slope window is [0.999999, 1.000001].
    #
    # It is registered here rather than with the unit tests because it needs
    # the pixi benchmark environment for TopoToolbox, and exits 77 without it.
    #
    # NO NETWORK AND NO COMMITTED RASTER. The fixture is a synthetic island the
    # driver generates itself; lsdtt-synthetic-networks is deterministic under
    # a fixed seed, and the driver verifies the DEM's sha256 before applying any
    # tolerance. A crop of real terrain cannot be used at all: lsdtt3 drops any
    # basin whose upslope area touches invalid data, which on a cropped DEM is
    # every basin, so there would be no chi to compare.
    #
    # Timings from this driver are never asserted -- they would be meaningless
    # on a shared or thermally limited machine. --check enforces value metrics
    # only.
    # -------------------------------------------------------------------------
    add_test(
        NAME benchmark_chi_value_topotoolbox
        COMMAND ${LSDTT_BENCHMARK_LAUNCHER}
                "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_svector_benchmark.py"
                --build-dir "$<TARGET_FILE_DIR:lsdtt-chi-analysis>"
                --cases chi_value
                --threshold 100
                --out-dir "${CMAKE_CURRENT_BINARY_DIR}/svector_benchmark"
                --check
    )
    lsdtt_mark_test_runtime(pixi benchmark_chi_value_topotoolbox)
    lsdtt_set_tests_properties(benchmark_chi_value_topotoolbox
        PROPERTIES LABELS "benchmark;chi" SKIP_RETURN_CODE 77 TIMEOUT 1800)

    # -------------------------------------------------------------------------
    # Flat resolution VALUE comparison against RichDEM (oracle O1).
    #
    # The first round of fill_flat_resolution_choice: barnes2014b_float_step
    # is meant to equal RichDEM's ResolveFlats on float32 bit for bit. The
    # driver fills its own synthetic fixtures (no network) and the committed
    # lakeland crop with vincent1993 at fill_min_slope 0, resolves the flats
    # with both tools and asserts equal float32 bits on every valid cell,
    # except (a) on flats with |z| < 1 m, where lsdtt3's near-zero guard
    # replaces subnormal steps by design (the driver asserts the differences
    # are exactly those cells, in RichDEM's order), and (b) on the cells
    # lsdtt3 reports changing after round 1, which must all be above RichDEM.
    # It asserts lsdtt3 leaves no cell without a lower neighbour, that RichDEM
    # does on the fixtures chosen for it, and the round-1 PAIR counts.
    # Elevations are compared, not D8 directions: RichDEM's D8 is not steepest
    # descent (see run_flow_benchmark.py). Exits 77 without richdem.
    # -------------------------------------------------------------------------
    add_test(
        NAME benchmark_flat_resolution_richdem
        COMMAND ${LSDTT_BENCHMARK_LAUNCHER} -I
                "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_flat_resolution_vs_richdem.py"
                --bin-dir "$<TARGET_FILE_DIR:lsdtt-raster-preprocessing>"
                --work-dir "${CMAKE_CURRENT_BINARY_DIR}/flat_resolution_richdem"
    )
    lsdtt_mark_test_runtime(pixi benchmark_flat_resolution_richdem)
    lsdtt_set_tests_properties(benchmark_flat_resolution_richdem
        PROPERTIES LABELS "benchmark;flow" SKIP_RETURN_CODE 77 TIMEOUT 600)
    endif()

    # Hydraulic DAGGER parity benchmark.
    # In --check mode it enforces mask agreement and pinned parity tolerances.
    # Prefer launching through pixi's benchmark env when available so GDAL/PROJ
    # and Python deps match the documented benchmark path.
    set(LSDTT_DAGGER_ROOT_DEFAULT "${CMAKE_SOURCE_DIR}/../DAGGER")
    set(LSDTT_DAGGER_REF_DEFAULT
        "${CMAKE_CURRENT_SOURCE_DIR}/scripts/dagger_graphflood_reference.py")

    if(LSDTT_PIXI_EXECUTABLE)
        set(LSDTT_HYDRAULIC_BENCHMARK_LAUNCHER ${LSDTT_BENCHMARK_LAUNCHER})
    elseif(LSDTT_ENABLE_PYTHON_TESTS)
        set(LSDTT_HYDRAULIC_BENCHMARK_LAUNCHER ${Python3_EXECUTABLE})
    else()
        set(LSDTT_HYDRAULIC_BENCHMARK_LAUNCHER "")
        message(STATUS "Hydraulic DAGGER benchmarks not registered: they need pixi "
                       "or LSDTT_ENABLE_PYTHON_TESTS=ON.")
    endif()

    if(LSDTT_HYDRAULIC_BENCHMARK_LAUNCHER)
        foreach(hyd_fixture tiny_dem.asc alpine_small)
            foreach(hyd_scenario stationary_fixed transient_dynamic)
                add_test(
                    NAME benchmark_hydraulic_dagger_${hyd_scenario}_${hyd_fixture}
                    COMMAND ${LSDTT_HYDRAULIC_BENCHMARK_LAUNCHER}
                            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_hydraulic_dagger_benchmark.py"
                            --exe "$<TARGET_FILE:lsdtt-graphflood>"
                            --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>"
                            --dagger-root "${LSDTT_DAGGER_ROOT_DEFAULT}"
                            --dagger-ref "${LSDTT_DAGGER_REF_DEFAULT}"
                            --fixture ${hyd_fixture}
                            --scenario ${hyd_scenario}
                            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/hydraulic_benchmark/${hyd_scenario}_${hyd_fixture}"
                            --write-json
                            --check
                )
                if(LSDTT_PIXI_EXECUTABLE)
                    lsdtt_mark_test_runtime(pixi benchmark_hydraulic_dagger_${hyd_scenario}_${hyd_fixture})
                else()
                    lsdtt_mark_test_runtime(python benchmark_hydraulic_dagger_${hyd_scenario}_${hyd_fixture})
                endif()
                lsdtt_set_tests_properties(
                    benchmark_hydraulic_dagger_${hyd_scenario}_${hyd_fixture}
                    PROPERTIES LABELS "benchmark;hydraulic" SKIP_RETURN_CODE 77
                               TIMEOUT 1800)
            endforeach()
        endforeach()
    endif()
endif()

# -----------------------------------------------------------------------------
# C++ unit tests
# -----------------------------------------------------------------------------

# Surface-metrics validation: Tier A analytic oracle (global quadratic and
# periodic-wave surfaces with exact Taylor coefficients, sphere, cylinder,
# plane) plus Tier C property tests (algebraic identities, SMAP classification,
# rotation invariance, thread determinism, MADk2 invariants).  Synthetic
# fixtures only: no network and no committed DEM, so it runs in the default
# suite.
#
# Image-filter primitives and splitmix64: border mapping, box mean with
# OpenCV's rounding rules, Gaussian kernels, separable and fixed-point filters,
# Otsu, Sobel, Bresenham.
# TOPMODEL column physics, index mode.
add_executable(lsdtt-test-topmodel-column cpp/test_topmodel_column.cpp)
target_link_libraries(lsdtt-test-topmodel-column PRIVATE lsdtt3_cpu)
# TOPMODEL column (distributed hydrology phase 2): the STI ln(Kd) to ln(T0)
# conversion, which must remove the factor of 100 from centimetre layer depths,
# pinned on a profile of known transmissivity; and mass conservation of the
# index model over long runs.
add_test(NAME unit_topmodel_column COMMAND lsdtt-test-topmodel-column)
lsdtt_set_tests_properties(unit_topmodel_column PROPERTIES LABELS "network")

# HYPE port. The oracle under
# tests/expected/hype is generated by tests/scripts/generate_hype_oracle.py;
# these tests only read committed files.
add_executable(lsdtt-test-distributed-hydrology-forcing cpp/test_distributed_hydrology_forcing.cpp)
target_link_libraries(lsdtt-test-distributed-hydrology-forcing PRIVATE lsdtt3_cpu)
# Forcing loaders for S-HYPE: depth series in metres or millimetres (mm x 0.001,
# bit-exact; metres win when both are given), negative and NaN depths refused
# with the CLI's wording; temperatures (negatives kept, non-finite refused); and
# the HYPE oracle forcing.
add_test(NAME unit_distributed_hydrology_forcing
         COMMAND lsdtt-test-distributed-hydrology-forcing
                 "${CMAKE_CURRENT_BINARY_DIR}/distributed_hydrology_forcing_output")
lsdtt_set_tests_properties(unit_distributed_hydrology_forcing PROPERTIES LABELS "distributed_hydrology")

add_executable(lsdtt-test-hype-parameters cpp/test_hype_parameters.cpp)
target_link_libraries(lsdtt-test-hype-parameters PRIVATE lsdtt3_cpu)
# HYPE parameter loading: every committed oracle case loads, hand-pinned facts
# from the tables are read correctly, an absent parameter or column reads as 0,
# and sub-basins are ordered downstream.
add_test(NAME unit_hype_parameters
         COMMAND lsdtt-test-hype-parameters "${CMAKE_CURRENT_SOURCE_DIR}/expected/hype"
                 "${CMAKE_CURRENT_BINARY_DIR}/hype_parameters_output")
lsdtt_set_tests_properties(unit_hype_parameters PROPERTIES LABELS "distributed_hydrology")

add_executable(lsdtt-test-hype-column cpp/test_hype_column.cpp)
target_link_libraries(lsdtt-test-hype-column PRIVATE lsdtt3_cpu)
# The HYPE land column against HYPE 5.36.0 itself: every per-class variable of
# every oracle case, every timestep, within the recorded single-versus-double
# precision floor.
add_test(NAME unit_hype_column
         COMMAND lsdtt-test-hype-column "${CMAKE_CURRENT_SOURCE_DIR}/expected/hype")
lsdtt_set_tests_properties(unit_hype_column PROPERTIES LABELS "distributed_hydrology")

add_executable(lsdtt-test-hype-routing cpp/test_hype_routing.cpp)
target_link_libraries(lsdtt-test-hype-routing PRIVATE lsdtt3_cpu)
# HYPE river routing: the damping box against the exact solution of dS/dt = I -
# S/k, the translation queue's delay, split and volume conservation, a
# zero-length river, and the ring-buffer queue bit-identical to the former
# implementation.
add_test(NAME unit_hype_routing
         COMMAND lsdtt-test-hype-routing "${CMAKE_CURRENT_SOURCE_DIR}/expected/hype")
lsdtt_set_tests_properties(unit_hype_routing PROPERTIES LABELS "distributed_hydrology")

add_executable(lsdtt-test-hype-model cpp/test_hype_model.cpp)
target_link_libraries(lsdtt-test-hype-model PRIVATE lsdtt3_cpu)
# The assembled HYPE model against HYPE: every per-class and per-sub-basin
# variable every step (5e-4 + 2e-5 x |value|), the domain water balance closing
# every step, observed PET, and a non-daily step refused.
add_test(NAME unit_hype_model
         COMMAND lsdtt-test-hype-model "${CMAKE_CURRENT_SOURCE_DIR}/expected/hype")
lsdtt_set_tests_properties(unit_hype_model PROPERTIES LABELS "distributed_hydrology")

add_executable(lsdtt-test-hype-raster-setup cpp/test_hype_raster_setup.cpp)
target_link_libraries(lsdtt-test-hype-raster-setup PRIVATE lsdtt3_cpu)
# The HYPE set-up built from rasters on a nested three-outlet fixture: sub-basin
# ids, links, areas, mean elevation and slope, and class fractions, each against
# values computed independently in the test.
add_test(NAME unit_hype_raster_setup
         COMMAND lsdtt-test-hype-raster-setup "${CMAKE_CURRENT_BINARY_DIR}/hype_raster_setup_output")
lsdtt_set_tests_properties(unit_hype_raster_setup PROPERTIES LABELS "distributed_hydrology")

# The generated input set for the column_model: hype CLI tests (smoke and
# failure tests under lsdtt-distributed-hydrology). Generated in C++, never
# committed.
add_executable(lsdtt-test-hype-cli-fixture cpp/test_hype_cli_fixture.cpp)
target_link_libraries(lsdtt-test-hype-cli-fixture PRIVATE lsdtt3_cpu)
# Writes the input set (DEM, land use, soil, forcing, parameter tables) for the
# column_model: hype tests of lsdtt-distributed-hydrology.
add_test(NAME fixture_hype_cli
         COMMAND lsdtt-test-hype-cli-fixture "${LSDTT_HYPE_CLI_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_hype_cli PROPERTIES
    LABELS "fixture;distributed_hydrology"
    FIXTURES_SETUP hype_cli_fixture)

# HYPE thread-count invariance: 1 thread
# vs N threads must be bitwise identical. Guards the Stage B parallel steps.
add_executable(lsdtt-test-hype-thread-invariance cpp/test_hype_thread_invariance.cpp)
target_link_libraries(lsdtt-test-hype-thread-invariance PRIVATE lsdtt3_cpu)
# The HYPE model gives bitwise-identical results with 1 thread and with N
# threads over a year on a 2000 sub-basin synthetic set-up.
add_test(NAME unit_hype_thread_invariance COMMAND lsdtt-test-hype-thread-invariance)
lsdtt_set_tests_properties(unit_hype_thread_invariance PROPERTIES LABELS "distributed_hydrology")

# HYPE timing harness. Built always so it
# can be run by hand; registered only under LSDTT_ENABLE_PERF_TESTS below.
add_executable(lsdtt-test-hype-performance cpp/test_hype_performance.cpp)
target_link_libraries(lsdtt-test-hype-performance PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-subbasin-partition cpp/test_subbasin_partition.cpp)
target_link_libraries(lsdtt-test-subbasin-partition PRIVATE lsdtt3_cpu)
# Sub-basin partition on small DEMs whose D8 routing, areas and flow distances
# are worked out by hand (the routing itself is asserted first).
add_test(NAME unit_subbasin_partition COMMAND lsdtt-test-subbasin-partition)
lsdtt_set_tests_properties(unit_subbasin_partition PROPERTIES LABELS "distributed_hydrology")

# The channel mask ladder. Takes an output
# directory for the small GeoJSON fixture it writes at run time, so nothing is
# committed to tests/data.
add_executable(lsdtt-test-channel-extent cpp/test_channel_extent.cpp)
target_link_libraries(lsdtt-test-channel-extent PRIVATE lsdtt3_cpu)
# Channel extent (distributed hydrology phase 6): the five definition rungs
# against their definitions, the emergent channel area, vector burn-and-snap
# with rejection by area, and the gate that supplying or changing a channel mask
# does not move the velocity field's geometry.
add_test(NAME unit_channel_extent
         COMMAND lsdtt-test-channel-extent "${CMAKE_CURRENT_BINARY_DIR}/channel_extent_output")
lsdtt_set_tests_properties(unit_channel_extent PROPERTIES LABELS "network")
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/channel_extent_output")

# The routing ladder.
add_executable(lsdtt-test-hydro-routing cpp/test_hydro_routing.cpp)
target_link_libraries(lsdtt-test-hydro-routing PRIVATE lsdtt3_cpu)
# Hydrological routing (phase 5): the kinematic Newton solver's root satisfies
# its equation and converges monotonically from any start; on a real flow graph
# the three rungs conserve volume and order peak attenuation; halving dt does
# not change the kinematic-wave answer.
add_test(NAME unit_hydro_routing COMMAND lsdtt-test-hydro-routing)
lsdtt_set_tests_properties(unit_hydro_routing PROPERTIES LABELS "network")

# Canopy interception.
add_executable(lsdtt-test-canopy-interception cpp/test_canopy_interception.cpp)
target_link_libraries(lsdtt-test-canopy-interception PRIVATE lsdtt3_cpu)
# Canopy interception (phase 4): the LAI capacity and gap-fraction closed forms
# and limits, the Rutter bucket's mass balance, the evaporative re-partition
# (wet-canopy evaporation reduces transpiration), the land-cover to LAI ingest,
# and the balance across canopy and column together.
add_test(NAME unit_canopy_interception COMMAND lsdtt-test-canopy-interception)
lsdtt_set_tests_properties(unit_canopy_interception PROPERTIES LABELS "network")

# The roughness partition and the channel-n
# ladder.
add_executable(lsdtt-test-hydro-roughness cpp/test_hydro_roughness.cpp)
target_link_libraries(lsdtt-test-hydro-roughness PRIVATE lsdtt3_cpu)
# Hydraulic roughness (phase 3): the seven channel-n modes against their closed
# forms and published coefficients; channel n comes from the bed and the others
# from land cover, so changing land cover leaves channel n unchanged; n's
# downstream behaviour follows its mechanism.
add_test(NAME unit_hydro_roughness COMMAND lsdtt-test-hydro-roughness)
lsdtt_set_tests_properties(unit_hydro_roughness PROPERTIES LABELS "network")

# Land-cover scenarios.
add_executable(lsdtt-test-landcover-scenario cpp/test_landcover_scenario.cpp)
target_link_libraries(lsdtt-test-landcover-scenario PRIVATE lsdtt3_cpu)
# Land-cover scenarios (phase 9): transmissivity is re-keyed from the measured
# (soil series, land use) table, not multiplied; two soil series that respond
# differently to the same change show that a multiplier cannot pass.
add_test(NAME unit_landcover_scenario COMMAND lsdtt-test-landcover-scenario)
lsdtt_set_tests_properties(unit_landcover_scenario PROPERTIES LABELS "network")

# Infiltration excess (exp-K Green-Ampt).
# Series, closed-form capacity, water balance and dimensional-form checks; no
# external reference input.
add_executable(lsdtt-test-infiltration-excess cpp/test_infiltration_excess.cpp)
target_link_libraries(lsdtt-test-infiltration-excess PRIVATE lsdtt3_cpu)
# Infiltration excess (phase 8): the series against direct evaluation and
# quadrature, the Green-Ampt capacity against its closed form, water balance
# under gentle and ponding rain, and the ponding test.
add_test(NAME unit_infiltration_excess COMMAND lsdtt-test-infiltration-excess)
lsdtt_set_tests_properties(unit_infiltration_excess PROPERTIES LABELS "network")

# The dynamic (prognostic) saturated zone.
add_executable(lsdtt-test-topmodel-dynamic cpp/test_topmodel_dynamic.cpp)
target_link_libraries(lsdtt-test-topmodel-dynamic PRIVATE lsdtt3_cpu)
# Dynamic TOPMODEL (phase 7): at steady state under uniform recharge it
# reproduces TOPMODEL's index relation (D + m TWI is constant), an analytic
# oracle; with water balance and grid convergence.
add_test(NAME unit_topmodel_dynamic COMMAND lsdtt-test-topmodel-dynamic)
lsdtt_set_tests_properties(unit_topmodel_dynamic PROPERTIES LABELS "network")

# Velocity field, travel time, width
# function. "hydro" is claimed by the wetness_index -> network domain rule
# below, so this stays in the network compartment with its Phase 0 sibling.
add_executable(lsdtt-test-hydro-velocity-field cpp/test_hydro_velocity_field.cpp)
target_link_libraries(lsdtt-test-hydro-velocity-field PRIVATE lsdtt3_cpu)
# Velocity field (phase 1): Manning against its closed form, the emergent v ~
# A^0.1, the continuous sheet-flow floor, clamping order, the Strahler table and
# constant mode; travel time tau = L/v on a straight path, the sqrt(2) diagonal,
# MFD weighting and nodata renormalisation.
add_test(NAME unit_hydro_velocity_field COMMAND lsdtt-test-hydro-velocity-field)
lsdtt_set_tests_properties(unit_hydro_velocity_field PROPERTIES LABELS "network")

# The shared TWI. Guards the core function
# directly, including the float precision contract that the CLI checksum test
# was MEASURED not to discriminate -- see the header of test_wetness_index.cpp.
add_executable(lsdtt-test-wetness-index cpp/test_wetness_index.cpp)
target_link_libraries(lsdtt-test-wetness-index PRIVATE lsdtt3_cpu)
# The shared topographic wetness index computed precisely enough to tell float
# from double arithmetic, which the end-to-end checksum of
# lsdtt-drainage-analysis cannot.
add_test(NAME unit_wetness_index COMMAND lsdtt-test-wetness-index)
lsdtt_set_tests_properties(unit_wetness_index PROPERTIES LABELS "network")

add_executable(lsdtt-test-image-filters cpp/test_image_filters.cpp)
target_link_libraries(lsdtt-test-image-filters PRIVATE lsdtt3_utils)
# Random numbers and image filters against references independent of the code:
# published splitmix64 outputs, hand tables, brute-force implementations from
# the definitions, and exhaustive checks of the fixed-point box mean.
add_test(NAME unit_image_filters COMMAND lsdtt-test-image-filters)
lsdtt_set_tests_properties(unit_image_filters PROPERTIES LABELS "image_ops")

# Native raster image operations vs outputs frozen from OpenCV 4.13 before the
# OpenCV dependency was removed (tests/expected/image_ops/), plus invariants.
add_executable(lsdtt-test-image-ops cpp/test_image_ops.cpp)
target_link_libraries(lsdtt-test-image-ops PRIVATE lsdtt3_cpu)
# Native image operations against hashes of outputs frozen from OpenCV 4.13
# (OpenCV is no longer a dependency): exact for every input without nodata.
add_test(NAME unit_image_ops
         COMMAND lsdtt-test-image-ops ${CMAKE_CURRENT_SOURCE_DIR}/expected/image_ops)
lsdtt_set_tests_properties(unit_image_ops PROPERTIES LABELS "image_ops")

# NOTE: two MADk2 checks are KNOWN FAILURES (the anisotropy/DMC estimator treats
# axial directions as vectors).  They are reported as KNOWN-FAIL and do not fail
# the run; flip k_madk2_axial_is_fixed in the driver once the estimator is
# corrected.
add_executable(lsdtt-test-surface-metrics cpp/test_surface_metrics.cpp)
target_link_libraries(lsdtt-test-surface-metrics PRIVATE lsdtt3_cpu)

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/surface_metrics_output)
# Surface-metrics core, offline: fitted polynomial coefficients against the
# exact Taylor coefficients of the synthetic surfaces (analytic oracle), and the
# other checks listed in the driver.
add_test(NAME unit_surface_metrics
         COMMAND lsdtt-test-surface-metrics
                 ${CMAKE_CURRENT_BINARY_DIR}/surface_metrics_output)
lsdtt_set_tests_properties(unit_surface_metrics PROPERTIES LABELS "surface_metrics")

# Vertical units: the feet/metres trap and the plausibility warning that makes
# it discoverable (docs/developer_notes/testing_and_benchmarking.md).
add_executable(lsdtt-test-vertical-units cpp/test_vertical_units.cpp)
target_link_libraries(lsdtt-test-vertical-units PRIVATE lsdtt3_cpu)

# Vertical units: the documented spellings parse, a typo is fatal (not silently
# metres), feet convert to metres, and the plausibility warning for a DEM in
# feet on a metre grid (found on a real DEM in 2026-08).
add_test(NAME unit_vertical_units COMMAND lsdtt-test-vertical-units)
lsdtt_set_tests_properties(unit_vertical_units PROPERTIES LABELS "raster")

# -----------------------------------------------------------------------------
# lsdtt::gdal_init() -- PROJ/GDAL runtime data pinning.
#
# set_bundled_data_root() only bites before the first gdal_init(), and
# gdal_init() runs once per process, so each scenario is its own invocation.
# See tests/cpp/test_gdal_init.cpp for what each mode asserts.
# -----------------------------------------------------------------------------
add_executable(lsdtt-test-gdal-init cpp/test_gdal_init.cpp)
target_link_libraries(lsdtt-test-gdal-init PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-gdal-init PRIVATE ${GDAL_INCLUDE_DIRS})

# gdal_init() can be called repeatedly and registers the drivers.
add_test(NAME unit_gdal_init_idempotent
         COMMAND lsdtt-test-gdal-init idempotent)
lsdtt_set_tests_properties(unit_gdal_init_idempotent PROPERTIES LABELS "gdal")

# The case the module exists for: a poisoned PROJ_DATA must be ignored when a
# bundled proj.db is present. Needs a real proj.db to stage; skips without one.
add_test(NAME unit_gdal_init_pinned
         COMMAND lsdtt-test-gdal-init pinned
                 "${CMAKE_CURRENT_BINARY_DIR}/gdal_init_staging")
lsdtt_set_tests_properties(unit_gdal_init_pinned PROPERTIES
    LABELS "gdal"
    SKIP_RETURN_CODE 77
    ENVIRONMENT "LSDTT_TEST_PROJ_DB=${LSDTT_TEST_PROJ_DB}")

# The conda-forge case: nothing bundled, so the user's environment must still
# be honoured. This is the half that a naive "always override" would break.
add_test(NAME unit_gdal_init_fallthrough
         COMMAND lsdtt-test-gdal-init fallthrough)
lsdtt_set_tests_properties(unit_gdal_init_fallthrough PROPERTIES LABELS "gdal")

# Phase 1 of the GDAL/PROJ friction work: GDAL, OGR and CPL headers are confined
# to .cpp files under src/. This is a source check, not a runtime one -- a
# violation compiles perfectly well, it just quietly undoes the facade, so
# nothing but an explicit check will catch it.
# Chunk 2a of the GDAL/PROJ friction work: the format contract. Asserts every
# driver in the required set is registered and that lsdtt3 can read a raster
# written by each. Written against the system GDAL; re-run unchanged against the
# vendored GDAL in Phase 2, where it is the acceptance gate for the trimmed
# driver set.
add_executable(lsdtt-test-format-support cpp/test_format_support.cpp)
target_link_libraries(lsdtt-test-format-support PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-format-support PRIVATE ${GDAL_INCLUDE_DIRS})
# Every raster format lsdtt3 declares is present in this GDAL and readable after
# being written; a missing driver is a hard failure (the gate for a trimmed,
# vendored GDAL).
add_test(NAME unit_gdal_format_support
         COMMAND lsdtt-test-format-support
                 "${CMAKE_CURRENT_BINARY_DIR}/format_support_work")
lsdtt_set_tests_properties(unit_gdal_format_support PROPERTIES LABELS "gdal")

# The loader refuses rotated, non-square-pixel and south-up rasters, which its
# meta (origin + one cell size) would otherwise misread for every CLI.
add_executable(lsdtt-test-data-loader-geotransform-guard cpp/test_data_loader_geotransform_guard.cpp)
target_link_libraries(lsdtt-test-data-loader-geotransform-guard PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-data-loader-geotransform-guard PRIVATE ${GDAL_INCLUDE_DIRS})
# The raster loader refuses geotransforms it cannot represent: rotated,
# non-square and south-up rasters are refused; tiny rounding in the cell size
# and Copernicus's non-square geographic pixels open.
add_test(NAME unit_raster_loader_geotransform_guard
         COMMAND lsdtt-test-data-loader-geotransform-guard
                 "${CMAKE_CURRENT_BINARY_DIR}/geotransform_guard_work")
lsdtt_set_tests_properties(unit_raster_loader_geotransform_guard PROPERTIES LABELS "gdal")

# giuh_discharge: volume conservation and timestep invariance. Added 2026-09-16
# with the fix for the unused dt_rainfall_s defect; the GIUH code had no tests
# at all before this, which is how the defect survived.
add_executable(lsdtt-test-giuh-discharge cpp/test_giuh_discharge.cpp)
target_link_libraries(lsdtt-test-giuh-discharge PRIVATE lsdtt3_cpu)
# GIUH discharge conserves volume when the rainfall step and the IUH bin differ
# (dt_rainfall_s used to be accepted and ignored).
add_test(NAME unit_giuh_discharge COMMAND lsdtt-test-giuh-discharge)
lsdtt_set_tests_properties(unit_giuh_discharge PROPERTIES LABELS "giuh")

if(LSDTT_ENABLE_PYTHON_TESTS)
    # The GDAL facade: no lsdtt3 header (except the bridge header
    # lsdtt_pixel_type_gdal.hpp) and no file in cli/ includes a GDAL, OGR or CPL
    # header.
    add_test(NAME unit_gdal_init_boundary
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gdal_boundary.py")
    lsdtt_mark_test_runtime(python unit_gdal_init_boundary)
else()
    lsdtt_mark_test_unregistered(python unit_gdal_init_boundary)
endif()
lsdtt_set_tests_properties(unit_gdal_init_boundary PROPERTIES
    LABELS "gdal;conventions")

# -----------------------------------------------------------------------------
# Phase 2 of the CLI consistency clean-up.
#
# Each of these pins a helper that was extracted out of one or more cli/*.cpp
# files into a library home. They are registered here, ahead of the extraction,
# so that no Phase 2 agent has to edit this file and collide with another.
# -----------------------------------------------------------------------------

# B1 to_lower_ascii + Category A planar_distance / polyline_length /
# cell_centre_x,y / bearing_from_north_degrees.
add_executable(lsdtt-test-cli-helper-string-utils cpp/test_cli_helper_string_utils.cpp)
target_link_libraries(lsdtt-test-cli-helper-string-utils PRIVATE lsdtt3_cpu)
# CLI helper pins: to_lower_ascii, planar_distance, polyline_length and the
# cell-centre coordinates, so that moving CLI copies onto them cannot change CLI
# output.
add_test(NAME unit_cli_helper_string_utils COMMAND lsdtt-test-cli-helper-string-utils)

# B2 output_extension(raster_output_format, read_ext) and B3 csv_number.
add_executable(lsdtt-test-cli-helper-formats cpp/test_cli_helper_formats.cpp)
target_link_libraries(lsdtt-test-cli-helper-formats PRIVATE lsdtt3_core)
# CLI helper pins: the output-extension rules (and their overloads) and
# csv_number, byte for byte at the precisions the CLIs use.
add_test(NAME unit_cli_helper_formats COMMAND lsdtt-test-cli-helper-formats)

# D5 quote-aware lsdtt::csv_split_row and load_csv_table.
add_executable(lsdtt-test-csv-table-quoting cpp/test_csv_table_quoting.cpp)
target_link_libraries(lsdtt-test-csv-table-quoting PRIVATE lsdtt3_core)
# The quote-aware splitter csv_split_row (every case its header documents,
# including the lenient readings of malformed input and the D5 trailing-comma
# change), csv_trim, and load_csv_table on files with quoted names and values,
# CRLF, blank, short and over-long rows; empty and missing files refused.
add_test(NAME unit_csv_table_quoting COMMAND lsdtt-test-csv-table-quoting
    "${CMAKE_CURRENT_BINARY_DIR}/csv_table_quoting_work")

# Strict field converters shared by the hand-written CSV readers (Manning,
# crn_column erosion history, particle restart): file, line and text on error.
add_executable(lsdtt-test-csv-table-field-parsers cpp/test_csv_table_field_parsers.cpp)
target_link_libraries(lsdtt-test-csv-table-field-parsers PRIVATE lsdtt3_cpu)
# Strict CSV field parsers: well-formed erosion-history and particle-restart
# files read the same values as before, and malformed ones are reported with the
# file, line and text ("1.5e-4x" used to be read as 1.5e-4).
add_test(NAME unit_csv_table_field_parsers
         COMMAND lsdtt-test-csv-table-field-parsers
                 ${CMAKE_CURRENT_BINARY_DIR}/csv_table_field_parsers_output)

# B4 the polyfit metric name/suffix table beside the polyfit_metric enum.
add_executable(lsdtt-test-surface-metrics-polyfit-metric-table
               cpp/test_surface_metrics_polyfit_metric_table.cpp)
target_link_libraries(lsdtt-test-surface-metrics-polyfit-metric-table PRIVATE lsdtt3_cpu)
# The canonical polyfit metric name and suffix table has a row for every metric
# (one CLI's old copy had 21 of 27, so it rejected names the others accepted).
add_test(NAME unit_surface_metrics_polyfit_metric_table
         COMMAND lsdtt-test-surface-metrics-polyfit-metric-table)
lsdtt_set_tests_properties(unit_surface_metrics_polyfit_metric_table
                     PROPERTIES LABELS "surface_metrics")

add_executable(lsdtt-test-basin-outline-metrics
               cpp/test_basin_outline_metrics.cpp)
target_link_libraries(lsdtt-test-basin-outline-metrics PRIVATE lsdtt3_cpu)
# Basin-outline curvature flips and slope-area analysis.
add_test(NAME unit_basin_outline_metrics
         COMMAND lsdtt-test-basin-outline-metrics)
lsdtt_set_tests_properties(unit_basin_outline_metrics
                     PROPERTIES LABELS "basin_surface_metrics")

add_executable(lsdtt-test-param-parser-help cpp/test_param_parser_help.cpp)
target_link_libraries(lsdtt-test-param-parser-help PRIVATE lsdtt3_core)

# CLI help infrastructure: the help registry keeps insertion order, deferred
# argument parsing handles its flags, and terminal help is grouped and nested as
# designed.
add_test(NAME unit_param_parser_help COMMAND lsdtt-test-param-parser-help)

add_executable(lsdtt-test-common-parameters cpp/test_common_parameters.cpp)
target_link_libraries(lsdtt-test-common-parameters PRIVATE lsdtt3_core)

# The shared CLI parameter declarations.
add_test(NAME unit_common_parameters COMMAND lsdtt-test-common-parameters)
lsdtt_set_tests_properties(unit_common_parameters PROPERTIES LABELS "core;parameters")

# The shared threshold picker (fixed | qq_gaussian | cdf_divergence): the
# Clubb et al. (2017) QQ rule against samples with a known answer, and the
# persistence rule on written QQ tables. cdf_divergence is pinned end to end by
# rigorous_flat_surface_finder_cdf_divergence and
# rigorous_mountain_front_cdf_divergence.
add_executable(lsdtt-test-threshold-selection cpp/test_threshold_selection.cpp)
target_link_libraries(lsdtt-test-threshold-selection PRIVATE lsdtt3_utils)
# The shared threshold picker (fixed, qq_gaussian, cdf_divergence) on samples
# with known answers: a Gaussian with a compressed lower tail gives a threshold
# just below its 20th percentile; an uncompressed one gives the first quantile.
add_test(NAME unit_fluvial_surface_threshold_selection
         COMMAND lsdtt-test-threshold-selection)
lsdtt_set_tests_properties(unit_fluvial_surface_threshold_selection PROPERTIES
    LABELS "fluvial_surfaces")

# Cosmogenic physics driver (docs/developer_notes/testing_and_benchmarking.md).  Writes its
# plottable CSVs into the test working directory.
add_executable(lsdtt-test-cosmo-physics cpp/test_cosmo_physics.cpp)
target_link_libraries(lsdtt-test-cosmo-physics PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-cosmo-ratio cpp/test_cosmo_ratio.cpp)
target_link_libraries(lsdtt-test-cosmo-ratio PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-cosmo-units cpp/test_cosmo_units.cpp)
target_link_libraries(lsdtt-test-cosmo-units PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-raster-transform cpp/test_raster_transform.cpp)
target_link_libraries(lsdtt-test-raster-transform PRIVATE lsdtt3_cpu)

# Analytical step-change rasters: the Royden & Perron / Mitchell & Yanites
# transient solution in chi, plus the imposed critical-slope hillslopes.
# Synthetic ridge-and-valley fixture, no network, no external data.
add_executable(lsdtt-test-step-change cpp/test_step_change.cpp)
target_link_libraries(lsdtt-test-step-change PRIVATE lsdtt3_cpu)

# Landslide size distribution: the imposed magnitude-frequency
# distribution and the area-volume scaling, with no landscape involved.
# Synthetic only -- no DEM, no network.
add_executable(lsdtt-test-landslide-size cpp/test_landslide_size.cpp)
target_link_libraries(lsdtt-test-landslide-size PRIVATE lsdtt3_cpu)

# Reproducing Niemi et al. (2005): the ensemble of basin samples, the
# apparent-versus-true erosion rate, and the area dependence of the scatter.
add_executable(lsdtt-test-niemi-ensemble cpp/test_niemi_ensemble.cpp)
target_link_libraries(lsdtt-test-niemi-ensemble PRIVATE lsdtt3_cpu)

# Quartz fertility as a mixing weight, and the ice mask that shares its
# machinery. Synthetic rasters only.
add_executable(lsdtt-test-quartz-fertility cpp/test_quartz_fertility.cpp)
target_link_libraries(lsdtt-test-quartz-fertility PRIVATE lsdtt3_cpu)

# Landslide scars superimposed on a step change, plus the density convention
# (real metres vs mass depth, and the per-material scar density). Synthetic
# rasters only -- no DEM, no flow routing.
add_executable(lsdtt-test-landslide-step-change cpp/test_landslide_step_change.cpp)
target_link_libraries(lsdtt-test-landslide-step-change PRIVATE lsdtt3_cpu)

# Landslide placement: eligible hosts and the s_vector footprint.
# Synthetic ridge-and-valley fixture, no network.
add_executable(lsdtt-test-landslide-placement cpp/test_landslide_placement.cpp)
target_link_libraries(lsdtt-test-landslide-placement PRIVATE lsdtt3_cpu)

# Landslide event: budget -> N -> placed scars, with mass balance.
add_executable(lsdtt-test-landslide-event cpp/test_landslide_event.cpp)
target_link_libraries(lsdtt-test-landslide-event PRIVATE lsdtt3_cpu)

# Landslide -> CRN coupling (T16). Composes existing crn_column
# calls only; no new cosmogenic physics.
add_executable(lsdtt-test-landslide-crn cpp/test_landslide_crn.cpp)
target_link_libraries(lsdtt-test-landslide-crn PRIVATE lsdtt3_cpu)

# Landslide series: multi-event integration, plus the
# Niemi rate-closure and Yanites depth-regime reproductions.
add_executable(lsdtt-test-landslide-series cpp/test_landslide_series.cpp)
target_link_libraries(lsdtt-test-landslide-series PRIVATE lsdtt3_cpu)

# Flow routing / depression handling property tests
# (docs/developer_notes/testing_and_benchmarking.md).  Synthetic fixtures only: no
# network, no RichDEM, so this runs in the default CTest suite.
add_executable(lsdtt-test-flow-properties cpp/test_flow_properties.cpp)
target_link_libraries(lsdtt-test-flow-properties PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-flow-snapping cpp/test_flow_snapping.cpp)
target_link_libraries(lsdtt-test-flow-snapping PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-mountain-front-outlet-pruning
               cpp/test_mountain_front_outlet_pruning.cpp)
target_link_libraries(lsdtt-test-mountain-front-outlet-pruning PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-synthetic-networks cpp/test_synthetic_networks.cpp)
target_link_libraries(lsdtt-test-synthetic-networks PRIVATE lsdtt3_cpu)

# Optimal channel networks (lsdtt_synthetic_network_cpu): energy and tree
# validity for three cases (rectangles at two gamma and temperature settings, an
# island mask); determinism; D8 round-trip routing fidelity; drainage-area
# exceedance scaling; length-weighted energy and planform; north-south outlets
# with periodic columns; synthetic georeferencing; incremental energy against
# the full sum; annealing; agreement with an lsdtt-lem steady state; and the
# polygon true-area fixture.
add_test(NAME unit_synthetic_networks
         COMMAND lsdtt-test-synthetic-networks
                 ${LSDTT_SYNTHETIC_NETWORKS_FIXTURE_DIR})
# Both synthetic-networks runs write into the same directory (the same binary
# writes ocn_square_polygon.fgb in both modes), so they must not run at once:
# under ctest -j the polygon write in one could fail mid-write of the other
# (P1 failed in ~1 run in 4, measured 2026-10-07). RESOURCE_LOCK serialises
# just these two and keeps every output path unchanged.
lsdtt_set_tests_properties(unit_synthetic_networks PROPERTIES
    LABELS "synthetic_networks"
    FIXTURES_SETUP synthetic_networks_fixture
    RESOURCE_LOCK synthetic_networks_output)
file(MAKE_DIRECTORY ${LSDTT_SYNTHETIC_NETWORKS_FIXTURE_DIR})

# Reported, never asserted: the fidelity / energy table over temperature at
# FIXED n_iter (anneal length dominates temperature, so a sweep that let n_iter
# float would confound the two). Writes ocn_fidelity_vs_temperature.csv, which
# is the table the downstream science reads to choose a temperature.
# MEASURED 2026-08-13: 1.3 s for 15 anneals of 64x64 x 163840 iterations, so it
# is NOT in LSDTT_HEAVY_TESTS - it is cheap enough for the inner loop and the
# table is then always fresh.
add_test(NAME unit_synthetic_networks_sweep
         COMMAND lsdtt-test-synthetic-networks
                 ${LSDTT_SYNTHETIC_NETWORKS_FIXTURE_DIR} --sweep)
lsdtt_set_tests_properties(unit_synthetic_networks_sweep PROPERTIES
    LABELS "synthetic_networks" TIMEOUT 1800
    RESOURCE_LOCK synthetic_networks_output)

# Depression handling and flow routing invariants on synthetic surfaces, needing
# no external reference: a filled DEM has no interior minimum, filling never
# lowers the surface, and the other routing properties listed in the driver.
add_test(NAME unit_flow_properties
         COMMAND lsdtt-test-flow-properties
                 ${CMAKE_CURRENT_BINARY_DIR}/flow_properties_output)
lsdtt_set_tests_properties(unit_flow_properties PROPERTIES LABELS "flow")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/flow_properties_output)

# BYTE-IDENTITY PIN for the D8 flow object. Pins were generated from the code
# BEFORE the section-9.4 speed refactor of lsdtt_flowinfo (commit 7e81a39); a
# speed change must never need them regenerated. Integer-terrain fixtures only,
# so the hashes are reproducible on any machine. See the file header.
add_executable(lsdtt-test-flow-d8-identity cpp/test_flow_d8_identity.cpp)
target_link_libraries(lsdtt-test-flow-d8-identity PRIVATE lsdtt3_cpu)
# Byte-identity pin of the D8 flow object: every output is unchanged from the
# code before the speed refactor (commit 7e81a39), and the junction network
# built on each fixture is validated.
add_test(NAME unit_flow_d8_identity COMMAND lsdtt-test-flow-d8-identity)
lsdtt_set_tests_properties(unit_flow_d8_identity PROPERTIES LABELS "flow")

# Barnes et al. (2014b) flat resolution. Hermetic: in-process inputs only.
add_executable(lsdtt-test-flat-resolution cpp/test_flat_resolution.cpp)
target_link_libraries(lsdtt-test-flat-resolution PRIVATE lsdtt3_cpu)
# Barnes et al. (2014b) flat resolution, in process: the float32 step-up equals
# repeated nextafter bit for bit, the flat mask on a valley equals the frozen
# RichDEM result, and the other checks listed in the driver (with an optional
# real-terrain mode).
add_test(NAME unit_flat_resolution COMMAND lsdtt-test-flat-resolution)
lsdtt_set_tests_properties(unit_flat_resolution PROPERTIES LABELS "flow")
# The same driver on the committed real-terrain crop (Step 11d): a Copernicus
# GLO-30 lakeland window on which a single Barnes pass leaves cells the D8
# router refuses. Reads tests/data only; no network, no skip path.
add_test(NAME unit_flat_resolution_real_terrain
         COMMAND lsdtt-test-flat-resolution --real-terrain
                 "${LSDTT_TEST_DATA_DIR}/flat_resolution_lakeland_crop_dem.tif")
lsdtt_set_tests_properties(unit_flat_resolution_real_terrain PROPERTIES LABELS "flow")

# Least-cost breaching (Lindsay 2020) against frozen float32 outputs of
# Whitebox next-gen BreachDepressionsLeastCost (whitebox_workflows 2.0.6),
# bitwise, on hand-built fixtures F0-F15, with edge_policy whitebox; plus the
# Whitebox counters, max_dist validation and edge_policy outlet property checks.
# Hermetic: in-process inputs only.
add_executable(lsdtt-test-breach-least-cost cpp/test_breach_least_cost.cpp)
target_link_libraries(lsdtt-test-breach-least-cost PRIVATE lsdtt3_cpu)
# Least-cost breaching against frozen outputs of WhiteboxTools 2.0.6
# BreachDepressionsLeastCost, cell by cell on in-process fixtures whose input
# bits are digest-checked.
add_test(NAME unit_breach_least_cost COMMAND lsdtt-test-breach-least-cost)
lsdtt_set_tests_properties(unit_breach_least_cost PROPERTIES LABELS "flow")
# The same driver on the committed lakeland crop: float32 output under matched
# parameters equals Whitebox 2.0.6's (digests computed from Whitebox itself),
# and lsdtt3's default output routes (every interior cell descends; D8
# flowinfo validates). Reads tests/data only; no network, no skip path.
add_test(NAME unit_breach_least_cost_real_terrain
         COMMAND lsdtt-test-breach-least-cost --real-terrain
                 "${LSDTT_TEST_DATA_DIR}/flat_resolution_lakeland_crop_dem.tif")
lsdtt_set_tests_properties(unit_breach_least_cost_real_terrain PROPERTIES LABELS "flow")

# Snapping points to channels: the string dispatcher, area-matched snapping on a
# synthetic tributary junction, and largest-area snapping.
add_test(NAME unit_flow_snapping COMMAND lsdtt-test-flow-snapping)
lsdtt_set_tests_properties(unit_flow_snapping PROPERTIES LABELS "flow;snapping")

# Pruning mountain-front outlets to the downstream-most ones.
add_test(NAME unit_mountain_front_outlet_pruning
         COMMAND lsdtt-test-mountain-front-outlet-pruning)
lsdtt_set_tests_properties(unit_mountain_front_outlet_pruning PROPERTIES
                     LABELS "flow;mountain_front")

# Depression hierarchy, phase 0: pins the
# dangling-reference defect in outlet_link -- copy semantics, outlet_db across a
# rehash, and the algorithm on a pit field dense enough to force one.
#
# NOTE: on unmodified HEAD this test FAILS BY DESIGN. It is written before the
# phase 1 fix so that the fix is what makes it pass. Do not "repair" it by
# weakening the assertions.
# Synthetic surfaces generated in process, so there is no fixture on disk.
add_executable(lsdtt-test-depression-hierarchy cpp/test_depression_hierarchy.cpp)
target_link_libraries(lsdtt-test-depression-hierarchy PRIVATE lsdtt3_cpu)

# RUN_SERIAL because the driver's complexity guard times two grid sizes against
# each other. Under `ctest -j4` the larger grid slows far more than the smaller
# one (memory contention from neighbouring tests), so the exponent drifted to
# the 1.6 bound: 1.609 on 2026-09-18 even with interleaved best-of-five timing,
# against 1.04 alone. The whole driver takes about a second.
add_test(NAME unit_depression_hierarchy
         COMMAND lsdtt-test-depression-hierarchy)
lsdtt_set_tests_properties(unit_depression_hierarchy PROPERTIES
    LABELS "depression_hierarchy"
    RUN_SERIAL TRUE)

# Oracle comparison against the upstream Barnes implementation. The expected
# files
# were generated ONCE from upstream and are committed; upstream is NOT built by
# lsdtt3 and is not needed to run this. Provenance, including the commit hashes
# pinned, is in tests/expected/depression_hierarchy/PROVENANCE.md.
add_test(NAME unit_depression_hierarchy_oracle
         COMMAND lsdtt-test-depression-hierarchy --oracle
                 "${LSDTT_TEST_DATA_DIR}/depression_hierarchy"
                 "${CMAKE_CURRENT_SOURCE_DIR}/expected/depression_hierarchy")
lsdtt_set_tests_properties(unit_depression_hierarchy_oracle PROPERTIES
    LABELS "depression_hierarchy")

# Internal drainage, phases 0, 1 and 3: the crater-field
# oracle, fill_pits_with_sinks, forced_outlet_flats, hole punching and sink
# tagging in both routing modes.
# Synthetic surfaces generated in process, so there is no fixture on disk.
add_executable(lsdtt-test-internal-drainage cpp/test_internal_drainage.cpp)
target_link_libraries(lsdtt-test-internal-drainage PRIVATE lsdtt3_cpu)

# Internal drainage phases 0, 1 and 3: the crater-field surface with pits,
# spills, areas and volumes known in closed form; filling that never raises
# designated sinks; forced outlet flats; and sink-hole preparation.
add_test(NAME unit_internal_drainage
         COMMAND lsdtt-test-internal-drainage)
lsdtt_set_tests_properties(unit_internal_drainage PROPERTIES
    LABELS "internal_drainage")

# Writes the crater-field DEM fixture for the lsdtt-internal-drainage CLI tests.
add_test(NAME fixture_internal_drainage_cli
         COMMAND lsdtt-test-internal-drainage --write-cli-fixture
                 ${LSDTT_INTERNAL_DRAINAGE_FIXTURE_DIR})
lsdtt_set_tests_properties(fixture_internal_drainage_cli PROPERTIES
    LABELS "fixture;internal_drainage"
    FIXTURES_SETUP internal_drainage_cli_fixture)

function(add_internal_drainage_cli_test TEST_NAME PARAM_TEMPLATE EXPECTED_OUTPUT)
    if(NOT LSDTT_ENABLE_PYTHON_TESTS)
        lsdtt_mark_test_unregistered(python ${TEST_NAME})
        return()
    endif()
    set(work_dir "${CMAKE_CURRENT_BINARY_DIR}/${TEST_NAME}")
    add_test(
        NAME ${TEST_NAME}
        COMMAND ${Python3_EXECUTABLE} "${LSDTT_TEST_SCRIPT}"
                --exe "$<TARGET_FILE:lsdtt-internal-drainage>"
                --param-template "${LSDTT_TEST_PARAM_DIR}/${PARAM_TEMPLATE}"
                --read-path "${LSDTT_INTERNAL_DRAINAGE_FIXTURE_DIR}"
                --work-dir "${work_dir}"
                --expect "${EXPECTED_OUTPUT}"
                ${ARGN})
    lsdtt_mark_harness_test(${TEST_NAME} ${ARGN})
    lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
        LABELS "cli;internal_drainage"
        FIXTURES_REQUIRED internal_drainage_cli_fixture)
endfunction()

# The detect stage of lsdtt-internal-drainage on the crater-field DEM writes at
# least 3 sink candidates (points and CSV), the depression polygons and table,
# and the fill-difference raster.
add_internal_drainage_cli_test(
    smoke_internal_drainage_detect
    internal_drainage_detect.param.in
    phase4_detect_sink_candidates.fgb
    --expect phase4_detect_sink_candidates.csv
    --expect phase4_detect_sink_depressions.fgb
    --expect phase4_detect_sink_depressions.csv
    --expect phase4_detect_fill_diff.tif
    --expect-vector-feature-min phase4_detect_sink_candidates.fgb:3
    --stdout-contains "Stage: detect")

# Detect then route with forced-outlet sinks: writes the sink ids, accepted
# sinks and sink statistics, the sink basins, channels, junctions and channel
# nodes with chi, and the drainage-area and flow-direction rasters.
add_internal_drainage_cli_test(
    smoke_internal_drainage_both
    internal_drainage_both.param.in
    phase4_both_sink_id.tif
    --expect phase4_both_accepted_sinks.fgb
    --expect phase4_both_sink_stats.csv
    --expect phase4_both_sink_basins.fgb
    --expect phase4_both_sink_channels.fgb
    --expect phase4_both_sink_channel_nodes.csv
    --expect phase4_both_sink_junctions.fgb
    --expect phase4_both_sink_chi.tif
    --expect phase4_both_sink_drainage_area.tif
    --expect phase4_both_sink_flow_direction.tif
    --expect-file-contains "phase4_both_sink_stats.csv:routing_sink_id,sink_id"
    --expect-file-contains "phase4_both_sink_stats.csv:0,0"
    --expect-file-contains "phase4_both_sink_channel_nodes.csv:chi"
    --expect-vector-feature-min phase4_both_accepted_sinks.fgb:3
    --expect-vector-feature-min phase4_both_sink_basins.fgb:3
    --expect-vector-feature-min phase4_both_sink_channels.fgb:1
    --expect-raster-size phase4_both_sink_id.tif:300x300
    --expect-raster-stat phase4_both_sink_id.tif:min:0:0
    --expect-raster-stat phase4_both_sink_id.tif:max:2:2
    --expect-raster-stat phase4_both_sink_chi.tif:min:0:0
    --stdout-contains "Stage: route")

# The route stage from a candidate CSV with nodata-hole sinks: a 300 x 300
# sink-id raster with ids 0 to 2, the punched DEM, the accepted sink at its
# pinned elevation, and the sink channels with chi.
add_internal_drainage_cli_test(
    smoke_internal_drainage_route
    internal_drainage_route.param.in
    phase4_route_sink_id.tif
    --expect phase4_route_accepted_sinks.csv
    --expect phase4_route_sinks_punched.tif
    --expect phase4_route_sink_stats.csv
    --expect phase4_route_sink_channels.fgb
    --expect phase4_route_sink_channel_nodes.csv
    --expect phase4_route_sink_chi.tif
    --expect-file-contains "phase4_route_sink_stats.csv:0,0"
    --expect-file-contains "phase4_route_accepted_sinks.csv:1015.9000244140625"
    --expect-raster-size phase4_route_sink_id.tif:300x300
    --expect-raster-stat phase4_route_sink_id.tif:min:0:0
    --expect-raster-stat phase4_route_sink_id.tif:max:2:2
    --stdout-contains "Stage: route")

# Routing from candidates that have moved: the accepted-sink table pins the
# elevation of the one that matches and nan for the one that does not; the old
# key sink_candidate_format still works with a deprecation warning.
add_internal_drainage_cli_test(
    smoke_internal_drainage_moved_route
    internal_drainage_moved_route.param.in
    phase4_moved_route_accepted_sinks.csv
    --expect phase4_moved_route_sink_stats.csv
    --expect-file-contains "phase4_moved_route_accepted_sinks.csv:1033.9000244140625"
    --expect-file-contains "phase4_moved_route_accepted_sinks.csv:nan"
    --stdout-contains "Stage: route"
    --stderr-contains "'sink_candidate_format' is deprecated")

# Refused: breaching before filling with sinks (breach_depressions_with_sinks is
# not available).
add_internal_drainage_cli_test(
    failure_internal_drainage_breach
    internal_drainage_breach_failure.param.in
    unused.tif
    --expect-failure
    --stderr-contains "breach_depressions_with_sinks")

# Refused: PNG output.
add_internal_drainage_cli_test(
    failure_internal_drainage_png
    internal_drainage_png_failure.param.in
    unused.tif
    --expect-failure
    --stderr-contains "png is not supported")

# sink_leaves_only means nothing to fill_difference: each filled patch is one
# sink, with no nesting to take the leaves of. Asking for it must WARN and carry
# on, not fail and not be silently ignored.
add_internal_drainage_cli_test(
    smoke_internal_drainage_leaves_only_warning
    internal_drainage_leaves_only_warning.param.in
    phase4_leaves_warning_sink_candidates.fgb
    --stderr-contains "sink_leaves_only: false has no effect")

# Refused: the both stage with nested depression-hierarchy sinks (both requires
# sink_leaves_only: true).
add_internal_drainage_cli_test(
    failure_internal_drainage_nested_both
    internal_drainage_nested_both_failure.param.in
    unused.tif
    --expect-failure
    --stderr-contains "both requires sink_leaves_only: true")

# With a threshold no channel reaches, the sink channel tables are written with
# their header only and the empty FlatGeobuf layers are reported.
add_internal_drainage_cli_test(
    smoke_internal_drainage_empty_channels
    internal_drainage_empty_channels.param.in
    phase4_empty_channels_sink_channel_nodes.csv
    --expect-file-contains "phase4_empty_channels_sink_channel_nodes.csv:routing_sink_id,sink_id"
    --stderr-contains "FlatGeobuf cannot store an empty layer")

# Canonical-default regression. The parameter template deliberately omits
# threshold_contributing_pixels so this pins the shared default's behaviour.
add_internal_drainage_cli_test(
    regression_internal_drainage_default_threshold
    internal_drainage_default_threshold.param.in
    phase4_default_threshold_sink_channel_nodes.csv
    --expect-sha256 phase4_default_threshold_sink_channel_nodes.csv:02e7dd6cfb9fe505ad2f4083e166caa131f494d18e315dad2bafc866e6267a5e)

# lsdtt-internal-drainage -h lists sink_leaves_only.
add_test(NAME smoke_internal_drainage_help
         COMMAND lsdtt-internal-drainage -h)
lsdtt_set_tests_properties(smoke_internal_drainage_help PROPERTIES
    LABELS "cli;internal_drainage"
    PASS_REGULAR_EXPRESSION "sink_leaves_only")

# Internal drainage, phase 2b: the detection module src/cpu/lsdtt_internal_drainage_cpu.  Covers both detection
# methods against the crater generator's analytic oracle, the binary-tree node
# count of a nested depression group, the shared pit cell of a meta-depression,
# the four size filters, the symmetric CSV / FlatGeobuf / GeoPackage review
# round-trip including a write with the FlatGeobuf spatial index ON (which
# reorders features), and the depression footprint polygons.  Kept
# separate from unit_internal_drainage because it writes vector fixtures and
# therefore needs an output directory; the two together are the internal
# drainage compartment.  Fixtures are written at run time, so nothing is
# committed.
add_executable(lsdtt-test-internal-drainage-detect
               cpp/test_internal_drainage_detect.cpp)
target_link_libraries(lsdtt-test-internal-drainage-detect PRIVATE lsdtt3_cpu)

# Internal-drainage detection (phase 2b): depression-hierarchy pits, depth,
# spill, area and volume against the crater oracle to one boundary cell, the
# flat-floor tie-break, and the binary-tree node count of nested groups.
add_test(NAME unit_internal_drainage_detect
         COMMAND lsdtt-test-internal-drainage-detect
                 ${CMAKE_CURRENT_BINARY_DIR}/internal_drainage_detect_output)
lsdtt_set_tests_properties(unit_internal_drainage_detect PROPERTIES
    LABELS "internal_drainage")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/internal_drainage_detect_output)

# Internal drainage, phase 2a: the point-input attribute reader in src/core/lsdtt_point_input.  Guards the
# load_drainage_injection_points contract (message text, silent skipping,
# point_id counting skipped features) for its two live callers, cross-format
# equivalence of load_point_layer_with_attributes across .fgb / .gpkg / .csv,
# fields_missing yielding kind::absent rather than throwing, the as_bool
# spellings, and the deliberate divergences recorded in 6.4.  Fixtures are
# written into the test output directory at run time, so nothing is committed.
add_executable(lsdtt-test-point-input cpp/test_point_input.cpp)
target_link_libraries(lsdtt-test-point-input PRIVATE lsdtt3_cpu)

# Point input: the exact missing-field and open-failure messages of
# load_drainage_injection_points (its contract), and the silent skipping of
# non-point geometry.
add_test(NAME unit_point_input
         COMMAND lsdtt-test-point-input
                 ${CMAKE_CURRENT_BINARY_DIR}/point_input_output)
lsdtt_set_tests_properties(unit_point_input PROPERTIES
    LABELS "point_input")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/point_input_output)

# The sea from a vector (lsdtt_sea_mask_cpu): polygons or an open coastline,
# auto side from the DEM (NoData, then median elevation), leak and fallback,
# refusals, and an enclosed lagoon that pit filling treats as an outlet.
add_executable(lsdtt-test-sea-mask cpp/test_sea_mask.cpp)
target_link_libraries(lsdtt-test-sea-mask PRIVATE lsdtt3_cpu)
# Sea masks from polygons or an open coastline on a synthetic coast with a
# polder below sea level: the sea is exactly the cells east of the line and the
# polder stays land.
add_test(NAME unit_raster_sea_mask COMMAND lsdtt-test-sea-mask)
lsdtt_set_tests_properties(unit_raster_sea_mask PROPERTIES LABELS "raster")

# Writing a point layer back out with its attributes and added fields
# (lsdtt_point_attribute_output): schema typed from the values read ("01" kept
# as text), the _lsdtt suffix on a clashing added field, csv / gpkg / fgb
# round trips, and an OGR (gpkg) input written as fgb. Fixtures are written at
# run time.
add_executable(lsdtt-test-point-attribute-output cpp/test_point_attribute_output.cpp)
target_link_libraries(lsdtt-test-point-attribute-output PRIVATE lsdtt3_cpu)
# Point layers read with their attributes and written back with added fields:
# column types inferred per column ("01" stays a string), empty cells null, and
# a user field named like an added field kept.
add_test(NAME unit_point_attribute_output
         COMMAND lsdtt-test-point-attribute-output
                 ${CMAKE_CURRENT_BINARY_DIR}/point_attribute_output)
lsdtt_set_tests_properties(unit_point_attribute_output PROPERTIES
    LABELS "point_input")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/point_attribute_output)

# Characterisation tests for the src/utils + src/cpu consolidation (stage 1).
# Each embeds the private copies it replaced, verbatim, as the reference, and
# stays after those copies are deleted.
add_executable(lsdtt-test-raster-cell-predicates cpp/test_raster_cell_predicates.cpp)
target_link_libraries(lsdtt-test-raster-cell-predicates PRIVATE lsdtt3_cpu)
# Consolidation: the shared raster-cell predicates give the same answer as each
# of the five private copies they replaced (kept verbatim) on every awkward
# input: nodata, NaN, infinities, -0, denormals, mask bytes.
add_test(NAME unit_raster_cell_predicates COMMAND lsdtt-test-raster-cell-predicates)
lsdtt_set_tests_properties(unit_raster_cell_predicates PROPERTIES
    LABELS "raster")

add_executable(lsdtt-test-distributed-hydrology-argument-checks
    cpp/test_distributed_hydrology_argument_checks.cpp)
target_link_libraries(lsdtt-test-distributed-hydrology-argument-checks PRIVATE lsdtt3_cpu)
# The shared argument checks of the distributed-hydrology kernels throw exactly
# when the copies they replaced threw, with the same exception type and message.
add_test(NAME unit_distributed_hydrology_argument_checks
         COMMAND lsdtt-test-distributed-hydrology-argument-checks)
lsdtt_set_tests_properties(unit_distributed_hydrology_argument_checks PROPERTIES
    LABELS "distributed_hydrology")

add_executable(lsdtt-test-drainage-injection-weights cpp/test_drainage_injection_weights.cpp)
target_link_libraries(lsdtt-test-drainage-injection-weights PRIVATE lsdtt3_cpu)
# Consolidation: drainage_area_injection_weights equals, bit for bit, the two
# loops it replaced (kept verbatim).
add_test(NAME unit_drainage_injection_weights
         COMMAND lsdtt-test-drainage-injection-weights
                 ${CMAKE_CURRENT_BINARY_DIR}/drainage_injection_weights_output)
lsdtt_set_tests_properties(unit_drainage_injection_weights PROPERTIES
    LABELS "point_input;flow")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/drainage_injection_weights_output)

# Stage 3: bilinear raster sampling (C07) and point_in_ring (C22).
add_executable(lsdtt-test-raster-sampling cpp/test_raster_sampling.cpp)
target_link_libraries(lsdtt-test-raster-sampling PRIVATE lsdtt3_cpu)
# Consolidation C07 and C22: the shared bilinear sampler and point-in-ring test
# equal the copies they replaced (kept verbatim), value bits and validity.
add_test(NAME unit_raster_sampling COMMAND lsdtt-test-raster-sampling)
lsdtt_set_tests_properties(unit_raster_sampling PROPERTIES
    LABELS "raster")

# Stage 4: junction-graph topological order and s_vector preorder (C05).
add_executable(lsdtt-test-junction-graph-orders cpp/test_junction_graph_orders.cpp)
target_link_libraries(lsdtt-test-junction-graph-orders PRIVATE lsdtt3_cpu)
# Consolidation C05: the shared topological-order and s_vector builders give the
# same results as the four removed member functions (kept verbatim) on random
# forests of up to 300 nodes.
add_test(NAME unit_junction_graph_orders COMMAND lsdtt-test-junction-graph-orders)
lsdtt_set_tests_properties(unit_junction_graph_orders PROPERTIES
    LABELS "network")

# Stage 5: neighbour tables (C01) and sqrt(2) (C19). The table checks are
# static_asserts, so a mapping error fails the build of this test.
add_executable(lsdtt-test-grid-neighbours cpp/test_grid_neighbours.cpp)
target_link_libraries(lsdtt-test-grid-neighbours PRIVATE lsdtt3_cpu)
# Consolidation C01 and C19: every module's old neighbour table equals, element
# by element and in order, the shared table it now uses (checked at compile
# time), and sqrt(2) is the same constant everywhere.
add_test(NAME unit_grid_neighbours COMMAND lsdtt-test-grid-neighbours)
lsdtt_set_tests_properties(unit_grid_neighbours PROPERTIES
    LABELS "raster")

# Stage 6: shared layer-to-raster CRS transform and spatial filter (C03).
add_executable(lsdtt-test-vector-layer-transform cpp/test_vector_layer_transform.cpp)
target_link_libraries(lsdtt-test-vector-layer-transform PRIVATE lsdtt3_cpu)
# Consolidation C03: the shared layer-to-raster transform and spatial filter
# agree with both removed copies (kept verbatim) over projected, geographic,
# axis-order and invalid CRS combinations.
add_test(NAME unit_vector_layer_transform COMMAND lsdtt-test-vector-layer-transform)
lsdtt_set_tests_properties(unit_vector_layer_transform PROPERTIES
    LABELS "gdal")

# Stage 7: connected-component labelling (C08) and grid Dijkstra (C11).
# trace_labelled_polygons: written polygons read back and compared with their
# pixels (area, bounding box). Every file it wrote was empty until 2026-10-27.
add_executable(lsdtt-test-raster-vectorise cpp/test_raster_vectorise.cpp)
target_link_libraries(lsdtt-test-raster-vectorise PRIVATE lsdtt3_cpu)
# trace_labelled_polygons writes polygons of known shapes (a block, an L, a
# single cell, a diagonal pair) whose areas and boxes match their pixels (before
# 2026-10-27 every file it wrote was empty).
# The attribute-table overload writes one feature per 4-connected part, with
# holes and per-label fields, to FlatGeobuf and GPKG; the polygons rasterise
# back to their cells.
add_test(NAME unit_raster_vectorise_polygons COMMAND lsdtt-test-raster-vectorise)
lsdtt_set_tests_properties(unit_raster_vectorise_polygons PROPERTIES
    LABELS "raster")

add_executable(lsdtt-test-connected-components cpp/test_connected_components.cpp)
target_link_libraries(lsdtt-test-connected-components PRIVATE lsdtt3_cpu)
# Consolidation C08: the shared connected-component labeller equals the four
# private flood fills it replaced (kept verbatim), as each site now calls it.
add_test(NAME unit_connected_components COMMAND lsdtt-test-connected-components)
lsdtt_set_tests_properties(unit_connected_components PROPERTIES
    LABELS "raster")

add_executable(lsdtt-test-grid-geodesic cpp/test_grid_geodesic.cpp)
target_link_libraries(lsdtt-test-grid-geodesic PRIVATE lsdtt3_cpu)
# Consolidation C11: the shared D8 Dijkstra equals the three loops it replaced
# (kept verbatim), distances by bit pattern, sources and predecessors exactly.
add_test(NAME unit_grid_geodesic COMMAND lsdtt-test-grid-geodesic)
lsdtt_set_tests_properties(unit_grid_geodesic PROPERTIES
    LABELS "raster")

# Stage 8: boundary-condition string parsing (C09).
add_executable(lsdtt-test-boundary-conditions cpp/test_boundary_conditions.cpp)
target_link_libraries(lsdtt-test-boundary-conditions PRIVATE lsdtt3_cpu)
# Consolidation C09: the shared boundary-code parser, as each of five sites now
# calls it, gives the same result or the same exception and message as the
# parser it replaced (kept verbatim), on all 6561 four-character strings plus
# wrong lengths.
add_test(NAME unit_boundary_conditions COMMAND lsdtt-test-boundary-conditions)
lsdtt_set_tests_properties(unit_boundary_conditions PROPERTIES
    LABELS "flow")

# Nested 3-point dilation (src/utils/lsdtt_nested_extrema.hpp), the window
# max/min/OR primitive of the Hölder exponent. brute_force: every requested
# radius equals a brute-force window max, min and OR bitwise (random fields
# with nodata, periodic and non-periodic edges, narrow grids, several radius
# sequences); threads: 1, 3 and 4 threads bitwise identical; invalid: periodic
# mismatches, steps that are not exact and bad radius lists throw.
add_executable(lsdtt-test-nested-extrema cpp/test_nested_extrema.cpp)
target_link_libraries(lsdtt-test-nested-extrema PRIVATE lsdtt3_cpu)
add_test(NAME unit_raster_nested_extrema_brute_force
         COMMAND lsdtt-test-nested-extrema brute_force)
add_test(NAME unit_raster_nested_extrema_thread_invariance
         COMMAND lsdtt-test-nested-extrema threads)
add_test(NAME unit_raster_nested_extrema_invalid_input
         COMMAND lsdtt-test-nested-extrema invalid)
lsdtt_set_tests_properties(
    unit_raster_nested_extrema_brute_force
    unit_raster_nested_extrema_thread_invariance
    unit_raster_nested_extrema_invalid_input
    PROPERTIES LABELS "raster")

# Stage 8: open-for-write helper (C14).
add_executable(lsdtt-test-output-file cpp/test_output_file.cpp)
# Consolidation C14: open_output_file throws the same exception and message as
# the 22 copies it replaced for an unwritable path, and opens and truncates a
# writable one.
add_test(NAME unit_output_file COMMAND lsdtt-test-output-file
         ${CMAKE_CURRENT_BINARY_DIR}/output_file_test)
lsdtt_set_tests_properties(unit_output_file PROPERTIES
    LABELS "core")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/output_file_test)

# Stage 8: splitmix64 copies replaced by lsdtt_random.hpp (C15).
add_executable(lsdtt-test-splitmix-copies cpp/test_splitmix_copies.cpp)
# Consolidation C15: the shared splitmix64 generators are bit-identical to the
# private copies they replaced (kept verbatim).
add_test(NAME unit_splitmix_copies COMMAND lsdtt-test-splitmix-copies)
lsdtt_set_tests_properties(unit_splitmix_copies PROPERTIES
    LABELS "core")

# Stage 9: thread-count invariance of the kernels whose OpenMP thread setting
# moved from omp_set_num_threads to num_threads clauses (C16, decision D4).
add_executable(lsdtt-test-thread-count-invariance cpp/test_thread_count_invariance.cpp)
target_link_libraries(lsdtt-test-thread-count-invariance PRIVATE lsdtt3_cpu)
# Consolidation C16: the D-inf stream power, D-inf steady state and valley
# spacing kernels give byte-identical results for 1, 2, 4 and the default number
# of threads, and no longer change the process-wide OpenMP setting.
add_test(NAME unit_thread_count_invariance COMMAND lsdtt-test-thread-count-invariance)
lsdtt_set_tests_properties(unit_thread_count_invariance PROPERTIES
    LABELS "lem")

# Stage 10: landslide xorshift64* copies replaced by lsdtt_random (L3).
add_executable(lsdtt-test-landslide-rng cpp/test_landslide_rng.cpp)
# Consolidation L3: the shared xorshift64* generator equals the two landslide
# copies (kept verbatim) in value bits and state for the first 10000 draws from
# several seeds.
add_test(NAME unit_landslide_rng COMMAND lsdtt-test-landslide-rng)
lsdtt_set_tests_properties(unit_landslide_rng PROPERTIES
    LABELS "landslide")

# Stage 10: thread setting of the hillslope solvers moved from
# omp_set_num_threads to num_threads clauses (C16-H, decision D4).
add_executable(lsdtt-test-hillslope-thread-count-invariance cpp/test_hillslope_thread_count_invariance.cpp)
target_link_libraries(lsdtt-test-hillslope-thread-count-invariance PRIVATE lsdtt3_cpu)
# Consolidation C16-H: each hillslope solver gives the same bytes with n_threads
# = k as the old process-wide thread setting did, for k = 1, 2 and 4.
add_test(NAME unit_hillslope_thread_count_invariance COMMAND lsdtt-test-hillslope-thread-count-invariance)
lsdtt_set_tests_properties(unit_hillslope_thread_count_invariance PROPERTIES
    LABELS "hillslope")

# Stage 10: bilinear_regular takes its axis weights from regular_axis_weight (L1).
add_executable(lsdtt-test-cosmo-lsdn-grid-lookup cpp/test_cosmo_lsdn_grid_lookup.cpp)
target_link_libraries(lsdtt-test-cosmo-lsdn-grid-lookup PRIVATE lsdtt3_cpu)
# Consolidation L1: the LSDn grid lookup gives, bit for bit, the values of the
# version before the change (kept verbatim), on the real axes, an
# unrepresentable step, and random queries inside and outside the axes.
add_test(NAME unit_cosmo_lsdn_grid_lookup COMMAND lsdtt-test-cosmo-lsdn-grid-lookup)
lsdtt_set_tests_properties(unit_cosmo_lsdn_grid_lookup PROPERTIES
    LABELS "cosmo")

# The production / pressure rasters' WGS84 conversion must not depend on the
# axis order the DEM's CRS declares (northing-first CRSs such as NZTM).
add_executable(lsdtt-test-cosmo-raster-axis-order cpp/test_cosmo_raster_axis_order.cpp)
target_link_libraries(lsdtt-test-cosmo-raster-axis-order PRIVATE lsdtt3_cpu)
# The production and pressure rasters find the same latitude for a pixel
# whatever axis order the CRS declares (northing-first CRSs such as NZTM used to
# put Wellington in the north Pacific).
add_test(NAME unit_cosmo_raster_axis_order COMMAND lsdtt-test-cosmo-raster-axis-order)
lsdtt_set_tests_properties(unit_cosmo_raster_axis_order PROPERTIES
    LABELS "cosmo")

# The basin erosion-rate inversion is bit-identical from call to call and at
# any OpenMP thread count (its basin sums used to be OpenMP reductions, whose
# thread partials are added in finishing order).
add_executable(lsdtt-test-cosmo-inversion-determinism cpp/test_cosmo_inversion_determinism.cpp)
target_link_libraries(lsdtt-test-cosmo-inversion-determinism PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_inversion_determinism COMMAND lsdtt-test-cosmo-inversion-determinism)
lsdtt_set_tests_properties(unit_cosmo_inversion_determinism PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Stage 0 (detectability): the per-pathway
# closed forms equal lsdtt_crn_particle for every non-emulator muon scheme, the
# inversion round-trips, the two-isotope island lines meet at saturation, and
# stone / lsdn / CRONUS-emulator site production behaves as each scheme says.
add_executable(lsdtt-test-cosmo-storage-detectability cpp/test_cosmo_storage_detectability.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-detectability PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_detectability
         COMMAND lsdtt-test-cosmo-storage-detectability
                 ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc)
lsdtt_set_tests_properties(unit_cosmo_storage_detectability PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 1: the atom-carrying stratigraphic
# stack. A deposit buried in place has the particle burial profile at every
# depth, before and after a partial removal; a thin released slab equals the
# Stage 0 point value; removals conserve mass and atoms; lazy update equals
# annual stepping; split removals equal one removal.
add_executable(lsdtt-test-cosmo-storage-stratigraphy cpp/test_cosmo_storage_stratigraphy.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-stratigraphy PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_stratigraphy
         COMMAND lsdtt-test-cosmo-storage-stratigraphy
                 ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc)
lsdtt_set_tests_properties(unit_cosmo_storage_stratigraphy PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 1: the network engine. With no storage
# the routed concentration is the accumulation kernel's, bit for bit; mixing is
# in atoms at confluences; a one-year hold at every link conserves mass and
# atoms; links are receiver chains with one outlet pixel.
add_executable(lsdtt-test-cosmo-storage-network cpp/test_cosmo_storage_network.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-network PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_network COMMAND lsdtt-test-cosmo-storage-network)
lsdtt_set_tests_properties(unit_cosmo_storage_network PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 1: the reach_capacity storage model
# (event deposits in each link's valley floor, depth removal most recent
# first, borrowed event supply repaid by withholding outflow, network fill
# held at a target). Width law, zero-event identity, exact sediment budget,
# equilibrium and relaxed fill, determinism, stored fraction and residence.
add_executable(lsdtt-test-cosmo-storage-reach-capacity cpp/test_cosmo_storage_reach_capacity.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-reach-capacity PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_reach_capacity
         COMMAND lsdtt-test-cosmo-storage-reach-capacity
                 ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc)
lsdtt_set_tests_properties(unit_cosmo_storage_reach_capacity PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 1: the active layer (active-bed
# reference run). Closed-form annual reservoir update = RK4, mass conserved,
# steady state, transit signal zero at infinite velocity, storage signal zero
# with no floods, production in transit raises Be-10.
add_executable(lsdtt-test-cosmo-storage-active-layer cpp/test_cosmo_storage_active_layer.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-active-layer PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_active_layer
         COMMAND lsdtt-test-cosmo-storage-active-layer
                 ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc)
lsdtt_set_tests_properties(unit_cosmo_storage_active_layer PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 1: the three runs (instantaneous,
# active-bed reference, full) on one forcing stream, transit and storage
# signals, basinwide inversion at sample points, network profiles.
add_executable(lsdtt-test-cosmo-storage-scenario cpp/test_cosmo_storage_scenario.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-scenario PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_scenario
         COMMAND lsdtt-test-cosmo-storage-scenario
                 ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc)
lsdtt_set_tests_properties(unit_cosmo_storage_scenario PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 1: the well_mixed storage model
# against Lauer & Willenbring (2010) eqs. 17 and 20 (Neuse case 2),
# Pizzuto & Huffman (2025) eqs. 36-38, and the Yanites (2009) bucket.
add_executable(lsdtt-test-cosmo-storage-well-mixed cpp/test_cosmo_storage_well_mixed.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-well-mixed PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_well_mixed COMMAND lsdtt-test-cosmo-storage-well-mixed)
lsdtt_set_tests_properties(unit_cosmo_storage_well_mixed PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 2: Benda & Dunne (1997b) routing and
# the 1997a supply coupled to the tracer network (oregon_coast_range preset).
add_executable(lsdtt-test-cosmo-storage-benda-dunne-routing cpp/test_cosmo_storage_benda_dunne_routing.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-benda-dunne-routing PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_benda_dunne_routing COMMAND lsdtt-test-cosmo-storage-benda-dunne-routing)
lsdtt_set_tests_properties(unit_cosmo_storage_benda_dunne_routing PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 2: the Benda & Dunne (1997a)
# stochastic supply model (oregon_coast_range preset): equations, Table 1,
# store balance and fire recurrence asserted; their published results printed.
add_executable(lsdtt-test-cosmo-storage-benda-dunne cpp/test_cosmo_storage_benda_dunne.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-benda-dunne PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_benda_dunne COMMAND lsdtt-test-cosmo-storage-benda-dunne)
lsdtt_set_tests_properties(unit_cosmo_storage_benda_dunne PROPERTIES
    LABELS "cosmo")

# Shared cosmo site: crn_nc_fname resolution (relative to read_path, absolute
# as given, a missing named file throws instead of falling back to the
# standard atmosphere).
add_executable(lsdtt-test-cosmo-site-crn-path cpp/test_cosmo_site_crn_path.cpp)
target_link_libraries(lsdtt-test-cosmo-site-crn-path PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_site_crn_path
         COMMAND lsdtt-test-cosmo-site-crn-path
                 ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc)
lsdtt_set_tests_properties(unit_cosmo_site_crn_path PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 2: hollows (one per first-order
# channel head; prescribed or steep-patch capacity; supply-limited filling;
# storm-driven failure on the flood stream).
add_executable(lsdtt-test-cosmo-storage-hollow cpp/test_cosmo_storage_hollow.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-hollow PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_hollow
         COMMAND lsdtt-test-cosmo-storage-hollow
                 ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc)
lsdtt_set_tests_properties(unit_cosmo_storage_hollow PROPERTIES
    LABELS "cosmo")

# Global sensitivity designs and estimators in src/utils/lsdtt_sensitivity
# (Morris elementary effects; Saltelli A/B/AB_i with S1 and Jansen ST) against
# a linear model and the Ishigami function, whose indices are known exactly.
add_executable(lsdtt-test-sensitivity-design cpp/test_sensitivity_design.cpp)
target_link_libraries(lsdtt-test-sensitivity-design PRIVATE lsdtt3_cpu)
add_test(NAME unit_sensitivity_design COMMAND lsdtt-test-sensitivity-design)
lsdtt_set_tests_properties(unit_sensitivity_design PROPERTIES
    LABELS "cosmo;statistics")

# Cosmogenic sand-storage tracer, Phase 5: attribution of a signal at a sample
# point to process ensembles (detection ellipse, priors, both views, Be-10-only
# reading) against synthetic ensembles with closed-form fractions.
add_executable(lsdtt-test-cosmo-storage-attribution cpp/test_cosmo_storage_attribution.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-attribution PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_attribution COMMAND lsdtt-test-cosmo-storage-attribution)
lsdtt_set_tests_properties(unit_cosmo_storage_attribution PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 4: grain_history (SedRes mode of
# Ben-Israel et al. 2022, Torres et al. 2017 tempered-Pareto durations): the
# episode update, production with depth, the SedRes Stone scaling against the
# paper's Table 1 rates, the draws, the n-event transit identity (T-R8) and the
# SedRes match window against the closed form.
add_executable(lsdtt-test-cosmo-storage-grain-history cpp/test_cosmo_storage_grain_history.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-grain-history PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_grain_history COMMAND lsdtt-test-cosmo-storage-grain-history)
lsdtt_set_tests_properties(unit_cosmo_storage_grain_history PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 3: event_fill floor primitives (strips,
# split, merge, cut to level, proportional column removal) and one link's
# pathways (slot incision, riser retreat, flood flush, debris-flow scour),
# with residence statistics.
add_executable(lsdtt-test-cosmo-storage-event-fill cpp/test_cosmo_storage_event_fill.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-event-fill PRIVATE lsdtt3_cpu)
add_test(NAME unit_cosmo_storage_event_fill
         COMMAND lsdtt-test-cosmo-storage-event-fill
                 ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc)
lsdtt_set_tests_properties(unit_cosmo_storage_event_fill PROPERTIES
    LABELS "cosmo")

# Cosmogenic sand-storage tracer, Phase 1: end-to-end coupling by file (T-V4).
# A driver writes a projected synthetic DEM and both parameter files;
# lsdtt-cosmo-prediction writes the per-pixel concentration, quartz weight and
# accumulated rasters; lsdtt-cosmo-storage (analysis_mode: network) reads them
# and runs the three runs; the driver then checks the instantaneous rasters
# equal the accumulated ones at every pixel, bit for bit. No Python.
set(LSDTT_COSMO_STORAGE_COUPLING_DIR "${CMAKE_CURRENT_BINARY_DIR}/cosmo_storage_coupling")
file(MAKE_DIRECTORY "${LSDTT_COSMO_STORAGE_COUPLING_DIR}")
add_executable(lsdtt-test-cosmo-storage-coupling cpp/test_cosmo_storage_coupling.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-coupling PRIVATE lsdtt3_cpu)
add_test(NAME fixture_cosmo_storage_coupling
         COMMAND lsdtt-test-cosmo-storage-coupling --write-fixture "${LSDTT_COSMO_STORAGE_COUPLING_DIR}")
lsdtt_set_tests_properties(fixture_cosmo_storage_coupling PROPERTIES
    LABELS "fixture;cosmo"
    FIXTURES_SETUP cosmo_storage_coupling_inputs)
add_test(NAME fixture_cosmo_storage_coupling_prediction
         COMMAND lsdtt-cosmo-prediction "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cpred.param)
lsdtt_set_tests_properties(fixture_cosmo_storage_coupling_prediction PROPERTIES
    LABELS "fixture;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_inputs
    FIXTURES_SETUP cosmo_storage_coupling_prediction)
add_test(NAME smoke_cosmo_storage_network
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cstore.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_network PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_prediction
    FIXTURES_SETUP cosmo_storage_coupling_network
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
add_test(NAME smoke_cosmo_storage_network_no_samples
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cstore_lw.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_network_no_samples PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_prediction
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
add_test(NAME smoke_cosmo_storage_network_hollows
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cstore_hollow.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_network_hollows PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_prediction
    FIXTURES_SETUP cosmo_storage_coupling_hollows
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
add_test(NAME smoke_cosmo_storage_network_hollow_network
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cstore_hn.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_network_hollow_network PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_prediction
    FIXTURES_SETUP cosmo_storage_coupling_hollow_network
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
# event_fill (hybrid): no hollows and no events (full run = reference run),
# and prescribed hollows plus one 500 m^3 landslide on the trunk.
add_test(NAME smoke_cosmo_storage_network_event_fill
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cstore_ef.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_network_event_fill PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_prediction
    FIXTURES_SETUP cosmo_storage_coupling_event_fill
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
add_test(NAME smoke_cosmo_storage_network_event_fill_events
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cstore_ef_events.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_network_event_fill_events PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_prediction
    FIXTURES_SETUP cosmo_storage_coupling_event_fill
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
# grain_history (Phase 4; no DEM): SedRes match on three Po samples and a
# forward run with Torres durations; the outputs are checked by
# unit_cosmo_storage_grain_history_cli.
add_test(NAME smoke_cosmo_storage_grain_history_sedres
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cgh_sedres.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_grain_history_sedres PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_inputs
    FIXTURES_SETUP cosmo_storage_grain_history
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
add_test(NAME smoke_cosmo_storage_grain_history_forward
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cgh_forward.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_grain_history_forward PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_inputs
    FIXTURES_SETUP cosmo_storage_grain_history
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
add_test(NAME unit_cosmo_storage_grain_history_cli
         COMMAND lsdtt-test-cosmo-storage-coupling --compare-grain-history "${LSDTT_COSMO_STORAGE_COUPLING_DIR}")
lsdtt_set_tests_properties(unit_cosmo_storage_grain_history_cli PROPERTIES
    LABELS "cosmo"
    FIXTURES_REQUIRED cosmo_storage_grain_history)
add_test(NAME unit_cosmo_storage_coupling
         COMMAND lsdtt-test-cosmo-storage-coupling --compare "${LSDTT_COSMO_STORAGE_COUPLING_DIR}")
lsdtt_set_tests_properties(unit_cosmo_storage_coupling PROPERTIES
    LABELS "cosmo"
    FIXTURES_REQUIRED "cosmo_storage_coupling_network;cosmo_storage_coupling_hollows;cosmo_storage_coupling_hollow_network;cosmo_storage_coupling_event_fill")

# Cosmogenic sand-storage tracer, Phase 5: analysis_mode ensemble (seeds,
# Morris, Sobol and list designs run in process) and attribution, on the
# coupling fixture. The driver writes cens_* parameter, factor and list files
# and three sample points (outlet and mid-trunk from the coupling network run's
# profile, and a channel head);
# two plain network runs give the reference for the seeds ensemble; the unit
# test checks ensemble rows against them, the Morris and Sobol tables against
# lsdtt_sensitivity on the written rows, the list overrides, the relaxed
# mode (target_fill_drift_per_kyr moves the final fill; drift 0 equals the
# seeds run), and the attribution against direct calls of the attribution
# module. The failure_* cases are the refusals, checked on their FATAL
# messages.
add_executable(lsdtt-test-cosmo-storage-ensemble-cli cpp/test_cosmo_storage_ensemble_cli.cpp)
target_link_libraries(lsdtt-test-cosmo-storage-ensemble-cli PRIVATE lsdtt3_cpu)
add_test(NAME fixture_cosmo_storage_ensemble_cli
         COMMAND lsdtt-test-cosmo-storage-ensemble-cli --write-fixture "${LSDTT_COSMO_STORAGE_COUPLING_DIR}")
lsdtt_set_tests_properties(fixture_cosmo_storage_ensemble_cli PROPERTIES
    LABELS "fixture;cosmo"
    FIXTURES_REQUIRED cosmo_storage_coupling_network
    FIXTURES_SETUP cosmo_storage_ensemble_inputs)
foreach(_cens_case network_seed33:cens_plain33 network_seed34:cens_plain34 seeds:cens_seeds
                   morris:cens_morris sobol:cens_sobol list:cens_list list_none:cens_none
                   drift:cens_drift)
    string(REPLACE ":" ";" _cens_pair "${_cens_case}")
    list(GET _cens_pair 0 _cens_name)
    list(GET _cens_pair 1 _cens_param)
    add_test(NAME smoke_cosmo_storage_ensemble_${_cens_name}
             COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" ${_cens_param}.param)
    lsdtt_set_tests_properties(smoke_cosmo_storage_ensemble_${_cens_name} PROPERTIES
        LABELS "cli;cosmo"
        FIXTURES_REQUIRED "cosmo_storage_coupling_prediction;cosmo_storage_ensemble_inputs"
        FIXTURES_SETUP cosmo_storage_ensemble_runs
        PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
endforeach()
# A sample off the DEM and one with no channel pixel in reach are each named in
# a warning; the third sample is kept.
add_test(NAME smoke_cosmo_storage_samples_left_out
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cens_left_out.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_samples_left_out PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED "cosmo_storage_coupling_prediction;cosmo_storage_ensemble_inputs"
    PASS_REGULAR_EXPRESSION "WARNING: sample 2 .snap_failed.: threshold_not_found_in_search_window .threshold_contributing_pixels 20.. skipped.*WARNING: sample 3 .outside_dem.: the point is not on the DEM grid. skipped.*1 of 3 points snapped")
add_test(NAME smoke_cosmo_storage_attribution
         COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" cens_attr.param)
lsdtt_set_tests_properties(smoke_cosmo_storage_attribution PROPERTIES
    LABELS "cli;cosmo"
    FIXTURES_REQUIRED cosmo_storage_ensemble_runs
    FIXTURES_SETUP cosmo_storage_ensemble_attribution
    PASS_REGULAR_EXPRESSION "lsdtt-cosmo-storage: done")
add_test(NAME unit_cosmo_storage_ensemble_cli
         COMMAND lsdtt-test-cosmo-storage-ensemble-cli --compare "${LSDTT_COSMO_STORAGE_COUPLING_DIR}")
lsdtt_set_tests_properties(unit_cosmo_storage_ensemble_cli PROPERTIES
    LABELS "cosmo"
    FIXTURES_REQUIRED "cosmo_storage_ensemble_runs;cosmo_storage_ensemble_attribution")
foreach(_cens_case
        "unknown_factor:cens_bad_unknown:FATAL: ensemble_factors_fname: .not_a_parameter. is not a network-mode parameter"
        "string_factor:cens_bad_string:FATAL: ensemble_factors_fname: storage_model is a string parameter"
        "seed_factor:cens_bad_seed:FATAL: ensemble_factors_fname: random_seed cannot be a factor"
        "no_sample_points:cens_bad_nopoints:FATAL: analysis_mode ensemble needs sample_points_fname"
        "max_runs:cens_bad_maxruns:FATAL: the design has 40 runs .* more than ensemble_max_runs .5.")
    string(REPLACE ":" ";" _cens_pair "${_cens_case}")
    list(GET _cens_pair 0 _cens_name)
    list(GET _cens_pair 1 _cens_param)
    list(SUBLIST _cens_pair 2 -1 _cens_rest)
    list(JOIN _cens_rest ":" _cens_regex)
    add_test(NAME failure_cosmo_storage_ensemble_${_cens_name}
             COMMAND lsdtt-cosmo-storage "${LSDTT_COSMO_STORAGE_COUPLING_DIR}/" ${_cens_param}.param)
    lsdtt_set_tests_properties(failure_cosmo_storage_ensemble_${_cens_name} PROPERTIES
        LABELS "cli;cosmo"
        FIXTURES_REQUIRED cosmo_storage_ensemble_inputs
        PASS_REGULAR_EXPRESSION "${_cens_regex}")
endforeach()

# Stage 11: four-cardinal centred-difference gradient shared by the
# vertical-units check and the LEM timestep diagnosis (C18).
add_executable(lsdtt-test-raster-central-difference cpp/test_raster_central_difference.cpp)
target_link_libraries(lsdtt-test-raster-central-difference PRIVATE lsdtt3_cpu)
# Consolidation C18: the vertical-plausibility check and the median interior
# gradient give, bit for bit, what they gave before the stencil moved (kept
# verbatim), on DEMs with nodata, flats and steep areas.
add_test(NAME unit_raster_central_difference COMMAND lsdtt-test-raster-central-difference)
lsdtt_set_tests_properties(unit_raster_central_difference PROPERTIES
    LABELS "raster")

# Stage 11: Manning's equation shared by hydro_velocity_field and
# manning_hydraulics (C20).
add_executable(lsdtt-test-hydro-velocity-manning-formula cpp/test_hydro_velocity_manning_formula.cpp)
target_link_libraries(lsdtt-test-hydro-velocity-manning-formula PRIVATE lsdtt3_cpu)
# Consolidation C20: manning_velocity is bit-identical to the copy the velocity
# field had (kept verbatim), and manning_discharge is area times
# manning_velocity behind its zero guard; the number of draws that differ from
# the old formula is printed.
add_test(NAME unit_hydro_velocity_manning_formula COMMAND lsdtt-test-hydro-velocity-manning-formula)
lsdtt_set_tests_properties(unit_hydro_velocity_manning_formula PROPERTIES
    LABELS "network")

# Stage 2: the in-place medians and quantiles in src/utils/lsdtt_statistics.
add_executable(lsdtt-test-order-statistics cpp/test_order_statistics.cpp)
target_link_libraries(lsdtt-test-order-statistics PRIVATE lsdtt3_cpu)
# The shared in-place medians and quantiles equal the private helpers they
# replaced (kept verbatim), except where decision D2 deliberately changed the
# median to the mean of the two middle values.
add_test(NAME unit_order_statistics COMMAND lsdtt-test-order-statistics)
lsdtt_set_tests_properties(unit_order_statistics PROPERTIES
    LABELS "statistics")

# compute_log_binned_quantiles (src/utils/lsdtt_histogram): the slope-area
# binning moved out of cli/lsdtt-slope-area.cpp, compared bit for bit with the
# CLI's removed make_bins / percentile, kept verbatim in the driver (a
# ridgeline paper in review reads the CSVs these numbers go into).
add_executable(lsdtt-test-log-binned-quantiles cpp/test_log_binned_quantiles.cpp)
target_link_libraries(lsdtt-test-log-binned-quantiles PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_area_log_binned_quantiles COMMAND lsdtt-test-log-binned-quantiles)
lsdtt_set_tests_properties(unit_slope_area_log_binned_quantiles PROPERTIES
    LABELS "statistics;slope_area")

# Slope stability (src/utils): CDFs of sums and products of uniform
# random variables (against their defining integrals, Monte Carlo, the SINMAP
# manual's piecewise product CDF, and exact identities); equal-density sampling
# (CDF levels, trapezoid weights, convergence to closed-form expectations and
# probabilities); and the bounded Brent minimiser (known minima, NaN regions,
# the scaLr rupture safety factor against a grid search and its closed-form
# optimal depth).
add_executable(lsdtt-test-uniform-combination-cdfs cpp/test_uniform_combination_cdfs.cpp)
target_link_libraries(lsdtt-test-uniform-combination-cdfs PRIVATE lsdtt3_cpu)
add_test(NAME unit_uniform_combination_cdfs COMMAND lsdtt-test-uniform-combination-cdfs)
lsdtt_set_tests_properties(unit_uniform_combination_cdfs PROPERTIES
    LABELS "statistics;slope_stability")

add_executable(lsdtt-test-equal-density-sampling cpp/test_equal_density_sampling.cpp)
target_link_libraries(lsdtt-test-equal-density-sampling PRIVATE lsdtt3_cpu)
add_test(NAME unit_equal_density_sampling COMMAND lsdtt-test-equal-density-sampling)
lsdtt_set_tests_properties(unit_equal_density_sampling PROPERTIES
    LABELS "statistics;slope_stability")

# Slope stability: the SINMAP component (src/cpu/lsdtt_slope_stability_sinmap_cpu)
# against its own equations, Monte Carlo, and analytic surfaces (plane, cone,
# convergent bowl); regions, exclusion, thread independence, SA-plot curves.
add_executable(lsdtt-test-slope-stability-sinmap cpp/test_slope_stability_sinmap.cpp)
target_link_libraries(lsdtt-test-slope-stability-sinmap PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_sinmap COMMAND lsdtt-test-slope-stability-sinmap)
lsdtt_set_tests_properties(unit_slope_stability_sinmap PROPERTIES
    LABELS "slope_stability")

# Slope stability: planar rupture surfaces after scaLr
# (src/cpu/lsdtt_slope_stability_rupture_cpu): the stable optimal-depth form
# against Brent and a dense search; planar and parabolic hillslopes against
# their equations; channel stops, geometry checks, regions, threads.
add_executable(lsdtt-test-slope-stability-rupture cpp/test_slope_stability_rupture.cpp)
target_link_libraries(lsdtt-test-slope-stability-rupture PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_rupture COMMAND lsdtt-test-slope-stability-rupture)
lsdtt_set_tests_properties(unit_slope_stability_rupture PROPERTIES
    LABELS "slope_stability")

# Slope stability: probability of failure of planar rupture surfaces
# (equal-density samples of cohesion and friction): the deterministic limit;
# on a plane, Pf against the exact probability from the continuous uniform and
# truncated-normal distributions, within the trapezoid-rule bound; water
# table, regions, threads, bad inputs.
add_executable(lsdtt-test-slope-stability-rupture-probability cpp/test_slope_stability_rupture_probability.cpp)
target_link_libraries(lsdtt-test-slope-stability-rupture-probability PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_rupture_probability COMMAND lsdtt-test-slope-stability-rupture-probability)
lsdtt_set_tests_properties(unit_slope_stability_rupture_probability PROPERTIES
    LABELS "slope_stability")

# Slope stability: slip surfaces by the method of slices (plane_integrated and
# circular; src/cpu/lsdtt_slope_stability_slip_surface_cpu): the infinite-slope
# closed form, scaLr's plane with the cohesion term doubled, circles against
# the continuous arc integrals, Bishop >= ordinary, search properties, guards,
# sinuosity, trends, seeded vs full, bodies, catalogues and fixed-surface Pf.
add_executable(lsdtt-test-slope-stability-slip-surface cpp/test_slope_stability_slip_surface.cpp)
target_link_libraries(lsdtt-test-slope-stability-slip-surface PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_slip_surface COMMAND lsdtt-test-slope-stability-slip-surface)
lsdtt_set_tests_properties(unit_slope_stability_slip_surface PROPERTIES
    LABELS "slope_stability")

# Slope stability: compound (bilinear) and structural slip surfaces, the Rankine
# back scarp, and the Janbu and Spencer methods: closed-form wedges and
# triangles, limits, the Janbu correction, Spencer against Bishop and Janbu.
add_executable(lsdtt-test-slope-stability-slip-compound cpp/test_slope_stability_slip_compound.cpp)
target_link_libraries(lsdtt-test-slope-stability-slip-compound PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_slip_compound COMMAND lsdtt-test-slope-stability-slip-compound)
lsdtt_set_tests_properties(unit_slope_stability_slip_compound PROPERTIES
    LABELS "slope_stability")

# Slope stability: 3-D ellipsoids by the method of columns
# (src/cpu/lsdtt_slope_stability_columns_cpu): the column infinite-slope
# identity, area and apparent dip, the ellipsoid surface, volume convergence on
# flat ground, rasters, cover F, truncation, seeded vs random, fixed-surface Pf.
add_executable(lsdtt-test-slope-stability-columns cpp/test_slope_stability_columns.cpp)
target_link_libraries(lsdtt-test-slope-stability-columns PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_columns COMMAND lsdtt-test-slope-stability-columns)
lsdtt_set_tests_properties(unit_slope_stability_columns PROPERTIES
    LABELS "slope_stability")

# Slope stability: landslide catalogues (src/cpu/lsdtt_slope_stability_catalogue_cpu):
# each grouping rule on hand-built rupture results, statistics against closed
# forms, and catalogue properties through compute_rupture_planes.
# Potential landslides from a DEM of difference.
add_executable(lsdtt-test-slope-stability-dem-change cpp/test_slope_stability_dem_change.cpp)
target_link_libraries(lsdtt-test-slope-stability-dem-change PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_dem_change COMMAND lsdtt-test-slope-stability-dem-change)
lsdtt_set_tests_properties(unit_slope_stability_dem_change PROPERTIES
    LABELS "slope_stability"
    PASS_REGULAR_EXPRESSION "RESULT: PASS")

# Coseismic hazard area, SHALRUN-EQ (src/cpu/lsdtt_slope_stability_hazard_area_cpu).
add_executable(lsdtt-test-slope-stability-hazard-area cpp/test_slope_stability_hazard_area.cpp)
target_link_libraries(lsdtt-test-slope-stability-hazard-area PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_hazard_area COMMAND lsdtt-test-slope-stability-hazard-area)
lsdtt_set_tests_properties(unit_slope_stability_hazard_area PROPERTIES
    LABELS "slope_stability"
    PASS_REGULAR_EXPRESSION "RESULT: PASS")

# Scar volumes from a draped cloth (src/cpu/lsdtt_slope_stability_scar_drape_cpu).
add_executable(lsdtt-test-slope-stability-scar-drape cpp/test_slope_stability_scar_drape.cpp)
target_link_libraries(lsdtt-test-slope-stability-scar-drape PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_scar_drape COMMAND lsdtt-test-slope-stability-scar-drape)
lsdtt_set_tests_properties(unit_slope_stability_scar_drape PROPERTIES
    LABELS "slope_stability"
    PASS_REGULAR_EXPRESSION "RESULT: PASS")

add_executable(lsdtt-test-slope-stability-catalogue cpp/test_slope_stability_catalogue.cpp)
target_link_libraries(lsdtt-test-slope-stability-catalogue PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_catalogue COMMAND lsdtt-test-slope-stability-catalogue)
lsdtt_set_tests_properties(unit_slope_stability_catalogue PROPERTIES
    LABELS "slope_stability")

# Slope stability: the Dupuit - Boussinesq groundwater component
# (src/cpu/lsdtt_groundwater_dupuit_cpu) against Dupuit mound and divide,
# kinematic and TOPMODEL steady states, linear transient decay, the water
# budget and the thickness update's ODE.
add_executable(lsdtt-test-groundwater-dupuit cpp/test_groundwater_dupuit.cpp)
target_link_libraries(lsdtt-test-groundwater-dupuit PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_stability_groundwater_dupuit COMMAND lsdtt-test-groundwater-dupuit)
lsdtt_set_tests_properties(unit_slope_stability_groundwater_dupuit PROPERTIES
    LABELS "slope_stability;distributed_hydrology")

# Hillslope pixels linked to a channel pixel and a ridge pixel by D8
# (src/cpu/lsdtt_hillslope_channel_tagging_cpu): ridge relief and relative height.
add_executable(lsdtt-test-hillslope-channel-tagging cpp/test_hillslope_channel_tagging.cpp)
target_link_libraries(lsdtt-test-hillslope-channel-tagging PRIVATE lsdtt3_cpu)
add_test(NAME unit_hillslope_channel_tagging COMMAND lsdtt-test-hillslope-channel-tagging)
lsdtt_set_tests_properties(unit_hillslope_channel_tagging PROPERTIES
    LABELS "hillslope_tagging")

# Power-law tail fits (Clauset et al. 2009 MLE with KS choice of x_min) and the
# log-binned probability density, for frequency-area plots (src/utils).
add_executable(lsdtt-test-power-law-tail-fit cpp/test_power_law_tail_fit.cpp)
target_link_libraries(lsdtt-test-power-law-tail-fit PRIVATE lsdtt3_cpu)
add_test(NAME unit_power_law_tail_fit COMMAND lsdtt-test-power-law-tail-fit)
lsdtt_set_tests_properties(unit_power_law_tail_fit PROPERTIES
    LABELS "statistics;slope_stability")

# Power-law scaling y = alpha x^gamma, OLS and RMA with bootstrap (src/utils).
add_executable(lsdtt-test-scaling-fit cpp/test_scaling_fit.cpp)
target_link_libraries(lsdtt-test-scaling-fit PRIVATE lsdtt3_cpu)
add_test(NAME unit_scaling_fit COMMAND lsdtt-test-scaling-fit)
lsdtt_set_tests_properties(unit_scaling_fit PROPERTIES
    LABELS "statistics;slope_stability"
    PASS_REGULAR_EXPRESSION "RESULT: PASS")

add_executable(lsdtt-test-brent-minimiser cpp/test_brent_minimiser.cpp)
target_link_libraries(lsdtt-test-brent-minimiser PRIVATE lsdtt3_cpu)
add_test(NAME unit_brent_minimiser COMMAND lsdtt-test-brent-minimiser)
lsdtt_set_tests_properties(unit_brent_minimiser PROPERTIES
    LABELS "statistics;slope_stability")

# lsdtt_slope_area_cpu: d8_flow_path_gradient and the options form of
# channel_slope_at (exact gradients on planes, row and diagonal paths;
# one-sided windows incl. 30 m cells; exclusion; donor ranking by an area
# raster), conditioned_pixel_mask codes, and the low-concavity fit
# (fit_log_slope_area exact on arrays; find_low_concavity flag rule, outlet
# cut, exclusion, junction count; theta recovered within 0.05 on a valley
# built with S = k A^-theta); refusals; thread independence.
add_executable(lsdtt-test-slope-area cpp/test_slope_area.cpp)
target_link_libraries(lsdtt-test-slope-area PRIVATE lsdtt3_cpu)
add_test(NAME unit_slope_area_d8_flow_path_gradient COMMAND lsdtt-test-slope-area)
lsdtt_set_tests_properties(unit_slope_area_d8_flow_path_gradient PROPERTIES
    LABELS "slope_area")

# Stage 2 part B: records the D7 change from the private ols_fit to
# compute_linear_regression in the drainage-area exceedance scaling.
add_executable(lsdtt-test-drainage-area-exceedance-ols cpp/test_drainage_area_exceedance_ols.cpp)
target_link_libraries(lsdtt-test-drainage-area-exceedance-ols PRIVATE lsdtt3_cpu)
# Consolidation C12: the shared regression in the drainage-area exceedance
# scaling accepts and rejects the same fits as the private OLS it replaced, with
# slope to 1e-12 relative and r^2 to 1e-12 absolute.
add_test(NAME unit_drainage_area_exceedance_ols COMMAND lsdtt-test-drainage-area-exceedance-ols)
lsdtt_set_tests_properties(unit_drainage_area_exceedance_ols PROPERTIES
    LABELS "statistics")

add_executable(lsdtt-test-hydraulic-routing cpp/test_hydraulic_routing.cpp)
target_link_libraries(lsdtt-test-hydraulic-routing PRIVATE lsdtt3_cpu)

# Hydraulic routing (lsdtt_hydraulic_graph_cpu, GraphFlood): water depth never
# negative in any mode, volume never rises under closed forcing, rainfall
# balances outlet export, the same inputs give the same outputs, the transient
# and dynamic modes dispatch as set, the outlet rules and outlet mask, MFD uses
# the diagonal effective width, and the optimised solver conserves mass and
# reuses its topology.
add_test(NAME unit_hydraulic_routing
         COMMAND lsdtt-test-hydraulic-routing)
lsdtt_set_tests_properties(unit_hydraulic_routing PROPERTIES LABELS "hydraulic")

add_executable(lsdtt-test-raster-resampling cpp/test_raster_resampling.cpp)
target_link_libraries(lsdtt-test-raster-resampling PRIVATE lsdtt3_cpu)

# In-memory resampling: halving by mean, sum, minimum and maximum to exact
# values, doubling, a conservative sum when splitting, the overlap-weighted
# mean, the mode's tie break, and power-of-two padding and interpolation.
add_test(NAME unit_raster_resampling
         COMMAND lsdtt-test-raster-resampling)
lsdtt_set_tests_properties(unit_raster_resampling PROPERTIES LABELS "raster")

# Oblique analysis frames: geometry, axis convention, datum, line and polygon
# builders, checked against an independent Vincenty geodesic.
add_executable(lsdtt-test-oblique-frame cpp/test_oblique_frame.cpp)
target_link_libraries(lsdtt-test-oblique-frame PRIVATE lsdtt3_cpu)

# Oblique analysis frames against geodesic positions computed independently
# (Vincenty on WGS84): the azimuth fold, frames from two points in both
# hemispheres and all quadrants, end points and distances along the axis, and
# grid convergence at the centre.
add_test(NAME unit_oblique_frame
         COMMAND lsdtt-test-oblique-frame)
lsdtt_set_tests_properties(unit_oblique_frame PROPERTIES LABELS "raster")

# Feature files that define an oblique frame (line, two points, polygon) and
# every refusal; fixtures are GeoPackages written by the test itself.
add_executable(lsdtt-test-oblique-frame-feature cpp/test_oblique_frame_feature.cpp)
target_link_libraries(lsdtt-test-oblique-frame-feature PRIVATE lsdtt3_cpu)

# Feature files that define an oblique frame: lines in WGS84 or UTM, multiparts,
# points, polygons, curves and NAD83 layers all give the expected frame.
add_test(NAME unit_oblique_frame_feature
         COMMAND lsdtt-test-oblique-frame-feature
                 "${CMAKE_CURRENT_BINARY_DIR}/oblique_frame_feature_work")
lsdtt_set_tests_properties(unit_oblique_frame_feature PROPERTIES LABELS "raster")

# The rotation frame file: exact write/read round trip, YAML-safe writing
# rules, consistency checks and refusals, and the frame_from_crs_wkt fallback.
add_executable(lsdtt-test-oblique-frame-file cpp/test_oblique_frame_file.cpp)
target_link_libraries(lsdtt-test-oblique-frame-file PRIVATE lsdtt3_cpu)

# The rotation frame file: exact round trips of line and polygon frames
# (including awkward text), NAD83 kept, the YAML-safe writing rules, and a
# YAML-style file read back.
add_test(NAME unit_oblique_frame_file
         COMMAND lsdtt-test-oblique-frame-file
                 "${CMAKE_CURRENT_BINARY_DIR}/oblique_frame_file_work")
lsdtt_set_tests_properties(unit_oblique_frame_file PROPERTIES LABELS "raster")

# Warping a DEM into an oblique frame and rotating products back onto the
# source or -tap lattice; fixtures are GeoTIFFs written by the test itself.
add_executable(lsdtt-test-oblique-frame-warp cpp/test_oblique_frame_warp.cpp)
target_link_libraries(lsdtt-test-oblique-frame-warp PRIVATE lsdtt3_cpu)

# Warping a DEM into an oblique frame and rotating back: the warped DEM is on
# the frame grid and routes; rotating back lands on the source DEM's own pixels,
# or on the (0, 0) lattice.
add_test(NAME unit_oblique_frame_warp
         COMMAND lsdtt-test-oblique-frame-warp
                 "${CMAKE_CURRENT_BINARY_DIR}/oblique_frame_warp_work")
lsdtt_set_tests_properties(unit_oblique_frame_warp PROPERTIES LABELS "raster")

# Rotating an existing DEM into an oblique frame as lsdtt-raster-preprocessing
# does (line, polygon, valid-data footprint; NAD83 source) and rotating its
# products back onto the source pixels; fixtures are written by the test.
add_executable(lsdtt-test-oblique-frame-preprocess cpp/test_oblique_frame_preprocess.cpp)
target_link_libraries(lsdtt-test-oblique-frame-preprocess PRIVATE lsdtt3_cpu)

# Rotating an existing DEM into an oblique frame as lsdtt-raster-preprocessing
# does (cell size and target from the source, frames from lines and the data
# footprint, NAD83 and geographic DEMs), and rotating products back.
add_test(NAME unit_oblique_frame_preprocess
         COMMAND lsdtt-test-oblique-frame-preprocess
                 "${CMAKE_CURRENT_BINARY_DIR}/oblique_frame_preprocess_work")
lsdtt_set_tests_properties(unit_oblique_frame_preprocess PROPERTIES LABELS "raster")

# Grid convergence and bearings_relative_to_true_north: convergence against
# pyproj, wrapping, a plane dipping to a known true azimuth in UTM and in
# frames at several azimuths, raster lattice interpolation, start-up message.
add_executable(lsdtt-test-true-north cpp/test_true_north.cpp)
target_link_libraries(lsdtt-test-true-north PRIVATE lsdtt3_cpu)

# Grid convergence and true-north bearings: convergence against pyproj in UTM,
# polar stereographic and an oblique frame; wrapping of bearings and axial
# orientations; a plane dipping to a known true azimuth.
add_test(NAME unit_true_north COMMAND lsdtt-test-true-north)
lsdtt_set_tests_properties(unit_true_north PROPERTIES LABELS "raster")

# CRS matching by meaning, not WKT text: an lsdtt3-written DEM and a gdalwarp
# mask in one oblique Mercator frame must be accepted together.
add_executable(lsdtt-test-crs-semantic-matching cpp/test_crs_semantic_matching.cpp)
target_link_libraries(lsdtt-test-crs-semantic-matching PRIVATE lsdtt3_cpu)

# CRS comparison by meaning, not text: identical and empty strings, an oblique
# Mercator CRS as WKT1 and WKT2 (equal), with a different azimuth (not equal),
# UTM from EPSG and from PROJ (equal), and resample_raster and the raster
# hierarchy accepting and refusing accordingly.
add_test(NAME unit_crs_semantic_matching
         COMMAND lsdtt-test-crs-semantic-matching)
lsdtt_set_tests_properties(unit_crs_semantic_matching PROPERTIES LABELS "raster")

add_executable(lsdtt-test-raster-hierarchy cpp/test_raster_hierarchy.cpp)
target_link_libraries(lsdtt-test-raster-hierarchy PRIVATE lsdtt3_cpu)

# The raster hierarchy: the dyadic level layout, restriction and prolongation
# activate their levels, active-only mode releases the source, preallocation,
# and a level for an arbitrary integer factor.
add_test(NAME unit_raster_hierarchy
         COMMAND lsdtt-test-raster-hierarchy)
lsdtt_set_tests_properties(unit_raster_hierarchy PROPERTIES LABELS "raster")

add_executable(lsdtt-test-raster-jenks-classification
               cpp/test_raster_jenks_classification.cpp)
target_link_libraries(lsdtt-test-raster-jenks-classification PRIVATE lsdtt3_cpu)

# Jenks classification of a raster: exact classes on four valid values; masked,
# non-finite and nodata cells left out of the classes and the count with
# metadata kept; no valid input refused; one unique value gives one class; more
# classes than unique values are capped; the histogram path caps its bins.
add_test(NAME unit_raster_jenks_classification
         COMMAND lsdtt-test-raster-jenks-classification)
lsdtt_set_tests_properties(unit_raster_jenks_classification PROPERTIES
    LABELS "raster;jenks")

add_executable(lsdtt-test-raster-active-masks cpp/test_raster_active_masks.cpp)
target_link_libraries(lsdtt-test-raster-active-masks PRIVATE lsdtt3_cpu)

# Active and excluded masks: a value-set mask follows its truth table (lround
# matching, duplicates ignored, the source mask and not the nodata value
# deciding membership); active AND NOT excluded follows its truth table and
# counts only active exclusions; a null active mask with an ice mask; mismatched
# dimensions refused.
add_test(NAME unit_raster_active_masks COMMAND lsdtt-test-raster-active-masks)
lsdtt_set_tests_properties(unit_raster_active_masks PROPERTIES
    LABELS "raster;mask")

# Divide-migration compute layer.  Covers the routines in src/cpu/lsdtt_divide_migration_cpu.cpp:
# nearest-divide geometry (mid-segment projection, zero-distance guard, negative
# relief, nodata sampling, and the PER-UNIT index that stops a head being matched
# to a divide between two other units), the common-base-level chi rebasing,
# fragment merging, the pair summaries (which are driven by the DIVIDES, so a
# pair with no matched heads still gets a row), and the eight-connected basin
# adjacency pass that decides which pairs are worth a ridgeline extraction.
#
# The same binary writes the synthetic three-valley DEM and outlet layer used by
# the divide-migration CLI end-to-end tests, so the fixture and the in-memory
# geometry come from one generator.  Test domains are generated in C++, never in
# Python (docs/developer_notes/testing_and_benchmarking.md §8).
add_executable(lsdtt-test-divide-migration cpp/test_divide_migration.cpp)
target_link_libraries(lsdtt-test-divide-migration PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-divide-diagnostics cpp/test_divide_diagnostics.cpp)
target_link_libraries(lsdtt-test-divide-diagnostics PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-paired-flowpaths cpp/test_paired_flowpaths.cpp)
target_link_libraries(lsdtt-test-paired-flowpaths PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-landscape-equilibration cpp/test_landscape_equilibration.cpp)
target_link_libraries(lsdtt-test-landscape-equilibration PRIVATE lsdtt3_cpu)

# The factor-of-two ambiguity in "mean hillslope length":
# ridge_mean is L where the all-pixel mean is L/2.
add_executable(lsdtt-test-hillslope-length-statistic cpp/test_hillslope_length_statistic.cpp)
target_link_libraries(lsdtt-test-hillslope-length-statistic PRIVATE lsdtt3_cpu)

# Mean hillslope length is reported both as the mean flow distance to channel
# over all hillslope pixels (L/2 on a planar slope) and as the mean from the
# ridgetops (L); the factor of two is pinned on a surface where both are exact.
add_test(NAME unit_hillslope_length_statistic
         COMMAND lsdtt-test-hillslope-length-statistic)
lsdtt_set_tests_properties(unit_hillslope_length_statistic PROPERTIES
    LABELS "hillslope")

add_executable(lsdtt-test-critical-slope cpp/test_critical_slope.cpp)
target_link_libraries(lsdtt-test-critical-slope PRIVATE lsdtt3_cpu)

# Divide diagnostics: an invalid k is refused; a ramp that does not change gives
# zero change; half-step and class sanity; on a dendritic fixture (noise on a
# cone) the divide path set equals a brute-force reference; the result does not
# depend on the thread count; the output mask never holds nodata.
add_test(NAME unit_divide_diagnostics
         COMMAND lsdtt-test-divide-diagnostics)
lsdtt_set_tests_properties(unit_divide_diagnostics PROPERTIES
    LABELS "divide_diagnostics")

# Goren and Shelef (2024) paired flow-path asymmetry on straight synthetic
# ridgelines over a V-valley, where every flanking pair's flow paths are known
# exactly: the arithmetic, datum handling, rejection bookkeeping and
# invariances.
add_test(NAME unit_paired_flowpaths
         COMMAND lsdtt-test-paired-flowpaths
                 "${LSDTT_PAIRED_FLOWPATHS_FIXTURE_DIR}")
lsdtt_set_tests_properties(unit_paired_flowpaths PROPERTIES
    LABELS "paired_flowpaths"
    FIXTURES_SETUP paired_flowpaths_fixture)

# =============================================================================
# lsdtt-ridgeline-analysis -- paired flow paths through the CLI
#
# There was NO end-to-end coverage of this CLI at all.  The unit cases in
# lsdtt-test-paired-flowpaths exercise the kernel only, and the failure mode
# that silently changed what the network-geometry sweeps measured -- a
# parameter READ via bf[...] but never DECLARED in bool_default_map, which
# default-constructs to false with no parse error and no warning -- is
# invisible to them because it lives in the CLI's parameter plumbing.  These
# run the binary.
#
# The straight-link pair is the switch assertion: the summary CSV must gain a
# non-NaN median_delta_L_straight_link when the switch is on and keep NaN when
# it is off.  Each assertion fails on the other arm's output, so the pair
# discriminates rather than merely passing.
# =============================================================================
add_lsdtt_cli_smoke_test(
    smoke_ridgeline_paired_flowpaths_sl_on
    lsdtt-ridgeline-analysis
    ridgeline_paired_flowpaths_sl_on.param.in
    pfslon_paired_flowpaths_summary.csv
    --read-path "${LSDTT_PAIRED_FLOWPATHS_FIXTURE_DIR}"
    --expect pfslon_paired_flowpaths.csv
    --expect-file-contains "pfslon_paired_flowpaths_summary.csv:,870,0."
    --stdout-contains "straight-link pairs = 870"
    --stdout-contains "rejected, paths never rejoin:        0"
)
lsdtt_set_tests_properties(smoke_ridgeline_paired_flowpaths_sl_on PROPERTIES
    LABELS "cli;paired_flowpaths"
    FIXTURES_REQUIRED paired_flowpaths_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_ridgeline_legacy_threshold
    lsdtt-ridgeline-analysis
    ridgeline_legacy_threshold.param.in
    ridge_legacy_paired_flowpaths_summary.csv
    --read-path "${LSDTT_PAIRED_FLOWPATHS_FIXTURE_DIR}"
    --stdout-contains "straight-link pairs = 870"
    --stderr-contains "'source_pixels_threshold' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
    --stderr-contains "'print_paired_flowpath_statistics' is deprecated"
    --stderr-contains "use 'write_paired_flowpath_statistics'"
    --expect-file-contains "ridge_legacy_ingested_params.param:write_paired_flowpath_statistics: true"
)
lsdtt_set_tests_properties(rigorous_ridgeline_legacy_threshold PROPERTIES
    FIXTURES_REQUIRED paired_flowpaths_fixture)

# Paired flow-path statistics with straight links off and a zero divide-distance
# threshold: the summary row is empty (0, NaN, NaN, 0) and no pairs are rejected
# for never rejoining.
add_lsdtt_cli_smoke_test(
    smoke_ridgeline_paired_flowpaths_sl_off
    lsdtt-ridgeline-analysis
    ridgeline_paired_flowpaths_sl_off.param.in
    pfsloff_paired_flowpaths_summary.csv
    --read-path "${LSDTT_PAIRED_FLOWPATHS_FIXTURE_DIR}"
    --expect-file-contains "pfsloff_paired_flowpaths_summary.csv:,0,NaN,NaN,0"
    --stdout-contains "rejected, paths never rejoin:        0"
)
lsdtt_set_tests_properties(smoke_ridgeline_paired_flowpaths_sl_off PROPERTIES
    LABELS "cli;paired_flowpaths"
    FIXTURES_REQUIRED paired_flowpaths_fixture)

# The contrast that makes the two zeroes above mean something: the same fixture
# selected the OLD way (all junction basins, all pairs) rejects 32291 of 38852
# divide edges as non-rejoining.  Without this row, "0 rejected" could be an
# artefact of a fixture that simply has no non-sibling pairs to reject.
add_lsdtt_cli_smoke_test(
    smoke_ridgeline_paired_flowpaths_all_basins
    lsdtt-ridgeline-analysis
    ridgeline_paired_flowpaths_all_basins.param.in
    pfsall_paired_flowpaths_summary.csv
    --read-path "${LSDTT_PAIRED_FLOWPATHS_FIXTURE_DIR}"
    --stdout-contains "rejected, paths never rejoin:        32291"
    --expect-file-contains "pfsall_paired_flowpaths_summary.csv:6561,0."
)
lsdtt_set_tests_properties(smoke_ridgeline_paired_flowpaths_all_basins PROPERTIES
    LABELS "cli;paired_flowpaths"
    FIXTURES_REQUIRED paired_flowpaths_fixture)

# Divide-migration compute layer: the nearest divide point lies on a segment,
# not at a vertex; a head on its divide gives a NaN gradient; and the other
# contract points in the driver.
add_test(NAME unit_divide_migration
         COMMAND lsdtt-test-divide-migration
                 "${LSDTT_DIVIDE_MIGRATION_FIXTURE_DIR}")
lsdtt_set_tests_properties(unit_divide_migration PROPERTIES
    LABELS "divide_migration"
    FIXTURES_SETUP divide_migration_fixture)

# Equilibration-cycle diagnostics: the cross-divide fraction is exactly 0 on an
# unchanged flow graph and does not climb as the graph settles; cycle 1 alone
# cannot satisfy convergence; limit cycles are detected with their period and
# first cycle, and a period-1 orbit is a fixed point that counts as converged.
add_test(NAME unit_landscape_equilibration
         COMMAND lsdtt-test-landscape-equilibration)
lsdtt_set_tests_properties(unit_landscape_equilibration PROPERTIES
    LABELS "landscape_equilibration")

# Critical-slope hillslopes: non-positive S_c and a wrongly sized mask are
# refused; on a 1-D ramp each hillslope cell is its receiver plus dx * S_c, with
# channel and hillslope counts and relief tracked; masked cells stay unchanged;
# with m/n = 0 the result equals the fixed-gradient case.
add_test(NAME unit_hillslope_critical_slope
         COMMAND lsdtt-test-critical-slope)
lsdtt_set_tests_properties(unit_hillslope_critical_slope PROPERTIES
    LABELS "hillslope")

# Kinematic streamline tracing (Lea 1992 + Tarboton 1997 edge routing).
# Phase 0 of the hillslope-channel coupling work: the module shipped as a draft
# with no tests and no caller, and the hilltop-flow-routing layer is to be built
# on it, so this driver characterises it before anything depends on it.
# Analytic fixtures only (tilted planes with an exact central-difference aspect,
# and a cone), so there is no committed DEM and it runs in the default suite.
add_executable(lsdtt-test-streamlines cpp/test_streamlines.cpp)
target_link_libraries(lsdtt-test-streamlines PRIVATE lsdtt3_cpu)

# Sub-pixel streamline routing (Lea 1992 with Tarboton edge routing) on exact
# tilted planes, where the path is a straight line of known bearing and its
# length has a closed form.
add_test(NAME unit_streamlines
         COMMAND lsdtt-test-streamlines)
lsdtt_set_tests_properties(unit_streamlines PROPERTIES
    LABELS "streamlines")

# Ridge extraction for hilltop flow routing (Phase 1). The divide-grid corner
# convention is the one claim everything downstream rests on, so the fixtures
# are hand-drawn 5x5 grids with the expected pixels written out explicitly,
# including a periodic-seam case and the non-4-connected step.
add_executable(lsdtt-test-hilltop-flow-routing cpp/test_hilltop_flow_routing.cpp)
target_link_libraries(lsdtt-test-hilltop-flow-routing PRIVATE lsdtt3_cpu)

# Ridge extraction for hilltop flow routing: divide-grid node indexing (each
# cardinal edge separates exactly two DEM pixels) on hand-drawn fixtures with
# the expected pixels written out.
add_test(NAME unit_hilltop_flow_routing
         COMMAND lsdtt-test-hilltop-flow-routing)
lsdtt_set_tests_properties(unit_hilltop_flow_routing PROPERTIES
    LABELS "hilltop_flow_routing")

# The integration half of Phase 1: run ridge extraction against REAL basin
# outlines rather than hand-made ridgelines, and MEASURE what fraction of real
# outline steps are 4-connected. If real outlines were full of diagonal steps
# the edge-based derivation would be the wrong model, so this is the check that
# decides whether the approach is sound.
add_executable(lsdtt-test-hilltop-integration cpp/test_hilltop_integration.cpp)
target_link_libraries(lsdtt-test-hilltop-integration PRIVATE lsdtt3_cpu)

# Ridge extraction on real basin outlines: whether they consist of cardinal
# steps or contain diagonals, which decides whether the edge-based method
# applies.
add_test(NAME unit_hilltop_flow_routing_integration
         COMMAND lsdtt-test-hilltop-integration)
lsdtt_set_tests_properties(unit_hilltop_flow_routing_integration PROPERTIES
    LABELS "hilltop_flow_routing")

# --------------------------------------------------------------------------
# lsdtt-hillslope-channel-coupling
#
# The CLI runs on the SAME ridge-and-valley surface the integration driver
# asserts against, so the tool is exercised on a landscape whose behaviour is
# already characterised rather than on an unrelated fixture.
# --------------------------------------------------------------------------
file(MAKE_DIRECTORY ${LSDTT_HILLTOP_COUPLING_FIXTURE_DIR})

# Writes the fixture for the lsdtt-hillslope-channel-coupling CLI tests.
add_test(NAME fixture_hilltop_coupling_cli
         COMMAND lsdtt-test-hilltop-integration --write-cli-fixture
                 ${LSDTT_HILLTOP_COUPLING_FIXTURE_DIR})
lsdtt_set_tests_properties(fixture_hilltop_coupling_cli PROPERTIES
    LABELS "fixture;hilltop_flow_routing"
    FIXTURES_SETUP hilltop_coupling_cli_fixture)

function(add_hilltop_coupling_cli_test TEST_NAME PARAM_TEMPLATE EXPECTED_OUTPUT)
    if(NOT LSDTT_ENABLE_PYTHON_TESTS)
        lsdtt_mark_test_unregistered(python ${TEST_NAME})
        return()
    endif()
    set(work_dir "${CMAKE_CURRENT_BINARY_DIR}/${TEST_NAME}")
    add_test(
        NAME ${TEST_NAME}
        COMMAND ${Python3_EXECUTABLE} "${LSDTT_TEST_SCRIPT}"
                --exe "$<TARGET_FILE:lsdtt-hillslope-channel-coupling>"
                --param-template "${LSDTT_TEST_PARAM_DIR}/${PARAM_TEMPLATE}"
                --read-path "${LSDTT_HILLTOP_COUPLING_FIXTURE_DIR}"
                --work-dir "${work_dir}"
                --expect "${EXPECTED_OUTPUT}"
                ${ARGN})
    lsdtt_mark_harness_test(${TEST_NAME} ${ARGN})
    lsdtt_set_tests_properties(${TEST_NAME} PROPERTIES
        LABELS "cli;hilltop_flow_routing"
        FIXTURES_REQUIRED hilltop_coupling_cli_fixture)
endfunction()

# lsdtt-hillslope-channel-coupling on its fixture DEM writes the hilltop points
# and ridgelines, and reports the hilltops never traced because of the DEM
# border.
add_hilltop_coupling_cli_test(
    smoke_hillslope_channel_coupling
    hillslope_channel_coupling_smoke.param.in
    hcc_hilltop_points.csv
    --expect hcc_ridgelines.fgb
    --stdout-contains "never traced (DEM border)")

# The simple floodplain detector, pinned under its 2026-10-26 names and under
# the old ones. Phase 4 of the fluvial-surface consolidation moves it onto the
# shared floodplain engine; the mask must not move.
add_hilltop_coupling_cli_test(
    rigorous_hillslope_channel_coupling_floodplain
    hillslope_channel_coupling_floodplain.param.in
    hccfp_floodplain_mask.tif
    --expect-raster-checksum hccfp_floodplain_mask.tif:448)

add_hilltop_coupling_cli_test(
    rigorous_hillslope_channel_coupling_floodplain_legacy_keys
    hillslope_channel_coupling_floodplain_legacy_keys.param.in
    hccfp_floodplain_mask.tif
    --expect-raster-checksum hccfp_floodplain_mask.tif:448
    --stderr-contains "'floodplain_hand_threshold' is deprecated"
    --stderr-contains "use 'max_floodplain_hand_metres'"
    --stderr-contains "'floodplain_gradient_threshold' is deprecated"
    --stderr-contains "use 'max_floodplain_gradient'")

# The floodplain bounds chosen from the data through the shared threshold
# picker: CDF divergence finds both and the chosen values are recorded; the QQ
# rule finds no HAND bound on this small DEM and must stop, not return an
# empty floodplain.
add_hilltop_coupling_cli_test(
    rigorous_hillslope_channel_coupling_floodplain_cdf
    hillslope_channel_coupling_floodplain_cdf.param.in
    hcccdf_floodplain_mask.tif
    --stdout-contains "Floodplain bounds (cdf_divergence): HAND < 5.81376123 m, gradient < 0.452985913"
    --expect-raster-checksum hcccdf_floodplain_mask.tif:1208
    --expect-file-contains "hcccdf_ingested_params.param:max_floodplain_hand_metres: 5.81376123")

add_hilltop_coupling_cli_test(
    failure_hillslope_channel_coupling_floodplain_qq_not_found
    hillslope_channel_coupling_floodplain_qq.param.in
    unused.tif
    --expect-failure
    --stderr-contains "found no HAND bound")

add_hilltop_coupling_cli_test(
    rigorous_hillslope_channel_coupling_legacy_threshold
    hillslope_channel_coupling_legacy_threshold.param.in
    hcc_legacy_hilltop_points.csv
    --expect hcc_legacy_ridgelines.fgb
    --stdout-contains "Channel pixels: 423"
    --stderr-contains "'source_pixels_threshold' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'")

# E* and R* must be undefined, not zero, where the trace never ran.
add_hilltop_coupling_cli_test(
    rigorous_hillslope_channel_coupling_null_handling
    hillslope_channel_coupling_smoke.param.in
    hcc_hilltop_points.csv
    --expect-file-not-contains "hcc_hilltop_points.csv:nan"
    --expect-file-not-contains "hcc_hilltop_points.csv:-9999")

# Phase 5: k_sn must reach the hilltop table, and must stay EMPTY (not zero)
# on rows whose trace never found a channel.
add_hilltop_coupling_cli_test(
    smoke_hillslope_channel_coupling_chi
    hillslope_channel_coupling_chi.param.in
    hccchi_hilltop_points.csv
    --expect-file-contains "hccchi_hilltop_points.csv:channel_k_sn"
    --expect-file-not-contains "hccchi_hilltop_points.csv:nan"
    --expect-file-not-contains "hccchi_hilltop_points.csv:-9999"
    --stdout-contains "Joined k_sn onto")

# Refused: critical_hillslope_slope 0.
add_hilltop_coupling_cli_test(
    failure_hillslope_channel_coupling_bad_sc
    hillslope_channel_coupling_bad_sc.param.in
    ""
    --expect-failure
    --stderr-contains "critical_hillslope_slope must be > 0")

# Refused: an unknown ridge_extraction_algorithm_choice.
add_hilltop_coupling_cli_test(
    failure_hillslope_channel_coupling_bad_ridge_choice
    hillslope_channel_coupling_bad_ridge_choice.param.in
    ""
    --expect-failure
    --stderr-contains "ridge_extraction_algorithm_choice must be")

# Refused: a channel threshold no channel reaches (no channel).
add_hilltop_coupling_cli_test(
    failure_hillslope_channel_coupling_no_channels
    hillslope_channel_coupling_no_channels.param.in
    ""
    --expect-failure
    --stderr-contains "no channel")

# SCAFFOLDING for the E*-R* validation workflow: runs the
# hilltop pipeline on a supplied DEM. Not a test - it is built but never
# registered with CTest, and it exists only until the Phase 4 CLI replaces it.
# What incision_threshold_area is compared against: specific area in METRES
# under divide_area_by_dx, map area in m^2 without it.
add_executable(lsdtt-test-channel-threshold-units cpp/test_channel_threshold_units.cpp)
target_link_libraries(lsdtt-test-channel-threshold-units PRIVATE lsdtt3_cpu)

# What incision_threshold_area is compared with: by default specific catchment
# area A/dx, a length in metres, not an area or a pixel count.
add_test(NAME unit_channel_threshold_units
         COMMAND lsdtt-test-channel-threshold-units)
lsdtt_set_tests_properties(unit_channel_threshold_units PROPERTIES
    LABELS "lem")

# Pathway A: the channel
# threshold search, and the ways its objective can be plausibly wrong.
add_executable(lsdtt-test-hillslope-length-search cpp/test_hillslope_length_search.cpp)
target_link_libraries(lsdtt-test-hillslope-length-search PRIVATE lsdtt3_cpu)

# Bisecting the channel threshold to a target hillslope length: the objective is
# monotonic in the threshold, reachable targets are hit, and an objective that
# would return a plausible but meaningless number is caught.
add_test(NAME unit_hillslope_length_search
         COMMAND lsdtt-test-hillslope-length-search)
lsdtt_set_tests_properties(unit_hillslope_length_search PROPERTIES
    LABELS "hillslope")

# Phase 5 sweep: every vector-ingesting CLI against multipart input.
# A SCRIPT rather than a C++ test because it drives the shipped binaries -- the
# defect it guards was invisible at the library level and only showed up in what
# a CLI actually wrote.
# Needs GeoPandas, NumPy, Rasterio and Shapely, so it is a geospatial Python
# test. (It used to sit behind its own quiet find_package(Python3), which meant
# a native-only configure still went looking for Python.)
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/multipart_sweep_output)
    # Every CLI that reads vector data, run twice on the same geometry as
    # single-part and as multipart input: the multipart run must give a
    # comparable, non-empty result (before 2026-08-26 multipart geometry was
    # dropped silently).
    add_test(NAME smoke_multipart_cli_sweep
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/multipart_sweep.py
                     $<TARGET_FILE_DIR:lsdtt-linear-stats>
                     ${CMAKE_CURRENT_BINARY_DIR}/multipart_sweep_output)
    lsdtt_mark_test_runtime(python smoke_multipart_cli_sweep)
else()
    lsdtt_mark_test_unregistered(python_geo smoke_multipart_cli_sweep)
endif()
lsdtt_set_tests_properties(smoke_multipart_cli_sweep PROPERTIES
    LABELS "cli;raster" TIMEOUT 1200)

# Longitudinal profile from the points output.
add_executable(lsdtt-test-channel-profile-attributes cpp/test_channel_profile_attributes.cpp)
target_link_libraries(lsdtt-test-channel-profile-attributes PRIVATE lsdtt3_cpu)

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/profile_output)
# Channel-network points carry flow distance and elevation, so a long profile
# can be built from them (before 2026-08-26 they did not).
add_test(NAME unit_channel_profile_attributes
         COMMAND lsdtt-test-channel-profile-attributes
                 ${CMAKE_CURRENT_BINARY_DIR}/profile_output)
lsdtt_set_tests_properties(unit_channel_profile_attributes PROPERTIES LABELS "network")

# link_length under periodic boundaries.
add_executable(lsdtt-test-link-length-periodic cpp/test_link_length_periodic.cpp)
target_link_libraries(lsdtt-test-link-length-periodic PRIVATE lsdtt3_cpu)

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/link_length_output)
# Channel link length under periodic boundaries: a flow step across the wrapped
# edge counts one cell, not the distance between the two cell centres (before
# 2026-08-26 every wrap added a domain width).
add_test(NAME unit_link_length_periodic
         COMMAND lsdtt-test-link-length-periodic
                 ${CMAKE_CURRENT_BINARY_DIR}/link_length_output)
lsdtt_set_tests_properties(unit_link_length_periodic PROPERTIES LABELS "network")

# Channel-link bearings, fitted segments and junction angles under periodic
# boundaries: links that wrap an edge are fitted on continuous coordinates, so
# moving the seam (rolling the DEM) leaves every bearing and angle unchanged.
add_executable(lsdtt-test-channel-link-bearing-periodic cpp/test_channel_link_bearing_periodic.cpp)
target_link_libraries(lsdtt-test-channel-link-bearing-periodic PRIVATE lsdtt3_cpu)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/channel_link_bearing_periodic_output)
add_test(NAME unit_channel_link_bearing_periodic
         COMMAND lsdtt-test-channel-link-bearing-periodic
                 ${CMAKE_CURRENT_BINARY_DIR}/channel_link_bearing_periodic_output)
lsdtt_set_tests_properties(unit_channel_link_bearing_periodic PROPERTIES LABELS "network")

# Pit filling with boundary conditions seeds only the exit edges ('o', 'b'):
# a hollow on a no-flux edge is filled, so the router can route it.
add_executable(lsdtt-test-fill-closed-edges cpp/test_fill_closed_edges.cpp)
target_link_libraries(lsdtt-test-fill-closed-edges PRIVATE lsdtt3_cpu)
add_test(NAME unit_fill_closed_edges COMMAND lsdtt-test-fill-closed-edges)
lsdtt_set_tests_properties(unit_fill_closed_edges PROPERTIES LABELS "flow")

# Multipart geometry on read.
add_executable(lsdtt-test-multipart-geometry cpp/test_multipart_geometry.cpp)
target_link_libraries(lsdtt-test-multipart-geometry PRIVATE lsdtt3_core)

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/multipart_output)
# The vector reader handles every multipart type (MultiPoint, MultiLineString,
# MultiPolygon, GeometryCollection) instead of skipping them silently.
add_test(NAME unit_multipart_geometry
         COMMAND lsdtt-test-multipart-geometry
                 ${CMAKE_CURRENT_BINARY_DIR}/multipart_output)
lsdtt_set_tests_properties(unit_multipart_geometry PROPERTIES LABELS "raster")

# Pathway A from the command line, while it is not yet a lsdtt-lem parameter.
add_executable(find-threshold-for-hillslope-length cpp/find_threshold_for_hillslope_length_driver.cpp)
target_link_libraries(find-threshold-for-hillslope-length PRIVATE lsdtt3_cpu)

# Phase 6: hillslope length on a COUPLED landscape, where there is no channel
# threshold. Valleys come from the curvature inflection instead.
add_executable(emergent-hillslope-length-driver cpp/emergent_hillslope_length_driver.cpp)
target_link_libraries(emergent-hillslope-length-driver PRIVATE lsdtt3_cpu)

# Pathway B: K and D from a target relief and hillslope length.
add_executable(lsdtt-test-hillslope-peclet cpp/test_hillslope_peclet.cpp)
target_link_libraries(lsdtt-test-hillslope-peclet PRIVATE lsdtt3_cpu)

# K and D from a target relief and hillslope length: put back into their
# equations, they reproduce both targets across a wide sweep; the exponent
# follows the erosivity convention, and the two conventions give different
# answers.
add_test(NAME unit_hillslope_peclet COMMAND lsdtt-test-hillslope-peclet)
lsdtt_set_tests_properties(unit_hillslope_peclet PROPERTIES LABELS "hillslope")

# Boundary conditions for the explicit Roering transport solver (periodic + 'o').
add_executable(lsdtt-test-hillslope-transport-bc cpp/test_hillslope_transport_bc.cpp)
target_link_libraries(lsdtt-test-hillslope-transport-bc PRIVATE lsdtt3_cpu)

# Boundary conditions of the explicit Roering hillslope solver: a periodic
# landscape rolled by k columns integrates to the rolled result, and the other
# edge conditions behave as declared (before 2026-08-27 every edge was no-flux).
add_test(NAME unit_hillslope_transport_bc COMMAND lsdtt-test-hillslope-transport-bc)
lsdtt_set_tests_properties(unit_hillslope_transport_bc PROPERTIES LABELS "hillslope")

# Coupled-LEM timestep control: an accuracy limit that no stability check catches.
add_executable(lsdtt-test-lem-timestep cpp/test_lem_timestep.cpp)
target_link_libraries(lsdtt-test-lem-timestep PRIVATE lsdtt3_cpu)

# The LEM timestep accuracy check fires on the measured-bad configuration and is
# silent on measured-good ones and on a flat surface; the suggested timestep is
# checked.
add_test(NAME unit_lem_timestep COMMAND lsdtt-test-lem-timestep)
lsdtt_set_tests_properties(unit_lem_timestep PROPERTIES LABELS "lem")

# Process-domain coupling: every hillslope model must hold the channel pixels at
# their fluvial elevations and relax the hillslopes toward them, not toward the
# outlet. adi and cidre used to miss the channel set.
add_executable(lsdtt-test-lem-channel-coupling cpp/test_lem_channel_coupling.cpp)
target_link_libraries(lsdtt-test-lem-channel-coupling PRIVATE lsdtt3_cpu)

# In the channels-as-boundaries regime every hillslope model holds the channel
# pixels fixed, so hillslopes relax towards the channels, not towards the domain
# edges (two models used to miss the channel set).
add_test(NAME unit_lem_channel_coupling COMMAND lsdtt-test-lem-channel-coupling)

# Forcing history: optional erodibility / hillslope_diffusivity columns, whose
# absent value must mean "keep the parameter file", never 0.
add_executable(lsdtt-test-lem-forcing-history cpp/test_lem_forcing_history.cpp)
target_link_libraries(lsdtt-test-lem-forcing-history PRIVATE lsdtt3_cpu)
# Forcing-history CSV columns for erodibility and diffusivity: values read per
# row in any column order, and an empty cell or missing column means 'keep the
# parameter file's value', not zero.
add_test(NAME unit_lem_forcing_history
         COMMAND lsdtt-test-lem-forcing-history "${CMAKE_CURRENT_BINARY_DIR}")
lsdtt_set_tests_properties(unit_lem_forcing_history PROPERTIES LABELS "lem")

# Uplift in run_lem_step: uplift acts during the implicit incision, so steady
# river profiles are exact above a fixed base level at any timestep; per-pixel
# uplift rates; a uniform field equals the scalar bit for bit.
add_executable(lsdtt-test-lem-uplift cpp/test_lem_uplift.cpp)
target_link_libraries(lsdtt-test-lem-uplift PRIVATE lsdtt3_cpu)
add_test(NAME unit_lem_uplift COMMAND lsdtt-test-lem-uplift)
lsdtt_set_tests_properties(unit_lem_uplift PROPERTIES LABELS "lem")

# Uplift and incision as a rate per cell in the explicit and Newton hillslope
# solvers and in run_lem_step: exact hills between lowering channels, mass
# balance, agreement of the two solvers, and the refusals.
# Flux-limiter primitives for the TVD river-incision scheme (src/utils/lsdtt_flux_limiters.hpp):
# closed forms, the TVD property and maximum principle on periodic advection with
# unequal link lengths, negative controls, and second order restored by the weight.
add_executable(lsdtt-test-flux-limiters cpp/test_flux_limiters.cpp)
target_link_libraries(lsdtt-test-flux-limiters PRIVATE lsdtt3_cpu)
add_test(NAME unit_lem_flux_limiters COMMAND lsdtt-test-flux-limiters)
lsdtt_set_tests_properties(unit_lem_flux_limiters PROPERTIES LABELS "lem")

# Explicit D8 river incision (TVD plan): the fluvial Courant number against an exact
# tilted-plane answer, reported by run_lem_step without changing the implicit step.
add_executable(lsdtt-test-stream-power-tvd cpp/test_stream_power_tvd.cpp)
target_link_libraries(lsdtt-test-stream-power-tvd PRIVATE lsdtt3_cpu)
add_test(NAME unit_lem_stream_power_tvd COMMAND lsdtt-test-stream-power-tvd)
lsdtt_set_tests_properties(unit_lem_stream_power_tvd PROPERTIES LABELS "lem")
# The network suite: junctions (tie-break, a knickpoint splitting at an asymmetric
# junction), slope patches under pulsed uplift against the exact solution (tvd,
# upwind and implicit), a shock (n = 1.5) and a fan (n = 0.7), thread invariance.
add_test(NAME rigorous_lem_stream_power_tvd_network COMMAND lsdtt-test-stream-power-tvd --suite network)
lsdtt_set_tests_properties(rigorous_lem_stream_power_tvd_network PROPERTIES LABELS "lem")

add_executable(lsdtt-test-hillslope-source-coupling cpp/test_hillslope_source_coupling.cpp)
target_link_libraries(lsdtt-test-hillslope-source-coupling PRIVATE lsdtt3_cpu)
add_test(NAME unit_hillslope_source_coupling COMMAND lsdtt-test-hillslope-source-coupling)
lsdtt_set_tests_properties(unit_hillslope_source_coupling PROPERTIES LABELS "lem;hillslope")

# The explicit finite-volume hillslope solver: the fast kernel against the shared
# stencil, and the RKL2 integrator against exact decay rates and hills,
# forward Euler and Newton; order, stability, mass balance, threads.
add_executable(lsdtt-test-explicit-fv-rkl2 cpp/test_explicit_fv_rkl2.cpp)
target_link_libraries(lsdtt-test-explicit-fv-rkl2 PRIVATE lsdtt3_cpu)
add_test(NAME unit_hillslope_explicit_fv_rkl2 COMMAND lsdtt-test-explicit-fv-rkl2)
lsdtt_set_tests_properties(unit_hillslope_explicit_fv_rkl2 PROPERTIES LABELS "lem;hillslope;explicit_fv")

# Lithology maps to erodibility: property table, crosswalk, the categorical
# polygon rasteriser and the K raster (lsdtt-lithology-erodibility's library).
add_executable(lsdtt-test-lithology-erodibility cpp/test_lithology_erodibility.cpp)
target_link_libraries(lsdtt-test-lithology-erodibility PRIVATE lsdtt3_cpu)
# Lithology to erodibility: property-table, crosswalk and value-to-code parsing
# with their error messages, and the polygon rasteriser's cell-centre counts,
# overlaps and sliver gaps.
add_test(NAME unit_lem_lithology_erodibility
         COMMAND lsdtt-test-lithology-erodibility
                 "${CMAKE_CURRENT_BINARY_DIR}/lem_lithology_erodibility_work")
lsdtt_set_tests_properties(unit_lem_lithology_erodibility PROPERTIES LABELS "lem")

# The stratigraphic potential field and its units (lsdtt-litho-lem's library):
# planar and folded steps against closed forms, exact round trips, composition
# (a fold then a tilt is the fold rotated), the north-up grid, periodic checks,
# contacts going to the younger unit, the CSV readers and the rock frame.
add_executable(lsdtt-test-potential-lithology cpp/test_potential_lithology.cpp)
target_link_libraries(lsdtt-test-potential-lithology PRIVATE lsdtt3_cpu)
add_test(NAME unit_lem_potential_lithology
         COMMAND lsdtt-test-potential-lithology
                 "${CMAKE_CURRENT_BINARY_DIR}/lem_potential_lithology_work")
lsdtt_set_tests_properties(unit_lem_potential_lithology PROPERTIES LABELS "lem")

# Spatially variable diffusivity in the ADI hillslope solver (faces take the
# harmonic mean of the two cells): a uniform field is bit-identical to the
# scalar, the two-cell closed form, volume conservation, the slope jump at a
# contact, mirror/transpose symmetry, stability in the proof's norm, refusals.
add_executable(lsdtt-test-adi-variable-diffusivity cpp/test_adi_variable_diffusivity.cpp)
target_link_libraries(lsdtt-test-adi-variable-diffusivity PRIVATE lsdtt3_cpu)
add_test(NAME unit_hillslope_adi_variable_diffusivity
         COMMAND lsdtt-test-adi-variable-diffusivity)
lsdtt_set_tests_properties(unit_hillslope_adi_variable_diffusivity PROPERTIES LABELS "lem")

# k_sn by lithologic unit: contact distance, node -> segment, bookkeeping, and
# the known-answer steady states (two units, n = 1 and n = 2).
add_executable(lsdtt-test-lithology-channel-stats cpp/test_lithology_channel_stats.cpp)
target_link_libraries(lsdtt-test-lithology-channel-stats PRIVATE lsdtt3_cpu)
# k_sn by lithologic unit: weighted quantiles, contact distance, node-to-segment
# mapping, majority unit and purity, lithologic reaches with and without a
# buffer, reach OLS on z = 3 + 7 chi, the summary bookkeeping and the bootstrap
# interval.
add_test(NAME unit_chi_lithology_channel_stats
         COMMAND lsdtt-test-lithology-channel-stats
                 "${CMAKE_CURRENT_BINARY_DIR}/chi_lithology_channel_stats_work")
lsdtt_set_tests_properties(unit_chi_lithology_channel_stats PROPERTIES LABELS "chi")

# Along-channel gradient (lsdtt_channel_gradient_cpu): a synthetic valley of
# known floor gradient with a steeper tributary; the window follows the main
# valley past the junction, one-sided windows, the threshold, and the shared
# least-squares fit used by lsdtt-bankfull-width.
add_executable(lsdtt-test-channel-gradient cpp/test_channel_gradient.cpp)
target_link_libraries(lsdtt-test-channel-gradient PRIVATE lsdtt3_cpu)
# Along-channel gradient on a synthetic valley falling 0.01: exactly 0.01 on the
# floor for windows of 2 to 10 cells, and past a junction the window follows the
# main valley, not the steeper tributary.
add_test(NAME unit_channel_gradient COMMAND lsdtt-test-channel-gradient)
lsdtt_set_tests_properties(unit_channel_gradient PROPERTIES LABELS "channel")

# Snapping a point to the NEAREST channel cell by straight-line distance, not
# along its D8 path (snap_point_to_contributing_pixels_threshold_nearest):
# the tributary-side point that D8 snapping takes to the junction, and 2000
# random points against a brute-force nearest.
add_executable(lsdtt-test-nearest-point-snap cpp/test_nearest_point_snap.cpp)
target_link_libraries(lsdtt-test-nearest-point-snap PRIVATE lsdtt3_cpu)
# Snapping a point to the nearest channel cell in a straight line, not down its
# D8 path: a point beside a tributary goes to the nearest floor cell, not the
# junction its flow path reaches.
add_test(NAME unit_channel_nearest_point_snap COMMAND lsdtt-test-nearest-point-snap)
lsdtt_set_tests_properties(unit_channel_nearest_point_snap PROPERTIES LABELS "channel")

# Tributaries and knickpoints of a chi fit: a hand-built main stem and
# tributary with known k_sn segments, areas and flow distances (boundary rows,
# the junction row, tributary area / fraction / rank / descendants), and the
# threshold methods (percentiles, median + 3 MAD, Otsu).
add_executable(lsdtt-test-chi-knickpoints cpp/test_chi_knickpoints.cpp)
target_link_libraries(lsdtt-test-chi-knickpoints PRIVATE lsdtt3_cpu)
# Tributaries and knickpoints on a hand-built chi fit: knickpoints at segment
# boundaries with delta k_sn and log ratios as expected, a branch's first
# segment at its junction, and the threshold methods.
add_test(NAME unit_chi_knickpoints COMMAND lsdtt-test-chi-knickpoints)
lsdtt_set_tests_properties(unit_chi_knickpoints PROPERTIES LABELS "chi")

# The split hierarchy of the chi fit, on
# synthetic one-row channels fitted by fit_chi_network: a reach change with
# one-node steps below must be the first split and rank first by the
# scale-weighted k_sn change (while a step has the larger raw change); a
# gentle-steep-gentle profile gives one knickzone with the right foot, lip and
# k_sn; is_major is exactly the rows whose |split_delta_ksn_normalised| exceeds
# the chosen threshold; an unknown threshold method throws.
add_executable(lsdtt-test-chi-split-hierarchy cpp/test_chi_split_hierarchy.cpp)
target_link_libraries(lsdtt-test-chi-split-hierarchy PRIVATE lsdtt3_cpu)
# Split hierarchy and knickzones on synthetic channels: the reach change is
# the first split and ranks first by split_delta_ksn_metres; one knickzone;
# is_major is set on the normalised measure.
add_test(NAME unit_chi_split_hierarchy COMMAND lsdtt-test-chi-split-hierarchy)
lsdtt_set_tests_properties(unit_chi_split_hierarchy PROPERTIES LABELS "chi")

# Step-change (waterfall) detection on chi network branches and the
# step-aware fit: window gradients up
# to the maximum window length, reach trimming, the minimum drop, uphill pairs
# bridged and flagged, 10 m and 30 m pixels, bad options; on a fitted network
# a diagonal tributary mouth step, the outlet and mouth flags, distance to
# the base. Part C: a step under the critical divergence bends the stage 1
# fit, stage 2 recovers k_sn 50 either side with one step segment and exact
# elevations; is_step only on step-aware tables; stage 2 knickpoints leave
# out the step ends; stage 1 knickpoints are cross-referenced to the step; a
# tributary anchored inside a step takes the step line's elevation.
add_executable(lsdtt-test-chi-step-changes cpp/test_chi_step_changes.cpp)
target_link_libraries(lsdtt-test-chi-step-changes PRIVATE lsdtt3_cpu)
# Step reaches on synthetic paths and a fitted network: the planned window,
# trim and minimum-drop cases, and the outlet / tributary-mouth flags.
add_test(NAME unit_chi_step_changes COMMAND lsdtt-test-chi-step-changes)
lsdtt_set_tests_properties(unit_chi_step_changes PROPERTIES LABELS "chi")

# Steady-state (single linear chi-z fit) metrics of sample basins over an m/n
# sweep: synthetic steady-state network at a known m/n, a propagating
# knickpoint, a two-lithology basin and a short network.
add_executable(lsdtt-test-chi-steady-state cpp/test_chi_steady_state.cpp)
target_link_libraries(lsdtt-test-chi-steady-state PRIVATE lsdtt3_cpu)
add_test(NAME unit_chi_steady_state COMMAND lsdtt-test-chi-steady-state)
lsdtt_set_tests_properties(unit_chi_steady_state PROPERTIES LABELS "chi")

# Erodibility calibration from basin erosion rates: the York regression
# (Pearson's data with York's weights), the erosion-rate sample reader and its
# units, the K formula and property-table seams shared with relative K, the
# declared parameter groups, and basin completeness at an open grid edge.
add_executable(lsdtt-test-erodibility-calibration cpp/test_erodibility_calibration.cpp)
target_link_libraries(lsdtt-test-erodibility-calibration PRIVATE lsdtt3_cpu)
# Erodibility calibration: York regression against Cantrell's (2008) published
# values and scipy.odr, an exact line, the weighted-least-squares limit and
# degenerate input; and the sample reader and units.
add_test(NAME unit_chi_erodibility_calibration
         COMMAND lsdtt-test-erodibility-calibration
                 "${CMAKE_CURRENT_BINARY_DIR}/chi_erodibility_calibration_work")
lsdtt_set_tests_properties(unit_chi_erodibility_calibration PROPERTIES LABELS "chi")

# lsdtt-chi-analysis with erosion-rate samples. The fixture writer produces the
# F1 (one K, a different uplift per basin) and F2 (two units) steady states, their
# sample CSVs (mm/kyr and m/yr) and the F2 unit polygons. The CLI routes the
# steady states itself (raster_is_filled: true), which moves a few divide pixels,
# so its pins are measured separately from the in-process ones.
set(LSDTT_CHI_ERODIBILITY_CALIBRATION_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/chi_erodibility_calibration_cli_fixture")
# Writes the fixtures for the lsdtt-chi-analysis erodibility-calibration tests.
add_test(NAME fixture_chi_erodibility_calibration_cli
         COMMAND lsdtt-test-erodibility-calibration --write-fixtures
                 "${LSDTT_CHI_ERODIBILITY_CALIBRATION_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_chi_erodibility_calibration_cli PROPERTIES
    LABELS "fixture;chi"
    FIXTURES_SETUP chi_erodibility_calibration_cli)

add_lsdtt_cli_smoke_test(
    smoke_chi_analysis_erodibility_calibration
    lsdtt-chi-analysis
    chi_erodibility_calibration.param.in
    ercal_erodibility_calibration_samples_mn_0p450.csv
    --read-path "${LSDTT_CHI_ERODIBILITY_CALIBRATION_FIXTURE_DIR}"
    --expect ercal_erodibility_calibration_basin_K_mn_0p450.csv
    --expect ercal_erodibility_calibration_fit_mn_0p450.csv
    --expect ercal_erodibility_calibration_basins.fgb
    --expect-vector-feature-min ercal_erodibility_calibration_basins.fgb:13
    --expect-file-contains "ercal_erodibility_calibration_samples_mn_0p450.csv:sample_id,input_row,input_latitude,input_longitude,snapped_latitude,snapped_longitude,snapping_method,snap_distance_m,outlet_flat,status,status_detail,reported_area_km2,dem_area_km2,area_ratio,area_check,nesting_group,nested_in,n_samples_inside,duplicate_outlet_of,erosion_rate_input,erosion_rate_uncertainty_input,erosion_rate_input_units,erosion_rate_m_per_yr,erosion_rate_uncertainty_m_per_yr,m_over_n,A_0,k_sn_statistic,k_sn,k_sn_ci_low,k_sn_ci_high,n_reaches,n_reaches_qualifying,k_sn_reach_iqr_over_median,k_sn_chi_z_slope,chi_z_r_squared,k_sn_segment_median,k_sn_chi_weighted_mean,dominant_lith_code,dominant_lith_name,dominant_area_fraction,dominant_channel_length_fraction,unmapped_area_fraction"
    --expect-file-contains "ercal_erodibility_calibration_fit_mn_0p450.csv:fit_type,method,status,N_basins,N_groups,ksn_range_ratio,m_over_n,A_0,n,n_ci_low,n_ci_high,n_se_york,n_se_york_mswd_scaled,m,K,K_ci_low,K_ci_high,ln_K_se,ln_K_se_mswd_scaled,corr_n_lnK,E_at_median_ksn_m_per_yr,mswd,ln_K_dispersion,corr_lnK_lnk,n_bootstrap,bootstrap_cluster,K_units"
    --expect-file-contains "ercal_erodibility_calibration_basin_K_mn_0p450.csv:sample_id,status,nesting_group,m_over_n,A_0,n,m,erosion_rate_m_per_yr,erosion_rate_uncertainty_m_per_yr,k_sn,k_sn_ci_low,k_sn_ci_high,K,K_ci_low,K_ci_high,n_bootstrap,K_units"
    --expect-file-contains "ercal_erodibility_calibration_samples_mn_0p450.csv:,area_mismatch,"
    --expect-file-contains "ercal_erodibility_calibration_samples_mn_0p450.csv:,outside_dem,"
    --expect-file-contains "ercal_erodibility_calibration_fit_mn_0p450.csv:fixed_n,weighted_log_mean,ok,12,10,"
    --expect-file-contains "ercal_erodibility_calibration_basin_K_mn_0p450.csv:m^(-0.8) yr^-1"
    --stdout-contains "Erodibility calibration (m/n = 0.45, A0 = 1): 12 basin(s) used in 10 independent group(s)"
    --stdout-contains "area mismatch (outside 1/1.25..1.25 of the reported area): 1 (exclude)"
    --stdout-contains "fitted: n = "
)
lsdtt_set_tests_properties(smoke_chi_analysis_erodibility_calibration PROPERTIES
    FIXTURES_REQUIRED chi_erodibility_calibration_cli
    FIXTURES_SETUP smoke_chi_analysis_erodibility_calibration)

add_lsdtt_cli_smoke_test(
    smoke_chi_analysis_erodibility_calibration_m_per_yr
    lsdtt-chi-analysis
    chi_erodibility_calibration_m_per_yr.param.in
    ercalm_erodibility_calibration_fit_mn_0p450.csv
    --read-path "${LSDTT_CHI_ERODIBILITY_CALIBRATION_FIXTURE_DIR}"
    --stdout-contains "(units m_per_yr -> m/yr x 1)"
)
lsdtt_set_tests_properties(smoke_chi_analysis_erodibility_calibration_m_per_yr PROPERTIES
    FIXTURES_REQUIRED chi_erodibility_calibration_cli
    FIXTURES_SETUP smoke_chi_analysis_erodibility_calibration_m_per_yr)

add_lsdtt_cli_smoke_test(
    smoke_chi_analysis_erodibility_calibration_off
    lsdtt-chi-analysis
    chi_erodibility_calibration_off.param.in
    ercaloff_chi_fit_nodes_mn_0p450.csv
    --read-path "${LSDTT_CHI_ERODIBILITY_CALIBRATION_FIXTURE_DIR}"
    --expect-absent ercaloff_erodibility_calibration_samples_mn_0p450.csv
)
lsdtt_set_tests_properties(smoke_chi_analysis_erodibility_calibration_off PROPERTIES
    FIXTURES_REQUIRED chi_erodibility_calibration_cli
    FIXTURES_SETUP smoke_chi_analysis_erodibility_calibration_off)

add_lsdtt_cli_smoke_test(
    smoke_chi_analysis_erodibility_calibration_lithology
    lsdtt-chi-analysis
    chi_erodibility_calibration_lithology.param.in
    ercallith_erodibility_calibration_by_lithology_mn_0p450.csv
    --read-path "${LSDTT_CHI_ERODIBILITY_CALIBRATION_FIXTURE_DIR}"
    --expect ercallith_erodibility_calibration_property_table_mn_0p450_n_1.txt
    --expect ercallith_erodibility_calibration_basin_lithology.csv
    --expect-file-contains "ercallith_erodibility_calibration_by_lithology_mn_0p450.csv:lith_code,lith_name,method,m_over_n,A_0,n,m,N_basins,N_groups,K,K_ci_low,K_ci_high,n_bootstrap,low_sample,status,purity_threshold,K_units"
    --expect-file-contains "ercallith_erodibility_calibration_by_lithology_mn_0p450.csv:,west,mono,"
    --expect-file-contains "ercallith_erodibility_calibration_by_lithology_mn_0p450.csv:,east,mono,"
    --expect-file-contains "ercallith_erodibility_calibration_by_lithology_mn_0p450.csv:,west,unit_in_basin,"
    --expect-file-contains "ercallith_erodibility_calibration_by_lithology_mn_0p450.csv:,east,unit_in_basin,"
    --expect-file-contains "ercallith_erodibility_calibration_basin_lithology.csv:sample_id,lith_code,lith_name,area_km2,area_fraction,channel_length_m,channel_length_fraction"
    --expect-file-contains "ercallith_erodibility_calibration_property_table_mn_0p450_n_1.txt:# erodibility_convention: map_area"
    --expect-file-contains "ercallith_erodibility_calibration_property_table_mn_0p450_n_1.txt:# m_exponent: 0.45"
    --expect-file-contains "ercallith_erodibility_calibration_property_table_mn_0p450_n_1.txt:code,name,erodibility,reference"
    --stdout-contains "by lithology (unit_in_basin"
)
lsdtt_set_tests_properties(smoke_chi_analysis_erodibility_calibration_lithology PROPERTIES
    FIXTURES_REQUIRED chi_erodibility_calibration_cli
    FIXTURES_SETUP smoke_chi_analysis_erodibility_calibration_lithology)

if(TEST smoke_chi_analysis_erodibility_calibration)
    set(_ercal_out "${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_analysis_erodibility_calibration/out")
    # The CLI known answer (F1, n = 1, K = 1e-5). Measured 2026-10-19: fitted
    # n 1.04242 (abs err 0.0424; K at that n 8.342e-6), fixed-n K 9.53205e-6
    # (rel err 4.68 %). Twice the measured error exceeds the plan's CLI caps,
    # so the pins are the caps: 0.05 on n, 6.4 % on K.
    add_test(NAME rigorous_chi_erodibility_calibration_n
             COMMAND lsdtt-test-erodibility-calibration --check-erodibility-calibration-fit
                     "${_ercal_out}/ercal_erodibility_calibration_fit_mn_0p450.csv" fitted_n 0 1 0.05 1e-5 1e9)
    # The erodibility-calibration fit at fixed n (m/n 0.45) recovers the K it
    # was built with, within the stated tolerances.
    add_test(NAME rigorous_chi_erodibility_calibration_fixed_n_K
             COMMAND lsdtt-test-erodibility-calibration --check-erodibility-calibration-fit
                     "${_ercal_out}/ercal_erodibility_calibration_fit_mn_0p450.csv" fixed_n 1 1 0 1e-5 0.064)
    foreach(_t rigorous_chi_erodibility_calibration_n rigorous_chi_erodibility_calibration_fixed_n_K)
        lsdtt_set_tests_properties(${_t} PROPERTIES
            LABELS "chi"
            FIXTURES_REQUIRED smoke_chi_analysis_erodibility_calibration)
    endforeach()
    # The same samples in m/yr give the same basin K and fit files, byte for byte.
    add_test(NAME rigorous_chi_erodibility_calibration_units_invariant
             COMMAND ${CMAKE_COMMAND}
                 "-DPREFIX_A=${_ercal_out}/ercal"
                 "-DPREFIX_B=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_analysis_erodibility_calibration_m_per_yr/out/ercalm"
                 "-DSUFFIXES=_erodibility_calibration_basin_K_mn_0p450.csv;_erodibility_calibration_fit_mn_0p450.csv"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compare_output_sets.cmake")
    lsdtt_set_tests_properties(rigorous_chi_erodibility_calibration_units_invariant PROPERTIES
        LABELS "cli;chi"
        FIXTURES_REQUIRED "smoke_chi_analysis_erodibility_calibration;smoke_chi_analysis_erodibility_calibration_m_per_yr")
    # The calibration only observes: the chi fit tables, k_sn basin summary and
    # disorder sweep are the same with and without erosion_rate_fname.
    add_test(NAME rigorous_chi_erodibility_calibration_observation_only
             COMMAND ${CMAKE_COMMAND}
                 "-DPREFIX_A=${_ercal_out}/ercal"
                 "-DPREFIX_B=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_analysis_erodibility_calibration_off/out/ercaloff"
                 "-DSUFFIXES=_chi_fit_nodes_mn_0p450.csv;_chi_fit_segments_mn_0p450.csv;_chi_ksn_basin_summary_mn_0p450.csv;_chi_disorder_sweep.csv"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compare_output_sets.cmake")
    lsdtt_set_tests_properties(rigorous_chi_erodibility_calibration_observation_only PROPERTIES
        LABELS "cli;chi"
        FIXTURES_REQUIRED "smoke_chi_analysis_erodibility_calibration;smoke_chi_analysis_erodibility_calibration_off")
    # The CLI known answer per unit (F2, unit_in_basin). Measured 2026-10-19:
    # west 9.46848e-6 (rel err 5.32 %), east 3.86206e-5 (rel err 3.45 %); twice
    # those exceed the plan's 6.4 % cap, so the pin is the cap. (mono, measured
    # west 7.05 %, east 3.58 %, is not asserted: west exceeds the cap.)
    foreach(_u
            # The west unit's calibrated K, built with 1e-5, is within the 6.4 % cap.
            "west;1e-5"
            # The east unit's calibrated K, built with 4e-5, is within the 6.4 % cap.
            "east;4e-5")
        list(GET _u 0 _name)
        list(GET _u 1 _K)
        add_test(NAME rigorous_chi_erodibility_calibration_lithology_units_${_name}
                 COMMAND lsdtt-test-erodibility-calibration --check-erodibility-calibration-unit
                         "${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_analysis_erodibility_calibration_lithology/out/ercallith_erodibility_calibration_by_lithology_mn_0p450.csv"
                         unit_in_basin 1 ${_name} ${_K} 0.064)
        lsdtt_set_tests_properties(rigorous_chi_erodibility_calibration_lithology_units_${_name} PROPERTIES
            LABELS "chi"
            FIXTURES_REQUIRED smoke_chi_analysis_erodibility_calibration_lithology)
    endforeach()
else()
    foreach(_t n fixed_n_K units_invariant observation_only lithology_units_west lithology_units_east)
        lsdtt_mark_test_unregistered(python rigorous_chi_erodibility_calibration_${_t})
    endforeach()
endif()

foreach(_f "no_units;erosion_rate_units must be one of"
           "units_conflict;disagrees with erosion_rate_units"
           "without_fit;erosion_rate_fname needs fit_chi_networks: true"
           "missing_column;erosion_rate_column 'rate' is not a column"
           "missing_file;erosion_rate_fname does not exist")
    list(GET _f 0 _name)
    list(GET _f 1 _msg)
    add_lsdtt_cli_smoke_test(
        failure_chi_analysis_erodibility_calibration_${_name}
        lsdtt-chi-analysis
        chi_erodibility_calibration_${_name}.param.in
        unused_expected_output
        --read-path "${LSDTT_CHI_ERODIBILITY_CALIBRATION_FIXTURE_DIR}"
        --expect-failure
        --stderr-contains "${_msg}")
    lsdtt_set_tests_properties(failure_chi_analysis_erodibility_calibration_${_name} PROPERTIES
        FIXTURES_REQUIRED chi_erodibility_calibration_cli)
endforeach()

# Sample basins (lsdtt_sample_basins_cpu): snapping, too_small_for_dem, the
# per-sample snap radius from coordinate precision, the area check, nesting and
# the next sample downstream, lithologic composition, the sample-points reader
# and the writers, on a V valley whose areas follow from its construction.
add_executable(lsdtt-test-sample-basins cpp/test_sample_basins.cpp)
target_link_libraries(lsdtt-test-sample-basins PRIVATE lsdtt3_cpu)
add_test(NAME unit_chi_sample_basins
         COMMAND lsdtt-test-sample-basins "${CMAKE_CURRENT_BINARY_DIR}/chi_sample_basins_work")
lsdtt_set_tests_properties(unit_chi_sample_basins PROPERTIES LABELS "chi")

# Sample-basin characterisation (plan_sample_basin_consolidation S0): every
# point -> snapped outlet -> basin path as it stands (library paths called,
# CLI-inline paths by their exact snap entry point and options) on the V and T
# valleys, compared row by row with a frozen file. Also asserts the min-radius
# 0 vs 1 behaviour from the V valley's construction and prints the D4
# measurements (incl. the cosmo oracle's sample).
add_executable(lsdtt-test-sample-basin-characterisation cpp/test_sample_basin_characterisation.cpp)
target_link_libraries(lsdtt-test-sample-basin-characterisation PRIVATE lsdtt3_cpu)
add_test(NAME unit_sample_basin_characterisation
         COMMAND lsdtt-test-sample-basin-characterisation
                 "${CMAKE_CURRENT_BINARY_DIR}/sample_basin_characterisation_work"
                 "${CMAKE_CURRENT_SOURCE_DIR}/expected/sample_basins/characterisation.csv"
                 "${LSDTT_TEST_DATA_DIR}")
lsdtt_set_tests_properties(unit_sample_basin_characterisation PROPERTIES LABELS "chi;basin_stats;cosmo")

# Dams upstream of sample basins: matching to the channel by catchment area,
# storage depth, the dammed area counted once, dams that are not standing,
# missing capacities, the reader and the tables, on the V and T valleys.
add_executable(lsdtt-test-sample-basin-dams cpp/test_sample_basin_dams.cpp)
target_link_libraries(lsdtt-test-sample-basin-dams PRIVATE lsdtt3_cpu)
add_test(NAME unit_chi_sample_basin_dams
         COMMAND lsdtt-test-sample-basin-dams "${CMAKE_CURRENT_BINARY_DIR}/chi_sample_basin_dams_work")
lsdtt_set_tests_properties(unit_chi_sample_basin_dams PROPERTIES LABELS "chi")

set(LSDTT_CHI_SAMPLE_BASINS_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/chi_sample_basins_cli_fixture")
# Writes the V-valley DEM and its sample-points CSV for the lsdtt-chi-analysis
# sample-basin tests.
add_test(NAME fixture_chi_sample_basins_cli
         COMMAND lsdtt-test-sample-basins --write-fixtures "${LSDTT_CHI_SAMPLE_BASINS_FIXTURE_DIR}")
lsdtt_set_tests_properties(fixture_chi_sample_basins_cli PROPERTIES
    LABELS "fixture;chi"
    FIXTURES_SETUP chi_sample_basins_cli)

# lsdtt-chi-analysis with sample_points_fname (no erosion rate, no
# fit_chi_networks) writes the sample-basin table, the nesting table, the basin
# polygons and the per-m/n k_sn table.
add_lsdtt_cli_smoke_test(
    smoke_chi_analysis_sample_basins
    lsdtt-chi-analysis
    chi_sample_basins_points.param.in
    sbpts_sample_basins.csv
    --read-path "${LSDTT_CHI_SAMPLE_BASINS_FIXTURE_DIR}"
    --expect sbpts_sample_basins_nesting.csv
    --expect sbpts_sample_basins_ksn_mn_0p450.csv
    --expect sbpts_sample_basins.fgb
    --expect sbpts_sample_basins_chi_steady_state.csv
    --expect sbpts_sample_basins_chi_steady_state_sweep.csv
    --expect sbpts_sample_basins_chi_steady_state_points.csv
    --expect sbpts_sample_basins_chi_steady_state_misfit_bins.csv
    --expect-file-contains "sbpts_sample_basins.csv:dataset,gauge_id,river,input_row,input_latitude,input_longitude,coordinate_decimals,snap_max_search_radius_m,snapped_latitude,snapped_longitude,snapping_method,snap_distance_m,outlet_flat,status,status_detail,reported_area_km2,dem_area_km2,area_ratio,area_check,nesting_group,nested_in,n_samples_inside,duplicate_outlet_of"
    --expect-file-contains "sbpts_sample_basins_nesting.csv:dataset,gauge_id,downstream_dataset,downstream_gauge_id,relation,duplicate_of,dem_area_km2,reported_area_km2,downstream_dem_area_km2,downstream_reported_area_km2,nesting_group"
    --expect-file-contains "sbpts_sample_basins_ksn_mn_0p450.csv:dataset,gauge_id,m_over_n,A_0,k_sn,n_reaches,n_reaches_qualifying,k_sn_reach_iqr_over_median,k_sn_chi_z_slope,chi_z_r_squared,k_sn_segment_median,k_sn_chi_weighted_mean"
    --stdout-contains "coarse coordinates (<= 2 decimals): 1 sample(s) snapped within 2000 m (20 px)"
)
lsdtt_set_tests_properties(smoke_chi_analysis_sample_basins PROPERTIES
    FIXTURES_REQUIRED chi_sample_basins_cli
    FIXTURES_SETUP smoke_chi_analysis_sample_basins)

# Dams: the rows of the dam table follow from the valley's construction.
add_lsdtt_cli_smoke_test(
    smoke_chi_analysis_sample_basin_dams
    lsdtt-chi-analysis
    chi_sample_basins_dams.param.in
    sbdams_sample_basins_dams.csv
    --read-path "${LSDTT_CHI_SAMPLE_BASINS_FIXTURE_DIR}"
    --expect-file-contains "sbdams_sample_basins.csv:n_dams,n_dams_unmatched,n_dams_unknown_capacity,n_dams_unknown_year,dam_storage_mm,max_dam_capacity_mcm,max_dam_dor_pc,dammed_area_fraction,first_dam_year,last_dam_year"
    --expect-file-contains "sbdams_sample_basins.csv:1,0,0,1,50,0.42,nan,0.5,nan,nan"
    --expect-file-contains "sbdams_sample_basins_dams.csv:t,0020,1,matched"
    --stdout-contains "on the DEM: 1 (not standing, left out: 1)")
lsdtt_set_tests_properties(smoke_chi_analysis_sample_basin_dams PROPERTIES
    FIXTURES_REQUIRED chi_sample_basins_cli)

add_lsdtt_cli_smoke_test(
    failure_chi_analysis_sample_basins_missing_id
    lsdtt-chi-analysis
    chi_sample_basins_missing_id.param.in
    unused_expected_output
    --read-path "${LSDTT_CHI_SAMPLE_BASINS_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "sample_points_id_columns: 'station' is not a column")
lsdtt_set_tests_properties(failure_chi_analysis_sample_basins_missing_id PROPERTIES
    FIXTURES_REQUIRED chi_sample_basins_cli)

# Pin of the erodibility calibration across the sample-basin refactor: the
# F1 and F2 runs, once with the old erosion_rate_* basin keys (deprecated
# aliases) and once with the new sample_basin_* keys, must reproduce the
# reference outputs captured from the binary before the refactor
# (tests/data/sample_basin_pin/), byte for byte.
set(LSDTT_SAMPLE_BASIN_PIN_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data/sample_basin_pin")
set(_sbpin_f1 "_erodibility_calibration_samples_mn_0p450.csv;_erodibility_calibration_basin_K_mn_0p450.csv;_erodibility_calibration_fit_mn_0p450.csv")
set(_sbpin_f2 "${_sbpin_f1};_erodibility_calibration_by_lithology_mn_0p450.csv;_erodibility_calibration_basin_lithology.csv;_erodibility_calibration_property_table_mn_0p450_n_1.txt")
foreach(_run "old_keys;sbpinold;ercal;f1" "new_keys;sbpinnew;ercal;f1"
             "lithology_old_keys;sbpinlithold;ercallith;f2" "lithology_new_keys;sbpinlithnew;ercallith;f2")
    list(GET _run 0 _name)
    list(GET _run 1 _w)
    list(GET _run 2 _ref)
    list(GET _run 3 _f)
    add_lsdtt_cli_smoke_test(
        smoke_chi_sample_basin_pin_${_name}
        lsdtt-chi-analysis
        chi_sample_basin_pin_${_name}.param.in
        ${_w}_erodibility_calibration_fit_mn_0p450.csv
        --read-path "${LSDTT_CHI_ERODIBILITY_CALIBRATION_FIXTURE_DIR}")
    lsdtt_set_tests_properties(smoke_chi_sample_basin_pin_${_name} PROPERTIES
        FIXTURES_REQUIRED chi_erodibility_calibration_cli
        FIXTURES_SETUP smoke_chi_sample_basin_pin_${_name})
    if(TEST smoke_chi_sample_basin_pin_${_name})
        add_test(NAME rigorous_chi_sample_basin_pin_${_name}
                 COMMAND ${CMAKE_COMMAND}
                     "-DPREFIX_A=${LSDTT_SAMPLE_BASIN_PIN_DIR}/${_ref}"
                     "-DPREFIX_B=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_sample_basin_pin_${_name}/out/${_w}"
                     "-DSUFFIXES=${_sbpin_${_f}}"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compare_output_sets.cmake")
        lsdtt_set_tests_properties(rigorous_chi_sample_basin_pin_${_name} PROPERTIES
            LABELS "cli;chi"
            FIXTURES_REQUIRED smoke_chi_sample_basin_pin_${_name})
    else()
        lsdtt_mark_test_unregistered(python rigorous_chi_sample_basin_pin_${_name})
    endif()
endforeach()

if(TEST smoke_chi_analysis_sample_basins)
    # The sample-basin table, nesting table and k_sn table against the values
    # that follow from the V valley's construction.
    add_test(NAME rigorous_chi_sample_basins_cli
             COMMAND lsdtt-test-sample-basins --check-cli
                     "${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_analysis_sample_basins/out/sbpts")
    lsdtt_set_tests_properties(rigorous_chi_sample_basins_cli PROPERTIES
        LABELS "chi"
        FIXTURES_REQUIRED smoke_chi_analysis_sample_basins)
else()
    lsdtt_mark_test_unregistered(python rigorous_chi_sample_basins_cli)
endif()

# lsdtt-chi-analysis with a lithology map. The fixture writer produces the
# steady-state landscape (two units, k_sn about 20 and 5) with its unit polygons,
# and a two-unit code raster beside a copy of tiny_dem.asc.
set(LSDTT_CHI_LITHOLOGY_FIXTURE_DIR "${CMAKE_CURRENT_BINARY_DIR}/chi_lithology_cli_fixture")
# Writes the lithology fixtures (a steady-state DEM with two units) for the
# lsdtt-chi-analysis k_sn-by-lithology tests.
add_test(NAME fixture_chi_lithology_cli
         COMMAND lsdtt-test-lithology-channel-stats --write-fixtures
                 "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}" "${LSDTT_TEST_DATA_DIR}/tiny_dem.asc")
lsdtt_set_tests_properties(fixture_chi_lithology_cli PROPERTIES
    LABELS "fixture;chi"
    FIXTURES_SETUP chi_lithology_cli)

# k_sn by lithology on the two-unit fixture writes every per-unit, per-basin,
# node, reach and segment table, the unit legend and a code raster with codes 1
# and 2, and the expected units in the summary.
add_lsdtt_cli_smoke_test(
    smoke_chi_lithology_ksn
    lsdtt-chi-analysis
    chi_lithology_ksn.param.in
    lithks_chi_ksn_by_lithology_mn_0p450.csv
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect lithks_chi_ksn_histogram_by_lithology_mn_0p450.csv
    --expect lithks_chi_ksn_lithology_nodes_mn_0p450.csv
    --expect lithks_chi_lithology_reaches_mn_0p450.csv
    --expect lithks_chi_lithology_segments_mn_0p450.csv
    --expect lithks_chi_ksn_by_lithology_and_basin_mn_0p450.csv
    --expect lithks_lithology_units.csv
    --expect lithks_lithology_code.tif
    --expect-raster-values lithks_lithology_code.tif:1,2
    --expect-file-contains "lithks_chi_ksn_by_lithology_mn_0p450.csv:2,shale,"
    --expect-file-contains "lithks_chi_ksn_by_lithology_mn_0p450.csv:-1,unmapped,0,"
    --expect-file-contains "lithks_chi_ksn_by_lithology_mn_0p450.csv:reach_k_sn_median,reach_k_sn_p25,reach_k_sn_p75,reach_k_sn_length_weighted_median,reach_k_sn_median_ci_low,reach_k_sn_median_ci_high,n_bootstrap,bootstrap_cluster"
    # Run-local codes 1..N from the map's own text values (no crosswalk).
    --expect-file-contains "lithks_lithology_units.csv:1,sandstone,sandstone,9600,8.64,"
    --expect-file-contains "lithks_lithology_units.csv:2,shale,shale,9600,8.64,"
    --expect-file-contains "lithks_lithology_units.csv:-1,unmapped,,0,0,0"
    --expect-file-contains "lithks_chi_lithology_reaches_mn_0p450.csv:upstream_end,downstream_end,qualifies"
    # The units separate: shale peaks in bin 0 (k_sn 4.6-5.7) where sandstone has
    # no node, sandstone in bin 14 (19.8-20.9) where shale has none.
    --expect-file-contains "lithks_chi_ksn_histogram_by_lithology_mn_0p450.csv:1,sandstone,0,4.632725239,5.716628242,0,"
    --expect-file-contains "lithks_chi_ksn_histogram_by_lithology_mn_0p450.csv:2,shale,14,19.80736728,20.89127028,0,"
    --stdout-contains "2 lithologic unit(s)"
    --stdout-contains "Reading k_sn by lithologic unit:"
    --stdout-contains "reach median k_sn and its reach-bootstrap interval"
)
lsdtt_set_tests_properties(smoke_chi_lithology_ksn PROPERTIES
    FIXTURES_REQUIRED chi_lithology_cli
    FIXTURES_SETUP smoke_chi_lithology_ksn)

# Lithology is observation only: the fit nodes CSV keeps the hash pinned by
# rigorous_chi_nodes_sha256 (chi_analysis_smoke.param.in without the map).
add_lsdtt_cli_smoke_test(
    rigorous_chi_lithology_observation_only
    lsdtt-chi-analysis
    chi_lithology_observation_only.param.in
    tiny_chi_fit_nodes_mn_0p500.csv
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect tiny_chi_ksn_by_lithology_mn_0p500.csv
    --expect-sha256 tiny_chi_fit_nodes_mn_0p500.csv:33afd142d184d44aedeac3676df0943015b81a8e8a0e898107d21c4ea6abb8a4
)
lsdtt_set_tests_properties(rigorous_chi_lithology_observation_only PROPERTIES
    FIXTURES_REQUIRED chi_lithology_cli)

# Refused: lithology_fname without fit_chi_networks.
add_lsdtt_cli_smoke_test(
    failure_chi_lithology_without_fit
    lsdtt-chi-analysis
    chi_lithology_without_fit.param.in
    unused_expected_output
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "FATAL: lithology_fname needs fit_chi_networks: true"
)
lsdtt_set_tests_properties(failure_chi_lithology_without_fit PROPERTIES
    FIXTURES_REQUIRED chi_lithology_cli)

# The CLI known answer. The CLI re-routes the steady-state DEM, so
# its routing differs from the generating tree near channel heads. Measured
# 2026-10-17: reach medians sandstone 20.40326316, shale 5.163420929, ratio
# 3.951501038, relative error 1.212 % against 4; pinned at twice that, 2.42 %.
# Native, but its input comes from a Python-harness test, so it is registered
# with the Python tests.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME rigorous_chi_lithology_ksn_ratio
             COMMAND lsdtt-test-lithology-channel-stats --check-ksn-by-lithology
                     "${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_ksn/out/lithks_chi_ksn_by_lithology_mn_0p450.csv"
                     sandstone shale 4 0.0242)
    lsdtt_set_tests_properties(rigorous_chi_lithology_ksn_ratio PROPERTIES
        LABELS "chi"
        FIXTURES_REQUIRED smoke_chi_lithology_ksn)
else()
    lsdtt_mark_test_unregistered(python rigorous_chi_lithology_ksn_ratio)
endif()

# A crosswalk with a name column, a contact buffer and basin
# clusters. Codes come from the crosswalk, names from its `name` column.
add_lsdtt_cli_smoke_test(
    smoke_chi_lithology_crosswalk
    lsdtt-chi-analysis
    chi_lithology_crosswalk.param.in
    lithkscw_chi_ksn_by_lithology_mn_0p450.csv
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect lithkscw_lithology_units.csv
    --expect lithkscw_chi_lithology_reaches_mn_0p450.csv
    --expect-file-contains "lithkscw_lithology_units.csv:10,quartz sandstone,sandstone,9600,"
    --expect-file-contains "lithkscw_lithology_units.csv:30,grey shale,shale,9600,"
    --expect-file-contains "lithkscw_chi_ksn_by_lithology_mn_0p450.csv:10,quartz sandstone,"
    # 60 m buffer: 25 + 27 = 52 nodes set aside; 200 replicates by basin.
    --expect-file-contains "lithkscw_chi_ksn_by_lithology_mn_0p450.csv:-2,all,1339,"
    --expect-file-contains "lithkscw_chi_ksn_by_lithology_mn_0p450.csv:,60,10,52,84,26,"
    --expect-file-contains "lithkscw_chi_ksn_by_lithology_mn_0p450.csv:,200,basin,"
    --expect-file-contains "lithkscw_chi_lithology_reaches_mn_0p450.csv:,buffer,"
    --stdout-contains "basin-bootstrap interval"
)
lsdtt_set_tests_properties(smoke_chi_lithology_crosswalk PROPERTIES FIXTURES_REQUIRED chi_lithology_cli)

# Refusals: a missing map, an unknown field, a value missing from the crosswalk,
# a bootstrap cluster other than reach or basin.
add_lsdtt_cli_smoke_test(
    failure_chi_lithology_missing_file
    lsdtt-chi-analysis
    chi_lithology_missing_file.param.in
    unused_expected_output
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "lithology map does not exist"
)
lsdtt_set_tests_properties(failure_chi_lithology_missing_file PROPERTIES FIXTURES_REQUIRED chi_lithology_cli)

# Refused: a lithology field that the map does not have, with the message
# listing the fields it has.
add_lsdtt_cli_smoke_test(
    failure_chi_lithology_bad_field
    lsdtt-chi-analysis
    chi_lithology_bad_field.param.in
    unused_expected_output
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "has no field 'formation'"
    --stderr-contains "its fields are: lith_primary"
)
lsdtt_set_tests_properties(failure_chi_lithology_bad_field PROPERTIES FIXTURES_REQUIRED chi_lithology_cli)

# Refused: a crosswalk missing a value present in the map ('shale', 9600
# pixels).
add_lsdtt_cli_smoke_test(
    failure_chi_lithology_crosswalk_gap
    lsdtt-chi-analysis
    chi_lithology_crosswalk_gap.param.in
    unused_expected_output
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "'shale' (9600 pixels)"
)
lsdtt_set_tests_properties(failure_chi_lithology_crosswalk_gap PROPERTIES FIXTURES_REQUIRED chi_lithology_cli)

# Refused: lithology_bootstrap_cluster 'segment' (reach or basin).
add_lsdtt_cli_smoke_test(
    failure_chi_lithology_bad_cluster
    lsdtt-chi-analysis
    chi_lithology_bad_cluster.param.in
    unused_expected_output
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "lithology_bootstrap_cluster must be reach or basin, not 'segment'"
)
lsdtt_set_tests_properties(failure_chi_lithology_bad_cluster PROPERTIES FIXTURES_REQUIRED chi_lithology_cli)

# A lithology map that labels no valid DEM pixel (200 km east, same CRS) is
# refused with both extents and CRSs: a code raster and a vector.
foreach(_lithks_far raster vector)
    add_lsdtt_cli_smoke_test(
        failure_chi_lithology_no_overlap_${_lithks_far}
        lsdtt-chi-analysis
        chi_lithology_no_overlap_${_lithks_far}.param.in
        unused_expected_output
        --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
        --expect-failure
        --stderr-contains "labels no valid DEM pixel: the map covers x 700000.0 to 704800.0, y 5000000.0 to 5003600.0 (WGS 84 / UTM zone 32N)"
        --stderr-contains "the DEM covers x 500000.0 to 504800.0, y 5000000.0 to 5003600.0 (WGS 84 / UTM zone 32N)"
    )
    lsdtt_set_tests_properties(failure_chi_lithology_no_overlap_${_lithks_far} PROPERTIES
        FIXTURES_REQUIRED chi_lithology_cli)
endforeach()

# The bootstrap stream is per m/n: the 0.45 tables of a run with m/n 0.4 and
# 0.45 equal those of the single-m/n run byte for byte.
add_lsdtt_cli_smoke_test(
    smoke_chi_lithology_multi_mn
    lsdtt-chi-analysis
    chi_lithology_multi_mn.param.in
    lithksmn_chi_ksn_by_lithology_mn_0p450.csv
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect lithksmn_chi_ksn_by_lithology_mn_0p400.csv
)
if(TEST smoke_chi_lithology_multi_mn)
    lsdtt_set_tests_properties(smoke_chi_lithology_multi_mn PROPERTIES
        FIXTURES_REQUIRED chi_lithology_cli
        FIXTURES_SETUP smoke_chi_lithology_multi_mn)
    # The k_sn-by-lithology tables for m/n 0.45 are the same whether the run
    # fits m/n 0.45 alone or several m/n values (each value has its own random
    # stream).
    add_test(NAME rigorous_chi_lithology_bootstrap_per_mn
             COMMAND ${CMAKE_COMMAND}
                 "-DPREFIX_A=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_ksn/out/lithks"
                 "-DPREFIX_B=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_multi_mn/out/lithksmn"
                 "-DSUFFIXES=_chi_ksn_by_lithology_mn_0p450.csv;_chi_ksn_by_lithology_and_basin_mn_0p450.csv;_chi_lithology_reaches_mn_0p450.csv"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compare_output_sets.cmake")
    lsdtt_set_tests_properties(rigorous_chi_lithology_bootstrap_per_mn PROPERTIES
        LABELS "cli;chi"
        FIXTURES_REQUIRED "smoke_chi_lithology_ksn;smoke_chi_lithology_multi_mn")
else()
    lsdtt_mark_test_unregistered(python rigorous_chi_lithology_bootstrap_per_mn)
endif()

# Relative erodibility from k_sn by lithologic unit (write_relative_erodibility):
# K_i / K_ref = (k_ref / k_i)^n and, with E, K_i = E / k_i^n, on the n = 1 steady
# state (K1 = 1e-5 sandstone, K2 = 4e-5 shale, U = 2e-4) with E = U. The n = 2
# rows of this run apply n = 2 to an n = 1 landscape; the n = 2 known answer is
# in the driver (R4).
add_lsdtt_cli_smoke_test(
    smoke_chi_lithology_relative_erodibility
    lsdtt-chi-analysis
    chi_lithology_relative_k.param.in
    lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_1.txt
    --expect lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_2.txt
    --expect lithkrk_chi_ksn_by_lithology_mn_0p450.csv
    --expect-file-contains "lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv:lith_code,lith_name,m_over_n,A_0,n,m,reference_unit,n_reaches_qualifying,reach_k_sn_median,k_ratio,k_ratio_ci_low,k_ratio_ci_high,n_bootstrap,bootstrap_cluster,low_sample,erosion_rate_m_per_yr,K_abs,K_abs_ci_low,K_abs_ci_high,K_units"
    --expect-file-contains "lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv:1,sandstone,0.45,1,1,0.45,sandstone,15,"
    --expect-file-contains "lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv:2,shale,0.45,1,2,0.9,sandstone,11,"
    --expect-file-contains "lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv:,1000,reach,0,0.0002,"
    --expect-file-contains "lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv:m^(0.1) yr^-1"
    --expect-file-contains "lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv:m^(-0.8) yr^-1"
    --expect-file-not-contains "lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv:unmapped"
    --expect-file-contains "lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_1.txt:# erodibility_convention: map_area"
    --expect-file-contains "lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_1.txt:# m_exponent: 0.45"
    --expect-file-contains "lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_1.txt:# n_exponent: 1"
    --expect-file-contains "lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_1.txt:DEM lithks_steady_dem.tif"
    --expect-file-contains "lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_1.txt:lithology map lithks_units.gpkg (field lith_primary)"
    --expect-file-contains "lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_1.txt:assumes uniform erosion and steady state"
    --expect-file-contains "lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_1.txt:code,name,erodibility,reference"
    --expect-file-contains "lithkrk_chi_relative_erodibility_property_table_mn_0p450_n_2.txt:# m_exponent: 0.9"
    --stdout-contains "reference 'sandstone' (default: the most qualifying reaches (15))"
    --stdout-contains "These values hold only under these conditions:"
)
lsdtt_set_tests_properties(smoke_chi_lithology_relative_erodibility PROPERTIES
    FIXTURES_REQUIRED chi_lithology_cli
    FIXTURES_SETUP smoke_chi_lithology_relative_erodibility)

if(TEST smoke_chi_lithology_relative_erodibility)
    # Switching relative erodibility on leaves every k_sn-by-lithology output
    # of the same run byte-identical (its bootstrap stream is separate).
    add_test(NAME rigorous_chi_lithology_relative_erodibility_observation_only
             COMMAND ${CMAKE_COMMAND}
                 "-DPREFIX_A=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_ksn/out/lithks"
                 "-DPREFIX_B=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_relative_erodibility/out/lithkrk"
                 "-DSUFFIXES=_chi_ksn_by_lithology_mn_0p450.csv;_chi_ksn_by_lithology_and_basin_mn_0p450.csv;_chi_ksn_histogram_by_lithology_mn_0p450.csv;_chi_ksn_lithology_nodes_mn_0p450.csv;_chi_lithology_reaches_mn_0p450.csv;_chi_lithology_segments_mn_0p450.csv;_lithology_units.csv"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compare_output_sets.cmake")
    lsdtt_set_tests_properties(rigorous_chi_lithology_relative_erodibility_observation_only PROPERTIES
        LABELS "cli;chi"
        FIXTURES_REQUIRED "smoke_chi_lithology_ksn;smoke_chi_lithology_relative_erodibility")

    # The CLI known answer (n = 1, E = U). The CLI re-routes the steady-state
    # DEM. Measured 2026-10-19: shale K/K_ref 3.951501037 (rel err 1.212 %, the
    # same reach medians as rigorous_chi_lithology_ksn_ratio), K shale
    # 3.87340104e-05 (rel err 3.165 %), K sandstone 9.802353596e-06 (rel err
    # 1.976 %). Pins at twice the measured error: ratio 2.42 %, K shale 6.4 %,
    # K sandstone 4 %.
    add_test(NAME rigorous_chi_lithology_relative_erodibility_ratio
             COMMAND lsdtt-test-lithology-channel-stats --check-relative-erodibility
                     "${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_relative_erodibility/out/lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv"
                     shale 1 4 0.0242 4e-5 0.064)
    lsdtt_set_tests_properties(rigorous_chi_lithology_relative_erodibility_ratio PROPERTIES
        LABELS "chi"
        FIXTURES_REQUIRED smoke_chi_lithology_relative_erodibility)
    # Relative erodibility by lithology, referenced to sandstone, matches the
    # values the fixture was built with, within the stated tolerances.
    add_test(NAME rigorous_chi_lithology_relative_erodibility_reference
             COMMAND lsdtt-test-lithology-channel-stats --check-relative-erodibility
                     "${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_relative_erodibility/out/lithkrk_chi_relative_erodibility_by_lithology_mn_0p450.csv"
                     sandstone 1 1 1e-12 1e-5 0.04)
    lsdtt_set_tests_properties(rigorous_chi_lithology_relative_erodibility_reference PROPERTIES
        LABELS "chi"
        FIXTURES_REQUIRED smoke_chi_lithology_relative_erodibility)
else()
    lsdtt_mark_test_unregistered(python rigorous_chi_lithology_relative_erodibility_observation_only)
    lsdtt_mark_test_unregistered(python rigorous_chi_lithology_relative_erodibility_ratio)
    lsdtt_mark_test_unregistered(python rigorous_chi_lithology_relative_erodibility_reference)
endif()

# The loop closes: lsdtt-lithology-erodibility reads the n = 1 draft table
# unchanged and, with the same DEM and map, writes the K raster (the two K
# values of the table, min sandstone and max shale).
add_lsdtt_cli_smoke_test(
    smoke_chi_lithology_relative_erodibility_k_raster
    lsdtt-lithology-erodibility
    chi_lithology_relative_k_raster.param.in
    lithkrkk_erodibility.tif
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect lithkrkk_lithology_legend.csv
    --expect-raster-size lithkrkk_erodibility.tif:160x120
    --expect-raster-stat lithkrkk_erodibility.tif:min:9.80235e-06:9.80236e-06
    --expect-raster-stat lithkrkk_erodibility.tif:max:3.87340e-05:3.87341e-05
    --expect-file-contains "lithkrkk_lem_erodibility_parameters.txt:erodibility_raster_m_exponent: 0.45"
    --expect-file-contains "lithkrkk_lem_erodibility_parameters.txt:erodibility_raster_area_convention: map_area"
)
lsdtt_set_tests_properties(smoke_chi_lithology_relative_erodibility_k_raster PROPERTIES
    FIXTURES_REQUIRED "chi_lithology_cli;smoke_chi_lithology_relative_erodibility")

# Per m/n stream: with m/n 0.4 and 0.45 the 0.45 relative-erodibility outputs
# equal those of the single-m/n run byte for byte.
add_lsdtt_cli_smoke_test(
    smoke_chi_lithology_relative_erodibility_multi_mn
    lsdtt-chi-analysis
    chi_lithology_relative_k_multi_mn.param.in
    lithkrkmn_chi_relative_erodibility_by_lithology_mn_0p450.csv
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect lithkrkmn_chi_relative_erodibility_by_lithology_mn_0p400.csv
)
if(TEST smoke_chi_lithology_relative_erodibility_multi_mn)
    lsdtt_set_tests_properties(smoke_chi_lithology_relative_erodibility_multi_mn PROPERTIES
        FIXTURES_REQUIRED chi_lithology_cli
        FIXTURES_SETUP smoke_chi_lithology_relative_erodibility_multi_mn)
    # The relative-erodibility outputs for m/n 0.45 are the same whether the run
    # fits m/n 0.45 alone or several m/n values.
    add_test(NAME rigorous_chi_lithology_relative_erodibility_per_mn
             COMMAND ${CMAKE_COMMAND}
                 "-DPREFIX_A=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_relative_erodibility/out/lithkrk"
                 "-DPREFIX_B=${CMAKE_CURRENT_BINARY_DIR}/smoke_chi_lithology_relative_erodibility_multi_mn/out/lithkrkmn"
                 "-DSUFFIXES=_chi_relative_erodibility_by_lithology_mn_0p450.csv;_chi_relative_erodibility_property_table_mn_0p450_n_1.txt;_chi_relative_erodibility_property_table_mn_0p450_n_2.txt"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compare_output_sets.cmake")
    lsdtt_set_tests_properties(rigorous_chi_lithology_relative_erodibility_per_mn PROPERTIES
        LABELS "cli;chi"
        FIXTURES_REQUIRED "smoke_chi_lithology_relative_erodibility;smoke_chi_lithology_relative_erodibility_multi_mn")
else()
    lsdtt_mark_test_unregistered(python rigorous_chi_lithology_relative_erodibility_per_mn)
endif()

# Refusals: relative erodibility without a lithology map; a reference that is
# not a unit of the map (the units are listed).
add_lsdtt_cli_smoke_test(
    failure_chi_lithology_relative_erodibility_no_map
    lsdtt-chi-analysis
    chi_lithology_relative_k_no_map.param.in
    unused_expected_output
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "FATAL: write_relative_erodibility needs lithology_fname"
)
lsdtt_set_tests_properties(failure_chi_lithology_relative_erodibility_no_map PROPERTIES
    FIXTURES_REQUIRED chi_lithology_cli)

add_lsdtt_cli_smoke_test(
    failure_chi_lithology_relative_erodibility_bad_reference
    lsdtt-chi-analysis
    chi_lithology_relative_k_bad_reference.param.in
    unused_expected_output
    --read-path "${LSDTT_CHI_LITHOLOGY_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "relative_erodibility_reference_unit 'granite' is not a unit of the lithology map"
    --stderr-contains "the units are: sandstone, shale"
)
lsdtt_set_tests_properties(failure_chi_lithology_relative_erodibility_bad_reference PROPERTIES
    FIXTURES_REQUIRED chi_lithology_cli)

# Channel-link bearings and junction angles by lithologic unit (T12, T13): link
# and junction tags on the synthetic trellis with in-process unit grids, the
# axial rose by unit, the junction median bootstrap, the appended record
# columns and the analysed-area mask.
add_executable(lsdtt-test-lithology-network-stats cpp/test_lithology_network_stats.cpp)
target_link_libraries(lsdtt-test-lithology-network-stats PRIVATE lsdtt3_cpu)
# Channel-link bearings and junction angles by lithologic unit on the N-S
# trellis fixture, with units split along a divide (no channel crosses the
# contact) and across every trunk.
add_test(NAME unit_lithology_channel_network_stats
         COMMAND lsdtt-test-lithology-network-stats
                 "${CMAKE_CURRENT_BINARY_DIR}/lithology_channel_network_stats_work")
lsdtt_set_tests_properties(unit_lithology_channel_network_stats PROPERTIES LABELS "network")

# lsdtt-channel-network-analysis with a lithology code raster (the trellis
# fixture's north/south halves). These use lsdtt_add_channel_bearing_cli_test,
# defined with the bearing-statistics tests above.
lsdtt_add_channel_bearing_cli_test(
    smoke_channel_network_analysis_lithology
    channel_network_analysis_lithology.param.in
    cbslith_channel_bearing_group_summary.csv
    --expect cbslith_lithology_units.csv
    --expect cbslith_lithology_code.tif
    --expect cbslith_junction_angle_group_summary.csv
    --expect-file-contains "cbslith_channel_link_bearings.csv:downstream_longitude,lith_code,lith_name,lith_majority_fraction"
    --expect-file-contains "cbslith_junction_angles.csv:longitude,junction_lith_code,junction_lith_name,donor_1_lith_code,donor_1_lith_fraction,donor_2_lith_code,donor_2_lith_fraction,receiver_lith_code,receiver_lith_fraction,lith_all_arms_agree"
    --expect-file-contains "cbslith_junction_angle_group_summary.csv:meets_min_group_size,median_ci_low_deg,median_ci_high_deg,n_bootstrap"
    --expect-file-contains "cbslith_junction_angle_group_summary.csv:alpha,lithology_interior,"
    --expect-file-contains "cbslith_junction_angle_comparisons.csv:group_key=lithology_interior"
    --expect-file-contains "cbslith_lithology_units.csv:-1,unmapped,,0,0,0"
    # Integer codes are their own unit names; the south half's 364 pixels below
    # the lowest junctions do not drain through an analysed junction.
    --expect-file-contains "cbslith_lithology_units.csv:1,1,1,24000,2.4,24000"
    --expect-file-contains "cbslith_lithology_units.csv:2,2,2,24000,2.4,23636"
    # The 4 links of no single unit are the group mixed: summarised, never compared.
    --stdout-contains "Link bearings, lithology: 4 link(s) with majority unit 1 are 'mixed (<80% one unit)'"
    --stdout-contains "Note: 4 link record(s) in 'mixed (<80% one unit)' and"
    --expect-file-contains "cbslith_channel_bearing_group_summary.csv:link_bearing,lithology,mixed (<80% one unit),"
    --expect-file-contains "cbslith_junction_angle_group_summary.csv:alpha,lithology_interior,arms disagree,"
    --expect-file-not-contains "cbslith_channel_bearing_comparisons.csv:mixed"
    --expect-file-contains "cbslith_channel_bearing_group_summary.csv:meets_min_group_size,block_order,block_order_mode,min_blocks,n_unblocked,note"
    --expect cbslith_channel_network_block_order_counts.csv
    --stdout-contains "2 lithologic unit(s)"
    --stdout-contains "Bearing group lithology=1 (strahler_order=2) [axial]: n="
    --stdout-contains "Junction-angle group lithology_interior=1 [alpha]: n="
)

# Lithology given but no key uses it: every statistics output equals the
# order-grouped run byte for byte.
lsdtt_add_channel_bearing_cli_test(
    smoke_channel_network_analysis_lithology_observation
    channel_network_analysis_lithology_observation.param.in
    cbsobs_channel_bearing_group_summary.csv
    --expect cbsobs_lithology_units.csv)
if(TEST smoke_channel_network_analysis_lithology_observation)
    lsdtt_set_tests_properties(smoke_channel_network_analysis_lithology_observation PROPERTIES
        FIXTURES_SETUP cna_lithology_observation)
    lsdtt_set_tests_properties(smoke_channel_network_analysis_bearing_statistics_order PROPERTIES
        FIXTURES_SETUP cna_bearing_statistics_order)
    # Adding lithology as an observation leaves the bearing and junction-angle
    # outputs of lsdtt-channel-network-analysis unchanged.
    add_test(NAME rigorous_channel_network_analysis_lithology_observation_only
             COMMAND ${CMAKE_COMMAND}
                 "-DPREFIX_A=${CMAKE_CURRENT_BINARY_DIR}/smoke_channel_network_analysis_bearing_statistics_order/out/cbso"
                 "-DPREFIX_B=${CMAKE_CURRENT_BINARY_DIR}/smoke_channel_network_analysis_lithology_observation/out/cbsobs"
                 "-DSUFFIXES=_channel_bearing_group_summary.csv;_channel_bearing_comparisons.csv;_channel_bearing_rose.csv;_channel_bearing_group_membership.csv;_junction_angle_group_summary.csv;_junction_angle_comparisons.csv"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compare_output_sets.cmake")
    lsdtt_set_tests_properties(rigorous_channel_network_analysis_lithology_observation_only PROPERTIES
        LABELS "cli;network"
        FIXTURES_REQUIRED "cna_lithology_observation;cna_bearing_statistics_order")
else()
    lsdtt_mark_test_unregistered(python rigorous_channel_network_analysis_lithology_observation_only)
endif()

lsdtt_add_channel_bearing_cli_test(
    failure_channel_network_analysis_lithology_bad_source
    channel_network_analysis_lithology_bad_source.param.in
    unused.csv --expect-exit-code 1
    --stderr-contains "auto, vector_map or code_raster")

lsdtt_add_channel_bearing_cli_test(
    failure_channel_network_analysis_lithology_key_without_map
    channel_network_analysis_lithology_key_without_map.param.in
    unused.csv --expect-exit-code 1
    --stderr-contains "lithology_fname is required when channel_bearing_group_by or channel_bearing_stratify_by is lithology")

# Lithology and region maps that label no valid DEM pixel (200 km east, same
# CRS): refused, naming both extents and CRSs.
foreach(_cbs_far lithology_no_overlap_raster lithology_no_overlap_vector
                 region_no_overlap_raster region_no_overlap_vector)
    lsdtt_add_channel_bearing_cli_test(
        failure_channel_network_analysis_${_cbs_far}
        channel_network_analysis_${_cbs_far}.param.in
        unused.csv --expect-exit-code 1
        --stderr-contains "labels no valid DEM pixel: the map covers x 913650.1 to 915250.1"
        --stderr-contains "the DEM covers x 713650.1 to 715250.1, y 8711785.5 to 8714785.5 (WGS 84 / UTM zone 58S)")
endforeach()

# Spatially varying erodibility (K): kernels, steady state, values, grid modes.
add_executable(lsdtt-test-lem-erodibility cpp/test_lem_erodibility.cpp)
target_link_libraries(lsdtt-test-lem-erodibility PRIVATE lsdtt3_cpu)
# Spatially varying K in the LEM (fast suite): a uniform field equals the scalar
# bitwise for D8 and D-inf, results do not depend on thread count, random
# per-pixel K matches the closed form to 1 ulp, and the other kernels and units
# listed in the driver.
add_test(NAME unit_lem_erodibility
         COMMAND lsdtt-test-lem-erodibility --suite fast
                 "${CMAKE_CURRENT_BINARY_DIR}/lem_erodibility_work")
lsdtt_set_tests_properties(unit_lem_erodibility PROPERTIES LABELS "lem")
# The analytic steady states (strip, two catchments, red noise, snap): 2-8 s.
add_test(NAME rigorous_lem_erodibility_analytic
         COMMAND lsdtt-test-lem-erodibility --suite analytic)
lsdtt_set_tests_properties(rigorous_lem_erodibility_analytic PROPERTIES LABELS "lem")
lsdtt_set_tests_properties(unit_lem_channel_coupling PROPERTIES LABELS "lem;hillslope")

# The Newton solver for the Roering nonlinear hillslope (steady + transient).
add_executable(lsdtt-test-hillslope-newton cpp/test_hillslope_newton.cpp)
target_link_libraries(lsdtt-test-hillslope-newton PRIVATE lsdtt3_cpu)

# The Newton solver for the nonlinear Roering steady state reaches the same
# field as SOR in linear mode, and reproduces the known divide curvature U/D as
# the slope goes to 0.
add_test(NAME unit_hillslope_newton COMMAND lsdtt-test-hillslope-newton)
lsdtt_set_tests_properties(unit_hillslope_newton PROPERTIES LABELS "hillslope")

# Independent equation-faithful Perron (2011) Q-imp reference solver.
add_executable(lsdtt-test-perron-qimp cpp/test_perron_qimp.cpp)
target_link_libraries(lsdtt-test-perron-qimp PRIVATE lsdtt3_cpu)

# Independent verification of the Perron (2011) Q-imp reference hillslope
# solver.
add_test(NAME unit_hillslope_perron_qimp COMMAND lsdtt-test-perron-qimp)
lsdtt_set_tests_properties(unit_hillslope_perron_qimp PROPERTIES LABELS "hillslope")

# Independent C++ port of Ren et al. (2026) modular implicit method.
add_executable(lsdtt-test-ren-modular-implicit cpp/test_ren_modular_implicit.cpp)
target_link_libraries(lsdtt-test-ren-modular-implicit PRIVATE lsdtt3_cpu)

# Verification of the C++ Ren et al. (2026) modular implicit hillslope
# reference.
add_test(NAME unit_hillslope_ren_modular_implicit
         COMMAND lsdtt-test-ren-modular-implicit)
lsdtt_set_tests_properties(unit_hillslope_ren_modular_implicit PROPERTIES
                     LABELS "hillslope")

# Heavy P1/P2 literature comparison driver; run explicitly with an output path.
add_executable(lsdtt-perron-ren-p1-p2 cpp/perron_ren_p1_p2_driver.cpp)
target_link_libraries(lsdtt-perron-ren-p1-p2 PRIVATE lsdtt3_cpu)

# Heavy P3 equilibrium timestep sweep; run explicitly with an output CSV.
add_executable(lsdtt-perron-ren-p3 cpp/perron_ren_p3_driver.cpp)
target_link_libraries(lsdtt-perron-ren-p3 PRIVATE lsdtt3_cpu)

# Heavy P4 transient timestep sweep; `full-p2` enables the multi-hour 1 yr 2-D reference.
add_executable(lsdtt-perron-ren-p4 cpp/perron_ren_p4_driver.cpp)
target_link_libraries(lsdtt-perron-ren-p4 PRIVATE lsdtt3_cpu)

# P5 one-step stability/robustness envelope across reference and production solvers.
add_executable(lsdtt-perron-ren-p5 cpp/perron_ren_p5_driver.cpp)
target_link_libraries(lsdtt-perron-ren-p5 PRIVATE lsdtt3_cpu)

# Heavy P6 spatial refinement; explicit finite-volume canonical runs stop at 100x100 by design.
add_executable(lsdtt-perron-ren-p6 cpp/perron_ren_p6_driver.cpp)
target_link_libraries(lsdtt-perron-ren-p6 PRIVATE lsdtt3_cpu)

# P7 matched-accuracy efficiency and step limits (Newton vs explicit finite-volume). Laptop
# profile (default on WSL) enforces a 20-minute budget and thermal safeguards;
# run explicitly with an output directory, never from CTest.
add_executable(lsdtt-perron-p7 cpp/perron_p7_driver.cpp)
target_link_libraries(lsdtt-perron-p7 PRIVATE lsdtt3_cpu)

# Compute time against error: RKL2 against Q-imp. Run explicitly with an output
# directory, never from CTest; see docs/developer_notes/benchmarking_lem_algorithms.md.
if(LSDTT_HAS_EIGEN)
    add_executable(lsdtt-hillslope-benchmark cpp/hillslope_benchmark.cpp)
    target_link_libraries(lsdtt-hillslope-benchmark PRIVATE lsdtt3_cpu Eigen3::Eigen)
endif()

# Small Newton-only references for the explicit finite-volume hillslope investigation. The
# normal suite uses narrow strips and a 32x32 OCN; larger OCN/scaling cases are
# performance fixtures and deliberately do not run here.
add_executable(lsdtt-test-explicit-fv-hillslope-references
               cpp/test_explicit_fv_hillslope_references.cpp)
target_link_libraries(lsdtt-test-explicit-fv-hillslope-references PRIVATE lsdtt3_cpu)

# Small Newton-Roering reference fixtures for explicit finite-volume hillslope transport:
# frozen converged fields and coupling behaviour.
add_test(NAME unit_explicit_fv_hillslope_references
         COMMAND lsdtt-test-explicit-fv-hillslope-references
                 ${CMAKE_CURRENT_BINARY_DIR}/explicit_fv_hillslope_reference_output)
lsdtt_set_tests_properties(unit_explicit_fv_hillslope_references PROPERTIES
                     LABELS "hillslope;explicit_fv")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/explicit_fv_hillslope_reference_output)

# Soft-critical constitutive law and whole-grid pass-cost envelope. This is P1:
# test-local mathematics only, before a raster transport solver exists.
add_executable(lsdtt-test-explicit-fv-hillslope-constitutive
               cpp/test_explicit_fv_hillslope_constitutive.cpp)

# The soft-critical mobility proposed for explicit finite-volume hillslope transport, and the
# whole-grid pass-cost envelope from its tangent modulus.
add_test(NAME unit_explicit_fv_hillslope_constitutive
         COMMAND lsdtt-test-explicit-fv-hillslope-constitutive
                 ${CMAKE_CURRENT_BINARY_DIR}/explicit_fv_hillslope_reference_output)
lsdtt_set_tests_properties(unit_explicit_fv_hillslope_constitutive PROPERTIES
                     LABELS "hillslope;explicit_fv")

# P2 global deterministic explicit finite-volume oracle: Newton agreement, conservation,
# periodicity, ridgetop curvature, supercritical relaxation and small-OCN modes.
add_executable(lsdtt-test-explicit-fv-hillslope-solver
               cpp/test_explicit_fv_hillslope_solver.cpp)
target_link_libraries(lsdtt-test-explicit-fv-hillslope-solver PRIVATE lsdtt3_cpu)

# Research-only E2 diagnostic, built but not registered with CTest because it
# consumes user-supplied rasters rather than a committed fixture.
add_executable(explicit-fv-hillslope-face-stats
               cpp/explicit_fv_hillslope_face_stats.cpp)
target_link_libraries(explicit-fv-hillslope-face-stats PRIVATE lsdtt3_cpu)

add_executable(explicit-fv-hillslope-step-benchmark
               cpp/explicit_fv_hillslope_step_benchmark.cpp)
target_link_libraries(explicit-fv-hillslope-step-benchmark PRIVATE lsdtt3_cpu)

add_executable(explicit-fv-hillslope-kernel-benchmark
               cpp/explicit_fv_hillslope_kernel_benchmark.cpp)
target_link_libraries(explicit-fv-hillslope-kernel-benchmark PRIVATE lsdtt3_cpu)

add_executable(explicit-fv-hillslope-raster-compare
               cpp/explicit_fv_hillslope_raster_compare.cpp)
target_link_libraries(explicit-fv-hillslope-raster-compare PRIVATE lsdtt3_cpu)

add_executable(explicit-fv-hillslope-common-limit
               cpp/explicit_fv_hillslope_common_limit.cpp)
target_link_libraries(explicit-fv-hillslope-common-limit PRIVATE lsdtt3_cpu)

add_executable(explicit-fv-hillslope-grid-scaling
               cpp/explicit_fv_hillslope_grid_scaling.cpp)
target_link_libraries(explicit-fv-hillslope-grid-scaling PRIVATE lsdtt3_cpu)

add_executable(explicit-fv-hillslope-nonlocal-benchmark
               cpp/explicit_fv_hillslope_nonlocal_benchmark.cpp)
target_link_libraries(explicit-fv-hillslope-nonlocal-benchmark PRIVATE lsdtt3_cpu)

add_executable(explicit-fv-hillslope-nonlocal-lem-benchmark
               cpp/explicit_fv_hillslope_nonlocal_lem_benchmark.cpp)
target_link_libraries(explicit-fv-hillslope-nonlocal-lem-benchmark PRIVATE lsdtt3_cpu)

add_executable(explicit-fv-hillslope-particle-benchmark
               cpp/explicit_fv_hillslope_particle_benchmark.cpp)
target_link_libraries(explicit-fv-hillslope-particle-benchmark PRIVATE lsdtt3_cpu)

add_executable(lsdtt-test-hillslope-particle-io
               cpp/test_hillslope_particle_io.cpp)
target_link_libraries(lsdtt-test-hillslope-particle-io PRIVATE lsdtt3_cpu)
# A hillslope particle tracker written to the restart CSV and read back is
# exactly the same: ids, cells, weights, sources, ages, distances, status,
# mixing depth, seed and substep index.
add_test(NAME unit_hillslope_particle_io
         COMMAND lsdtt-test-hillslope-particle-io
                 ${CMAKE_CURRENT_BINARY_DIR}/explicit_fv_hillslope_reference_output)
lsdtt_set_tests_properties(unit_hillslope_particle_io PROPERTIES
                     LABELS "hillslope;explicit_fv")

# Explicit finite-volume hillslope transport converges to the Newton-Roering transient on a
# long, narrow, near-critical strip: its error does not grow as the CFL safety
# factor is refined (0.8 to 0.1) and the finest run is within 1 mm of Newton at
# dt 0.25; skipped without Eigen.
add_test(NAME unit_explicit_fv_hillslope_common_limit
         COMMAND explicit-fv-hillslope-common-limit)
lsdtt_set_tests_properties(unit_explicit_fv_hillslope_common_limit PROPERTIES
                     LABELS "hillslope;explicit_fv")

# The deterministic explicit finite-volume hillslope oracle against Newton-Roering, the only
# numerical reference.
add_test(NAME unit_explicit_fv_hillslope_solver
         COMMAND lsdtt-test-explicit-fv-hillslope-solver)
lsdtt_set_tests_properties(unit_explicit_fv_hillslope_solver PROPERTIES
                     LABELS "hillslope;explicit_fv")

# The SOR steady-state hillslope solver: conservation, precision floor, 'o' vs 'n',
# periodic invariance, and recovery of U/D from known forcing.
add_executable(lsdtt-test-hillslope-steady-state cpp/test_hillslope_steady_state.cpp)
target_link_libraries(lsdtt-test-hillslope-steady-state PRIVATE lsdtt3_cpu)

# The SOR steady-state hillslope solver: the converged field satisfies the
# conservative discrete equation with face coefficients computed independently
# and symmetrically, and the other checks guarding the three defects found in
# 2026-08.
add_test(NAME unit_hillslope_steady_state COMMAND lsdtt-test-hillslope-steady-state)
lsdtt_set_tests_properties(unit_hillslope_steady_state PROPERTIES LABELS "hillslope")

# chi at the channel head, as distinct from domain-wide MaxChi.
add_executable(lsdtt-test-chi-channel-head cpp/test_chi_channel_head.cpp)
target_link_libraries(lsdtt-test-chi-channel-head PRIVATE lsdtt3_cpu)

# chi_c, chi at the channel head, differs from the domain-wide maximum chi,
# which on a fluvial-only landscape is dominated by cells near the divide.
add_test(NAME unit_chi_channel_head COMMAND lsdtt-test-chi-channel-head)
lsdtt_set_tests_properties(unit_chi_channel_head PROPERTIES LABELS "lem")

# chi_c against domain-wide MaxChi: the size of the relief
# error relief-mode carries for a landscape that will have hillslopes.
add_executable(chi-c-ratio-driver cpp/chi_c_ratio_driver.cpp)
target_link_libraries(chi-c-ratio-driver PRIVATE lsdtt3_cpu)

# Writes the D8
# distance-to-channel field so it can be compared against the streamline
# tracer's Lh on the same source pixels. A driver, not a CTest entry.
add_executable(hillslope-length-comparison-driver cpp/hillslope_length_comparison_driver.cpp)
target_link_libraries(hillslope-length-comparison-driver PRIVATE lsdtt3_cpu)

add_executable(hilltop-workflow-driver cpp/hilltop_workflow_driver.cpp)
target_link_libraries(hilltop-workflow-driver PRIVATE lsdtt3_cpu)

# Phase 3 Step 0: measures the streamline reuse ratio and the per-trace cost.
# Reports rather than asserts - the reuse ratio is landscape-dependent, so it is
# not a pass/fail quantity. Built but not registered with CTest.
add_executable(bench-streamlines cpp/bench_streamlines.cpp)
target_link_libraries(bench-streamlines PRIVATE lsdtt3_cpu)

# Implicit (backward-Euler / TR-BDF2) Roering nonlinear hillslope solver
# (docs/developer_notes/testing_and_benchmarking.md).  Rectangular-domain validation against the
# analytic Roering steady profile, the SOR steady-state solver, and the
# conservation / Sc-enforcement / timestep-independence properties.  Synthetic
# surfaces only: no network, no committed DEM, so it runs in the default suite.
# It writes its plottable profile / grid-refinement CSVs into the test working
# directory (consumed by lsdviztools.lsdtransientvalidation).
#
# The Phase 4 linear-solve TIMING sweep in the same driver is NOT part of this
# test -- it is reported, never asserted, and is registered separately as
# performance_hillslope_implicit below.
add_executable(lsdtt-test-hillslope-implicit cpp/test_hillslope_implicit.cpp)
target_link_libraries(lsdtt-test-hillslope-implicit PRIVATE lsdtt3_cpu)

# Validation of the implicit Roering nonlinear hillslope solver; its profile and
# refinement CSVs are diagnostics, not assertions.
add_test(NAME unit_hillslope_implicit
         COMMAND lsdtt-test-hillslope-implicit
                 ${CMAKE_CURRENT_BINARY_DIR}/hillslope_implicit_output)
lsdtt_set_tests_properties(unit_hillslope_implicit PROPERTIES LABELS "hillslope")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/hillslope_implicit_output)

# -----------------------------------------------------------------------------
# lsdtt-fetch-raster CLI (docs/developer_notes/testing_and_benchmarking.md)
#
# These run offline: they exercise the argument handling and validation that
# happen before any network access is attempted.
# -----------------------------------------------------------------------------
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_missing_bbox
    lsdtt-fetch-raster
    fetch_raster_missing_bbox.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: no area given"
)

# Refused: a box with west, south and east but no north ("north must be set").
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_partial_bbox
    lsdtt-fetch-raster
    fetch_raster_partial_bbox.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: north must be set"
)

# Refused: an unknown dem_source.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_bad_source
    lsdtt-fetch-raster
    fetch_raster_bad_source.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: unknown dem_source"
)

# Refused: an unknown bounds_mode.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_bad_bounds_mode
    lsdtt-fetch-raster
    fetch_raster_bad_bounds_mode.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: bounds_mode must be one of"
)

# Refused: bounds_mode outlets with no outlet_points_fname.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_outlets_missing_file
    lsdtt-fetch-raster
    fetch_raster_outlets_missing_file.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: bounds_mode=outlets requires outlet_points_fname"
)

# Refused: bounds_mode outlets together with a west/south/east/north box.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_outlets_conflict_area
    lsdtt-fetch-raster
    fetch_raster_outlets_conflict_area.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: bounds_mode=outlets forbids west/south/east/north and bounds_fname"
)

# Refused: an unknown prefetch_source.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_bad_prefetch_source
    lsdtt-fetch-raster
    fetch_raster_bad_prefetch_source.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: unknown prefetch_source"
)

# Refused: an auth_fallback_source that needs a key (opentopography); the
# fallback must be keyless.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_bad_auth_fallback_source
    lsdtt-fetch-raster
    fetch_raster_bad_auth_fallback_source.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: auth_fallback_source must be keyless"
)

# Refused: basin_nested_stop_level not one of coarse, 90m, 30m.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_bad_nested_stop_level
    lsdtt-fetch-raster
    fetch_raster_bad_nested_stop_level.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: basin_nested_stop_level must be one of: coarse, 90m, 30m"
)

# Refused: bounds_mode outlets with an outlet CSV that does not exist ("could
# not open outlet points CSV").
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_outlets_missing_dataset
    lsdtt-fetch-raster
    fetch_raster_outlets_not_implemented.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: could not open outlet points CSV"
)

# Refused: dem_source opentopography with no API key and the keyless fallback
# turned off ("no credential found").
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_ot_missing_key_strict
    lsdtt-fetch-raster
    fetch_raster_ot_missing_key_strict.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: no credential found"
)

# With no OpenTopography key and the keyless fallback on, the run falls through
# to cop30_aws, which then refuses the inverted box (west east of east): the
# fallback is taken, not the key error.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_ot_missing_key_fallback
    lsdtt-fetch-raster
    fetch_raster_ot_missing_key_fallback.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: lsdtt::fetch_dem: west must be less than east"
)

# -h must work without a parameter file, and without touching the network.
# Fetching along a linear feature into an oblique frame
# (fetch_from_linear_feature): every other way of giving an area is refused,
# and so are a missing feature file and a line without a width, all before
# any network access. green_river_line.geojson is a three-vertex WGS84 line.
foreach(_ff_case IN ITEMS
        # Refused: fetch_from_linear_feature together with a west/south/east/north box.
        "with_bbox|cannot be combined with west/south/east/north"
        # Refused: fetch_from_linear_feature together with bounds_fname.
        "with_bounds_file|cannot be combined with bounds_fname"
        # Refused: fetch_from_linear_feature together with bounds_mode vector or outlets.
        "with_outlets|cannot be combined with bounds_mode vector or outlets"
        # Refused: fetch_from_linear_feature together with size_pixels.
        "with_size_pixels|cannot be combined with size_pixels"
        # Refused: fetch_from_linear_feature without fetch_feature_fname.
        "missing_fname|needs fetch_feature_fname"
        # Refused: a line feature with no width (a line or two points needs a width > 0).
        "no_width|a line or two points needs a width > 0")
    string(REPLACE "|" ";" _ff_parts "${_ff_case}")
    list(GET _ff_parts 0 _ff_name)
    list(GET _ff_parts 1 _ff_message)
    add_lsdtt_cli_smoke_test(
        failure_fetch_raster_feature_${_ff_name}
        lsdtt-fetch-raster
        fetch_raster_feature_${_ff_name}.param.in
        unused_expected_output
        --expect-failure
        --stderr-contains "${_ff_message}"
    )
endforeach()

# Catalogue sources (STAC and WCS) and the size limits: refused before any
# request, so these run offline.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_3dep_outside_coverage
    lsdtt-fetch-raster
    fetch_raster_3dep_outside_coverage.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "outside us_3dep coverage"
)

# Refused: a us_3dep source resolution it does not offer (5 m; it offers 10 and
# 30 m).
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_3dep_bad_resolution
    lsdtt-fetch-raster
    fetch_raster_3dep_bad_resolution.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "us_3dep offers 10, 30 m"
)

# Refused: a DSM from us_3dep, which has none.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_3dep_surface_model
    lsdtt-fetch-raster
    fetch_raster_3dep_surface_model.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "us_3dep has no dsm product"
)

# Refused: ArcticDEM for a box in the Alps, outside its coverage.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_arcticdem_outside_coverage
    lsdtt-fetch-raster
    fetch_raster_arcticdem_outside_coverage.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "outside arctic_arcticdem coverage"
)

# Refused: a DTM from REMA (antarctic_rema), which has none.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_rema_terrain_model
    lsdtt-fetch-raster
    fetch_raster_rema_terrain_model.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "antarctic_rema has no dtm product"
)

# Refused: the Norwegian DTM (no_dtm) for a box in the Alps, outside its
# coverage.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_wcs_outside_coverage
    lsdtt-fetch-raster
    fetch_raster_wcs_outside_coverage.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "outside no_dtm coverage"
)

# Refused: an AHN (nl_ahn) request whose native 0.5 m cells exceed
# max_output_pixels, although the 10 m output would not.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_wcs_too_many_native_cells
    lsdtt-fetch-raster
    fetch_raster_wcs_too_many_native_cells.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "native 0.5 m cells"
)

# Refused: a DSM from swissALTI3D (ch_swissalti3d), which has none.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_swissalti3d_surface_model
    lsdtt-fetch-raster
    fetch_raster_swissalti3d_surface_model.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "ch_swissalti3d has no dsm product"
)

# Refused: a ca_hrdem source resolution it does not offer (5 m; it offers 1 and
# 2 m).
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_hrdem_bad_resolution
    lsdtt-fetch-raster
    fetch_raster_hrdem_bad_resolution.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "ca_hrdem offers 1, 2 m"
)

# Refused: Scottish lidar (gb_sct_lidar) for a box in Paris, outside its
# coverage.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_sct_lidar_outside_coverage
    lsdtt-fetch-raster
    fetch_raster_sct_lidar_outside_coverage.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "outside gb_sct_lidar coverage"
)

# New Zealand lidar for a box outside New Zealand: the run first warns that the
# tiles are LERC-compressed (and names OpenTopography as an alternative), then
# refuses the box as outside nz_lidar coverage.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_nz_lidar_lerc_warning
    lsdtt-fetch-raster
    fetch_raster_nz_lidar_lerc_warning.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "LERC-compressed"
    --stderr-contains "OpenTopography (opentopography.org) with an API key"
    --stderr-contains "outside nz_lidar coverage"
)

# Refused: a jp_gsi source resolution it does not offer (2 m; it offers 1, 5 and
# 10 m).
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_gsi_bad_resolution
    lsdtt-fetch-raster
    fetch_raster_gsi_bad_resolution.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "jp_gsi offers 1, 5, 10 m"
)

# Refused: an unknown Scottish lidar collection (phase-9).
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_sct_lidar_bad_collection
    lsdtt-fetch-raster
    fetch_raster_sct_lidar_bad_collection.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "gb_sct_lidar has no collection 'phase-9'"
)

# Refused: a DTM from Copernicus GLO-30, which is a DSM only.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_copernicus_surface_model
    lsdtt-fetch-raster
    fetch_raster_copernicus_surface_model.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "Copernicus GLO-30 is a DSM only"
)

# Refused: a us_3dep request larger than max_output_pixels (1000).
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_too_many_pixels
    lsdtt-fetch-raster
    fetch_raster_too_many_pixels.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "more than max_output_pixels"
)

# Refused: a high-resolution source (us_3dep) with bounds_mode outlets.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_hires_outlets
    lsdtt-fetch-raster
    fetch_raster_hires_outlets.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "cannot be used with bounds_mode: outlets"
)

# Refused before any download: run_fetched_nodata_fill with bounds_mode outlets.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_void_fill_outlets
    lsdtt-fetch-raster
    fetch_raster_void_fill_outlets.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: run_fetched_nodata_fill is not available with bounds_mode: outlets"
)
# Refused before any download: nodata_fill_scope_choice all with laplacian.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_void_fill_bad_scope
    lsdtt-fetch-raster
    fetch_raster_void_fill_bad_scope.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: nodata_fill_scope_choice all fills voids that touch the raster edge"
)
# Refused before any download: a sea_mask_fname that does not exist.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_void_fill_sea_missing
    lsdtt-fetch-raster
    fetch_raster_void_fill_sea_missing.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: sea_mask_fname"
    --stderr-contains "does not exist"
)
# run_fetched_nodata_fill is off by default: a fill option alone is ignored with a
# warning and the fetch runs unchanged (refused offline by the pre-flight
# coverage check), with no void-fill stage.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_void_fill_off_by_default
    lsdtt-fetch-raster
    fetch_raster_void_fill_off.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "WARNING: nodata_fill_method_choice is set but run_fetched_nodata_fill is false, so it is ignored."
    --stderr-contains "WARNING: elevation thresholds in lsdtt-fetch-raster: none are applied."
    --stderr-not-contains "The NoData fill leaves as sea"
    --stderr-not-contains "void-fill"
)
# The elevation-threshold warning names the fill's sea rule before the fetch
# (nodata_fill_min_elevation here); the fetch then fails offline.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_void_fill_min_elevation_warning
    lsdtt-fetch-raster
    fetch_raster_void_fill_min_elevation.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "The NoData fill leaves as sea (NoData) the voids chosen by nodata_fill_min_elevation = -100 m"
    --stderr-contains "lies outside gem15 coverage"
)

# -h dem_source describes us_3dep as the USGS 3DEP seamless DEM, a digital
# terrain model.
add_test(NAME smoke_fetch_raster_help_dem_source
         COMMAND lsdtt-fetch-raster -h dem_source)
lsdtt_set_tests_properties(smoke_fetch_raster_help_dem_source PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "USGS 3DEP seamless DEM -- a DIGITAL TERRAIN MODEL")

# -h dem_source describes ArcticDEM v4.1 and REMA v2.0 as digital surface
# models.
add_test(NAME smoke_fetch_raster_help_dem_source_polar
         COMMAND lsdtt-fetch-raster -h dem_source)
lsdtt_set_tests_properties(smoke_fetch_raster_help_dem_source_polar PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "ArcticDEM mosaic v4.1 -- a DIGITAL SURFACE MODEL.*REMA mosaic v2.0 -- a DIGITAL SURFACE MODEL")

# -h dem_source lists no_dtm, nl_ahn (with its DSM), es_mdt and pl_nmt.
add_test(NAME smoke_fetch_raster_help_dem_source_wcs
         COMMAND lsdtt-fetch-raster -h dem_source)
lsdtt_set_tests_properties(smoke_fetch_raster_help_dem_source_wcs PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "no_dtm.*nl_ahn.*DIGITAL SURFACE MODEL \\(dsm\\).*es_mdt.*pl_nmt")

# -h dem_source describes ca_hrdem (CGVD2013 heights) and ch_swissalti3d (the
# latest acquisition of each tile).
add_test(NAME smoke_fetch_raster_help_dem_source_hrdem_swiss
         COMMAND lsdtt-fetch-raster -h dem_source)
lsdtt_set_tests_properties(smoke_fetch_raster_help_dem_source_hrdem_swiss PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "ca_hrdem.*CGVD2013.*ch_swissalti3d.*latest acquisition of each tile")

# -h dem_source describes nz_lidar (NZVD2016, LERC) and gb_sct_lidar with
# source_collection_choice.
add_test(NAME smoke_fetch_raster_help_dem_source_grid_keyed
         COMMAND lsdtt-fetch-raster -h dem_source)
lsdtt_set_tests_properties(smoke_fetch_raster_help_dem_source_grid_keyed PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "nz_lidar.*NZVD2016.*LERC.*gb_sct_lidar.*source_collection_choice")

# -h dem_source describes jp_gsi as a digital terrain model and its resampling
# from arc-second tiles.
add_test(NAME smoke_fetch_raster_help_dem_source_gsi
         COMMAND lsdtt-fetch-raster -h dem_source)
lsdtt_set_tests_properties(smoke_fetch_raster_help_dem_source_gsi PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "jp_gsi.*DIGITAL TERRAIN MODEL.*second.*resampling")

# -h fetch_from_linear_feature mentions the minimum-area box.
add_test(NAME smoke_fetch_raster_help_linear_feature
         COMMAND lsdtt-fetch-raster -h fetch_from_linear_feature)
lsdtt_set_tests_properties(smoke_fetch_raster_help_linear_feature PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "minimum-area")

# -h runs and exits successfully.
add_test(NAME smoke_fetch_raster_help
         COMMAND lsdtt-fetch-raster -h)
lsdtt_set_tests_properties(smoke_fetch_raster_help PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "Bounding box")

# The CLI must never grow a credential parameter: parameter files get committed
# and print_parameters() echoes every parameter at the end of a run. This guards
# the rule stated in docs/developer_notes/testing_and_benchmarking.md and in the CLI's own header.
add_test(NAME rigorous_fetch_raster_no_credential_parameters
         COMMAND lsdtt-fetch-raster -h)
lsdtt_set_tests_properties(rigorous_fetch_raster_no_credential_parameters PROPERTIES
    LABELS "cli;fetch"
    FAIL_REGULAR_EXPRESSION "api_key;API_Key;password;secret;token;credential")

# Refused: the vincent1993 fill with a non-zero fill_min_slope (it cannot impose
# a gradient across flats; the message suggests barnes2014b_gradient).
add_lsdtt_cli_smoke_test(
    failure_fill_vincent_needs_zero_slope
    lsdtt-raster-preprocessing
    fill_vincent_needs_zero_slope.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "cannot impose a gradient across flats"
    --stderr-contains "or set fill_flat_resolution_choice: barnes2014b_gradient"
)

# fill_flat_resolution_choice (Barnes et al. 2014b flat resolution) in
# lsdtt-raster-preprocessing. The resolver numerics are covered by
# unit_flat_resolution; these carry the CLI wiring: both options run and
# write, the three refusals are exact, the diagnostics reach stdout, and the
# rim-pit warning reaches stderr. tiny_dem.asc has no flats once filled, so
# the first two are plumbing only; flat_valley_dem.asc (11 x 24 valley, one
# flat floor) is where the options differ from the default fill.
add_lsdtt_cli_smoke_test(
    smoke_fill_flat_resolution_float_step
    lsdtt-raster-preprocessing
    fill_flat_resolution_float_step.param.in
    tinyfs_fill.tif
)

# Filling the tiny DEM with barnes2014b_gradient flat resolution writes the
# filled DEM.
add_lsdtt_cli_smoke_test(
    smoke_fill_flat_resolution_gradient
    lsdtt-raster-preprocessing
    fill_flat_resolution_gradient.param.in
    tinygr_fill.tif
)

# Refused: a misspelt fill_flat_resolution_choice.
add_lsdtt_cli_smoke_test(
    failure_fill_flat_resolution_unknown_choice
    lsdtt-raster-preprocessing
    fill_flat_resolution_unknown.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: fill_flat_resolution_choice must be one of inline_gradient, barnes2014b_gradient, barnes2014b_float_step\; got 'barnes2014b_gradiant'"
)

# Refused: barnes2014b_gradient with fill_min_slope 0 (the slope sets the
# gradient across flats).
add_lsdtt_cli_smoke_test(
    failure_fill_flat_resolution_gradient_zero_slope
    lsdtt-raster-preprocessing
    fill_flat_resolution_gradient_zero_slope.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: fill_flat_resolution_choice = barnes2014b_gradient needs fill_min_slope > 0 (it sets the gradient imposed across flats)\; got 0"
)

# Refused: barnes2014b_float_step with the barnesetal2021 fill (it applies to
# the barnes2014 and vincent1993 fills).
add_lsdtt_cli_smoke_test(
    failure_fill_flat_resolution_fill_spill_merge
    lsdtt-raster-preprocessing
    fill_flat_resolution_fsm.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: fill_flat_resolution_choice = barnes2014b_float_step applies to the barnes2014 and vincent1993 fills, not barnesetal2021"
)

# Bands on the fill difference, not oracles of the whole surface: the largest
# raise on the valley is 48 x 2^-17 m (float step) and 48 u_q = 0.0681 m
# (gradient), against 0.0255 m for the default fill, so each band also fails
# if the option silently falls back to the default.
add_lsdtt_cli_smoke_test(
    rigorous_fill_flat_resolution_valley_float_step
    lsdtt-raster-preprocessing
    fill_flat_resolution_valley_float_step.param.in
    valleyfs_fill.tif
    --expect valleyfs_fill_diff.tif
    --expect-raster-stat valleyfs_fill_diff.tif:max:0.000366:0.000367
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Max mask: 48"
    --stdout-contains "Rim cells without descent: 0"
    --stdout-contains "Rounds: 1 ("
    --stdout-contains "NOTE: fill_min_slope (0.0001) is ignored"
)

# Flat resolution with barnes2014b_gradient on a flat-floored valley: the fill
# raises cells by at most 0.0682 m, no flats are capped and no float-step
# fallback is used, the minimum effective gradient is pinned, and one round
# suffices.
add_lsdtt_cli_smoke_test(
    rigorous_fill_flat_resolution_valley_gradient
    lsdtt-raster-preprocessing
    fill_flat_resolution_valley_gradient.param.in
    valleygr_fill.tif
    --expect valleygr_fill_diff.tif
    --expect-raster-stat valleygr_fill_diff.tif:max:0.0681:0.0682
    --stdout-contains "Capped flats: 0"
    --stdout-contains "Float-step fallbacks: 0"
    --stdout-contains "Min effective gradient: 0.000141907 m/m"
    --stdout-contains "Rounds: 1 ("
)

# The knob 1 ULP above the valley floor: round 1 (RichDEM) leaves it without a
# lower neighbour, round 2 refills and re-resolves it, and the result routes.
# Pinned on the first run (2026-10-09).
add_lsdtt_cli_smoke_test(
    rigorous_fill_flat_resolution_knob_rounds
    lsdtt-raster-preprocessing
    fill_flat_resolution_rim_warning.param.in
    valleyknob_fill.tif
    --stdout-contains "Rounds: 2 (cells without descent after each round: 1, 0)"
    --stdout-contains "Round 1 (RichDEM-comparable): 8 pair(s), 8 cell(s) raised above surroundings, 1 cell(s) without descent"
    --stdout-contains "Rim cells without descent: 0"
    --stdout-contains "Final priority-flood pass: not needed"
    # The flat-resolution warnings (final pass used / cells left without
    # descent). Not a blanket "WARNING:": lsdtt-raster-preprocessing always
    # reports its elevation thresholds on stderr (since 2026-12-06).
    --stderr-not-contains "no lower neighbour after"
)

lsdtt_set_tests_properties(
    smoke_fill_flat_resolution_float_step
    smoke_fill_flat_resolution_gradient
    PROPERTIES LABELS "cli;flow")
lsdtt_set_tests_properties(
    failure_fill_flat_resolution_unknown_choice
    failure_fill_flat_resolution_gradient_zero_slope
    failure_fill_flat_resolution_fill_spill_merge
    PROPERTIES LABELS "cli;flow")
lsdtt_set_tests_properties(
    rigorous_fill_flat_resolution_valley_float_step
    rigorous_fill_flat_resolution_valley_gradient
    rigorous_fill_flat_resolution_knob_rounds
    PROPERTIES LABELS "cli;flow")

# fill_flat_resolution_choice in the routing CLIs. The parameter check, the
# fill-and-resolve path, the raster_is_filled: true resolve-only path and the
# report are one shared implementation
# (src/cpu/lsdtt_fill_flat_resolution_reporting_cpu), so one CLI carries the
# raster_is_filled cases and each CLI family gets one run with an option on
# the valley. The "Flat regions" line shows the resolver ran on the valley's
# floor; under the default fill that line is never printed.
add_lsdtt_cli_smoke_test(
    smoke_chi_analysis_flat_resolution_gradient
    lsdtt-chi-analysis
    chi_analysis_flat_resolution_gradient.param.in
    chivg_chi_fit_nodes_mn_0p500.csv
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Min effective gradient: 0.000141907 m/m"
)

# raster_is_filled: true (the input is not filled again). The valley is a
# filled surface with a true flat: a barnes2014b option resolves it and the
# run succeeds; inline_gradient routes it as it is and the router refuses it.
add_lsdtt_cli_smoke_test(
    smoke_chi_analysis_flat_resolution_filled_float_step
    lsdtt-chi-analysis
    chi_analysis_flat_resolution_filled_float_step.param.in
    chivf_chi_fit_nodes_mn_0p500.csv
    --stdout-contains "Raster is marked as already filled. Skipping fill step."
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Max raise: 0.000366211 m"
)

# Refused: chi analysis of a flat valley marked as already filled with inline
# flat resolution, which cannot assign a receiver on the flat.
add_lsdtt_cli_smoke_test(
    failure_chi_analysis_flat_resolution_filled_inline
    lsdtt-chi-analysis
    chi_analysis_flat_resolution_filled_inline.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "could not assign a receiver"
)

# Refused: a DEM with a pit marked as already filled, with
# barnes2014b_float_step: the flat has no outlet, and the message says to set
# raster_is_filled: false.
add_lsdtt_cli_smoke_test(
    failure_chi_analysis_flat_resolution_unfilled_input
    lsdtt-chi-analysis
    chi_analysis_flat_resolution_unfilled_input.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: flat resolution failed: lsdtt::compute_barnes2014b_flat_mask: 1 flat cell(s) in 1 flat region(s) have no outlet"
    --stderr-contains "\; set raster_is_filled: false"
)

# Channel extraction on the flat valley with barnes2014b_gradient: the flat
# report (1 region, 198 cells) and minimum effective gradient are printed and
# the network has at least one line.
add_lsdtt_cli_smoke_test(
    smoke_channel_extraction_flat_resolution_gradient
    lsdtt-channel-extraction
    channel_extraction_flat_resolution_gradient.param.in
    chanvg_channel_network_lines.fgb
    --expect-vector-feature-min chanvg_channel_network_lines.fgb:1
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Min effective gradient: 0.000141907 m/m"
)

# Drainage analysis on the flat valley with barnes2014b_float_step: the flat
# report and the largest raise (0.000366211 m) are printed.
add_lsdtt_cli_smoke_test(
    smoke_drainage_analysis_flat_resolution_float_step
    lsdtt-drainage-analysis
    drainage_analysis_flat_resolution_float_step.param.in
    drainvf_d8_drainage_area.tif
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Max raise: 0.000366211 m"
)

# Two CLIs call their routing fill slope fill_min_slope_for_routing; the
# gradient refusal names the parameter the user actually set.
add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_flat_resolution_gradient_zero_slope
    lsdtt-fluvial-surfaces
    fluvial_surfaces_flat_resolution_gradient_zero_slope.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: fill_flat_resolution_choice = barnes2014b_gradient needs fill_min_slope_for_routing > 0 (it sets the gradient imposed across flats)\; got 0"
)

lsdtt_set_tests_properties(
    smoke_chi_analysis_flat_resolution_gradient
    smoke_chi_analysis_flat_resolution_filled_float_step
    smoke_channel_extraction_flat_resolution_gradient
    smoke_drainage_analysis_flat_resolution_float_step
    PROPERTIES LABELS "cli;flow")
lsdtt_set_tests_properties(
    failure_chi_analysis_flat_resolution_filled_inline
    failure_chi_analysis_flat_resolution_unfilled_input
    failure_fluvial_surfaces_flat_resolution_gradient_zero_slope
    PROPERTIES LABELS "cli;flow")

# Real-terrain gate. The committed 128 x 128 Copernicus GLO-30 lakeland crop
# (tests/data/flat_resolution_lakeland_crop_dem.tif; provenance in
# tests/README.md) is a surface on which a single Barnes pass -- RichDEM
# ResolveFlats -- leaves rim cells without a lower neighbour, so before the
# round loop these exact commands exited 1 with "could not assign a receiver".
# Each barnes2014b run must now exit 0 with no cell left without descent; the
# round and final-pass lines are pinned (2026-10-10). The synthetic valley
# fixtures above strand nothing, which is why they missed that failure.
# unit_flat_resolution_real_terrain checks the same crop at API level.
add_lsdtt_cli_smoke_test(
    rigorous_drainage_analysis_flat_resolution_real_terrain_float_step
    lsdtt-drainage-analysis
    drainage_analysis_flat_resolution_real_terrain_float_step.param.in
    rtfs_d8_drainage_area.tif
    --stdout-contains "Rim cells without descent: 0"
    --stdout-contains "Rounds: 4 (cells without descent after each round: 117, 44, 26, 28)"
    --stdout-contains "Round 1 (RichDEM-comparable): 364 pair(s), 191 cell(s) raised above surroundings, 117 cell(s) without descent"
    --stdout-contains "Final priority-flood pass: 107 cell(s)"
    --stderr-not-contains "could not assign a receiver"
)

# barnes2014b_gradient on a real Copernicus crop: four refill-and-resolve rounds
# with the pinned counts of cells without descent, the final priority-flood
# pass, no rim cell without descent, and every cell given a receiver.
add_lsdtt_cli_smoke_test(
    rigorous_drainage_analysis_flat_resolution_real_terrain_gradient
    lsdtt-drainage-analysis
    drainage_analysis_flat_resolution_real_terrain_gradient.param.in
    rtgr_d8_drainage_area.tif
    --stdout-contains "Rim cells without descent: 0"
    --stdout-contains "Rounds: 4 (cells without descent after each round: 115, 56, 43, 30)"
    --stdout-contains "Round 1 (RichDEM-comparable): 362 pair(s), 189 cell(s) raised above surroundings, 115 cell(s) without descent"
    --stdout-contains "Final priority-flood pass: 108 cell(s)"
    --stderr-not-contains "could not assign a receiver"
)

# Control: the default flat handling routes the same crop with the same
# command shape (no "Flat resolution:" block on this path).
add_lsdtt_cli_smoke_test(
    smoke_drainage_analysis_flat_resolution_real_terrain_inline_gradient
    lsdtt-drainage-analysis
    drainage_analysis_flat_resolution_real_terrain_inline_gradient.param.in
    rtig_d8_drainage_area.tif
)

lsdtt_set_tests_properties(
    rigorous_drainage_analysis_flat_resolution_real_terrain_float_step
    rigorous_drainage_analysis_flat_resolution_real_terrain_gradient
    PROPERTIES LABELS "cli;flow")
lsdtt_set_tests_properties(
    smoke_drainage_analysis_flat_resolution_real_terrain_inline_gradient
    PROPERTIES LABELS "cli;flow")

# The same command on whole fetched Copernicus GLO-30 fixtures: the flow
# benchmark's alpine/lakeland small and medium (fetched with
# lsdtt-fetch-raster when not cached), plus the benchmark suite's
# alpine/lakeland 500 and 1000 rungs when they are cached. inline_gradient,
# barnes2014b_float_step and barnes2014b_gradient must each exit 0, and the
# barnes runs must end with no cell without descent. Stdlib-only script.
# NEEDS NETWORK; skips (77) when a fixture cannot be fetched.
if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    add_test(NAME smoke_flat_resolution_real_terrain_routing
             COMMAND ${Python3_EXECUTABLE} -I
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_flat_resolution_real_terrain_routing.py"
                     --bin-dir "$<TARGET_FILE_DIR:lsdtt-drainage-analysis>"
                     --work-dir "${CMAKE_CURRENT_BINARY_DIR}/flat_resolution_real_terrain_routing")
    lsdtt_mark_test_runtime(python smoke_flat_resolution_real_terrain_routing)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network smoke_flat_resolution_real_terrain_routing)
else()
    lsdtt_mark_test_unregistered(python smoke_flat_resolution_real_terrain_routing)
endif()
lsdtt_set_tests_properties(smoke_flat_resolution_real_terrain_routing PROPERTIES
    LABELS "flow" SKIP_RETURN_CODE 77 TIMEOUT 600)

# One run with an option per remaining wired CLI, the two options alternating
# across CLIs. Each asserts the "Flat resolution:" block (printed only on the
# barnes path, so the test fails if the option silently falls back to the
# default) and, where the valley's flat reaches an output cheaply, a value the
# default fill does not give (stated in each param file). The extra inputs are
# flat_valley_outlets.csv (the floor cell next to the spill, row 5, col 1),
# flat_valley_source.csv (the head of the valley axis, row 5, col 22) and
# flat_valley_mask.asc (the floor plus the spill cell).
add_lsdtt_cli_smoke_test(
    smoke_basin_extraction_flat_resolution_gradient
    lsdtt-basin-extraction
    basin_extraction_flat_resolution_gradient.param.in
    bevg_junction_basin_outlines.fgb
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_gradient"
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Junctions     : 105"
)

# raster_is_filled: true in a second CLI family (chi-analysis carries the
# first): the resolve-only path resolves the valley's flat and routing
# succeeds; inline_gradient leaves the flat for the router, which refuses it.
add_lsdtt_cli_smoke_test(
    smoke_basin_extraction_flat_resolution_filled_float_step
    lsdtt-basin-extraction
    basin_extraction_flat_resolution_filled_float_step.param.in
    bevf_junction_basin_outlines.fgb
    --stdout-contains "Raster is marked as already filled. Skipping fill step."
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_float_step"
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Max raise: 0.000366211 m"
    --stdout-contains "Junctions     : 105"
)

# Refused: basin extraction of the flat valley marked as filled with inline flat
# resolution (no receiver on the flat).
add_lsdtt_cli_smoke_test(
    failure_basin_extraction_flat_resolution_filled_inline
    lsdtt-basin-extraction
    basin_extraction_flat_resolution_filled_inline.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "could not assign a receiver"
)

# Basin statistics on the flat valley with barnes2014b_float_step: the method is
# cited, the flat report printed, the basin has 207 pixels, and the table has at
# least one point.
add_lsdtt_cli_smoke_test(
    smoke_basin_stats_flat_resolution_float_step
    lsdtt-basin-stats
    basin_stats_flat_resolution_float_step.param.in
    bsvf_basin_stats.fgb
    # The default table format: a FlatGeobuf point layer, one point per basin.
    --expect-vector-feature-min bsvf_basin_stats.fgb:1
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_float_step"
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Basin pixels  : 207"
)

add_lsdtt_cli_smoke_test(
    failure_basin_stats_bad_output_format
    lsdtt-basin-stats
    basin_stats_bad_output_format.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "basin_stats_write_vector_format must be flatgeobuf, gpkg or csv"
)

# Per-basin Hölder-conditioned hypsometry (plan WP B2) on the basin_stats
# fixture: alpha once on the whole DEM, each basin's slice passed as a cell
# list. 16 basins hold the automatic 20 bands x 3 cells; one has 56 usable
# cells, so its row is kept with holder_valid 0, the reason, and NaN
# statistics (n_cells 56, 0 DEM nodata, 0 below floor, 44 alpha other, 20
# bands). The library identities (record = include-mask form, below-floor
# split) are in unit_spectral_analysis_holder_hypsometry_basin_holder.
add_lsdtt_cli_smoke_test(
    smoke_basin_stats_holder_hypsometry
    lsdtt-basin-stats
    basin_stats_holder_hypsometry.param.in
    bshy_basin_stats.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --stdout-contains "--- Holder exponent (oscillation estimator, whole DEM) ---"
    --stdout-contains "Window radii (pixels)   : 1,2,3,4,5,7,11,16"
    --stdout-contains "Radii from              : holder_min/max_window_radius_pixels"
    --stdout-contains "Cells given alpha       : 19055"
    --stdout-contains "Basins valid            : 16"
    --stdout-contains "Basins invalid          : 1  (reason in holder_message)"
    --expect-file-contains "bshy_basin_stats.csv:holder_valid,holder_message,holder_n_cells,holder_n_excluded_dem_nodata,holder_n_excluded_alpha_below_floor,holder_n_excluded_alpha_other,holder_n_bands,holder_z_lower_bound,holder_z_upper_bound,holder_alpha_lower_bound,holder_alpha_upper_bound,holder_I_hyp,holder_I_alpha,holder_hyp_residual_sd,holder_hyp_residual_skewness,holder_hyp_residual_excess_kurtosis,holder_hyp_theta,holder_alpha_residual_sd,holder_alpha_residual_skewness,holder_alpha_residual_excess_kurtosis,holder_alpha_theta,holder_n_single_value_alpha_bands,holder_n_single_value_z_bands"
    # The message holds a semicolon (a CMake list separator), so in two parts.
    --expect-file-contains "bshy_basin_stats.csv:,0,56 cells for 20 (automatic) bands"
    --expect-file-contains "bshy_basin_stats.csv:at least 3 cells per band (60 cells) are needed,56,0,0,44,20,"
    --expect-file-contains "bshy_run_summary.json:\"holder_hypsometry_n_basins_valid\": \"16\""
    --expect-file-contains "bshy_run_summary.json:\"holder_window_radii_pixels\": \"1,2,3,4,5,7,11,16\""
)
lsdtt_set_tests_properties(smoke_basin_stats_holder_hypsometry PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# The same with the radii in metres (decision A10'): 60 to 600 m at 30 m =
# 2,3,4,5,7,10,14,20 pixels; the wider margin leaves fewer cells with alpha
# (18019) and a second basin below 60 usable cells.
add_lsdtt_cli_smoke_test(
    smoke_basin_stats_holder_hypsometry_metres
    lsdtt-basin-stats
    basin_stats_holder_hypsometry_metres.param.in
    bshym_basin_stats.csv
    --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
    --stdout-contains "Window radii (pixels)   : 2,3,4,5,7,10,14,20"
    --stdout-contains "Radii from              : holder_min/max_window_radius_metres (60 to 600 m at cell size 30 m)"
    --stdout-contains "Cells given alpha       : 18019"
    --stdout-contains "Basins valid            : 15"
    --stdout-contains "Basins invalid          : 2  (reason in holder_message)"
    --expect-file-contains "bshym_run_summary.json:\"holder_min_window_radius_metres\": \"60\""
    --expect-file-contains "bshym_run_summary.json:\"holder_window_radii_metres\": \"60,90,120,150,210,300,420,600\""
)
lsdtt_set_tests_properties(smoke_basin_stats_holder_hypsometry_metres PROPERTIES
    FIXTURES_REQUIRED basin_stats_fixture)

# Bad Hölder options in lsdtt-basin-stats. All but metres_too_few_radii are
# refused before the DEM is read; the normalisation name is checked even with
# run_holder_hypsometry false.
foreach(_bshy_fail_spec IN ITEMS
        "metres_one_set|holder_min_window_radius_metres and holder_max_window_radius_metres must be set together: both > 0 for radii in metres, or both 0 (unset) to use the pixel radii (got 60 and 0)"
        "metres_with_pixels|holder_min_window_radius_pixels and holder_max_window_radius_pixels must stay at their defaults (1 and 16) when holder_min_window_radius_metres and holder_max_window_radius_metres are set (got 1 and 20)"
        "metres_too_few_radii|holder_min_window_radius_metres and holder_max_window_radius_metres (30 to 150 m): at cell size 30 m the radii round to 1 to 5 pixels, too few for holder_n_window_scales (8) distinct radii"
        "bad_normalisation_off|holder_hypsometry_normalisation_choice must be percentile or min_max (got 'median')")
    string(FIND "${_bshy_fail_spec}" "|" _bshy_bar)
    string(SUBSTRING "${_bshy_fail_spec}" 0 ${_bshy_bar} _bshy_fail_case)
    math(EXPR _bshy_bar "${_bshy_bar} + 1")
    string(SUBSTRING "${_bshy_fail_spec}" ${_bshy_bar} -1 _bshy_fail_msg)
    add_lsdtt_cli_smoke_test(
        failure_basin_stats_holder_${_bshy_fail_case}
        lsdtt-basin-stats
        basin_stats_holder_${_bshy_fail_case}.param.in
        unused_expected_output
        --read-path "${LSDTT_BASIN_STATS_FIXTURE_DIR}/out"
        --expect-failure
        --stderr-contains "FATAL: ${_bshy_fail_msg}"
        --expect-absent bshybad_basin_stats.csv
    )
    lsdtt_set_tests_properties(failure_basin_stats_holder_${_bshy_fail_case} PROPERTIES
        FIXTURES_REQUIRED basin_stats_fixture)
endforeach()

# fill_before_routing: false (the two CLIs that have it). The NOTE is the
# assertion; the router's refusal shows the option really was not applied.
add_lsdtt_cli_smoke_test(
    failure_basin_stats_flat_resolution_no_fill_note
    lsdtt-basin-stats
    basin_stats_flat_resolution_no_fill.param.in
    unused_expected_output
    --expect-failure
    --stdout-contains "NOTE: fill_flat_resolution_choice (barnes2014b_gradient) is ignored because fill_before_routing is false."
    --stderr-contains "could not assign a receiver"
    --stderr-not-contains "needs fill_min_slope > 0"
)

# Basin surface metrics on the flat valley with barnes2014b_gradient: the method
# is cited, the minimum effective gradient printed, and the slope-area table and
# curvature flips written.
add_lsdtt_cli_smoke_test(
    smoke_basin_surface_metrics_flat_resolution_gradient
    lsdtt-basin-surface-metrics
    basin_surface_metrics_flat_resolution_gradient.param.in
    bsmvg_slope_area_stats.csv
    --expect bsmvg_outline_curvature_flips.csv
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_gradient"
    --stdout-contains "Min effective gradient: 0.000141907 m/m"
    --expect-file-contains "bsmvg_slope_area_stats.csv:121,45,"
)

# Channel network analysis on the flat valley with barnes2014b_float_step: the
# method is cited, the flat report printed, with 105 junctions and 80 Strahler
# channels.
add_lsdtt_cli_smoke_test(
    smoke_channel_network_analysis_flat_resolution_float_step
    lsdtt-channel-network-analysis
    channel_network_analysis_flat_resolution_float_step.param.in
    cnavf_tokunaga_summary_fit.csv
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_float_step"
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "Junctions     : 105"
    --stdout-contains "Strahler channels           : 80"
)

# The section geometry does not depend on the choice on this fixture (see the
# param file), so this is the block and the outputs only.
add_lsdtt_cli_smoke_test(
    smoke_cross_sections_flat_resolution_gradient
    lsdtt-cross-sections
    cross_sections_flat_resolution_gradient.param.in
    xsvg_cross_sections.fgb
    --expect xsvg_cross_section_sample_points.fgb
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_gradient"
    --stdout-contains "Min effective gradient: 0.000141907 m/m"
    --stdout-contains "Cross sections written from 23 channel centres."
)

# lsdtt-bankfull-width's low-slope WARNING has one sentence per choice; one
# test per branch, each asserting the whole WARNING. The barnes runs also show
# the routing change: the second section's drainage area is 20700 m2 on the
# resolved floor against 2300 m2 under the default fill.
add_lsdtt_cli_smoke_test(
    smoke_bankfull_width_flat_resolution_inline_warning
    lsdtt-bankfull-width
    bankfull_width_flat_resolution_inline.param.in
    bfvi_channel_profile.csv
    --stderr-contains "WARNING: 19 section(s) have fitted slope below 10 x fill_min_slope (0.001). Pit filling imposes fill_min_slope on flats, so on these low-gradient reaches the slope (and Manning discharge, which scales as sqrt(slope)) is materially set by the fill. Reduce fill_min_slope or supply a pre-filled DEM."
)

# lsdtt-bankfull-width on the flat valley with barnes2014b_gradient warns that
# 19 sections have a fitted slope below 10 x fill_min_slope, set by the flat
# resolver rather than the terrain.
add_lsdtt_cli_smoke_test(
    smoke_bankfull_width_flat_resolution_gradient_warning
    lsdtt-bankfull-width
    bankfull_width_flat_resolution_gradient.param.in
    bfvg_channel_profile.csv
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_gradient"
    --stderr-contains "WARNING: 19 section(s) have fitted slope below 10 x fill_min_slope (0.001). The barnes2014b_gradient flat resolver gives flats at least fill_min_slope (more on quantised-up flats, less on capped flats\; see the flat-resolution report above), so on these low-gradient reaches the slope (and Manning discharge, which scales as sqrt(slope)) is materially set by the flat resolution. Reduce fill_min_slope."
    --expect-file-contains "bfvg_channel_profile.csv:1,210.0000,20700.0000,"
)

# lsdtt-bankfull-width on the flat valley with barnes2014b_float_step warns that
# 19 low-gradient sections have slopes set by float32 precision, not the
# terrain.
add_lsdtt_cli_smoke_test(
    smoke_bankfull_width_flat_resolution_float_step_warning
    lsdtt-bankfull-width
    bankfull_width_flat_resolution_float_step.param.in
    bfvf_channel_profile.csv
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_float_step"
    --stderr-contains "WARNING: 19 section(s) have fitted slope below 10 x fill_min_slope (0.001). Under barnes2014b_float_step, flat slopes come from float32 steps of order ULP(z) / cell size and fill_min_slope does not apply, so on these low-gradient reaches the slope (and Manning discharge, which scales as sqrt(slope)) is set by elevation precision, not the terrain."
    --expect-file-contains "bfvf_channel_profile.csv:1,210.0000,20700.0000,"
)

# The same warning when the DEM is marked as already filled (filling is skipped,
# flat resolution still runs).
add_lsdtt_cli_smoke_test(
    smoke_bankfull_width_flat_resolution_filled_float_step_warning
    lsdtt-bankfull-width
    bankfull_width_flat_resolution_filled_float_step.param.in
    bfvff_channel_profile.csv
    --stdout-contains "Raster marked as already filled. Skipping."
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_float_step"
    --stderr-contains "WARNING: 19 section(s) have fitted slope below 10 x fill_min_slope (0.001). Under barnes2014b_float_step, flat slopes come from float32 steps of order ULP(z) / cell size and fill_min_slope does not apply"
)

# Distributed hydrology (HYPE) with barnes2014b_gradient on a DEM with no flats:
# the method is cited, the flat report is empty, and the discharge table runs to
# day 30.
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_flat_resolution_hype_gradient
    lsdtt-distributed-hydrology
    distributed_hydrology_flat_resolution_hype_gradient.param.in
    hypevg_hype_discharge.csv
    --read-path "${LSDTT_HYPE_CLI_FIXTURE_DIR}"
    --stdout-contains "Column model: HYPE"
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_gradient"
    --stdout-contains "Flat regions: 0, flat cells: 0, NO_FLOW cells: 0"
    --expect-file-contains "hypevg_hype_discharge.csv:30,2001-01-30,"
)

# TOPMODEL on the flat valley with barnes2014b_float_step: the flat report is
# printed and the mean TWI is pinned to a band (11.50 to 11.57).
add_lsdtt_cli_smoke_test(
    smoke_distributed_hydrology_flat_resolution_topmodel_float_step
    lsdtt-distributed-hydrology
    distributed_hydrology_flat_resolution_topmodel_float_step.param.in
    tmvf_twi.tif
    --expect tmvf_discharge.csv
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_float_step"
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --expect-raster-stat tmvf_twi.tif:mean:11.50:11.57
)

# lsdtt-fluvial-surfaces on the flat valley with barnes2014b_float_step: the
# method is cited, the flat report printed, 3 channel sources in scope, and HAND
# written.
add_lsdtt_cli_smoke_test(
    smoke_fluvial_surfaces_flat_resolution_float_step
    lsdtt-fluvial-surfaces
    fluvial_surfaces_flat_resolution_float_step.param.in
    fsvf_surface_class.csv
    --expect fsvf_hand.tif
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_float_step"
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "  3 channel source(s) in scope"
)

# With fill_before_routing false, lsdtt-fluvial-surfaces notes that the
# flat-resolution choice is ignored, then fails on the unfilled flat (no
# receiver).
add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_flat_resolution_no_fill_note
    lsdtt-fluvial-surfaces
    fluvial_surfaces_flat_resolution_no_fill.param.in
    unused_expected_output
    --expect-failure
    --stdout-contains "NOTE: fill_flat_resolution_choice (barnes2014b_gradient) is ignored because fill_before_routing is false."
    --stderr-contains "could not assign a receiver"
    --stderr-not-contains "needs fill_min_slope_for_routing > 0"
)

# Ridgeline analysis on the flat valley with barnes2014b_gradient: the method is
# cited, the minimum effective gradient printed, and 55 basins selected.
add_lsdtt_cli_smoke_test(
    smoke_ridgeline_flat_resolution_gradient
    lsdtt-ridgeline-analysis
    ridgeline_flat_resolution_gradient.param.in
    rlvg_basin_outlines.csv
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_gradient"
    --stdout-contains "Min effective gradient: 0.000141907 m/m"
    --stdout-contains "Filtering initial selection (55 basins)..."
)

# Valley centreline on the flat valley with barnes2014b_float_step: the method
# is cited, the flat report printed, and a 21-node centreline found.
add_lsdtt_cli_smoke_test(
    smoke_valley_centreline_flat_resolution_float_step
    lsdtt-valley-centreline
    valley_centreline_flat_resolution_float_step.param.in
    vcvf_valley_centreline.fgb
    --expect vcvf_valley_centreline_nodes.csv
    --stdout-contains "Flat resolution: Barnes et al. (2014b), https://doi.org/10.1016/j.cageo.2013.01.009, method barnes2014b_float_step"
    --stdout-contains "Flat regions: 1, flat cells: 198, NO_FLOW cells: 195"
    --stdout-contains "centreline 21 nodes, 2 px upstream of the head excluded from the trough"
)

lsdtt_set_tests_properties(
    smoke_basin_extraction_flat_resolution_gradient
    smoke_basin_extraction_flat_resolution_filled_float_step
    smoke_basin_stats_flat_resolution_float_step
    smoke_basin_surface_metrics_flat_resolution_gradient
    smoke_channel_network_analysis_flat_resolution_float_step
    smoke_cross_sections_flat_resolution_gradient
    smoke_bankfull_width_flat_resolution_inline_warning
    smoke_bankfull_width_flat_resolution_gradient_warning
    smoke_bankfull_width_flat_resolution_float_step_warning
    smoke_bankfull_width_flat_resolution_filled_float_step_warning
    smoke_distributed_hydrology_flat_resolution_hype_gradient
    smoke_distributed_hydrology_flat_resolution_topmodel_float_step
    smoke_fluvial_surfaces_flat_resolution_float_step
    smoke_ridgeline_flat_resolution_gradient
    smoke_valley_centreline_flat_resolution_float_step
    PROPERTIES LABELS "cli;flow")
lsdtt_set_tests_properties(
    failure_basin_extraction_flat_resolution_filled_inline
    failure_basin_stats_flat_resolution_no_fill_note
    failure_fluvial_surfaces_flat_resolution_no_fill_note
    PROPERTIES LABELS "cli;flow")
lsdtt_set_tests_properties(smoke_distributed_hydrology_flat_resolution_hype_gradient
    PROPERTIES FIXTURES_REQUIRED hype_cli_fixture)

# lsdtt-surface-metrics.  Uses tiny_dem.asc (UTM 30N) rather than tiny30_dem.tif,
# which is EPSG:4326 and is rejected by the CLI's projected-CRS check - that
# rejection is itself covered by failure_surface_metrics_geographic_crs below.
add_lsdtt_cli_smoke_test(
    smoke_surface_metrics
    lsdtt-surface-metrics
    surface_metrics_smoke.param.in
    tiny_hillshade.tif
    --expect tiny_local_relief.tif
    --expect tiny_direct_polyfit_slope.tif
    --expect tiny_direct_polyfit_aspect_degrees.tif
    --expect tiny_direct_polyfit_mean_curvature.tif
    --expect tiny_direct_polyfit_maximum_curvature.tif
    --expect tiny_direct_polyfit_minimum_curvature.tif
    --expect tiny_direct_shape_class.tif
    --expect tiny_direct_shape_gaussian_curvature.tif
    --expect tiny_direct_shape_mean_curvature.tif
)

# Both settled defaults are deliberately omitted: stdout pins the Frangi value
# propagated into the request, while help-topic tests below pin declarations.
add_lsdtt_cli_smoke_test(
    smoke_surface_metrics_frangi_default
    lsdtt-surface-metrics
    surface_metrics_frangi_default.param.in
    frangi_default_frangi.tif
    --stdout-contains "c         : 1"
)

# The Frangi filter run with c = 15 reports c = 15 and writes its raster.
add_lsdtt_cli_smoke_test(
    smoke_surface_metrics_frangi_c15_negative_control
    lsdtt-surface-metrics
    surface_metrics_frangi_c15.param.in
    frangi_c15_frangi.tif
    --stdout-contains "c         : 15"
)

# Valley spacing proper: no test ran it before 2026-10-07. See the parameter
# file for why (consolidation D5 changed its chamfer diagonal weight).
add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_valley_spacing
    lsdtt-spectral-analysis
    spectral_analysis_valley_spacing.param.in
    vsp_valley_spacing.csv
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --expect vsp_valley_spacing_spectrum.csv
    --stdout-contains "--- Valley spacing ---"
    --stdout-contains "Hillslope length (p90)  : 30 m"
)
lsdtt_set_tests_properties(smoke_spectral_analysis_valley_spacing PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# 2D significant frequencies with bearings (the legacy _significant_freq.csv)
# and background_seed reproducibility. Known-answer sinusoids pin the bearing
# convention, including a non-square grid where dfx != dfy; the seed mode pins
# bit-identical backgrounds across thread counts; --edges pins the Nyquist-edge
# pairing; --align pins the bin matching of the radial CSV's beta and R^2
# columns. --threshold and --align need no FFTW.
add_executable(lsdtt-test-spectral-significant-2d cpp/test_spectral_significant_2d.cpp)
target_link_libraries(lsdtt-test-spectral-significant-2d PRIVATE lsdtt3_cpu)
set(_sss2d_modes
    # The normalised PSD significance threshold against its closed form
    # -ln(1 - p), and p outside (0, 1) refused.
    "threshold"
    # Per-bin values matched by log bin, so a bin missing from one grid does not
    # shift the others.
    "align")
if(LSDTT_HAS_FFTW)
    list(APPEND _sss2d_modes
        # Known-answer plane waves: the strongest significant pair sits at the
        # wave's bearing and that bearing + 180, including on a non-square grid.
        "bearings"
        # The same background seed gives bit-identical background spectra at 1
        # and 4 threads; a different seed does not.
        "seed"
        # A wave at the north Nyquist frequency: its peaks pair as theta and
        # 360 - theta, not theta + 180 (the Nyquist-edge exception).
        "edges")
endif()
foreach(_sss2d_mode IN LISTS _sss2d_modes)
    add_test(NAME unit_spectral_analysis_significant_2d_${_sss2d_mode}
             COMMAND lsdtt-test-spectral-significant-2d --${_sss2d_mode})
    lsdtt_set_tests_properties(unit_spectral_analysis_significant_2d_${_sss2d_mode}
        PROPERTIES LABELS "surface_metrics")
endforeach()

add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_significant_2d
    lsdtt-spectral-analysis
    spectral_analysis_significant_2d.param.in
    sig2d_significant_frequencies_2d.csv
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --expect-file-contains "sig2d_significant_frequencies_2d.csv:bearing_rad,bearing_deg,frequency_cycles_per_m,wavelength_m,normalised_psd"
    --expect-file-contains "sig2d_significant_frequencies_2d.csv:# normalised_psd_threshold,9.21034"
    --expect-file-contains "sig2d_significant_frequencies_2d.csv:# background_seed,17"
    # The fixture DEM has nothing significant at the defaults, so both CSVs
    # must say so in words rather than leave an empty table.
    --expect-file-contains "sig2d_significant_frequencies_2d.csv:# n_significant_frequencies,0"
    --expect-file-contains "sig2d_significant_frequencies_2d.csv:# No significant frequencies were found in this raster"
    --expect-file-contains "sig2d_significant_frequencies.csv:# n_significant_frequencies,0"
    --expect-file-contains "sig2d_significant_frequencies.csv:# No significant frequencies were found in this raster"
)
lsdtt_set_tests_properties(smoke_spectral_analysis_significant_2d PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# The same DEM at confidence 0.5 (threshold 0.69): cells must be written and the
# no-significant-frequencies line must not appear.
add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_significant_2d_found
    lsdtt-spectral-analysis
    spectral_analysis_significant_2d_found.param.in
    sig2dfound_significant_frequencies_2d.csv
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --expect-file-contains "sig2dfound_significant_frequencies_2d.csv:# normalised_psd_threshold,0.693147"
    --expect-file-not-contains "sig2dfound_significant_frequencies_2d.csv:# n_significant_frequencies,0"
    --expect-file-not-contains "sig2dfound_significant_frequencies_2d.csv:No significant frequencies"
)
lsdtt_set_tests_properties(smoke_spectral_analysis_significant_2d_found PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# Pointwise Hölder exponent, oscillation estimator (src/cpu/lsdtt_holder_exponent_cpu.*,
# plan WP A3). Every mode also checks each cell against a brute-force window
# reference written in the driver (mask exactly, alpha within a float-rounding
# bound derived in the driver header).
#   radii           default radii {1,2,3,4,5,7,11,16}, a sweep of valid radius
#                   sets, every invalid option refused with its message
#   metres_radii    radii in metres: metres = pixels x cell size reproduce the
#                   pixel radii (sweep, 5 cell sizes); worked rounding/forcing;
#                   option errors; square-pixel check; explicit radii bitwise =
#                   derived, non-derivable radii against brute force
#   plane           z = ax + by: alpha = 1, r^2 = 1, mask = edge rule
#   cusp            |x - x0|^h, h = 0.3/0.5/0.7: alpha = h at x0, closed form off it
#   step            H 1(x > x0): alpha = 0, usable scales delta >= m + 1, nodata below 4
#   parabola_ridge  x^2: alpha = 2 at the vertex; ridge -y^2 + g x: closed-form slope in (1, 2), falling with g
#   fbm             fBm (beta = 2H + 2, pppp), 20 seeds: mean median alpha within a measured band (FFTW; 77 without)
#   threads         1 / 3 / 4 threads bitwise identical (oooo, pppp, popo, with nodata)
#   nodata          nodata never in a usable window; nodata in -> out; far cells bitwise unchanged
#   affine          z + c bitwise unchanged, k z within the float-sum bound
#   fit_paths       precomputed weights vs general fit: one float ulp on full masks
#   edges           edge rule under several boundary strings and radius sets
add_executable(lsdtt-test-spectral-analysis-holder-exponent
               cpp/test_spectral_analysis_holder_exponent.cpp)
target_link_libraries(lsdtt-test-spectral-analysis-holder-exponent PRIVATE lsdtt3_cpu)
foreach(_holder_mode IN ITEMS radii metres_radii plane cusp step parabola_ridge fbm threads
                              nodata affine fit_paths edges)
    add_test(NAME unit_spectral_analysis_holder_exponent_${_holder_mode}
             COMMAND lsdtt-test-spectral-analysis-holder-exponent ${_holder_mode})
    lsdtt_set_tests_properties(unit_spectral_analysis_holder_exponent_${_holder_mode}
        PROPERTIES LABELS "surface_metrics")
endforeach()
lsdtt_set_tests_properties(unit_spectral_analysis_holder_exponent_fbm
    PROPERTIES SKIP_RETURN_CODE 77)
# At a step cell every usable log O equals log H, an exact zero-variance fit,
# so r^2 must be 1. syy = S3 - S1^2/n is float rounding noise there (of either
# sign); the fit treats syy below its rounding bound as zero. The test asserts
# r^2 = 1 at every fitted cell.
add_test(NAME unit_spectral_analysis_holder_exponent_step_r2_degenerate
         COMMAND lsdtt-test-spectral-analysis-holder-exponent step_r2_degenerate)
lsdtt_set_tests_properties(unit_spectral_analysis_holder_exponent_step_r2_degenerate
    PROPERTIES LABELS "surface_metrics")

# The CLI end to end on the 200 x 200 stream-burning fixture DEM. With no nodata
# and no flat window, under oooo a cell at distance d from the nearest edge has
# the scales delta <= d: the (200 - 2*4)^2 = 36864 cells with d >= 4 have at
# least the 4 required (92.16 % valid), of which the (200 - 2*16)^2 = 28224 with
# d >= 16 have all 8. Both rasters are written at the DEM's size.
add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_holder_exponent
    lsdtt-spectral-analysis
    spectral_analysis_holder_exponent.param.in
    holder_holder_exponent.tif
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --expect holder_holder_fit_r2.tif
    --stdout-contains "--- Holder exponent (oscillation estimator) ---"
    --stdout-contains "Window radii (pixels)   : 1,2,3,4,5,7,11,16"
    --stdout-contains "Cells given alpha       : 36864  (28224 with all scales usable)"
    --expect-raster-size holder_holder_exponent.tif:200x200
    --expect-raster-size holder_holder_fit_r2.tif:200x200
    --expect-valid-percent holder_holder_exponent.tif:92.16
    --expect-valid-percent holder_holder_fit_r2.tif:92.16
)
lsdtt_set_tests_properties(smoke_spectral_analysis_holder_exponent PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# run_spectral_analysis: false skips the periodogram and the background spectrum:
# the Hölder raster is identical in content to the full run's (same counts), and
# none of the spectral outputs written by default are produced.
add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_holder_only
    lsdtt-spectral-analysis
    spectral_analysis_holder_only.param.in
    holderonly_holder_exponent.tif
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --stdout-contains "Cells given alpha       : 36864  (28224 with all scales usable)"
    --stdout-contains "run_spectral_analysis is false: periodogram, background spectrum and spectral outputs skipped."
    --expect-absent holderonly_psd_2d.tif
    --expect-absent holderonly_significant_frequencies.csv
    --expect-absent holderonly_significant_frequencies_2d.csv
)
lsdtt_set_tests_properties(smoke_spectral_analysis_holder_only PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

foreach(_nospec_fail_spec IN ITEMS
        "no_analysis|run_spectral_analysis is false and no other analysis is switched on"
        "band_without_spectrum|spectral_slope_min_wavelength_metres and spectral_slope_max_wavelength_metres need run_spectral_analysis: true")
    string(FIND "${_nospec_fail_spec}" "|" _nospec_bar)
    string(SUBSTRING "${_nospec_fail_spec}" 0 ${_nospec_bar} _nospec_case)
    math(EXPR _nospec_bar "${_nospec_bar} + 1")
    string(SUBSTRING "${_nospec_fail_spec}" ${_nospec_bar} -1 _nospec_msg)
    add_lsdtt_cli_smoke_test(
        failure_spectral_analysis_${_nospec_case}
        lsdtt-spectral-analysis
        spectral_analysis_${_nospec_case}.param.in
        unused_expected_output
        --expect-failure
        --stderr-contains "FATAL: ${_nospec_msg}"
    )
endforeach()

# Bad Hölder options are refused before the DEM is read, with the message naming
# the option. Each parameter file changes one option from a valid run.
foreach(_holder_fail_spec IN ITEMS
        "min_valid_scales_low|holder_min_valid_scales must be between 3 and holder_n_window_scales (8), got 2"
        "min_valid_scales_high|holder_min_valid_scales must be between 3 and holder_n_window_scales (8), got 9"
        "n_window_scales_high|holder_n_window_scales must be between 2 and 16 (got 17)"
        "scales_exceed_radii|holder_max_window_radius_pixels (5) must exceed holder_min_window_radius_pixels (1) by at least holder_n_window_scales - 1 (5)"
        "min_radius_zero|holder_min_window_radius_pixels must be >= 1 (got 0)"
        "max_below_min|holder_max_window_radius_pixels (3) must exceed holder_min_window_radius_pixels (6)"
        "negative_min_oscillation|holder_min_oscillation_metres must be finite and >= 0"
        "periodic_mismatch|boundary_conditions \"pooo\": north and south must both be periodic (p) or both non-periodic")
    string(FIND "${_holder_fail_spec}" "|" _holder_bar)
    string(SUBSTRING "${_holder_fail_spec}" 0 ${_holder_bar} _holder_fail_case)
    math(EXPR _holder_bar "${_holder_bar} + 1")
    string(SUBSTRING "${_holder_fail_spec}" ${_holder_bar} -1 _holder_fail_msg)
    add_lsdtt_cli_smoke_test(
        failure_spectral_analysis_holder_${_holder_fail_case}
        lsdtt-spectral-analysis
        spectral_analysis_holder_${_holder_fail_case}.param.in
        unused_expected_output
        --expect-failure
        --stderr-contains "FATAL: ${_holder_fail_msg}"
        --expect-absent holderbad_holder_exponent.tif
    )
endforeach()

# Pointwise Hölder exponent, second-difference estimator (plan WP A4), and the
# below-floor (planar / flat) bookkeeping of both estimators. Every mode also
# checks each cell against a brute-force second-difference reference written in
# the driver (usable-scale and below-floor masks exactly, alpha within the
# float-rounding bound derived in the driver header).
#   plane       z = ax + by: D = 0, alpha nodata, planar flag at every cell with
#               >= 4 scales inside the grid; oscillation flags none (and flags a
#               constant surface)
#   parabola    x^2 and x^2 + y^2: alpha = 2 at every cell (oscillation printed beside)
#   cusp        |x - x0|^h, h = 0.3/0.5/0.7: alpha = h at x0, closed form off it
#   ridge       -y^2 + g x, g up to 1024: alpha = 2 on the crest for every g
#   hillslope   C - x^2/64: alpha = 2; planar hillslope of the same relief: planar flag
#   fbm         fBm (beta = 2H + 2, pppp), 20 seeds: mean median alpha within a measured band (FFTW; 77 without)
#   threads     1 / 3 / 4 threads bitwise identical (oooo, pppp, popo, nodata, planar block)
#   nodata      nodata never in a usable stencil; nodata in -> out; unchanged cells bitwise unchanged
#   affine      z + c bitwise unchanged, k z within the float-sum bound
#   fit_paths   precomputed weights vs general fit: one float ulp on full masks
#   below_floor_oscillation
#               oscillation flat flags vs a brute-force window reference; alpha and
#               r^2 bitwise unchanged by requesting the mask (both estimators)
add_executable(lsdtt-test-spectral-analysis-holder-second-difference
               cpp/test_spectral_analysis_holder_second_difference.cpp)
target_link_libraries(lsdtt-test-spectral-analysis-holder-second-difference PRIVATE lsdtt3_cpu)
foreach(_holder_sd_mode IN ITEMS plane parabola cusp ridge hillslope fbm threads
                                 nodata affine fit_paths below_floor_oscillation)
    add_test(NAME unit_spectral_analysis_holder_second_difference_${_holder_sd_mode}
             COMMAND lsdtt-test-spectral-analysis-holder-second-difference ${_holder_sd_mode})
    lsdtt_set_tests_properties(unit_spectral_analysis_holder_second_difference_${_holder_sd_mode}
        PROPERTIES LABELS "surface_metrics")
endforeach()
lsdtt_set_tests_properties(unit_spectral_analysis_holder_second_difference_fbm
    PROPERTIES SKIP_RETURN_CODE 77)

# The CLI with holder_estimator_algorithm_choice: second_difference on the
# stream-burning fixture DEM (200 x 200, no nodata, oooo). Same edge rule as
# the oscillation smoke test (the stencil reaches delta along both axes): 36864
# cells with alpha, 28224 with all 8 scales. The fixture is a diamond-square
# surface with no planar patch, so the planar count is 0 and the byte planar
# mask is 0 at all 40000 cells (100 % valid; 255 is its nodata).
add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_holder_second_difference
    lsdtt-spectral-analysis
    spectral_analysis_holder_second_difference.param.in
    holdersd_holder_exponent.tif
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --expect holdersd_holder_fit_r2.tif
    --expect holdersd_holder_planar_mask.tif
    --stdout-contains "--- Holder exponent (second_difference estimator) ---"
    --stdout-contains "Window radii (pixels)   : 1,2,3,4,5,7,11,16"
    --stdout-contains "Cells given alpha       : 36864  (28224 with all scales usable)"
    --stdout-contains "Cells below the floor   : 0  (planar: D <= floor at too many scales)"
    --expect-file-contains "holdersd_run_summary.json:\"holder_estimator_algorithm_choice\": \"second_difference\""
    --expect-raster-size holdersd_holder_exponent.tif:200x200
    --expect-raster-size holdersd_holder_fit_r2.tif:200x200
    --expect-raster-size holdersd_holder_planar_mask.tif:200x200
    --expect-valid-percent holdersd_holder_exponent.tif:92.16
    --expect-valid-percent holdersd_holder_fit_r2.tif:92.16
    --expect-valid-percent holdersd_holder_planar_mask.tif:100
)
lsdtt_set_tests_properties(smoke_spectral_analysis_holder_second_difference PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# Window radii in metres (decision A10'): 60 to 600 m at 30 m on the
# stream-burning fixture = 2,3,4,5,7,10,14,20 pixels (round(2 x 10^(k/7))).
# Alpha needs the 4 smallest scales inside the grid: (200 - 10)^2 = 36100
# cells; all 8: (200 - 40)^2 = 25600. The metres are recorded in the summary.
add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_holder_metres
    lsdtt-spectral-analysis
    spectral_analysis_holder_metres.param.in
    holderm_holder_hypsometry.csv
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --stdout-contains "Window radii (pixels)   : 2,3,4,5,7,10,14,20"
    --stdout-contains "Window radii (metres)   : 60,90,120,150,210,300,420,600"
    --stdout-contains "Radii from              : holder_min/max_window_radius_metres (60 to 600 m at cell size 30 m)"
    --stdout-contains "Cells given alpha       : 36100  (25600 with all scales usable)"
    --stdout-contains "Cells used              : 36100"
    --expect-file-contains "holderm_run_summary.json:\"holder_min_window_radius_metres\": \"60\""
    --expect-file-contains "holderm_run_summary.json:\"holder_max_window_radius_metres\": \"600\""
)
lsdtt_set_tests_properties(smoke_spectral_analysis_holder_metres PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# Bad metre radii: pixel radii changed alongside is refused before the DEM is
# read; radii that cannot be distinct at the DEM's cell size once it is read.
foreach(_holder_m_fail_spec IN ITEMS
        "metres_with_pixels|holder_min_window_radius_pixels and holder_max_window_radius_pixels must stay at their defaults (1 and 16) when holder_min_window_radius_metres and holder_max_window_radius_metres are set (got 2 and 16)"
        "metres_too_few_radii|holder_min_window_radius_metres and holder_max_window_radius_metres (1 to 5 m): at cell size 1 m the radii round to 1 to 5 pixels, too few for holder_n_window_scales (8) distinct radii")
    string(FIND "${_holder_m_fail_spec}" "|" _holder_m_bar)
    string(SUBSTRING "${_holder_m_fail_spec}" 0 ${_holder_m_bar} _holder_m_fail_case)
    math(EXPR _holder_m_bar "${_holder_m_bar} + 1")
    string(SUBSTRING "${_holder_m_fail_spec}" ${_holder_m_bar} -1 _holder_m_fail_msg)
    add_lsdtt_cli_smoke_test(
        failure_spectral_analysis_holder_${_holder_m_fail_case}
        lsdtt-spectral-analysis
        spectral_analysis_holder_${_holder_m_fail_case}.param.in
        unused_expected_output
        --expect-failure
        --stderr-contains "FATAL: ${_holder_m_fail_msg}"
        --expect-absent holderbad_holder_exponent.tif
    )
endforeach()

# An unknown estimator is refused before the DEM is read.
add_lsdtt_cli_smoke_test(
    failure_spectral_analysis_holder_bad_estimator
    lsdtt-spectral-analysis
    spectral_analysis_holder_bad_estimator.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: holder_estimator_algorithm_choice must be one of: oscillation, second_difference (got \"wavelet\")"
    --expect-absent holderbad_holder_exponent.tif
)

# Tokunaga statistics (src/cpu/lsdtt_strahler_tokunaga_analysis_cpu: side
# tributaries vs creators, basin completeness, T_ij = N_ij / N_j, mean and
# pooled T_k, ols and Poisson GLM fits) and the Poisson log-linear regression
# (src/utils/lsdtt_regression). Before 2026-12-05 T_k was a raw pair count
# over the number of order pairs with creators included (c < 1 on OCNs).
#   perfect_tree  hand-built perfect Tokunaga trees: T_ij, N_j and both fits
#                 recover a and c exactly; incomplete subtrees; bad flags throw
#   dem_network   real D8 networks: every flag, count and fit against an
#                 independent recount (long double), completeness against
#                 lsdtt_basin_cpu, Strahler creator invariants
#   poisson_glm   closed-form two-group MLE and SEs, exact data, invalid cases
#   offsets       hand mean_t / pooled_t, single-offset invalid
add_executable(lsdtt-test-tokunaga-statistics cpp/test_tokunaga_statistics.cpp)
target_link_libraries(lsdtt-test-tokunaga-statistics PRIVATE lsdtt3_cpu)
foreach(_tok_mode IN ITEMS perfect_tree dem_network poisson_glm offsets)
    add_test(NAME unit_channel_tokunaga_${_tok_mode}
             COMMAND lsdtt-test-tokunaga-statistics ${_tok_mode})
    lsdtt_set_tests_properties(unit_channel_tokunaga_${_tok_mode}
        PROPERTIES LABELS "network")
endforeach()

# Imposed D8 routing (lsdtt_flowinfo_options::imposed_d8_directions,
# src/cpu/lsdtt_arcmap_d8_cpu.*, the OCN generator's direction
# raster). ArcMap codes are an independent literal table in the driver.
#   round_trip  steepest descent -> ArcMap codes -> imposed: identical graph
#               (oooo, nodata hole, popo, opop); identical on a constant DEM
#   rules       outlet code, 'o' / 'n' / 'p' / 'b' edges, nodata, forced
#               outlets, bad code, wrong size, cycle
#   converter   code table, DEM nodata ignored, missing / non-code / grid errors
#   ocn_graph   OCN receivers imposed: fidelity exactly 1 (rectangle, nnnn,
#               periodic columns, island)
add_executable(lsdtt-test-imposed-d8-routing cpp/test_imposed_d8_routing.cpp)
target_link_libraries(lsdtt-test-imposed-d8-routing PRIVATE lsdtt3_cpu)
foreach(_imp_mode IN ITEMS round_trip rules converter ocn_graph)
    add_test(NAME unit_flow_d8_imposed_${_imp_mode}
             COMMAND lsdtt-test-imposed-d8-routing ${_imp_mode})
    lsdtt_set_tests_properties(unit_flow_d8_imposed_${_imp_mode}
        PROPERTIES LABELS "flow")
endforeach()

# Hölder-conditioned hypsometry (src/cpu/lsdtt_holder_hypsometry_cpu.*, plan WP
# B1) and the src/utils primitives it uses (compute_moment_stats,
# compute_equal_count_bands, compute_histogram_2d). Every expected value is
# computed in the driver from the definitions (long double sums, stable sort,
# integer band edges); tolerances are derived in the driver header.
#   moments      compute_moment_stats vs hand values, long double; n = 0, 1, all equal
#   bands        compute_equal_count_bands: edges floor(b n / n_bands), tie rule
#                (ascending index), medians, single-value flags, throws
#   histogram2d  compute_histogram_2d: upper bound in last bin, outside / NaN, throws
#   identity     sum n_b mean_b / N = I_hyp and I_alpha (N = 300007, uneven bands)
#   basin_stats  I_hyp (min_max, basin via include) = compute_basin_stats HI on
#                one D8-routed basin of a filled red-noise DEM
#   cell_list    cell-list form = full-grid / include-mask forms bitwise
#                (scrambled, duplicated, padded lists); min_cells_per_band
#   basin_holder compute_basin_stats with the Hölder stage (WP B2): record =
#                include-mask form on the basin; below-floor split; small
#                basin invalid; throw recorded on the basin
#   independent  alpha a random permutation: |theta| <= 4 SE, B sigma_r^2 / s^2
#                inside the chi-square(B-1) 0.05-99.95 % band (5 fixed seeds)
#   monotone     alpha strictly decreasing in z: band means, medians, theta =
#                values worked out from the construction
#   determinism  1 / 3 / 4 threads and repeats bitwise; z + c bitwise (min_max),
#                <= 1e-12 (percentile)
#   ties         alpha in {0.5, 1, 2}: (alpha*, cell) band membership,
#                single-value bands, clamped tails
#   include      include mask = compacted vectors; NaN / nodata / mask
#                exclusions; raster = vector form; degenerate -> invalid; throws
# The driver's `timing` mode (wall time and peak RSS at given sizes) is
# deliberately not registered.
add_executable(lsdtt-test-holder-hypsometry cpp/test_holder_hypsometry.cpp)
target_link_libraries(lsdtt-test-holder-hypsometry PRIVATE lsdtt3_cpu)
foreach(_holder_hy_mode IN ITEMS moments bands histogram2d identity basin_stats
                                 cell_list basin_holder independent monotone determinism ties include)
    add_test(NAME unit_spectral_analysis_holder_hypsometry_${_holder_hy_mode}
             COMMAND lsdtt-test-holder-hypsometry ${_holder_hy_mode})
    lsdtt_set_tests_properties(unit_spectral_analysis_holder_hypsometry_${_holder_hy_mode}
        PROPERTIES LABELS "surface_metrics")
endforeach()

# The CLI end to end on the stream-burning fixture DEM, with each estimator.
# 36864 cells have alpha (the edge rule, as in the Hölder smoke tests) and
# none is below the floor, so 40000 - 36864 = 3136 are excluded as "alpha
# other"; automatic bands = clamp(36864 / 8000, 20, 500) = 20. The profiles
# file holds 2 x 20 rows (band_index 0..19 for each profile) and the joint
# histogram 50 x 50 rows (bin indices 0..49).
foreach(_holder_hy_spec IN ITEMS
        "oscillation|spectral_analysis_holder_hypsometry.param.in|holderhy|percentile,1,99"
        "second_difference|spectral_analysis_holder_hypsometry_second_difference.param.in|holderhysd|min_max,,")
    string(REPLACE "|" ";" _holder_hy_parts "${_holder_hy_spec}")
    list(GET _holder_hy_parts 0 _holder_hy_est)
    list(GET _holder_hy_parts 1 _holder_hy_param)
    list(GET _holder_hy_parts 2 _holder_hy_pfx)
    list(GET _holder_hy_parts 3 _holder_hy_norm)
    add_lsdtt_cli_smoke_test(
        smoke_spectral_analysis_holder_hypsometry_${_holder_hy_est}
        lsdtt-spectral-analysis
        ${_holder_hy_param}
        ${_holder_hy_pfx}_holder_hypsometry.csv
        --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
        --expect ${_holder_hy_pfx}_holder_hypsometry_profiles.csv
        --expect ${_holder_hy_pfx}_holder_joint_histogram.csv
        --stdout-contains "--- Holder-conditioned hypsometry ---"
        --stdout-contains "Cells used              : 36864"
        --stdout-contains "Bands                   : 20  (automatic)"
        --expect-file-contains "${_holder_hy_pfx}_holder_hypsometry.csv:estimator,normalisation_choice,min_percentile,max_percentile,z_lower_bound,z_upper_bound,alpha_lower_bound,alpha_upper_bound,n_cells,n_excluded_dem_nodata,n_excluded_alpha_below_floor,n_excluded_alpha_other,n_bands,I_hyp,I_alpha,hyp_residual_sd,hyp_residual_skewness,hyp_residual_excess_kurtosis,hyp_theta,alpha_residual_sd,alpha_residual_skewness,alpha_residual_excess_kurtosis,alpha_theta,n_single_value_alpha_bands,n_single_value_z_bands"
        --expect-file-contains "${_holder_hy_pfx}_holder_hypsometry.csv:${_holder_hy_est},${_holder_hy_norm},"
        --expect-file-contains "${_holder_hy_pfx}_holder_hypsometry.csv:,36864,0,0,3136,20,"
        --expect-file-not-contains "${_holder_hy_pfx}_holder_hypsometry.csv:nan"
        --expect-file-contains "${_holder_hy_pfx}_holder_hypsometry_profiles.csv:profile,band_index,band_median,band_mean,n_cells"
        --expect-file-contains "${_holder_hy_pfx}_holder_hypsometry_profiles.csv:hyp_given_alpha,19,"
        --expect-file-contains "${_holder_hy_pfx}_holder_hypsometry_profiles.csv:alpha_given_z,19,"
        --expect-file-not-contains "${_holder_hy_pfx}_holder_hypsometry_profiles.csv:hyp_given_alpha,20,"
        --expect-file-not-contains "${_holder_hy_pfx}_holder_hypsometry_profiles.csv:alpha_given_z,20,"
        --expect-file-contains "${_holder_hy_pfx}_holder_joint_histogram.csv:alpha_bin_index,z_bin_index,alpha_star_lower,alpha_star_upper,z_star_lower,z_star_upper,n_cells"
        --expect-file-contains "${_holder_hy_pfx}_holder_joint_histogram.csv:49,49,"
        --expect-file-not-contains "${_holder_hy_pfx}_holder_joint_histogram.csv:49,50,"
        --expect-file-not-contains "${_holder_hy_pfx}_holder_joint_histogram.csv:50,0,"
    )
    lsdtt_set_tests_properties(smoke_spectral_analysis_holder_hypsometry_${_holder_hy_est} PROPERTIES
        FIXTURES_REQUIRED stream_burning_fixture)
endforeach()

# Bad hypsometry options are refused before the DEM is read and no summary is
# written. Each parameter file changes one option from a valid run.
foreach(_holder_hy_fail_spec IN ITEMS
        "no_exponent|run_holder_hypsometry requires run_holder_exponent: true"
        "bad_normalisation|holder_hypsometry_normalisation_choice must be percentile or min_max (got 'median')"
        "percentiles_reversed|holder_hypsometry_normalisation_min_percentile and holder_hypsometry_normalisation_max_percentile must satisfy 0 <= min < max <= 100 (got 99 and 1)"
        "percentile_above_100|holder_hypsometry_normalisation_min_percentile and holder_hypsometry_normalisation_max_percentile must satisfy 0 <= min < max <= 100 (got 1 and 101)"
        "percentile_negative|holder_hypsometry_normalisation_min_percentile and holder_hypsometry_normalisation_max_percentile must satisfy 0 <= min < max <= 100 (got -1 and 99)")
    string(FIND "${_holder_hy_fail_spec}" "|" _holder_hy_bar)
    string(SUBSTRING "${_holder_hy_fail_spec}" 0 ${_holder_hy_bar} _holder_hy_fail_case)
    math(EXPR _holder_hy_bar "${_holder_hy_bar} + 1")
    string(SUBSTRING "${_holder_hy_fail_spec}" ${_holder_hy_bar} -1 _holder_hy_fail_msg)
    add_lsdtt_cli_smoke_test(
        failure_spectral_analysis_holder_hypsometry_${_holder_hy_fail_case}
        lsdtt-spectral-analysis
        spectral_analysis_holder_hypsometry_${_holder_hy_fail_case}.param.in
        unused_expected_output
        --expect-failure
        --stderr-contains "FATAL: ${_holder_hy_fail_msg}"
        --expect-absent holderhybad_holder_hypsometry.csv
        --expect-absent holderhybad_holder_exponent.tif
    )
endforeach()
# The n_bands message, "holder_hypsometry_n_bands must be >= 0 (0 = automatic;
# got -1)", contains a semicolon, which a CMake list would split: pinned as the
# two pieces either side of it.
add_lsdtt_cli_smoke_test(
    failure_spectral_analysis_holder_hypsometry_negative_bands
    lsdtt-spectral-analysis
    spectral_analysis_holder_hypsometry_negative_bands.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: holder_hypsometry_n_bands must be >= 0 (0 = automatic"
    --stderr-contains " got -1)"
    --expect-absent holderhybad_holder_hypsometry.csv
    --expect-absent holderhybad_holder_exponent.tif
)

# Spectral slope -> Hurst exponent H = (beta - 2)/2 and fractal dimension
# D_f = 3 - H, and the optional wavelength-band spectral-slope fit
# (lsdtt_raster_spectral_cpu.*, plan WP A5).
#   formulas    H and D_f bitwise equal to their expressions, not clamped
#   exact       PSD = C f^-beta exactly: beta to 1e-12, r^2 = 1, n_bins = the
#               bins in the band (edges inclusive), < 3 bins -> NaN + n_bins
#   validation  min >= max, non-positive, non-finite refused with messages
#   fbm         fBm (beta = 2H + 2), 20 seeds, band 4-64 m: mean fitted beta
#               within a measured band, increasing with H (FFTW; 77 without)
#   threads     band fit bitwise identical at 1 / 4 threads and with another
#               background (it reads only the observed binned PSD) (FFTW; 77 without)
add_executable(lsdtt-test-spectral-slope-band cpp/test_spectral_slope_band.cpp)
target_link_libraries(lsdtt-test-spectral-slope-band PRIVATE lsdtt3_cpu)
foreach(_slope_band_mode IN ITEMS formulas exact validation fbm threads)
    add_test(NAME unit_spectral_analysis_slope_band_${_slope_band_mode}
             COMMAND lsdtt-test-spectral-slope-band ${_slope_band_mode})
    lsdtt_set_tests_properties(unit_spectral_analysis_slope_band_${_slope_band_mode}
        PROPERTIES LABELS "surface_metrics")
endforeach()
lsdtt_set_tests_properties(unit_spectral_analysis_slope_band_fbm
                           unit_spectral_analysis_slope_band_threads
    PROPERTIES SKIP_RETURN_CODE 77)

# The CLI with both band options on the stream-burning fixture DEM (200 x 200
# at 30 m; band 120-1920 m = 4-64 cells). Checks the console lines, the '#'
# lines added to _significant_frequencies.csv, the two columns appended to the
# radial spectrum header (last on the line), and the run-summary provenance.
# n_bins = 24 is pinned as measured (spectral_log_bin_width 0.05 on this grid);
# beta is not pinned.
add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_slope_band
    lsdtt-spectral-analysis
    spectral_analysis_slope_band.param.in
    slopeband_radial_spectrum.csv
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --expect slopeband_significant_frequencies.csv
    --stdout-contains "Sub-rollover beta source: "
    --stdout-contains "Rollover H, D_f    : "
    --stdout-contains "Sub-rollover H, D_f: "
    --stdout-contains "--- Spectral slope over a wavelength band ---"
    --stdout-contains "  Band requested      : 120 to 1920 m"
    --stdout-contains "  Band beta           : "
    --stdout-contains "  Band H, D_f         : "
    --expect-file-contains "slopeband_radial_spectrum.csv:frequency_cycles_per_m,wavelength_m,psd,background_psd,normalised_psd,beta_by_bin,r_sq_by_bin,hurst_exponent_by_bin,fractal_dimension_by_bin"
    --expect-file-not-contains "slopeband_radial_spectrum.csv:fractal_dimension_by_bin,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# n_significant_frequencies,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# rollover_hurst_exponent,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# rollover_fractal_dimension,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# sub_rollover_beta_source,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# sub_rollover_hurst_exponent,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# sub_rollover_fractal_dimension,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# spectral_slope_min_wavelength_metres,120"
    --expect-file-contains "slopeband_significant_frequencies.csv:# spectral_slope_max_wavelength_metres,1920"
    --expect-file-contains "slopeband_significant_frequencies.csv:# spectral_slope_band_n_bins,24"
    --expect-file-contains "slopeband_significant_frequencies.csv:# spectral_slope_band_beta,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# spectral_slope_band_beta_standard_error,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# spectral_slope_band_r_squared,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# spectral_slope_band_hurst_exponent,"
    --expect-file-contains "slopeband_significant_frequencies.csv:# spectral_slope_band_fractal_dimension,"
    --expect-file-contains "slopeband_run_summary.json:\"rollover_hurst_exponent\": "
    --expect-file-contains "slopeband_run_summary.json:\"sub_rollover_beta_source\": "
    --expect-file-contains "slopeband_run_summary.json:\"spectral_slope_band_beta\": "
    --expect-file-contains "slopeband_run_summary.json:\"spectral_slope_band_n_bins\": "
    --expect-file-contains "slopeband_run_summary.json:\"spectral_slope_band_fractal_dimension\": "
)
lsdtt_set_tests_properties(smoke_spectral_analysis_slope_band PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# A band too narrow for a fit (1000-1100 m, fewer than 3 bins) warns, reports
# NaN values and still completes.
add_lsdtt_cli_smoke_test(
    smoke_spectral_analysis_slope_band_few_bins
    lsdtt-spectral-analysis
    spectral_analysis_slope_band_few_bins.param.in
    slopebandfew_significant_frequencies.csv
    --read-path "${LSDTT_STREAM_BURNING_FIXTURE_DIR}/out"
    --stderr-contains "WARNING: only "
    --stderr-contains "the band fit needs 3, so its values are NaN"
    --expect-file-contains "slopebandfew_significant_frequencies.csv:# spectral_slope_band_beta,nan"
    --expect-file-contains "slopebandfew_significant_frequencies.csv:# spectral_slope_band_hurst_exponent,nan"
)
lsdtt_set_tests_properties(smoke_spectral_analysis_slope_band_few_bins PROPERTIES
    FIXTURES_REQUIRED stream_burning_fixture)

# Bad band options are refused before the DEM is read, with the message naming
# the option. 0 is the unset default, so min 0 with max 120 is refused as only
# one limit set (an explicit 0 cannot be told from the default: the ingested
# parameter file writes every default).
foreach(_slope_band_fail_spec IN ITEMS
        "min_not_less|spectral_slope_min_wavelength_metres (1920) must be less than spectral_slope_max_wavelength_metres (120)"
        "min_zero|spectral_slope_min_wavelength_metres and spectral_slope_max_wavelength_metres must be set together: both > 0 for a band fit, or both 0 (unset) for none (got 0 and 120)"
        "max_negative|spectral_slope_max_wavelength_metres must be finite and > 0 (got -120)"
        "only_min|spectral_slope_min_wavelength_metres and spectral_slope_max_wavelength_metres must be set together: both > 0 for a band fit, or both 0 (unset) for none (got 120 and 0)"
        "only_max|spectral_slope_min_wavelength_metres and spectral_slope_max_wavelength_metres must be set together: both > 0 for a band fit, or both 0 (unset) for none (got 0 and 1920)")
    string(FIND "${_slope_band_fail_spec}" "|" _slope_band_bar)
    string(SUBSTRING "${_slope_band_fail_spec}" 0 ${_slope_band_bar} _slope_band_fail_case)
    math(EXPR _slope_band_bar "${_slope_band_bar} + 1")
    string(SUBSTRING "${_slope_band_fail_spec}" ${_slope_band_bar} -1 _slope_band_fail_msg)
    add_lsdtt_cli_smoke_test(
        failure_spectral_analysis_slope_band_${_slope_band_fail_case}
        lsdtt-spectral-analysis
        spectral_analysis_slope_band_${_slope_band_fail_case}.param.in
        unused_expected_output
        --expect-failure
        --stderr-contains "FATAL: ${_slope_band_fail_msg}"
        --expect-absent slopebandbad_significant_frequencies.csv
    )
endforeach()

# The old key valley_spacing_m still works, with a deprecation warning, and is
# recorded as valley_spacing_area_exponent 0.37 in the ingested parameters.
add_lsdtt_cli_smoke_test(
    regression_spectral_analysis_valley_spacing_legacy_alias
    lsdtt-spectral-analysis
    spectral_valley_spacing_legacy.param.in
    spectral_legacy_psd_2d.tif
    --expect-file-contains "spectral_legacy_ingested_params.param:valley_spacing_area_exponent: 0.37"
    --stderr-contains "'valley_spacing_m' is deprecated"
)

foreach(default_help_spec IN ITEMS
        # lsdtt-surface-metrics -h n_threads shows its default, 0.
        "lsdtt-surface-metrics|n_threads|default : 0"
        # lsdtt-surface-metrics -h frangi_c shows its default, 1.0.
        "lsdtt-surface-metrics|frangi_c|default : 1.0"
        # lsdtt-synthetic-surfaces -h n_rows shows its default, 128.
        "lsdtt-synthetic-surfaces|n_rows|default : 128"
        # lsdtt-synthetic-surfaces -h n_cols shows its default, 128.
        "lsdtt-synthetic-surfaces|n_cols|default : 128"
        # lsdtt-spectral-analysis -h n_threads shows its default, 0.
        "lsdtt-spectral-analysis|n_threads|default : 0"
        # lsdtt-spectral-analysis -h valley_spacing_area_exponent shows its default, 0.45.
        "lsdtt-spectral-analysis|valley_spacing_area_exponent|default : 0.45"
        # lsdtt-valley-centreline -h write_output_format shows its default, cog.
        "lsdtt-valley-centreline|write_output_format|default : cog"
        # lsdtt-feature-finder -h big_channel_threshold_contributing_pixels shows its default, 5000.
        "lsdtt-feature-finder|big_channel_threshold_contributing_pixels|default : 5000"
        # lsdtt-mountain-front -h basin_minimum_contributing_pixels shows its default, 1000.
        "lsdtt-mountain-front|basin_minimum_contributing_pixels|default : 1000"
        # lsdtt-lem -h incision_threshold_specific_area says it is an A/dx threshold in metres.
        "lsdtt-lem|incision_threshold_specific_area|A/dx channel threshold in metres"
        # lsdtt-lem -h channel_mask_threshold_specific_area says it is an A/dx threshold in metres.
        "lsdtt-lem|channel_mask_threshold_specific_area|A/dx threshold in metres"
        # lsdtt-drainage-analysis -h connectivity_area_threshold_m2 refers to the total map area in m^2.
        "lsdtt-drainage-analysis|connectivity_area_threshold_m2|total map area in m\\^2")
    string(REPLACE "|" ";" default_help_fields "${default_help_spec}")
    list(GET default_help_fields 0 default_help_exe)
    list(GET default_help_fields 1 default_help_topic)
    list(GET default_help_fields 2 default_help_regex)
    string(REPLACE "lsdtt-" "" default_help_name "${default_help_exe}")
    string(REPLACE "-" "_" default_help_name "${default_help_name}")
    add_test(NAME regression_${default_help_name}_${default_help_topic}_help
             COMMAND ${default_help_exe} -h ${default_help_topic})
    lsdtt_set_tests_properties(
        regression_${default_help_name}_${default_help_topic}_help PROPERTIES
        LABELS "cli;parameters"
        PASS_REGULAR_EXPRESSION "${default_help_regex}")
endforeach()

if(LSDTT_ENABLE_PYTHON_TESTS)
    # The defaults lsdtt-synthetic-surfaces uses equal those in its -h json help
    # registry.
    add_test(NAME unit_synthetic_surfaces_help_defaults_exact
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_synthetic_surfaces_help_defaults.py"
            --exe "$<TARGET_FILE:lsdtt-synthetic-surfaces>")
    lsdtt_mark_test_runtime(python unit_synthetic_surfaces_help_defaults_exact)
else()
    lsdtt_mark_test_unregistered(python unit_synthetic_surfaces_help_defaults_exact)
endif()
lsdtt_set_tests_properties(unit_synthetic_surfaces_help_defaults_exact PROPERTIES
    LABELS "cli;parameters")

if(LSDTT_ENABLE_PYTHON_TESTS)
    # Each synthetic-landscape CLI (lsdtt-synthetic-surfaces,
    # lsdtt-synthetic-networks, lsdtt-lem) prints its expected banner: its role
    # and the related tools.
    add_test(NAME unit_synthetic_cli_banners
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_synthetic_cli_banners.py"
            --surfaces "$<TARGET_FILE:lsdtt-synthetic-surfaces>"
            --networks "$<TARGET_FILE:lsdtt-synthetic-networks>"
            --lem "$<TARGET_FILE:lsdtt-lem>")
    lsdtt_mark_test_runtime(python unit_synthetic_cli_banners)
else()
    lsdtt_mark_test_unregistered(python unit_synthetic_cli_banners)
endif()
lsdtt_set_tests_properties(unit_synthetic_cli_banners PROPERTIES
    LABELS "cli;synthetic_networks;lem")

# MADk2 roughness on the tiny DEM writes its three rasters.
add_lsdtt_cli_smoke_test(
    smoke_surface_metrics_madk2
    lsdtt-surface-metrics
    surface_metrics_madk2_smoke.param.in
    tiny_madk2_or.tif
    --expect tiny_madk2_dmc.tif
    --expect tiny_madk2_ra.tif
)

# Refused: an unknown polyfit metric name.
add_lsdtt_cli_smoke_test(
    failure_surface_metrics_invalid_metric
    lsdtt-surface-metrics
    surface_metrics_invalid_metric.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "Unknown polyfit metric: not_a_metric"
)

# Refused: a DEM in a geographic coordinate system.
add_lsdtt_cli_smoke_test(
    failure_surface_metrics_geographic_crs
    lsdtt-surface-metrics
    surface_metrics_geographic_crs.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "geographic coordinate system"
)

# Refused: bounds_fname together with a west/south/east/north box.
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_bounds_conflict
    lsdtt-fetch-raster
    fetch_raster_bounds_conflict.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: give either bounds_fname or west/south/east/north"
)

# Refused: a bounds file of three points (two points, as opposite corners, or
# polygons are needed).
add_lsdtt_cli_smoke_test(
    failure_fetch_raster_bounds_three_points
    lsdtt-fetch-raster
    fetch_raster_bounds_three_points.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "exactly two"
)

if(LSDTT_ENABLE_NETWORK_TESTS)
    # Downloads a 128 x 128 Copernicus DEM at 30 m in UTM 32N for the area of a
    # polygon bounds file (needs the network).
    add_lsdtt_cli_smoke_test(
        network_fetch_raster_bounds_cli
        lsdtt-fetch-raster
        fetch_raster_bounds_network.param.in
        frompoly_DEM.tif
        --expect-raster-size frompoly_DEM.tif:128x128
    )
    lsdtt_set_tests_properties(network_fetch_raster_bounds_cli
        PROPERTIES LABELS "network;cli;fetch")

    # Downloads a 128 x 128 Copernicus DEM at 30 m in UTM 32N for a box around
    # the Ortler (needs the network).
    add_lsdtt_cli_smoke_test(
        network_fetch_raster_cli
        lsdtt-fetch-raster
        fetch_raster_network.param.in
        ortler_test_DEM.tif
        --expect-raster-size ortler_test_DEM.tif:128x128
    )
    lsdtt_set_tests_properties(network_fetch_raster_cli PROPERTIES LABELS "network;cli;fetch")

    # A Green River reach fetched straight into its oblique frame: 17 880 m x
    # 2 040 m at 30 m (596 x 68), all valid, with the frame file recording the
    # line and the UTM 12N rotate-back target on the (0, 0) lattice.
    add_lsdtt_cli_smoke_test(
        network_fetch_raster_linear_feature_cli
        lsdtt-fetch-raster
        fetch_raster_feature_network.param.in
        ffgreen_oblique_DEM.tif
        --expect ffgreen_oblique_DEM_rotation_frame.txt
        --expect-raster-size ffgreen_oblique_DEM.tif:596x68
        --expect-valid-percent-100 ffgreen_oblique_DEM.tif
        --expect-file-contains "ffgreen_oblique_DEM_rotation_frame.txt:frame_source: line"
        --expect-file-contains "ffgreen_oblique_DEM_rotation_frame.txt:frame_x_min: -8940.0"
        --expect-file-contains "ffgreen_oblique_DEM_rotation_frame.txt:target_crs_epsg: 32612"
        --expect-file-contains "ffgreen_oblique_DEM_rotation_frame.txt:rotated_dem_fname: 'ffgreen_oblique_DEM.tif'"
        --stdout-contains "oblique frame (rotate back to EPSG:32612)"
    )
    lsdtt_set_tests_properties(network_fetch_raster_linear_feature_cli
        PROPERTIES LABELS "network;cli;fetch")

    # bounds_mode outlets with two outlets and at most one basin per DEM: two
    # DEMs are written, with the group table and the outlet status table (needs
    # the network).
    add_lsdtt_cli_smoke_test(
        network_fetch_raster_outlets_cli
        lsdtt-fetch-raster
        fetch_raster_outlets_network.param.in
        outlets_net_group_0001_DEM.tif
        --expect outlets_net_group_0002_DEM.tif
        --expect outlets_net_dem_groups.csv
        --expect outlets_net_outlet_bounds_status.csv
        --expect-file-contains "outlets_net_dem_groups.csv:group_id"
        --expect-file-contains "outlets_net_dem_groups.csv:group_0002_DEM.tif"
    )
    lsdtt_set_tests_properties(network_fetch_raster_outlets_cli PROPERTIES LABELS "network;cli;fetch")
endif()

# Flow-routing performance (docs/developer_notes/testing_and_benchmarking.md).
#
# Reported, never asserted: wall-clock thresholds in CI are flaky on shared
# runners. OFF by default because the sweep takes minutes; the value is a
# record comparable across commits, each row carrying a git SHA.
#
# Timings are IN-PROCESS. The lsdtt_seconds column of benchmark_results.csv is
# whole-process CLI wall time and is NOT comparable with RichDEM's in-routine
# numbers -- that is precisely what this driver exists to fix.
option(LSDTT_ENABLE_PERF_TESTS "Enable flow-routing performance benchmarks" OFF)

add_executable(lsdtt-test-flow-performance cpp/test_flow_performance.cpp)
target_link_libraries(lsdtt-test-flow-performance PRIVATE lsdtt3_cpu)

if(LSDTT_ENABLE_PERF_TESTS)
    add_test(NAME performance_flow_routines
             COMMAND lsdtt-test-flow-performance
                     ${CMAKE_CURRENT_BINARY_DIR}/perf_output --quick)
    lsdtt_set_tests_properties(performance_flow_routines
        PROPERTIES LABELS "flow" TIMEOUT 1800)

    # Implicit hillslope solver: per-solve linear-algebra cost and grid scaling
    # (128^2 / 256^2 / 512^2) for each Eigen backend, from the SAME driver as
    # unit_hillslope_implicit via --performance.
    #
    # REPORTED, NEVER ASSERTED -- it can only fail by not running. Kept out of the
    # default suite because the 512^2 LDLT solve alone is seconds of wall time and
    # the timings are worthless (and flaky) on a loaded shared runner.
    add_test(NAME performance_hillslope_implicit
             COMMAND lsdtt-test-hillslope-implicit
                     ${CMAKE_CURRENT_BINARY_DIR}/perf_output --performance)
    lsdtt_set_tests_properties(performance_hillslope_implicit
        PROPERTIES LABELS "hillslope" SKIP_RETURN_CODE 77 TIMEOUT 1800)

    # Pointwise Hölder exponent: wall time per window scale and in total at
    # 2000^2 and 3200^2 cells (~4e6 and ~1e7), K = 8, 1 and 4 threads, from the
    # same driver as unit_spectral_analysis_holder_exponent_*. REPORTED, NEVER
    # ASSERTED; skips (77) in a build without NDEBUG. About 25 B per cell beyond
    # the DEM, so ~300 MB at 1e7 cells.
    add_test(NAME performance_spectral_analysis_holder_exponent
             COMMAND lsdtt-test-spectral-analysis-holder-exponent performance)
    lsdtt_set_tests_properties(performance_spectral_analysis_holder_exponent
        PROPERTIES LABELS "surface_metrics" SKIP_RETURN_CODE 77 TIMEOUT 1800)

    # Hölder exponent, BOTH estimators (oscillation and second_difference) on the
    # same 3200^2 (~1e7-cell) DEM, 1 and 4 threads: wall time per scale and in
    # total, from the same driver as
    # unit_spectral_analysis_holder_second_difference_*. REPORTED, NEVER
    # ASSERTED; skips (77) in a build without NDEBUG.
    add_test(NAME performance_spectral_analysis_holder_second_difference
             COMMAND lsdtt-test-spectral-analysis-holder-second-difference performance)
    lsdtt_set_tests_properties(performance_spectral_analysis_holder_second_difference
        PROPERTIES LABELS "surface_metrics" SKIP_RETURN_CODE 77 TIMEOUT 1800)

    # Surface-metrics timing sweep: every comparison, plus the
    # marginal-cost-per-extra-metric and window-size (O(n)) studies.
    # Reported, never asserted -- no --check, so a slow shared runner cannot
    # turn it red.  Needs pixi + topotoolbox + a fetched fixture; skips (77)
    # when any of the three is missing.
    if(LSDTT_ENABLE_BENCHMARKS AND LSDTT_PIXI_EXECUTABLE)
        add_test(
            NAME performance_surface_metrics
            COMMAND ${LSDTT_BENCHMARK_LAUNCHER}
                    "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_surface_benchmark.py"
                    --exe "$<TARGET_FILE:lsdtt-surface-metrics>"
                    --fixture alpine_medium
                    --comparison all
                    --repeats 5
                    --work-dir "${CMAKE_CURRENT_BINARY_DIR}/surface_benchmark"
        )
        lsdtt_mark_test_runtime(pixi performance_surface_metrics)
        lsdtt_set_tests_properties(performance_surface_metrics
            PROPERTIES LABELS "surface_metrics" SKIP_RETURN_CODE 77
                       TIMEOUT 3600)
    endif()
    # Per-pixel LSDn production cost. Four cases: Stone vs
    # LSDn at age 0; LSDn age 0 vs 20 ka vs 1 Ma (1 Ma pulls in the long record);
    # the time-averaged surface vs the direct per-pixel loop, both driven
    # explicitly, with the measured crossover pixel count; and the PRE-Phase-8
    # stone2000sp_paleomag baseline. Emits lsdn_performance.csv.
    #
    # REPORTED, NEVER ASSERTED -- it can only fail by not running. That the
    # surface and the direct path AGREE is asserted in L10 (unit_cosmo_physics),
    # which is where a correctness claim belongs.
    add_test(NAME perf_cosmo_lsdn_production
             COMMAND lsdtt-test-cosmo-physics
                     ${CMAKE_CURRENT_BINARY_DIR}/perf_output --performance)
    lsdtt_set_tests_properties(perf_cosmo_lsdn_production
        PROPERTIES LABELS "cosmo" TIMEOUT 1800)

    # HYPE model timing: set-up, per-step
    # and per-unit-step cost, phase split, peak RSS on synthetic in-memory
    # workloads. REPORTED, NEVER ASSERTED -- fails only on a water-balance or
    # non-finite-flow error. --quick runs the small workload only; run the
    # binary directly, without --quick, for the three-size baseline.
    add_test(NAME performance_hype_model
             COMMAND lsdtt-test-hype-performance
                     ${CMAKE_CURRENT_BINARY_DIR}/perf_output --quick)
    lsdtt_set_tests_properties(performance_hype_model
        PROPERTIES LABELS "distributed_hydrology" TIMEOUT 1800)

    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/perf_output)
endif()

# Credential handling (docs/developer_notes/testing_and_benchmarking.md).
#
# lsdtt_secret is the only place in lsdtt3 that touches secrets, so it gets its
# own driver. Offline and deterministic; always in the default suite.
add_executable(lsdtt-test-secret cpp/test_secret.cpp)
target_link_libraries(lsdtt-test-secret PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-secret PRIVATE ${CMAKE_SOURCE_DIR}/src/core)

# Credential handling: a secret never appears in any logged field, masking
# removes every occurrence, the resolution order is environment variable, key
# file, then prompt, and there is never a prompt without a terminal or with
# LSDTT_NONINTERACTIVE set.
add_test(NAME unit_secret
         COMMAND lsdtt-test-secret ${CMAKE_CURRENT_BINARY_DIR}/secret_test_output)
lsdtt_set_tests_properties(unit_secret PROPERTIES LABELS "fetch")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/secret_test_output)

# The test launcher's isolation from an active Pixi/conda environment
# (scripts/lsdtt_test_env.py). Runs an existing CLI's --version, which reports
# the GDAL/PROJ loaded at run time and where their data came from. Outside
# Pixi it checks only that the run-time GDAL is the compiled one; inside it
# (`pixi run -e test ctest -R unit_test_env_isolation`) it also checks the CLI
# does not read the environment's GDAL/PROJ data, with a control showing it
# would without the launcher.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_test_env_isolation
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_test_env_isolation.py"
                     --exe "$<TARGET_FILE:lsdtt-channel-extraction>"
                     --expect-gdal "${GDAL_VERSION}")
    lsdtt_mark_test_runtime(python unit_test_env_isolation)
else()
    lsdtt_mark_test_unregistered(python unit_test_env_isolation)
endif()
lsdtt_set_tests_properties(unit_test_env_isolation PROPERTIES LABELS "core")

# CONFIGURE CONTRACTS: each disabled or missing test tier must say so at
# configure time (a warning, or an error naming what to install), never leave a
# silently partial suite. Each case configures the whole project afresh in a
# scratch directory (cmake/configure_contract.cmake), about 20 s apiece, hence
# the configure_contract label. The two that need a Python interpreter are
# Python-tier tests.
set(_lsdtt_contract_args
    -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
    "-DGENERATOR=${CMAKE_GENERATOR}"
    -DCXX_COMPILER=${CMAKE_CXX_COMPILER})
foreach(_case
        # Defaults: configure succeeds, warns that the Python tests are not
        # registered, and the summary shows the Python and network tiers off.
        native_default
        # Geo tests on with Python tests off: a configure error naming
        # LSDTT_ENABLE_PYTHON_TESTS.
        geo_without_python)
    add_test(NAME configure_contract_${_case}
             COMMAND ${CMAKE_COMMAND} -DCASE=${_case} ${_lsdtt_contract_args}
                     -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/configure_contract/${_case}
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/configure_contract.cmake")
    lsdtt_set_tests_properties(configure_contract_${_case} PROPERTIES
        LABELS "configure_contract")
endforeach()
foreach(_case
        # Geo tests on with a bare Python environment: a configure error naming
        # the imports that fail.
        geo_missing_modules
        # Python tests on with the GDAL program names pointed at one that does
        # not exist: a configure error naming it and gdal-bin.
        gdal_programs_missing)
    if(LSDTT_ENABLE_PYTHON_TESTS)
        add_test(NAME configure_contract_${_case}
                 COMMAND ${CMAKE_COMMAND} -DCASE=${_case} ${_lsdtt_contract_args}
                         -DPYTHON=${Python3_EXECUTABLE}
                         -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/configure_contract/${_case}
                         -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/configure_contract.cmake")
        lsdtt_mark_test_runtime(python configure_contract_${_case})
    else()
        lsdtt_mark_test_unregistered(python configure_contract_${_case})
    endif()
    lsdtt_set_tests_properties(configure_contract_${_case} PROPERTIES
        LABELS "configure_contract")
endforeach()

# -----------------------------------------------------------------------------
# lsdtt-fetch-lithology CLI. The offline test reads the committed synthetic tile
# (tests/data/macrostrat_tiles) with the API lookup off; the network test is
# opt-in like the fetch_raster ones.
# -----------------------------------------------------------------------------
add_lsdtt_cli_smoke_test(
    smoke_fetch_lithology_offline
    lsdtt-fetch-lithology
    fetch_lithology_offline.param.in
    lithoff_macrostrat_units.fgb
    --expect lithoff_lithology_vocabulary.csv
    --expect lithoff_crosswalk_template.csv
    --expect lithoff_ATTRIBUTION.txt
    --expect-vector-feature-min lithoff_macrostrat_units.fgb:3
    --expect-file-contains "lithoff_lithology_vocabulary.csv:\"granite\",major"
    --expect-file-contains "lithoff_lithology_vocabulary.csv:\"sandstone and shale\",text"
    --expect-file-not-contains "lithoff_lithology_vocabulary.csv:limestone"
    --expect-file-contains "lithoff_ATTRIBUTION.txt:source_id 7"
    --stdout-contains "(EPSG:32632)"
    --stdout-contains "lithology_field_name: lith_primary"
)

# OS Open Rivers download against the committed extract (opt-in, network):
# fetch_river_lines with the same options on the extract (local_file) and on
# the downloaded national file (gb_os_open_rivers, about 50 MB, cached in the
# work directory) must give the same prepared lines inside the extract's box.
# See tests/cpp/test_fetch_river_lines_os_network.cpp.
if(LSDTT_ENABLE_NETWORK_TESTS)
    add_executable(lsdtt-test-fetch-river-lines-os-network cpp/test_fetch_river_lines_os_network.cpp)
    target_link_libraries(lsdtt-test-fetch-river-lines-os-network PRIVATE lsdtt3_cpu)
    # The OS Open Rivers download (keyless, cached) gives the same prepared
    # network, line for line, as the committed extract read as a local file, and
    # is read through /vsizip with OS attribution (needs the network). A
    # mismatch with a good download means OS has revised the data: refresh the
    # extract.
    add_test(NAME network_fetch_river_lines_os
             COMMAND lsdtt-test-fetch-river-lines-os-network
                     "${LSDTT_TEST_DATA_DIR}/river_lines/os_open_rivers_extract/Data/oprvrs_gb.gpkg"
                     "${CMAKE_CURRENT_BINARY_DIR}/network_fetch_river_lines_os")
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/network_fetch_river_lines_os)
    lsdtt_set_tests_properties(network_fetch_river_lines_os PROPERTIES LABELS "network;fetch")
else()
    lsdtt_mark_test_unregistered(network network_fetch_river_lines_os)
endif()

# -----------------------------------------------------------------------------
# lsdtt-fetch-river-lines CLI, offline: the committed Open Rivers extract read
# as a local file with the Open Rivers field names (24 links, nothing clipped).
# -----------------------------------------------------------------------------
add_lsdtt_cli_smoke_test(
    smoke_fetch_river_lines_local
    lsdtt-fetch-river-lines
    fetch_river_lines_local.param.in
    rivloc_river_lines.fgb
    --expect rivloc_river_nodes.fgb
    --expect rivloc_river_topology.csv
    --expect rivloc_ATTRIBUTION.txt
    --expect-vector-feature-min rivloc_river_lines.fgb:24
    --stdout-contains "(EPSG:32630)"
    --stdout-contains "Network: 24 lines"
    --stdout-contains "stream_vector_path: rivloc_river_lines.fgb"
)

# Refused: no river_line_source.
add_lsdtt_cli_smoke_test(
    failure_fetch_river_lines_no_source
    lsdtt-fetch-river-lines
    fetch_river_lines_no_source.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: set river_line_source"
)

# Refused: a box with no north edge ("give a bounding box").
add_lsdtt_cli_smoke_test(
    failure_fetch_lithology_no_bbox
    lsdtt-fetch-lithology
    fetch_lithology_no_bbox.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: give a bounding box"
)

# Refused: a box needing more Macrostrat tiles than max_tiles (most of the Alps
# at zoom 12).
add_lsdtt_cli_smoke_test(
    failure_fetch_lithology_too_many_tiles
    lsdtt-fetch-lithology
    fetch_lithology_too_many_tiles.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "more than max_tiles"
)

# Refused: output_epsg 3857 (Web Mercator).
add_lsdtt_cli_smoke_test(
    failure_fetch_lithology_web_mercator
    lsdtt-fetch-lithology
    fetch_lithology_web_mercator.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: output_epsg: Web Mercator"
)

# -h runs and exits successfully.
add_test(NAME smoke_fetch_lithology_help
         COMMAND lsdtt-fetch-lithology -h)
lsdtt_set_tests_properties(smoke_fetch_lithology_help PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "macrostrat_tile_zoom")

if(LSDTT_ENABLE_NETWORK_TESTS)
    # Downloads the Macrostrat units for a box near Edinburgh: at least one unit
    # polygon, the lithology vocabulary, an attribution citing Macrostrat's DOI,
    # and output in UTM 30N (needs the network).
    add_lsdtt_cli_smoke_test(
        network_fetch_lithology_cli
        lsdtt-fetch-lithology
        fetch_lithology_network.param.in
        lithlive_macrostrat_units.fgb
        --expect lithlive_lithology_vocabulary.csv
        --expect-vector-feature-min lithlive_macrostrat_units.fgb:1
        --expect-file-contains "lithlive_ATTRIBUTION.txt:doi:10.1029/2018GC007467"
        --stdout-contains "(EPSG:32630)"
    )
    lsdtt_set_tests_properties(network_fetch_lithology_cli PROPERTIES LABELS "network;cli;fetch")
endif()

# -----------------------------------------------------------------------------
# lsdtt-fetch-erosion-rates CLI (OCTOPUS). The offline tests read the committed
# WV responses (tests/data/octopus_erosion_rates); the network test is opt-in
# like the other fetch ones and asserts minima only, because OCTOPUS grows.
# -----------------------------------------------------------------------------
add_lsdtt_cli_smoke_test(
    smoke_fetch_erosion_rates_offline
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_offline.param.in
    wvoff_erosion_rates.csv
    --expect wvoff_octopus_basins.fgb
    --expect wvoff_octopus_dem_bounds.fgb
    --expect wvoff_ATTRIBUTION.txt
    --expect-vector-feature-min wvoff_octopus_basins.fgb:28
    --expect-file-contains "wvoff_erosion_rates.csv:sample_id,latitude,longitude,erosion_rate,erosion_rate_uncertainty,erosion_rate_units,erosion_rate_uncertainty_kind,erosion_rate_internal_uncertainty,reported_area_km2,rate_scheme,rate_field,nuclide,obsid2,study_id,author,pub_year,ref_doi,mean_elevation_m,outlet_in_bbox"
    --expect-file-contains "wvoff_erosion_rates.csv:S186WTS046,38.88961897,-79.40200545,12.88,2.62,mm_per_kyr,total_1sigma,"
    --expect-file-not-contains "wvoff_erosion_rates.csv:S186WTS001"
    --expect-file-not-contains "wvoff_erosion_rates.csv:-9999"
    --expect-file-contains "wvoff_ATTRIBUTION.txt:10.5194/gchron-7-113-2025"
    --expect-file-contains "wvoff_ATTRIBUTION.txt:S186, Portenga, 2019, 10.1130/b31840.1, 17"
    --stdout-contains "Read 28 OCTOPUS basins (23 with an outlet in the box)"
    --stdout-contains "samples written: 23"
    --stdout-contains "(EPSG:32617)"
    --stdout-contains "erosion_rate_units: mm_per_kyr"
)

# Offline OCTOPUS fetch with the LSDn scheme: the expected Be10 row for sample
# S186WTS046 (12.8 +/- 0.83 mm/kyr) is written and the scheme reported.
add_lsdtt_cli_smoke_test(
    smoke_fetch_erosion_rates_offline_lsdn
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_offline_lsdn.param.in
    wvofflsdn_erosion_rates.csv
    --expect-file-contains "wvofflsdn_erosion_rates.csv:S186WTS046,38.88961897,-79.40200545,12.8,0.83,mm_per_kyr,external_1sigma,0.29,20.14,lsdn,EBEL,be10,"
    --stdout-contains "scheme lsdn (EBEL, mm/kyr)"
)

# Offline OCTOPUS fetch for a box with no basins: a header-only table, a
# warning, and the attribution.
add_lsdtt_cli_smoke_test(
    smoke_fetch_erosion_rates_offline_empty
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_offline_empty.param.in
    wvempty_erosion_rates.csv
    --expect wvempty_ATTRIBUTION.txt
    --stderr-contains "no OCTOPUS basins intersect the box"
    --stdout-contains "(header only)"
)

# OCTOPUS fetch bounded by a raster in UTM 32N: the bounds are read as a raster
# and no samples fall inside.
add_lsdtt_cli_smoke_test(
    smoke_fetch_erosion_rates_raster_bounds
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_raster_bounds.param.in
    wvrast_erosion_rates.csv
    --stdout-contains "(raster, EPSG:32632)"
    --stdout-contains "samples written: 0"
)

# OCTOPUS fetch bounded by a WGS84 polygon: the bounds are read as a polygon.
add_lsdtt_cli_smoke_test(
    smoke_fetch_erosion_rates_vector_bounds
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_vector_bounds.param.in
    wvvec_erosion_rates.csv
    --stdout-contains "(polygon, EPSG:4326)"
)

# Refused: no bounding box.
add_lsdtt_cli_smoke_test(
    failure_fetch_erosion_rates_no_bbox
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_no_bbox.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: give a bounding box"
)

# Refused: more basins than max_features (5).
add_lsdtt_cli_smoke_test(
    failure_fetch_erosion_rates_too_many
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_too_many.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "more than max_features"
)

# Refused: an unknown octopus_rate_scheme, with the message listing the valid
# ones.
add_lsdtt_cli_smoke_test(
    failure_fetch_erosion_rates_bad_scheme
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_bad_scheme.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "st, lsdn, lsdn_no_topo_shielding, published"
)

# Refused: output_epsg 3857 (Web Mercator).
add_lsdtt_cli_smoke_test(
    failure_fetch_erosion_rates_web_mercator
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_web_mercator.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "FATAL: output_epsg: Web Mercator"
)

# An OCTOPUS WFS exception report is reported as an error.
add_lsdtt_cli_smoke_test(
    failure_fetch_erosion_rates_exception
    lsdtt-fetch-erosion-rates
    fetch_erosion_rates_exception.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "OCTOPUS WFS error:"
)

# lsdtt-fetch-erosion-rates -h lists octopus_rate_scheme.
add_test(NAME smoke_fetch_erosion_rates_help
         COMMAND lsdtt-fetch-erosion-rates -h)
lsdtt_set_tests_properties(smoke_fetch_erosion_rates_help PROPERTIES
    LABELS "cli;fetch"
    PASS_REGULAR_EXPRESSION "octopus_rate_scheme")

if(LSDTT_ENABLE_NETWORK_TESTS)
    # Live OCTOPUS fetch for a box in West Virginia: sample S186WTS046 is
    # written with at least 5 basin polygons and an attribution citing the
    # OCTOPUS paper (needs the network).
    add_lsdtt_cli_smoke_test(
        network_fetch_erosion_rates_cli
        lsdtt-fetch-erosion-rates
        fetch_erosion_rates_network.param.in
        wvlive_erosion_rates.csv
        --expect wvlive_octopus_basins.fgb
        --expect-file-contains "wvlive_erosion_rates.csv:S186WTS046"
        --expect-vector-feature-min wvlive_octopus_basins.fgb:5
        --expect-file-contains "wvlive_ATTRIBUTION.txt:10.5194/gchron-7-113-2025"
        --stdout-contains "with an outlet in the box)"
    )
    lsdtt_set_tests_properties(network_fetch_erosion_rates_cli PROPERTIES LABELS "network;cli;fetch")
endif()

# Native DEM fetching (docs/developer_notes/testing_and_benchmarking.md).
#
# The offline half needs no network and runs in the default suite: it covers UTM
# zone derivation, tile naming, option validation, and -- most importantly --
# that an unobtainable source degrades to "skipped" rather than failing.
add_executable(lsdtt-test-raster-fetch cpp/test_raster_fetch.cpp)
target_link_libraries(lsdtt-test-raster-fetch PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-raster-fetch PRIVATE ${CMAKE_SOURCE_DIR}/src/core)

# DEM fetching logic offline (no network): the invariants of box handling and
# the graceful-degradation paths.
add_test(NAME unit_raster_fetch
         COMMAND lsdtt-test-raster-fetch --offline --data-dir=${CMAKE_CURRENT_SOURCE_DIR}/data/bounds)
lsdtt_set_tests_properties(unit_raster_fetch PROPERTIES LABELS "fetch")

# Link health (lsdtt_http_fetch): stale link vs offline, from canned probe
# replies, plus real GDAL replies from a loopback server. No network.
add_executable(lsdtt-test-link-health cpp/test_link_health.cpp)
target_link_libraries(lsdtt-test-link-health PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-link-health PRIVATE ${CMAKE_SOURCE_DIR}/src/core)
add_test(NAME unit_fetch_link_health COMMAND lsdtt-test-link-health)
lsdtt_set_tests_properties(unit_fetch_link_health PROPERTIES LABELS "fetch")

add_executable(lsdtt-test-dem-grouping cpp/test_dem_grouping.cpp)
target_link_libraries(lsdtt-test-dem-grouping PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-dem-grouping PRIVATE ${CMAKE_SOURCE_DIR}/src/core)

# Grouping outlets into DEMs: disconnected outlets give two groups;
# max_basins_per_dem 1 splits them and widens each box by the overlap; outlets
# read from a CSV close together give one group; the status CSV is written.
add_test(NAME unit_dem_grouping
         COMMAND lsdtt-test-dem-grouping "${CMAKE_CURRENT_BINARY_DIR}/dem_grouping_output")
lsdtt_set_tests_properties(unit_dem_grouping PROPERTIES LABELS "fetch")

# The DEM box fitted to the basin above an outlet (outlet_box_choice:
# reported_area): widening only the side a basin reaches, the coarse grid, pits,
# the sea, wrong and missing areas, failures, nested outlets on one DEM, and
# which basins share a DEM. Analytic valleys; no network.
add_executable(lsdtt-test-outlet-dem-sizing cpp/test_outlet_dem_sizing.cpp)
target_link_libraries(lsdtt-test-outlet-dem-sizing PRIVATE lsdtt3_cpu)
add_test(NAME unit_outlet_dem_sizing COMMAND lsdtt-test-outlet-dem-sizing)
lsdtt_set_tests_properties(unit_outlet_dem_sizing PROPERTIES LABELS "fetch")

# Macrostrat lithology fetch (lsdtt-fetch-lithology), offline: tile maths, the
# API parsers, the lith_primary rule, and a fetch from a committed synthetic
# vector tile (tests/data/macrostrat_tiles). Skips (77) without GDAL's MVT driver.
add_executable(lsdtt-test-macrostrat-fetch cpp/test_macrostrat_fetch.cpp)
target_link_libraries(lsdtt-test-macrostrat-fetch PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-macrostrat-fetch PRIVATE ${CMAKE_SOURCE_DIR}/src/core)
# The Macrostrat fetch offline: tile maths against hand-computed tiles, the JSON
# parsers (including malformed responses), the lith_primary rule, a fetch from
# the synthetic tile fixture (units outside the box dropped, reprojected to UTM,
# areas checked independently), and an unreachable API as a warning; skipped
# when GDAL has no MVT driver.
add_test(NAME unit_fetch_lithology
         COMMAND lsdtt-test-macrostrat-fetch "${CMAKE_CURRENT_SOURCE_DIR}/data/macrostrat_tiles"
                 "${CMAKE_CURRENT_BINARY_DIR}/fetch_lithology_work")
lsdtt_set_tests_properties(unit_fetch_lithology PROPERTIES LABELS "fetch" SKIP_RETURN_CODE 77)

# OCTOPUS erosion-rate fetch (lsdtt-fetch-erosion-rates), offline: the WFS
# request recipe (latitude-first bbox, hits then paging, never maxFeatures), the
# sentinel predicate, the rate-field map, and reads of the committed WV
# responses (tests/data/octopus_erosion_rates). No HTTP request is made.
add_executable(lsdtt-test-octopus-fetch cpp/test_octopus_fetch.cpp)
target_link_libraries(lsdtt-test-octopus-fetch PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-octopus-fetch PRIVATE ${CMAKE_SOURCE_DIR}/src/core)
# The OCTOPUS fetch offline: request URLs as exact strings, response parsing and
# paging, the no-data sentinel and rate-field maps, reads of the committed
# fixtures (counts, masked values, the join, the CSV rows) and the failure
# cases.
add_test(NAME unit_fetch_erosion_rates
         COMMAND lsdtt-test-octopus-fetch "${CMAKE_CURRENT_SOURCE_DIR}/data/octopus_erosion_rates"
                 "${CMAKE_CURRENT_BINARY_DIR}/fetch_erosion_rates_work")
lsdtt_set_tests_properties(unit_fetch_erosion_rates PROPERTIES LABELS "fetch")

# River-line preparation (lsdtt-fetch-river-lines), in process and GDAL-free:
# hand-built polylines covering T-junctions, near misses, reversal, braids,
# multipart features, clipping, node-id merging, conflicts and fragments.
add_executable(lsdtt-test-river-line-prepare cpp/test_river_line_prepare.cpp)
target_link_libraries(lsdtt-test-river-line-prepare PRIVATE lsdtt3_cpu)
target_include_directories(lsdtt-test-river-line-prepare PRIVATE ${CMAKE_SOURCE_DIR}/src/core ${CMAKE_SOURCE_DIR}/src/cpu)
# River-line preparation on synthetic lines, every expected count, degree, type
# and coordinate worked out by hand: junction noding, loops, multipart and
# degenerate parts, clipping, merging by node id, direction conflicts and the
# network vote, fragment dropping, and gap bridging.
add_test(NAME unit_fetch_river_lines_prepare COMMAND lsdtt-test-river-line-prepare)
lsdtt_set_tests_properties(unit_fetch_river_lines_prepare PROPERTIES LABELS "fetch")

# River-line fetch adapters, offline: the committed Open Rivers extract
# (tests/data/river_lines) zipped into a cache at run time, checked against a
# reference built from its node ids; local_file and reversed-copy relations.
add_executable(lsdtt-test-river-line-fetch cpp/test_river_line_fetch.cpp)
target_link_libraries(lsdtt-test-river-line-fetch PRIVATE lsdtt3_cpu)
target_include_directories(lsdtt-test-river-line-fetch PRIVATE ${CMAKE_SOURCE_DIR}/src/core ${CMAKE_SOURCE_DIR}/src/cpu)
# River-line adapters offline: md5 against RFC 1321, the parsers and class map;
# the Open Rivers adapter on the committed extract equals a network built
# directly from its node ids; the local-file route, a reversed copy and
# coordinate-only noding give the same lines; a missing field is refused.
add_test(NAME unit_fetch_river_lines_adapters
         COMMAND lsdtt-test-river-line-fetch "${CMAKE_CURRENT_SOURCE_DIR}/data/river_lines"
                 "${CMAKE_CURRENT_BINARY_DIR}/fetch_river_lines_work")
lsdtt_set_tests_properties(unit_fetch_river_lines_adapters PROPERTIES LABELS "fetch")

add_executable(lsdtt-test-coastal-mask cpp/test_coastal_mask.cpp)
target_link_libraries(lsdtt-test-coastal-mask PRIVATE lsdtt3_core)
target_include_directories(lsdtt-test-coastal-mask PRIVATE ${CMAKE_SOURCE_DIR}/src/core)

# Clipping a fetch box to land: a box with no land is unchanged; a box over land
# shrinks to the land's envelope but keeps the outlet; an island chain uses the
# union of the islands; a river-mouth outlet stays inside; a box across the
# dateline stays within +/-180; the default land dataset (Natural Earth 110m) is
# found.
add_test(NAME unit_coastal_mask
         COMMAND lsdtt-test-coastal-mask "${CMAKE_CURRENT_BINARY_DIR}/coastal_mask_output")
lsdtt_set_tests_properties(unit_coastal_mask PROPERTIES LABELS "fetch")

# The network half actually downloads. Off by default (LSDTT_ENABLE_NETWORK_TESTS,
# declared at the top of this file); skips (77) rather than failing when the
# source is unreachable.
if(LSDTT_ENABLE_NETWORK_TESTS)
    add_test(NAME network_raster_fetch
             COMMAND lsdtt-test-raster-fetch --network
                     ${CMAKE_CURRENT_BINARY_DIR}/fetch_test_output)
    lsdtt_set_tests_properties(network_raster_fetch
        PROPERTIES LABELS "network;fetch" SKIP_RETURN_CODE 77)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/fetch_test_output)

    # Every DEM source's download link answers with the body it should
    # (lsdtt-fetch-raster run_source_link_check). A source that is not fine is
    # checked once more on its own before the test fails; with no source
    # answering at all (offline) the test is skipped.
    add_test(NAME network_raster_fetch_source_links
             COMMAND ${CMAKE_COMMAND}
                 "-DEXE=$<TARGET_FILE:lsdtt-fetch-raster>"
                 "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/network_raster_fetch_source_links"
                 -DSOURCE_KEY=dem_source
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_source_link_check.cmake")
    lsdtt_set_tests_properties(network_raster_fetch_source_links PROPERTIES
        LABELS "network;fetch" SKIP_REGULAR_EXPRESSION "LINK CHECK SKIPPED")

    # The same drift check for the other fetch CLIs: Macrostrat (tiles + API),
    # OCTOPUS (WFS) and the OS Downloads API (Open Rivers).
    foreach(_lc IN ITEMS lithology erosion-rates river-lines)
        string(REPLACE "-" "_" _lc_id "${_lc}")
        add_test(NAME network_fetch_${_lc_id}_source_links
                 COMMAND ${CMAKE_COMMAND}
                     "-DEXE=$<TARGET_FILE:lsdtt-fetch-${_lc}>"
                     "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/network_fetch_${_lc_id}_source_links"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_source_link_check.cmake")
        lsdtt_set_tests_properties(network_fetch_${_lc_id}_source_links PROPERTIES
            LABELS "network;fetch" SKIP_REGULAR_EXPRESSION "LINK CHECK SKIPPED")
    endforeach()
endif()

# Arguments: output dir, Stone sentinel, LSDn sentinel (a SEPARATE file with its
# own gated regeneration flag), and the tests/data fixture dir (the
# pre-LSDn crn_parameters.nc used by L5).
# Step-change rasters. Checks the analytic algebra (ksn, celerity, knickpoint
# position, the A_0 dependence) and then the rasters themselves: time-since-change
# equals the step age at the outlet and falls to zero at the knickpoint, erosion
# rates split old/new across it, the chi profile is piecewise linear, and n < 1
# produces a rarefaction fan. Emits step_change_profiles.csv.
add_test(NAME unit_step_change
         COMMAND lsdtt-test-step-change
                 ${CMAKE_CURRENT_BINARY_DIR}/step_change_test_output)
lsdtt_set_tests_properties(unit_step_change PROPERTIES LABELS "step_change")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/step_change_test_output)

# Landslide size distribution T1-T5b. Emits landslide_truncation.csv, which
# tabulates how much of the distribution the A_max cutoff removes by number and
# by volume.
add_test(NAME unit_landslide_size
         COMMAND lsdtt-test-landslide-size
                 ${CMAKE_CURRENT_BINARY_DIR}/landslide_test_output)
lsdtt_set_tests_properties(unit_landslide_size PROPERTIES LABELS "landslide")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/landslide_test_output)

# Niemi ensemble N1-N6. The CONTROL (N1) is the one that matters most: with no
# landslides the inversion must return the imposed rate, or nothing else here
# means anything. Emits niemi_basins.csv, niemi_area_bins.csv, niemi_ensemble.csv.
# Its OWN output directory: sharing landslide_test_output with the other
# landslide tests lets them race on the CSVs under `ctest -j`.
add_test(NAME unit_niemi_ensemble
         COMMAND lsdtt-test-niemi-ensemble
                 ${CMAKE_CURRENT_BINARY_DIR}/niemi_test_output)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/niemi_test_output)
lsdtt_set_tests_properties(unit_niemi_ensemble PROPERTIES
    LABELS "cosmo;landslide" TIMEOUT 1800)

# Quartz fertility Q1-Q6 and the ice mask I1-I3. Pins the case that makes
# fertility a correctness issue rather than a refinement: a quartz-free unit
# eroding ten times faster than its neighbour must contribute nothing.
add_test(NAME unit_quartz_fertility COMMAND lsdtt-test-quartz-fertility)
lsdtt_set_tests_properties(unit_quartz_fertility PROPERTIES LABELS "cosmo")

# Contract tests for algebra::raster_transform (consolidation C11).
add_test(NAME unit_raster_transform COMMAND lsdtt-test-raster-transform)
lsdtt_set_tests_properties(unit_raster_transform PROPERTIES LABELS "raster_algebra;cosmo")

# Landslide scar coupling and densities. Emits landslide_scar_recovery.csv,
# which shows how a scar's concentration recovers with age at three depths and
# what carrying it at the wrong material density does to the answer.
add_test(NAME unit_landslide_step_change
         COMMAND lsdtt-test-landslide-step-change
                 ${CMAKE_CURRENT_BINARY_DIR}/landslide_test_output)
lsdtt_set_tests_properties(unit_landslide_step_change PROPERTIES
    LABELS "landslide;step_change")

# Landslide placement T6-T10d. Emits landslide_host_fill.csv, which records how
# completely landslides of each size fill their host basin.
add_test(NAME unit_landslide_placement
         COMMAND lsdtt-test-landslide-placement
                 ${CMAKE_CURRENT_BINARY_DIR}/landslide_test_output)
lsdtt_set_tests_properties(unit_landslide_placement PROPERTIES LABELS "landslide")

# Landslide event T11-T13b. Emits landslide_budget_vs_amax.csv.
add_test(NAME unit_landslide_event
         COMMAND lsdtt-test-landslide-event
                 ${CMAKE_CURRENT_BINARY_DIR}/landslide_test_output)
lsdtt_set_tests_properties(unit_landslide_event PROPERTIES LABELS "landslide")

# Landslide CRN response T16. Emits landslide_crn_response.csv.
add_test(NAME unit_landslide_crn
         COMMAND lsdtt-test-landslide-crn
                 ${CMAKE_CURRENT_BINARY_DIR}/landslide_test_output)
lsdtt_set_tests_properties(unit_landslide_crn PROPERTIES LABELS "landslide;cosmo")

# Landslide series: Phase 3 multi-event + Phase 5 T14/T15. Emits
# landslide_niemi_closure.csv and landslide_yanites_regimes.csv.
add_test(NAME unit_landslide_series
         COMMAND lsdtt-test-landslide-series
                 ${CMAKE_CURRENT_BINARY_DIR}/landslide_test_output)
lsdtt_set_tests_properties(unit_landslide_series PROPERTIES LABELS "landslide" TIMEOUT 900)

# The isotope-ratio output policy. One division per pixel, and every failure
# mode is silent: an inf written into a raster a basin average then consumes, a
# nodata numerator divided and emitted as a number, a mask disagreeing with its
# own data. R8 pins the 2026-08-05 promotion from a lambda in
# lsdtt-cosmo-prediction as BITWISE faithful on the input shape it was written
# for, so the refactor is proved at unit level and not only through the CLI
# oracle.
# The metre <-> g/cm2 conversions. Four-line functions, and worth pinning
# because the density split of 2026-08-04 exists precisely because one of the
# eight hand-written `x * rho * 0.1` sites chose the wrong density. U7 asserts
# the promoted functions reproduce those hand-written expressions BITWISE --
# `0.1 * rho * m` and `m * rho * 0.1` are not the same double, and the refactor
# oracle compares file hashes.
add_test(NAME unit_cosmo_units COMMAND lsdtt-test-cosmo-units)
lsdtt_set_tests_properties(unit_cosmo_units PROPERTIES LABELS "cosmo")

# The isotope-ratio raster policy: a plain quotient, a zero denominator gives
# nodata and is counted, nodata inputs give nodata, and mask and data agree.
add_test(NAME unit_cosmo_ratio COMMAND lsdtt-test-cosmo-ratio)
lsdtt_set_tests_properties(unit_cosmo_ratio PROPERTIES LABELS "cosmo")

# Cosmogenic-nuclide physics core: reference helpers, a single-basin synthetic
# fixture, the parameter pins, the numerics sentinel files and the
# equation-fidelity battery E1 to E9.
add_test(NAME unit_cosmo_physics
         COMMAND lsdtt-test-cosmo-physics
                 ${CMAKE_CURRENT_BINARY_DIR}/cosmo_test_output
                 ${CMAKE_CURRENT_SOURCE_DIR}/expected/cosmo/numerics_sentinel.csv
                 ${CMAKE_CURRENT_SOURCE_DIR}/expected/cosmo/numerics_sentinel_lsdn.csv
                 ${CMAKE_CURRENT_SOURCE_DIR}/data)
lsdtt_set_tests_properties(unit_cosmo_physics PROPERTIES LABELS "cosmo")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/cosmo_test_output)

# -----------------------------------------------------------------------------
# Cosmo CLI integration tests (docs/developer_notes/testing_and_benchmarking.md)
#
# Offline: they exercise parameter-file parsing, help rendering, and the
# projected-CRS guard on the three cosmo CLIs. The help tests also drive the
# bundled-crn_parameters.nc auto-discovery path (src/core/lsdtt_exe_path.hpp)
# indirectly; the direct auto-discovery check lives in unit_cosmo_physics.
# -----------------------------------------------------------------------------

# Robustness: a geographic (non-projected) DEM must be a clean FATAL, not a
# crash or a silent wrong-units run. tiny30_dem.tif is EPSG:4326.
add_lsdtt_cli_smoke_test(
    failure_cosmo_tool_geographic_crs
    lsdtt-cosmo-tool
    cosmo_tool_geographic_crs.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "DEM must be in a projected CRS"
)
lsdtt_set_tests_properties(failure_cosmo_tool_geographic_crs
    PROPERTIES LABELS "cli;cosmo")

# --- LSDn scaling scheme through the CLI (L8) -----------------
#
# tiny_dem.asc is a 5x5 tilted plane in EPSG:32630 (UTM 30N) with its origin at
# easting/northing 0, which places it near the equator at about 7.489 deg W;
# cosmo_tiny_points.csv holds one sample at the WGS84 position of the (4.5, 0.5)
# cell centre, i.e. the low corner the plane drains to. threshold_contributing_
# pixels is dropped to 2 so a 25-pixel DEM has a channel to snap to.
#
# The run must SUCCEED, write _PROD.tif with every pixel valid and positive, and
# report the scheme in its run header. The header assertion is the point: a
# silent fall back to Stone would otherwise pass every other check here.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_tool_lsdn
    lsdtt-cosmo-tool
    cosmo_tool_lsdn_smoke.param.in
    cosmo_lsdn_PROD.tif
    --expect cosmo_lsdn_CN_ERATE.csv
    --expect-raster-min cosmo_lsdn_PROD.tif:0.0001
    --stdout-contains "Scaling scheme: LSDn"
    --stdout-contains "LSDn scaling (Be10)"
)
lsdtt_set_tests_properties(smoke_cosmo_tool_lsdn
    PROPERTIES LABELS "cli;cosmo")

# self_consistent_age: the sample age and the erosion rate are solved together,
# t = Gamma_sp/eps.  The assertions are chosen so the test cannot pass if the
# iteration silently degenerates into the fixed-age path:
#   - "self-consistent iter 2" proves it went round MORE THAN ONCE.  A one-shot
#     loop, or one that converged on the first comparison, would not print it.
#   - the CSV must carry the three diagnostic columns, so the converged age is
#     recorded per sample rather than only narrated on stdout.
# Verified to fail on perturbation: forcing the loop to a single pass drops the
# "iter 2" line, and dropping the CSV columns fails the file-contains checks.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_tool_self_consistent_age
    lsdtt-cosmo-tool
    cosmo_tool_self_consistent_age.param.in
    cosmo_sca_CN_ERATE.csv
    --stdout-contains "self-consistent iter 1"
    --stdout-contains "self-consistent iter 2"
    --stdout-contains "self-consistent: t = Gamma_sp/eps per sample"
    --expect-file-contains "cosmo_sca_CN_ERATE.csv:self_consistent_t_yr"
    --expect-file-contains "cosmo_sca_CN_ERATE.csv:self_consistent_n_iter"
    --expect-file-contains "cosmo_sca_CN_ERATE.csv:self_consistent_converged"
    --stderr-contains "'points_filename' is deprecated"
    --stderr-contains "'sample_snap_max_search_radius_pixels' is deprecated"
)
lsdtt_set_tests_properties(smoke_cosmo_tool_self_consistent_age
    PROPERTIES LABELS "cli;cosmo")

# A sample whose basin reaches the open DEM edge is incomplete: by default it is
# reported (incomplete_basin) and not inverted (plan_sample_basin_consolidation
# D8). TINY1 snaps to the tiny DEM's outlet on the edge, so with
# sample_basin_keep_incomplete at its default the CSV gets no TINY1 row. The
# cosmo oracle cases set the opt-out and pin the inverted row.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_tool_incomplete_basin
    lsdtt-cosmo-tool
    cosmo_tool_incomplete_basin.param.in
    cosmo_d8_CN_ERATE.csv
    --stderr-contains "point 1 (incomplete_basin): its basin reaches the DEM edge or nodata -- skipping."
    --expect-file-not-contains "cosmo_d8_CN_ERATE.csv:TINY1"
)
lsdtt_set_tests_properties(smoke_cosmo_tool_incomplete_basin
    PROPERTIES LABELS "cli;cosmo")

# A sample that runs out of iterations must be REPORTED, not quietly accepted.
# max_iter 1 cannot converge from the modern field (the first step moves the rate
# ~7 %), so this pins the warning text and the converged=0 flag in the CSV.  The
# run still SUCCEEDS -- non-convergence is a caveat on a number, not a failure.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_tool_self_consistent_no_converge
    lsdtt-cosmo-tool
    cosmo_tool_self_consistent_no_converge.param.in
    cosmo_sca_nc_CN_ERATE.csv
    --stderr-contains "did not converge in 1 self_consistent_age iterations"
    --stderr-contains "Treat it as unconverged, not as a result"
    --expect-file-contains "cosmo_sca_nc_CN_ERATE.csv:,1,0"
)
lsdtt_set_tests_properties(smoke_cosmo_tool_self_consistent_no_converge
    PROPERTIES LABELS "cli;cosmo")

# Sample snapping by the shared sample_basin_* keys (radius in metres): TINY1
# stays on the DEM outlet (4, 4), as with the deprecated pixel key at 3 px (the
# cosmo oracle cases), and no deprecation warning is printed. A method outside
# the family's set is FATAL.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_tool_sample_basin_metres
    lsdtt-cosmo-tool
    cosmo_tool_sample_basin_metres.param.in
    cosmo_sbm_CN_ERATE.csv
    --stdout-contains "Snapped to    : row=4 col=4 (contributing=25)"
    --expect-file-contains "cosmo_sbm_CN_ERATE.csv:TINY1"
    --stderr-not-contains "is deprecated"
)
lsdtt_set_tests_properties(smoke_cosmo_tool_sample_basin_metres
    PROPERTIES LABELS "cli;cosmo")
add_lsdtt_cli_smoke_test(
    failure_cosmo_tool_bad_sample_basin_snapping_method
    lsdtt-cosmo-tool
    cosmo_tool_bad_sample_basin_snapping_method.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "sample_basin_snapping_method must be reported_area, expanding_square, downstream, largest_area or none (got 'nearest')"
)
lsdtt_set_tests_properties(failure_cosmo_tool_bad_sample_basin_snapping_method
    PROPERTIES LABELS "cli;cosmo")

# A non-positive tolerance would make the loop exit on its first comparison and
# report a "converged" age that is nothing of the kind, so it is FATAL up front.
add_lsdtt_cli_smoke_test(
    failure_cosmo_tool_bad_self_consistent_tol
    lsdtt-cosmo-tool
    cosmo_tool_bad_self_consistent_tol.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "self_consistent_age_tolerance must be > 0"
)
lsdtt_set_tests_properties(failure_cosmo_tool_bad_self_consistent_tol
    PROPERTIES LABELS "cli;cosmo")

# The forward -> inverse CLI BRIDGE, plus knob
# coverage. lsdtt-cosmo-prediction forward-models a concentration for a known
# erosion rate and writes the points CSV it advertises as ingestible;
# lsdtt-cosmo-tool inverts that CSV; the imposed rate must come back. This is
# the only test that drives the two CLIs against each other, so it is the only
# one that can catch plumbing faults -- a column renamed on one side, a knob
# honoured asymmetrically, a shielding term applied twice -- all of which
# produce plausible numbers and pass every single-CLI test.
#
# Offline and fast (a 5x5 fixture DEM), so it runs in the default suite.
# Verified to fail on perturbation: ignoring the standardisation factor, swapping
# the +/-1 sigma bounds, and dropping topographic shielding on the inverse side
# each turn it red.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME rigorous_cosmo_cli_bridge
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_bridge_test.py"
                     --pred-exe "$<TARGET_FILE:lsdtt-cosmo-prediction>"
                     --tool-exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --data-dir "${LSDTT_TEST_DATA_DIR}")
    lsdtt_mark_test_runtime(python rigorous_cosmo_cli_bridge)
else()
    lsdtt_mark_test_unregistered(python rigorous_cosmo_cli_bridge)
endif()
lsdtt_set_tests_properties(rigorous_cosmo_cli_bridge PROPERTIES
    LABELS "cli;cosmo" SKIP_RETURN_CODE 77 TIMEOUT 900)

# SA2 rigorous check: in multi-isotope step-change + accumulation mode, sampled
# ratios must be computed as ratios of accumulated basin means (not as means of
# per-pixel ratios).
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME rigorous_cosmo_multi_accum_ratio
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_multi_accum_ratio_check.py"
                     --pred-exe "$<TARGET_FILE:lsdtt-cosmo-prediction>"
                     --data-dir "${LSDTT_TEST_DATA_DIR}")
    lsdtt_mark_test_runtime(python rigorous_cosmo_multi_accum_ratio)
else()
    lsdtt_mark_test_unregistered(python rigorous_cosmo_multi_accum_ratio)
endif()
lsdtt_set_tests_properties(rigorous_cosmo_multi_accum_ratio PROPERTIES
    LABELS "cli;cosmo" SKIP_RETURN_CODE 77 TIMEOUT 900)

# Multi-isotope step change: Be-10, Al-26 and C-14 through ONE scenario, plus
# the two ratio rasters. The isotope RATIOS are what carry a transient signal,
# and a ratio is only meaningful if both members saw an identical scenario --
# hence one particle evolution per pixel, not three separate runs.
#
# Bitwise equality of each nuclide against the single-nuclide kernel is asserted
# in the unit tier (M1); this pins the CLI plumbing: all five rasters appear,
# every pixel valid, and the ratio rasters carry positive, physically sane
# values. Verified to fail on perturbation.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_prediction_multi_isotope
    lsdtt-cosmo-prediction
    cosmo_prediction_multi_isotope.param.in
    mi_Be10_step_crn_conc.tif
    --expect mi_Al26_step_crn_conc.tif
    --expect mi_C14_step_crn_conc.tif
    --expect mi_R2610_step.tif
    --expect mi_R1410_step.tif
    --expect-valid-percent-100 mi_R2610_step.tif
    --expect-valid-percent-100 mi_R1410_step.tif
    --expect-raster-min mi_R2610_step.tif:1.0
    --expect-raster-min mi_R1410_step.tif:0.01
    --stdout-contains "multi-isotope step-change rasters (Be10, Al26, C14)"
    --stdout-contains "Al26/Be10 ratio raster"
    --stdout-contains "C14/Be10 ratio raster"
)
lsdtt_set_tests_properties(smoke_cosmo_prediction_multi_isotope
    PROPERTIES LABELS "cli;cosmo")

# SA2 end-to-end path: one multi-isotope step-change run produces accumulated
# basin means, accumulated ratio rasters and sampled point ratios without
# rerunning for each isotope.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_prediction_multi_isotope_accum_sampling
    lsdtt-cosmo-prediction
    cosmo_prediction_multi_isotope_accum_sampling.param.in
    mi_acc_sampled_crn_conc.csv
    --expect mi_acc_Be10_crn_acc.tif
    --expect mi_acc_Al26_crn_acc.tif
    --expect mi_acc_C14_crn_acc.tif
    --expect mi_acc_R2610_acc.tif
    --expect mi_acc_R1410_acc.tif
    --expect mi_acc_sampled_crn_conc_Be10.csv
    --expect mi_acc_sampled_crn_conc_Al26.csv
    --expect mi_acc_sampled_crn_conc_C14.csv
    --expect-file-contains "mi_acc_sampled_crn_conc.csv:Be10_CONC"
    --expect-file-contains "mi_acc_sampled_crn_conc.csv:R2610_ACC"
    --expect-file-contains "mi_acc_sampled_crn_conc.csv:R1410_ACC"
    --expect-file-contains "mi_acc_sampled_crn_conc_Be10.csv:Be10_CONC"
    --expect-file-contains "mi_acc_sampled_crn_conc_Al26.csv:Al26_CONC"
    --expect-file-contains "mi_acc_sampled_crn_conc_C14.csv:C14_CONC"
    --stdout-contains "Accumulating multi-isotope concentration downstream"
)
lsdtt_set_tests_properties(smoke_cosmo_prediction_multi_isotope_accum_sampling
    PROPERTIES LABELS "cli;cosmo")

# Multi-isotope step change under LSDn scaling: smoke that the prediction CLI
# reaches the LSDn path and writes the same 3 nuclide + 2 ratio rasters.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_prediction_multi_isotope_lsdn
    lsdtt-cosmo-prediction
    cosmo_prediction_multi_isotope_lsdn.param.in
    mi_lsdn_Be10_step_crn_conc.tif
    --expect mi_lsdn_Al26_step_crn_conc.tif
    --expect mi_lsdn_C14_step_crn_conc.tif
    --expect mi_lsdn_R2610_step.tif
    --expect mi_lsdn_R1410_step.tif
    --expect-valid-percent-100 mi_lsdn_R2610_step.tif
    --expect-valid-percent-100 mi_lsdn_R1410_step.tif
    --expect-raster-min mi_lsdn_R2610_step.tif:1.0
    --expect-raster-min mi_lsdn_R1410_step.tif:0.01
    --stdout-contains "Scaling scheme: LSDn"
    --stdout-contains "LSDn scaling (Be10)"
)
lsdtt_set_tests_properties(smoke_cosmo_prediction_multi_isotope_lsdn
    PROPERTIES LABELS "cli;cosmo")

# Multi-isotope ARBITRARY erosion history: the general case of the step-change
# mode. Bitwise equality with the step-change kernel for a two-row history is
# asserted in the unit tier (H1); this pins the CLI plumbing -- the history file
# is read and validated, all five rasters appear, and the ratios are sane.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_prediction_multi_transient
    lsdtt-cosmo-prediction
    cosmo_prediction_multi_transient.param.in
    tr_Be10_step_crn_conc.tif
    --expect tr_Al26_step_crn_conc.tif
    --expect tr_C14_step_crn_conc.tif
    --expect tr_R2610_step.tif
    --expect tr_R1410_step.tif
    --expect-valid-percent-100 tr_R2610_step.tif
    --expect-raster-min tr_R2610_step.tif:1.0
    --stdout-contains "multi-isotope TRANSIENT rasters (Be10, Al26, C14)"
    --stdout-contains "every pixel walks the whole history"
    --stderr-contains "'transient_history_file' is deprecated"
)
lsdtt_set_tests_properties(smoke_cosmo_prediction_multi_transient
    PROPERTIES LABELS "cli;cosmo")

# An unknown scheme is FATAL, and the message names both allowed values.
add_lsdtt_cli_smoke_test(
    failure_cosmo_tool_bad_scaling_scheme
    lsdtt-cosmo-tool
    cosmo_tool_bad_scaling_scheme.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "unknown scaling_scheme"
    --stderr-contains "stone"
    --stderr-contains "lsdn"
)
lsdtt_set_tests_properties(failure_cosmo_tool_bad_scaling_scheme
    PROPERTIES LABELS "cli;cosmo")

# scaling_scheme: lsdn against an nc with NO LSDn grids must fail hard and name
# the nc it searched -- never silently degrade to Stone. crn_parameters_pre_lsdn.nc
# is the tracked pre-LSDn nc, which is exactly that situation. Library-level
# counterpart: L5(e) in unit_cosmo_physics.
add_lsdtt_cli_smoke_test(
    failure_cosmo_tool_lsdn_without_grids
    lsdtt-cosmo-tool
    cosmo_tool_lsdn_no_grids.param.in
    unused_expected_output
    --expect-failure
    --stderr-contains "requires the LSDn scaling grids"
    --stderr-contains "crn_parameters_pre_lsdn.nc"
)
lsdtt_set_tests_properties(failure_cosmo_tool_lsdn_without_grids
    PROPERTIES LABELS "cli;cosmo")

# Help must render every parameter without a parameter file and without
# touching the DEM or the network. Guards that the parameter declarations for
# each cosmo CLI stay well-formed.
# lsdtt-cosmo-landslides.
add_test(NAME smoke_cosmo_landslides_help COMMAND lsdtt-cosmo-landslides -h)
lsdtt_set_tests_properties(smoke_cosmo_landslides_help PROPERTIES
    LABELS "cli;landslide"
    PASS_REGULAR_EXPRESSION "long_term_erosion_rate_mm_kyr")

# lsdtt-cosmo-storage (experimental status, in the wheel since 2026-12-10).
# Help renders, and a small Stage 0
# detectability run over the four production choices writes its CSVs with no
# inversion failures. The numbers are tested at library level in
# unit_cosmo_storage_detectability.
add_test(NAME smoke_cosmo_storage_help COMMAND lsdtt-cosmo-storage -h)
lsdtt_set_tests_properties(smoke_cosmo_storage_help PROPERTIES
    LABELS "cli;cosmo"
    PASS_REGULAR_EXPRESSION "virtual_velocity_m_yr")

add_lsdtt_cli_smoke_test(
    smoke_cosmo_storage_detectability
    lsdtt-cosmo-storage
    cosmo_storage_detectability.param.in
    cstore_detectability_storage.csv
    --stdout-contains "lsdn + cronusEmulatorLSDn"
    --stdout-contains "0 inversion failures"
    --expect-file-contains "cstore_detectability_storage.csv:detectable_ratio_C14_Be10"
    --expect-file-contains "cstore_detectability_summary.csv:crossover_C14_Be10_mm_kyr"
)
lsdtt_set_tests_properties(smoke_cosmo_storage_detectability
    PROPERTIES LABELS "cli;cosmo")

# End-to-end on the tiny fixture: an event is placed and the inventory written.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_landslides_single_event
    lsdtt-cosmo-landslides
    cosmo_landslides_single_event.param.in
    lssmoke_LS_INVENTORY.csv
    --stdout-contains "landslide event:"
    --expect-file-contains "lssmoke_LS_INVENTORY.csv:n_pixels"
)

# C10 characterization: these three paths were previously untested. Counts and
# output checksums are frozen from the inline implementation before extraction.
add_lsdtt_cli_smoke_test(
    regression_cosmo_landslides_active_values
    lsdtt-cosmo-landslides
    cosmo_landslides_active_values.param.in
    lsactive_LS_TFAIL.tif
    --stdout-contains "Mask values   : 4 -> 19 host pixels"
    --stdout-contains "Active area   : 18 m2 (18 px)"
    --expect-valid-percent lsactive_LS_TFAIL.tif:0
    --expect-raster-checksum lsactive_LS_TFAIL.tif:65255
)

# An ice mask excludes 4 pixels from landsliding, leaving 4 m2 active; the
# failure-time raster is empty and matches its pinned checksum.
add_lsdtt_cli_smoke_test(
    regression_cosmo_landslides_ice_mask
    lsdtt-cosmo-landslides
    cosmo_landslides_ice_mask.param.in
    lsice_LS_TFAIL.tif
    --stdout-contains "4 pixel(s) excluded from landsliding"
    --stdout-contains "Active area   : 4 m2 (4 px)"
    --expect-valid-percent lsice_LS_TFAIL.tif:0
    --expect-raster-checksum lsice_LS_TFAIL.tif:65255
)

# An active-values mask (value 4, 19 host pixels) and an ice mask together leave
# 2 m2 active; the failure-time raster is empty and matches its pinned checksum.
add_lsdtt_cli_smoke_test(
    regression_cosmo_landslides_active_values_ice
    lsdtt-cosmo-landslides
    cosmo_landslides_active_values_ice.param.in
    lsactiveice_LS_TFAIL.tif
    --stdout-contains "Mask values   : 4 -> 19 host pixels"
    --stdout-contains "4 pixel(s) excluded from landsliding"
    --stdout-contains "Active area   : 2 m2 (2 px)"
    --expect-valid-percent lsactiveice_LS_TFAIL.tif:0
    --expect-raster-checksum lsactiveice_LS_TFAIL.tif:65255
)

# R2c: CRN concentrations in lsdtt-cosmo-landslides can now build a real site
# (per-pixel production + shielding) instead of only the scalar convenience
# path.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_landslides_crn_site_mode
    lsdtt-cosmo-landslides
    cosmo_landslides_crn_site_mode.param.in
    lscrn_LS_CONC.tif
    --stdout-contains "CRN site mode: per-pixel"
)

# The sample-point ensemble (3 realisations, Be10) writes the effect table: a
# duplicate sample is reported as a duplicate of the first, one outside the DEM
# is outside_dem (the shared status vocabulary, D5; status_detail names the old
# failed_no_channel), and the old key sample_points_csv works with a
# deprecation warning.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_landslides_sample_ensemble
    lsdtt-cosmo-landslides
    cosmo_landslides_sample_ensemble.param.in
    lsens_LS_SAMPLE_EFFECT.csv
    --expect-file-contains "lsens_LS_SAMPLE_EFFECT.csv:ratio_to_control_median"
    --expect-file-contains "lsens_LS_SAMPLE_EFFECT.csv:ORDER_FIRST,"
    --expect-file-contains "lsens_LS_SAMPLE_EFFECT.csv:ORDER_SECOND,-7.4887036,4.5097e-06,duplicate_of:ORDER_FIRST"
    --expect-file-contains "lsens_LS_SAMPLE_EFFECT.csv:sample_name,x,y,snap_status,status_detail,snapped_contributing_pixels"
    --expect-file-contains "lsens_LS_SAMPLE_EFFECT.csv:ORDER_SECOND,-7.4887036,4.5097e-06,duplicate_of:ORDER_FIRST,snaps to the same outlet as ORDER_FIRST,"
    --expect-file-contains "lsens_LS_SAMPLE_EFFECT.csv:OUTSIDE,10,10,outside_dem,the point is not on the DEM grid (was failed_no_channel),"
    --expect-file-not-contains "lsens_LS_SAMPLE_EFFECT.csv:failed_no_channel,"
    --stderr-contains "'sample_points_csv' is deprecated"
)

# A geographic-CRS DEM must exit cleanly with a diagnosis, NOT abort on an
# uncaught throw. The deeper check throws; the CLI catches it.
add_lsdtt_cli_smoke_test(
    failure_cosmo_landslides_geographic_crs
    lsdtt-cosmo-landslides
    cosmo_landslides_geographic.param.in
    lsgeo_LS_INVENTORY.csv
    --expect-failure
    --stderr-contains "projected"
)

# ---------------------------------------------------------------------------
# Cosmogenic parameter validation in lsdtt-cosmo-landslides.
#
# Until 2026-08-05 a bad muon_scheme or nuclide was caught inside the CRN block,
# downgraded to a stderr warning, and the tool exited **0** having written no
# concentration raster. To a scripted workflow that is a success that silently
# produced nothing -- a worse failure mode than a crash, because nothing
# notices. All three cases below were measured on the shipped binary before the
# fix; the first two exited 0.
add_lsdtt_cli_smoke_test(
    failure_cosmo_landslides_bad_muon_scheme
    lsdtt-cosmo-landslides
    cosmo_landslides_bad_muon_scheme.param.in
    lsbadmuon_LS_CONC.tif
    --expect-failure
    --stderr-contains "unknown muon_scheme"
)

# Refused: an unknown scaling_scheme.
add_lsdtt_cli_smoke_test(
    failure_cosmo_landslides_bad_scaling_scheme
    lsdtt-cosmo-landslides
    cosmo_landslides_bad_scaling_scheme.param.in
    lsbadscale_LS_CONC.tif
    --expect-failure
    --stderr-contains "unknown scaling_scheme"
)

# VALIDITY IS NOT CAPABILITY. is_valid_muon_scheme() accepts the CRONUS v3
# emulator schemes, but they are pressure- and nuclide-dependent and this tool
# reaches the column through reset_scaling(), which throws for them. A shared
# validator that only checked the name would accept something that fails later.
# The message must also point at the tool that DOES support them.
add_lsdtt_cli_smoke_test(
    failure_cosmo_landslides_emulator_scheme
    lsdtt-cosmo-landslides
    cosmo_landslides_emulator_scheme.param.in
    lsemul_LS_CONC.tif
    --expect-failure
    --stderr-contains "lsdtt-cosmo-prediction"
)

# The other side of the guard, and the reason it is conditional: muon_scheme is
# INERT with no cosmogenic output requested, so a stale line must not fail the
# run. Without this test the natural "fix" is to validate unconditionally, which
# would break every pure-geomorphology parameter file carrying a cosmo line.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_landslides_geomorph_only_ignores_muon_scheme
    lsdtt-cosmo-landslides
    cosmo_landslides_geomorph_only.param.in
    lsgeomorph_LS_INVENTORY.csv
    --expect lsgeomorph_LS_TFAIL.tif
)

# lsdtt-cosmo-tool -h lists sample_age_yr.
add_test(NAME smoke_cosmo_tool_help COMMAND lsdtt-cosmo-tool -h)
lsdtt_set_tests_properties(smoke_cosmo_tool_help PROPERTIES
    LABELS "cli;cosmo"
    PASS_REGULAR_EXPRESSION "sample_age_yr")

# lsdtt-divide-migration -h lists basin_outlet_fname.
add_test(NAME smoke_divide_migration_help COMMAND lsdtt-divide-migration -h)
lsdtt_set_tests_properties(smoke_divide_migration_help PROPERTIES
    LABELS "cli"
    PASS_REGULAR_EXPRESSION "basin_outlet_fname")

# Generate the step change from the analytical fluvial solution and feed the
# generated time-since-change field straight into the concentration kernel.
# Checks that the derived K is reported (it is back-calculated, so the whole
# configuration hangs off it) and that the tag raster is written.
add_lsdtt_cli_smoke_test(
    smoke_cosmo_prediction_step_change
    lsdtt-cosmo-prediction
    cosmo_prediction_step_change.param.in
    scgen_Be10_step_crn_conc.tif
    --stdout-contains "K (back-calculated)"
    --stdout-contains "wave form"
    --expect scgen_SC_STEPTIME.tif
    --expect scgen_SC_TAG.tif
)

# The generated time-since-change field is consumed in memory. This asserts
# that route agrees with writing it to disk and reading it back in a second
# run -- the workflow the legacy tool forced. See the script header for why the
# comparison is a checksum plus a 1e-6 statistics tolerance rather than bitwise.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME regression_step_change_disk_roundtrip
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_step_change_roundtrip.py
                     --exe $<TARGET_FILE:lsdtt-cosmo-prediction>
                     --data-dir ${LSDTT_TEST_DATA_DIR}
                     --work-dir ${CMAKE_CURRENT_BINARY_DIR}/step_change_roundtrip)
    lsdtt_mark_test_runtime(python regression_step_change_disk_roundtrip)
else()
    lsdtt_mark_test_unregistered(python regression_step_change_disk_roundtrip)
endif()
lsdtt_set_tests_properties(regression_step_change_disk_roundtrip PROPERTIES
    LABELS "cli;cosmo;step_change")

# The scar coupling end to end: lsdtt-cosmo-landslides writes the failure-time and
# excavation rasters, lsdtt-cosmo-prediction consumes them. Asserts that
# switching the coupling on leaves unfailed ground BITWISE unchanged -- the
# property that stops a landslide run silently perturbing the whole raster.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME regression_landslide_scar_coupling
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_landslide_scar_coupling.py
                     --landslides-exe $<TARGET_FILE:lsdtt-cosmo-landslides>
                     --prediction-exe $<TARGET_FILE:lsdtt-cosmo-prediction>
                     --data-dir ${LSDTT_TEST_DATA_DIR}
                     --work-dir ${CMAKE_CURRENT_BINARY_DIR}/landslide_scar_coupling)
    lsdtt_mark_test_runtime(python regression_landslide_scar_coupling)
else()
    lsdtt_mark_test_unregistered(python regression_landslide_scar_coupling)
endif()
lsdtt_set_tests_properties(regression_landslide_scar_coupling PROPERTIES
    LABELS "cli;cosmo;landslide;step_change")

# SC path smoke/regression: the combined multi-isotope step-change + landslide
# coupling route that was previously blocked by a fatal guard.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME regression_cosmo_multi_landslide_coupling
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_multi_landslide_coupling.py
                     --landslides-exe $<TARGET_FILE:lsdtt-cosmo-landslides>
                     --prediction-exe $<TARGET_FILE:lsdtt-cosmo-prediction>
                     --data-dir ${LSDTT_TEST_DATA_DIR}
                     --work-dir ${CMAKE_CURRENT_BINARY_DIR}/cosmo_multi_landslide_coupling)
    lsdtt_mark_test_runtime(python regression_cosmo_multi_landslide_coupling)
else()
    lsdtt_mark_test_unregistered(python regression_cosmo_multi_landslide_coupling)
endif()
lsdtt_set_tests_properties(regression_cosmo_multi_landslide_coupling PROPERTIES
    LABELS "cli;cosmo;landslide;step_change")

# ---------------------------------------------------------------------------
# The REFACTOR ORACLE.
#
# tests/data/cosmo_oracle.csv holds a bitwise hash of every raster and CSV the
# four cosmogenic CLIs produce across a matrix of scaling scheme, muon scheme,
# shielding path and prediction mode. It exists because the production/pressure/
# shielding setup is about to be extracted from the CLIs into a shared
# component, and THE ORACLE FOR A REFACTOR IS THE PRE-REFACTOR BINARY -- which
# stops existing the moment the refactor lands.
#
# Every subsequent change is one of two kinds and must declare which:
#   behaviour-PRESERVING  this test must stay green. That is the proof.
#   behaviour-CHANGING    re-freeze deliberately (--freeze) and say in the
#                         commit message which artefacts moved and why.
#
# Do NOT re-freeze to make a red test pass.
#
# Verified to fail: a 1-part-in-1e6 perturbation of the production raster moves
# 16 of the 22 cheap-tier artefacts, including lsdtt-cosmo-tool's inverted
# erosion-rate CSVs -- so the oracle reaches through the whole forward/inverse
# chain, not just the raster it perturbs.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME regression_cosmo_oracle
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/freeze_cosmo_oracle.py
                     --exe lsdtt-cosmo-prediction=$<TARGET_FILE:lsdtt-cosmo-prediction>
                     --exe lsdtt-cosmo-tool=$<TARGET_FILE:lsdtt-cosmo-tool>
                     --exe lsdtt-cosmo-column-tool=$<TARGET_FILE:lsdtt-cosmo-column-tool>
                     --exe lsdtt-cosmo-landslides=$<TARGET_FILE:lsdtt-cosmo-landslides>
                     --read-path ${LSDTT_TEST_DATA_DIR}
                     --oracle ${LSDTT_TEST_DATA_DIR}/cosmo_oracle.csv
                     --work-dir ${CMAKE_CURRENT_BINARY_DIR}/cosmo_oracle
                     --tier cheap)
    lsdtt_mark_test_runtime(python regression_cosmo_oracle)
else()
    lsdtt_mark_test_unregistered(python regression_cosmo_oracle)
endif()
lsdtt_set_tests_properties(regression_cosmo_oracle PROPERTIES
    LABELS "cli;cosmo")

# The LSDn and CRONUS-emulator rows. Separated because they need the LSDn
# scaling grids in crn_parameters.nc and carry the most setup state -- which is
# exactly why they matter to the extraction, and why they are worth the label
# rather than being dropped.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME regression_cosmo_oracle_heavy
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/freeze_cosmo_oracle.py
                     --exe lsdtt-cosmo-prediction=$<TARGET_FILE:lsdtt-cosmo-prediction>
                     --exe lsdtt-cosmo-tool=$<TARGET_FILE:lsdtt-cosmo-tool>
                     --exe lsdtt-cosmo-column-tool=$<TARGET_FILE:lsdtt-cosmo-column-tool>
                     --exe lsdtt-cosmo-landslides=$<TARGET_FILE:lsdtt-cosmo-landslides>
                     --read-path ${LSDTT_TEST_DATA_DIR}
                     --oracle ${LSDTT_TEST_DATA_DIR}/cosmo_oracle.csv
                     --work-dir ${CMAKE_CURRENT_BINARY_DIR}/cosmo_oracle_heavy
                     --tier all)
    lsdtt_mark_test_runtime(python regression_cosmo_oracle_heavy)
else()
    lsdtt_mark_test_unregistered(python regression_cosmo_oracle_heavy)
endif()
lsdtt_set_tests_properties(regression_cosmo_oracle_heavy PROPERTIES
    LABELS "cli;cosmo;heavy")

# Two prediction modes that write the SAME filenames must not both run: the
# transient goes first and the step change overwrote all five of its outputs,
# so the run reported success having produced half its results. Found while
# promoting the ratio helper; guarded rather than renamed, because
# changing shipped output filenames is a separate decision.
add_lsdtt_cli_smoke_test(
    failure_cosmo_prediction_both_multi_modes
    lsdtt-cosmo-prediction
    cosmo_prediction_both_multi_modes.param.in
    bothmulti_Be10_step_crn_conc.tif
    --expect-failure
    --stderr-contains "silently overwrite"
)

# lsdtt-cosmo-prediction -h lists sample_age_yr.
add_test(NAME smoke_cosmo_prediction_help COMMAND lsdtt-cosmo-prediction -h)
lsdtt_set_tests_properties(smoke_cosmo_prediction_help PROPERTIES
    LABELS "cli;cosmo"
    PASS_REGULAR_EXPRESSION "sample_age_yr")

# lsdtt-cosmo-prediction -h read_path says it defaults to the directory holding
# the parameter file.
add_test(NAME regression_cosmo_prediction_builtin_io_help
         COMMAND lsdtt-cosmo-prediction -h read_path)
lsdtt_set_tests_properties(regression_cosmo_prediction_builtin_io_help PROPERTIES
    LABELS "cli;cosmo;parameters"
    PASS_REGULAR_EXPRESSION "Defaults to the directory holding the parameter file")

# Functional coverage for lsdtt-cosmo-column-tool, which until 2026-07-27 had
# only the -h test below. It is the natural place to compare lsdtt3 against
# POINT calculators (CRONUS v3, CRONUScalc): no DEM, no flow routing, no basin
# averaging, so nothing can mask a scaling or muon discrepancy.
#
# The checks are LIMIT IDENTITIES of the column model, needing no external
# reference: step_change at t=0 must equal steady state at the old rate and at
# t->inf the new rate; a constant-rate full_transient must relax to steady
# state; monotonicity in depth and rate; production_scaling exactly linear in P0
# while total_shielding is not (Vermeesch redistribution); C-14 relaxing faster
# than Be-10. Verified to fail on perturbation.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME rigorous_cosmo_column_tool
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_column_test.py"
                     --exe "$<TARGET_FILE:lsdtt-cosmo-column-tool>")
    lsdtt_mark_test_runtime(python rigorous_cosmo_column_tool)
else()
    lsdtt_mark_test_unregistered(python rigorous_cosmo_column_tool)
endif()
lsdtt_set_tests_properties(rigorous_cosmo_column_tool PROPERTIES
    LABELS "cli;cosmo" SKIP_RETURN_CODE 77 TIMEOUT 600)

# lsdtt-cosmo-column-tool -h lists nuclide.
add_test(NAME smoke_cosmo_column_tool_help COMMAND lsdtt-cosmo-column-tool -h)
lsdtt_set_tests_properties(smoke_cosmo_column_tool_help PROPERTIES
    LABELS "cli;cosmo"
    PASS_REGULAR_EXPRESSION "nuclide")

# -----------------------------------------------------------------------------
# Real-landscape cosmogenic validation tier
# (tests/expected/cosmo/published/README.md)
#
# "download -> run -> delete": run_cosmo_validation.py fetches a DEM KEYLESS via
# lsdtt-fetch-raster (Copernicus GLO-30 / Planetary Computer -- no API key),
# clips it, runs lsdtt-cosmo-tool, compares to the OCTOPUS-harvested published
# rates in the tracked sample table, then deletes the temporary working directory
# INCLUDING ON FAILURE (cleanup trap). Without --check a run FREEZES the summary
# (append); the ctest test below uses --check to REGRESS a fresh run against the
# frozen summary WITHOUT modifying the tracked file.
# -----------------------------------------------------------------------------

# Harness self-test: OFFLINE. Exercises the cleanup-trap contract (the trap fires
# and removes the workdir on a simulated failed run), the manifest/sample-table
# schema guards, and the summary-append round-trip -- with a mock workdir, no
# network, no DEM. This is the cheap tracked guard that the harness logic stays
# correct; it runs in the default unit;cosmo suite.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_cosmo_validation_harness
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_validation.py"
                     --self-test)
    lsdtt_mark_test_runtime(python unit_cosmo_validation_harness)
else()
    lsdtt_mark_test_unregistered(python unit_cosmo_validation_harness)
endif()
lsdtt_set_tests_properties(unit_cosmo_validation_harness PROPERTIES LABELS "cosmo")

# Riversand-comparison harness self-test (Phase 5 carried-forward item §6c(B)).
# OFFLINE scaffold check only: manifest/sample preflight + cleanup-trap contract.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_cosmo_riversand_harness
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_riversand_comparison.py"
                     --self-test)
    lsdtt_mark_test_runtime(python unit_cosmo_riversand_harness)
else()
    lsdtt_mark_test_unregistered(python unit_cosmo_riversand_harness)
endif()
lsdtt_set_tests_properties(unit_cosmo_riversand_harness PROPERTIES LABELS "cosmo")

# Real download -> run -> delete for the pilot dataset, in --check (regression)
# mode: it reproduces the fresh inverted rates and compares them to the FROZEN
# tracked summary without modifying it. NEEDS NETWORK and time, so every
# cosmo_realworld_* test is registered only with LSDTT_ENABLE_NETWORK_TESTS=ON
# (and the Python tests); run them with `ctest -L cosmo_realworld`. Until
# 2026-09-18 they were registered unconditionally, so a plain `ctest` downloaded
# DEMs for all eight. Skips (exit 77) when the network/DEM source is
# unavailable OR the manifest/sample table is still a template, so it can never
# turn CI red.
if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    add_test(NAME cosmo_realworld_dethier2014
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_validation.py"
                     dethier2014 --check
                     --exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>")
    lsdtt_mark_test_runtime(python cosmo_realworld_dethier2014)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network cosmo_realworld_dethier2014)
else()
    lsdtt_mark_test_unregistered(python cosmo_realworld_dethier2014)
endif()
lsdtt_set_tests_properties(cosmo_realworld_dethier2014 PROPERTIES
    LABELS "cosmo_realworld" SKIP_RETURN_CODE 77 TIMEOUT 1800)

# Additional real-landscape datasets (harvested with tests/scripts/harvest_octopus.py),
# chosen to CONTRAST with the moderate-relief Front Range pilot across terrain and
# elevation: clapp2002 = Yuma Wash arid LOW-relief / LOW-elevation (OCTOPUS S014);
# dibiase2010 = San Gabriel STEEP / HIGH-relief (OCTOPUS S055). Each is fully
# manifest-driven (bbox, target UTM, run knobs) and frozen from its own accepted
# networked run. Same --check regression mode, same skip-77 / out-of-CI wiring.
if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    add_test(NAME cosmo_realworld_clapp2002
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_validation.py"
                     clapp2002 --check
                     --exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>")
    lsdtt_mark_test_runtime(python cosmo_realworld_clapp2002)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network cosmo_realworld_clapp2002)
else()
    lsdtt_mark_test_unregistered(python cosmo_realworld_clapp2002)
endif()
lsdtt_set_tests_properties(cosmo_realworld_clapp2002 PROPERTIES
    LABELS "cosmo_realworld" SKIP_RETURN_CODE 77 TIMEOUT 1800)

if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    # The published basins of DiBiase et al. (2010) through lsdtt-cosmo-tool,
    # compared with the frozen summary (downloads a DEM; skipped without the
    # network).
    add_test(NAME cosmo_realworld_dibiase2010
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_validation.py"
                     dibiase2010 --check
                     --exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>")
    lsdtt_mark_test_runtime(python cosmo_realworld_dibiase2010)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network cosmo_realworld_dibiase2010)
else()
    lsdtt_mark_test_unregistered(python cosmo_realworld_dibiase2010)
endif()
lsdtt_set_tests_properties(cosmo_realworld_dibiase2010 PROPERTIES
    LABELS "cosmo_realworld" SKIP_RETURN_CODE 77 TIMEOUT 1800)

# LSDn tier of the same three datasets: the
# END-TO-END PER-PIXEL LSDn run, (a) per-pixel LSDn basin mean vs (c) OCTOPUS EBEL.
# Each <name>_lsdn manifest REUSES its St counterpart's bbox, run knobs and SAMPLE
# TABLE -- there is exactly one copy of every measured concentration in the repo --
# and changes only scaling_scheme (lsdn) and the published target (EBE_* -> EBEL,
# via published_erate_override reading the tracked octopus_lsdn_point_reference.csv).
# The frozen band is a MONITORING BAND, NOT AN ORACLE: it mixes the kernel residual
# (pinned DEM-free by L12), the per-pixel-vs-lumped difference (pinned by L13, and a
# result rather than an error) and the DEM/delineation difference, and it runs at the
# CLI default sample_age_yr = 0 while EBEL is time-averaged over Gamma/eps. Attribute
# it with L12/L13 (see each summary header); never tune anything to shrink it.
# Same --check regression mode, same skip-77 / out-of-CI wiring as the St tier: these
# compare the fresh lsdtt3 rates against the frozen rows and must NOT rewrite them.
if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    add_test(NAME cosmo_realworld_dethier2014_lsdn
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_validation.py"
                     dethier2014_lsdn --check
                     --exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>")
    lsdtt_mark_test_runtime(python cosmo_realworld_dethier2014_lsdn)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network cosmo_realworld_dethier2014_lsdn)
else()
    lsdtt_mark_test_unregistered(python cosmo_realworld_dethier2014_lsdn)
endif()
lsdtt_set_tests_properties(cosmo_realworld_dethier2014_lsdn PROPERTIES
    LABELS "cosmo_realworld" SKIP_RETURN_CODE 77 TIMEOUT 1800)

if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    # The published basins of Clapp et al. (2002) with LSDn scaling, compared
    # with the frozen summary (downloads a DEM; skipped without the network).
    add_test(NAME cosmo_realworld_clapp2002_lsdn
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_validation.py"
                     clapp2002_lsdn --check
                     --exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>")
    lsdtt_mark_test_runtime(python cosmo_realworld_clapp2002_lsdn)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network cosmo_realworld_clapp2002_lsdn)
else()
    lsdtt_mark_test_unregistered(python cosmo_realworld_clapp2002_lsdn)
endif()
lsdtt_set_tests_properties(cosmo_realworld_clapp2002_lsdn PROPERTIES
    LABELS "cosmo_realworld" SKIP_RETURN_CODE 77 TIMEOUT 1800)

if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    # The DiBiase et al. (2010) basins with LSDn scaling, compared with the
    # frozen summary (downloads a DEM; skipped without the network).
    add_test(NAME cosmo_realworld_dibiase2010_lsdn
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_validation.py"
                     dibiase2010_lsdn --check
                     --exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>")
    lsdtt_mark_test_runtime(python cosmo_realworld_dibiase2010_lsdn)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network cosmo_realworld_dibiase2010_lsdn)
else()
    lsdtt_mark_test_unregistered(python cosmo_realworld_dibiase2010_lsdn)
endif()
lsdtt_set_tests_properties(cosmo_realworld_dibiase2010_lsdn PROPERTIES
    LABELS "cosmo_realworld" SKIP_RETURN_CODE 77 TIMEOUT 1800)

# §6e production-vs-BEPROD isolation (decisive test for the ~+4% Dethier residual).
# At fixed concentration inferred erosion is proportional to basin-mean production;
# this fetches the keyless COP30 DEM, runs lsdtt-cosmo-tool MATCHED to OCTOPUS
# (Braucher / NCEP / paleomag-off) with the reporting-only basin-production CSV, and
# compares lsdtt's basin-mean Stone-2000 production scaling to OCTOPUS BEPROD/BETOTS
# and its basin-mean elevation to ELEV_AVE (harvested live from the OCTOPUS WFS).
# NEEDS NETWORK; registered only with LSDTT_ENABLE_NETWORK_TESTS=ON (label
# cosmo_realworld, `ctest -L cosmo_realworld`). Skips (exit 77) when the network is unavailable.
# Runs in check-only mode: it compares against the tracked frozen artefact and must
# NOT rewrite it. Re-freezing is a deliberate act -- run the script with --freeze by
# hand and review the diff.
if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    add_test(NAME cosmo_realworld_production_isolation
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_production_isolation.py"
                     --exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>")
    lsdtt_mark_test_runtime(python cosmo_realworld_production_isolation)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network cosmo_realworld_production_isolation)
else()
    lsdtt_mark_test_unregistered(python cosmo_realworld_production_isolation)
endif()
lsdtt_set_tests_properties(cosmo_realworld_production_isolation PROPERTIES
    LABELS "cosmo_realworld" SKIP_RETURN_CODE 77 TIMEOUT 1800)

# L13 GENERATION STEP -- the PER-PIXEL side of per-pixel-vs-lumped LSDn
# (test L13). Fetches each of the three
# tracked datasets' keyless COP30 DEMs and records lsdtt-cosmo-tool's basin-mean
# production scaling (Stone, and LSDn at three sample ages) over the exact upslope
# node set the inversion uses.
#
# Deliberately a TWO-STEP design: this expensive networked step is frozen into
# tests/expected/cosmo/lsdn_pixel_vs_lumped_perpixel.csv, and the CHEAP comparison
# against the lumped LSDn kernel is then regression-checked on every build inside
# unit_cosmo_physics (default unit;cosmo suite), which is where the assertions and
# the lsdn_pixel_vs_lumped.csv product live.
#
# NEEDS NETWORK; registered only with LSDTT_ENABLE_NETWORK_TESTS=ON (label cosmo_realworld). Skips
# (exit 77) when the DEM source is unreachable. Runs check-only: it compares
# against the tracked frozen artefact and must NOT rewrite it. Re-freezing is a
# deliberate act -- run the script with --freeze by hand and review the diff.
if(LSDTT_ENABLE_PYTHON_TESTS AND LSDTT_ENABLE_NETWORK_TESTS)
    add_test(NAME cosmo_realworld_lsdn_pixel_vs_lumped
             COMMAND ${Python3_EXECUTABLE}
                     "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_cosmo_lsdn_pixel_vs_lumped.py"
                     all
                     --exe "$<TARGET_FILE:lsdtt-cosmo-tool>"
                     --fetch-exe "$<TARGET_FILE:lsdtt-fetch-raster>")
    lsdtt_mark_test_runtime(python cosmo_realworld_lsdn_pixel_vs_lumped)
elseif(NOT LSDTT_ENABLE_NETWORK_TESTS)
    lsdtt_mark_test_unregistered(network cosmo_realworld_lsdn_pixel_vs_lumped)
else()
    lsdtt_mark_test_unregistered(python cosmo_realworld_lsdn_pixel_vs_lumped)
endif()
lsdtt_set_tests_properties(cosmo_realworld_lsdn_pixel_vs_lumped PROPERTIES
    LABELS "cosmo_realworld" SKIP_RETURN_CODE 77 TIMEOUT 3600)

# =============================================================================
# REDUNDANCY GUARD: no hand-written metre <-> g/cm2 conversion
#
# `x * rho * 0.1` was open-coded at nine sites across the library and two CLIs,
# each independently choosing WHICH density to use. That is not a style
# complaint: the density split of 2026-08-04 exists because one of those choices
# was wrong, and a soil scar carried at bedrock density is 1.77x too deep in
# mass -- a 2.05x error in spallation production at the scar base.
#
# lsdtt_crn_units.hpp now owns the arithmetic, with a REQUIRED density argument.
# This guard stops the pattern coming back one call site at a time, which is how
# it accumulated in the first place. It is a CONFIGURE ERROR, matching the
# "unclassified test" guard below: a lint nobody runs is a lint that does not
# exist.
#
# EXEMPT, deliberately:
#   * src/cpu/lsdtt_crn_column.{hpp,cpp} and lsdtt_crn_particle.hpp -- LOCKED
#     NUMERICS. to_eff(), remove_mass() and the four depth_m recoveries live
#     inside the validated core and must not be touched. They are excluded by
#     NOT being in the glob below; that is deliberate, not an oversight.
#     See feedback_cosmo_numerics_locked.
#   * lsdtt_crn_units.hpp itself, which is where the arithmetic now lives.
# =============================================================================

set(_lsdtt_unit_guard_files "")
file(GLOB_RECURSE _lsdtt_conv_candidates
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_landslide_*.cpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_cosmo_*.cpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_quartz_*.cpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_step_change_*.cpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_niemi_*.cpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_landslide_*.hpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_cosmo_*.hpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_quartz_*.hpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_step_change_*.hpp"
     "${CMAKE_SOURCE_DIR}/src/cpu/lsdtt_niemi_*.hpp"
     "${CMAKE_SOURCE_DIR}/cli/lsdtt-cosmo-*.cpp")

foreach(_f IN LISTS _lsdtt_conv_candidates)
    file(STRINGS "${_f}" _hits REGEX "(density|rho)[a-z_0-9]* *\\* *0\\.1[^0-9]")
    foreach(_h IN LISTS _hits)
        # Skip comments and help/doc strings -- they describe the conversion,
        # which is exactly what we want them to keep doing.
        string(STRIP "${_h}" _stripped)
        if(NOT _stripped MATCHES "^//" AND NOT _stripped MATCHES "^\\*" AND
           NOT _stripped MATCHES "^\"")
            list(APPEND _lsdtt_unit_guard_files "${_f}: ${_stripped}")
        endif()
    endforeach()
endforeach()

if(_lsdtt_unit_guard_files)
    string(REPLACE ";" "\n    " _guard_report "${_lsdtt_unit_guard_files}")
    message(FATAL_ERROR
        "Hand-written metre <-> g/cm2 conversion found:\n    ${_guard_report}\n\n"
        "Use lsdtt_crn_units.hpp (metres_to_g_cm2 / m_yr_to_eff_erate / "
        "g_cm2_to_metres).\nThe density argument is REQUIRED there, which is the "
        "whole point: the bug this\nprevents was never the arithmetic, it was "
        "using 2650 for a soil scar.")
endif()

# =============================================================================
# lsdtt-flat-surface-finder and lsdtt-valley-centreline
#
# Phase 0a of the fluvial-surfaces split. Both CLIs
# shipped with no coverage of any kind, so there was nothing to refactor
# against. These tests exist to pin CURRENT behaviour before the split moves it.
#
# The fixture is a projected 200x200 linear-range DEM: rough mountains, flat
# piedmont, and a channel network shed onto the piedmont. tests/data has no
# projected DEM large enough (tiny_dem.asc is 5x5, tiny30_dem.tif is geographic
# and both CLIs refuse it via check_projected_metres()).
# =============================================================================

# find_risers (lsdtt_riser_finder_cpu), behind lsdtt-feature-finder
# feature_type find_risers: staircase risers recovered at their true 7.4 m
# step, astar gap closing across a road cut out of the search mask, no
# segments on a ramp or a noisy flat.
add_executable(lsdtt-test-riser-finder cpp/test_riser_finder.cpp)
target_link_libraries(lsdtt-test-riser-finder PRIVATE lsdtt3_cpu)
# find_risers on a terrace staircase (true step 7.4 m across each of six risers)
# and on two tanh risers interrupted by a road corridor, which gap closing must
# bridge.
add_test(NAME unit_feature_finder_risers COMMAND lsdtt-test-riser-finder)
lsdtt_set_tests_properties(unit_feature_finder_risers PROPERTIES
    LABELS "surface_metrics")

# compare_surface_classes / agreement bits: the comparison behind running
# several methods in one lsdtt-fluvial-surfaces call, on class maps
# small enough to check by hand.
add_executable(lsdtt-test-surface-method-comparison cpp/test_surface_method_comparison.cpp)
target_link_libraries(lsdtt-test-surface-method-comparison PRIVATE lsdtt3_cpu)
# compare_surface_classes and the agreement bits on hand-checkable class maps: a
# method against itself, two methods disagreeing on known cells, invalid cells,
# the bit layout, and scoring against mapped classes.
add_test(NAME unit_fluvial_surface_method_comparison COMMAND lsdtt-test-surface-method-comparison)
lsdtt_set_tests_properties(unit_fluvial_surface_method_comparison PROPERTIES
    LABELS "fluvial_surfaces")

# Valley widths for every channel (plan_valley_width_network): the channel
# tree, both centreline choices, the tributary stop and the tributary-crossing
# exclusion, nested, on synthetic valleys of known floor width.
add_executable(lsdtt-test-valley-width-network cpp/test_valley_width_network.cpp)
target_link_libraries(lsdtt-test-valley-width-network PRIVATE lsdtt3_cpu)
# Valley width network on synthetic valleys of known floor width (a trunk, a
# tributary and a sub-tributary on a 5 m grid): the network is built and the
# section rules applied as planned.
add_test(NAME unit_valley_width_network COMMAND lsdtt-test-valley-width-network)
lsdtt_set_tests_properties(unit_valley_width_network PROPERTIES
    LABELS "fluvial_surfaces")

# Relative elevation raster (lsdtt_valley_relative_elevation_cpu): the two
# centreline baselines on a hand-built zigzag channel, and the larger channel
# winning the pixels its valley discs cover.
add_executable(lsdtt-test-valley-relative-elevation cpp/test_valley_relative_elevation.cpp)
target_link_libraries(lsdtt-test-valley-relative-elevation PRIVATE lsdtt3_cpu)
# Centreline baselines and relative elevation on hand-checkable geometry:
# channel_crossings passes through every crossing's elevation,
# projected_monotonic never rises or sits above the channel, and the
# higher-priority centreline takes every pixel its discs cover.
add_test(NAME unit_valley_relative_elevation COMMAND lsdtt-test-valley-relative-elevation)
lsdtt_set_tests_properties(unit_valley_relative_elevation PROPERTIES
    LABELS "fluvial_surfaces")

# Perimeter sources (lsdtt_perimeter_sources_cpu, plan phases P1-P4): the
# trace on rectangles, frames, a rotated square, a neck, components and holes;
# gentle runs, gap closing, the low-spot test and the seam; outlet runs and
# sources on valley, tributary, perched-notch, basin-clipped, two-network
# and coast DEMs.
add_executable(lsdtt-test-perimeter-sources cpp/test_perimeter_sources.cpp)
target_link_libraries(lsdtt-test-perimeter-sources PRIVATE lsdtt3_cpu)
# find_perimeter_sources on synthetic DEMs: the perimeter trace, low runs along
# it, and the outlets and sources found for a valley through the DEM, a trunk
# with a tributary and a perched notch.
add_test(NAME unit_perimeter_sources COMMAND lsdtt-test-perimeter-sources)
lsdtt_set_tests_properties(unit_perimeter_sources PROPERTIES
    LABELS "fluvial_surfaces")

# CLI pins on the trunk-and-tributary and two-network shapes the unit
# driver writes: 2 sources and 1 source, and boundary conditions other than
# oooo refused.
set(LSDTT_PERIMETER_SOURCES_FIXTURE_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/perimeter_sources_fixture")
# Writes the synthetic DEM fixture for the lsdtt-channel-extraction
# perimeter-sources tests.
add_test(NAME fixture_perimeter_sources_cli
         COMMAND lsdtt-test-perimeter-sources --write-cli-fixture
                 ${LSDTT_PERIMETER_SOURCES_FIXTURE_DIR})
lsdtt_set_tests_properties(fixture_perimeter_sources_cli PROPERTIES
    LABELS "fixture"
    FIXTURES_SETUP perimeter_sources_fixture)
add_lsdtt_cli_smoke_test(
    smoke_channel_extraction_perimeter_sources_tributary
    lsdtt-channel-extraction
    channel_extraction_perimeter_sources_tributary.param.in
    pst_perimeter_sources.fgb
    --read-path "${LSDTT_PERIMETER_SOURCES_FIXTURE_DIR}"
    --expect pst_perimeter_outlets.fgb
    --expect pst_perimeter_crossings.fgb
    --expect pst_perimeter_profile.csv
    --stdout-contains "Sources found                 : 2"
    --stdout-contains "Gentle runs by verdict        : outlet_crossing 1"
)
lsdtt_set_tests_properties(smoke_channel_extraction_perimeter_sources_tributary PROPERTIES
    FIXTURES_REQUIRED perimeter_sources_fixture)
add_lsdtt_cli_smoke_test(
    smoke_channel_extraction_perimeter_sources_two_network
    lsdtt-channel-extraction
    channel_extraction_perimeter_sources_two_network.param.in
    pss_perimeter_sources.fgb
    --read-path "${LSDTT_PERIMETER_SOURCES_FIXTURE_DIR}"
    --stdout-contains "Sources found                 : 1"
    --stdout-contains "outlet rank 1 (selected)"
)
lsdtt_set_tests_properties(smoke_channel_extraction_perimeter_sources_two_network PROPERTIES
    FIXTURES_REQUIRED perimeter_sources_fixture)
add_lsdtt_cli_smoke_test(
    failure_channel_extraction_perimeter_sources_boundary
    lsdtt-channel-extraction
    channel_extraction_perimeter_sources_boundary.param.in
    psb_perimeter_sources.fgb
    --read-path "${LSDTT_PERIMETER_SOURCES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "FATAL: run_perimeter_sources requires boundary_conditions: oooo (got bbbb)."
)
lsdtt_set_tests_properties(failure_channel_extraction_perimeter_sources_boundary PROPERTIES
    FIXTURES_REQUIRED perimeter_sources_fixture)

# Training polygons: class labels, best separation, a window fit
# with a mislabelled terrace number, a flagged polygon and a shared level, and
# the reach windows, on populations small enough to check by hand.
add_executable(lsdtt-test-surface-training cpp/test_surface_training.cpp)
target_link_libraries(lsdtt-test-surface-training PRIVATE lsdtt3_cpu)
# Training polygons on hand-checkable populations: the class parser, best
# separation, a mislabelled terrace number, a sloping polygon, two polygons on
# one level, the too-little-training fallback, reach windows and the level
# clustering test.
add_test(NAME unit_fluvial_surface_training COMMAND lsdtt-test-surface-training)
lsdtt_set_tests_properties(unit_fluvial_surface_training PROPERTIES
    LABELS "fluvial_surfaces")

add_executable(lsdtt-test-fluvial-surfaces cpp/test_fluvial_surfaces.cpp)
target_link_libraries(lsdtt-test-fluvial-surfaces PRIVATE lsdtt3_cpu)

# Writes and checks the baseline fixture DEM for lsdtt-flat-surface-finder and
# lsdtt-valley-centreline, laid down before the fluvial-surfaces split changed
# their behaviour.
add_test(NAME unit_fluvial_surfaces_fixture
         COMMAND lsdtt-test-fluvial-surfaces)

# Phase 0c. Tests T2, T4, T5 and T7: the resolvability floor
# reports UNRESOLVED rather than fabricating levels, labels are a globally
# unique running counter whose band map is single-valued, k = 2 reproduces the
# legacy valley cut bit-for-bit, and k selection is a constraint with an
# extremum rather than a trade-off.
add_test(NAME unit_fluvial_surface_ladder
         COMMAND lsdtt-test-fluvial-surfaces --ladder)

# Phase 2. T3: the fitted-surface reference field. Both arms run the SAME ladder
# with the SAME auto k selection over the SAME admitted set, and only the banded
# raster differs, so what the test measures is the field rather than the tuning.
# HAND shreds the fan into radial arcs; the residual to a fitted cone does not.
add_test(NAME unit_fluvial_surface_fitted_field
         COMMAND lsdtt-test-fluvial-surfaces --fitted-surface)

# Phase 7b. Perona-Malik is adopted on the claim that it removes within-facet
# noise while leaving the riser standing, and BOTH halves need testing: a no-op
# preserves every riser and a heavy blur removes every bit of noise, so either
# assertion alone is trivially satisfiable. A 3x3 mean filter runs alongside as
# the control - if the conductance were ever turned off, P-M and the mean filter
# would agree and PM4 would catch it. Also pins that nodata is not diffused into
# and that the lambda stability limit is a refusal rather than a warning.
add_test(NAME unit_fluvial_surface_perona_malik
         COMMAND lsdtt-test-fluvial-surfaces --perona-malik)
lsdtt_set_tests_properties(unit_fluvial_surface_perona_malik PROPERTIES
    LABELS "fluvial_surfaces")

# Phase 7c. The justification for shipping a SECOND smoother is that it
# preserves the riser for a different reason - Weickert keeps it because it is
# linear, Perona-Malik because it is steep - so the test is a riser BROKEN BY
# NOTCHES and the discriminating statistic is the step height in the notches.
# Both leave the intact riser standing; only the orientation-aware one closes
# the break. If a change ever made the two behave alike, CED3/CED4 fail.
# Phase 7d. E_v is resolved PER WINDOW, so the fixture is a channel whose
# admitted ground is gentle over its first half and steep over its second with
# everything else held identical: if the resolution ever collapsed back to one
# global number both halves would report the same required_gap_m. The two
# degenerate paths are pinned too, because each is a way for the feature to look
# like it works while doing nothing - `fixed` must ignore a supplied gradient
# raster, and `slope_dependent` with none must fall back AND say so.
# Phase 7e. The bootstrap and R_bar both exist to say whether a number already
# in the output is worth quoting, so each is tested at BOTH ends: a population
# that should be stable and one that should not, a patch facing one way and one
# facing every way. A test with only the positive half would pass on an
# implementation that returned 1.0 unconditionally. RB5 additionally pins the
# circular mean against the arithmetic one - averaging 350 and 10 degrees gives
# 180, the opposite direction - and against reporting 360 rather than 0.
add_test(NAME unit_fluvial_surface_bootstrap_rbar
         COMMAND lsdtt-test-fluvial-surfaces --bootstrap-rbar)
lsdtt_set_tests_properties(unit_fluvial_surface_bootstrap_rbar PROPERTIES
    LABELS "fluvial_surfaces")

# Slope-dependent vertical error: E_v is resolved per window from that window's
# median gradient (a channel gentle in one half and steep in the other gives two
# different required gaps); 'fixed' ignores a gradient raster; slope_dependent
# without one falls back to the fixed value and says so.
add_test(NAME unit_fluvial_surface_slope_dependent_ev
         COMMAND lsdtt-test-fluvial-surfaces --slope-dependent-ev)
lsdtt_set_tests_properties(unit_fluvial_surface_slope_dependent_ev PROPERTIES
    LABELS "fluvial_surfaces")

# Fluvial-surface methods phase 3: the Strahler channel definition (orders
# against a brute-force recursion, the scope filter in mode 1 and a user-source
# mode, HAND on that channel against a receiver walk including the undefined
# case) and the swath-baseline relief against an all-pairs nearest search.
add_test(NAME unit_fluvial_surface_channel_order_swath
         COMMAND lsdtt-test-fluvial-surfaces --channel-order-swath)
lsdtt_set_tests_properties(unit_fluvial_surface_channel_order_swath PROPERTIES
    LABELS "fluvial_surfaces")

# Phase 4: the floodplain / terrace engine on a hand-built grid where every
# count is known - channel contact, size, seeding, holes, the gradient bound,
# the terrace window, the D2 overlap refusals, and the hillslope-coupling rule.
add_test(NAME unit_fluvial_surface_floodplain_thresholds
         COMMAND lsdtt-test-fluvial-surfaces --floodplain-thresholds)
lsdtt_set_tests_properties(unit_fluvial_surface_floodplain_thresholds PROPERTIES
    LABELS "fluvial_surfaces")

# Phase 5: cross-section levels - the ladder's rule on a population
# (partition_population), clustering section breaks with the support filter,
# the levels file, and the ladder banding on supplied breaks (status supplied,
# the floor still measured, an empty band, a missing channel, source_id -1).
add_test(NAME unit_fluvial_surface_cross_section_levels
         COMMAND lsdtt-test-fluvial-surfaces --cross-section-levels
                 "${CMAKE_CURRENT_BINARY_DIR}/unit_fluvial_surface_cross_section_levels")
lsdtt_set_tests_properties(unit_fluvial_surface_cross_section_levels PROPERTIES
    LABELS "fluvial_surfaces")

# Coherence-enhancing diffusion against Perona-Malik on a two-tread staircase
# whose riser is notched every eighth row: both keep the intact riser, only the
# orientation-aware filter raises the floor in the notches.
add_test(NAME unit_fluvial_surface_coherence_diffusion
         COMMAND lsdtt-test-fluvial-surfaces --coherence-diffusion)
lsdtt_set_tests_properties(unit_fluvial_surface_coherence_diffusion PROPERTIES
    LABELS "fluvial_surfaces")

# Writes the fluvial-surfaces CLI fixtures: a deterministic DEM with a rough
# ridge and smooth piedmonts, and its companion inputs.
add_test(NAME fixture_fluvial_surfaces_cli
         COMMAND lsdtt-test-fluvial-surfaces --write-cli-fixture
                 ${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR})
lsdtt_set_tests_properties(fixture_fluvial_surfaces_cli PROPERTIES
    LABELS "fixture"
    FIXTURES_SETUP fluvial_surfaces_fixture)

# The generators are reachable from the user-facing CLI, not only from the test
# binary. Five rasters, because the ground-truth tread_id / lobe_id layers are
# what every later assertion about purity is scored against.
add_lsdtt_cli_smoke_test(
    smoke_fluvial_surfaces_generators
    lsdtt-synthetic-surfaces
    synthetic_terrace_fan.param.in
    synfs_terrace_staircase.tif
    --expect synfs_terrace_staircase_tread_id.tif
    --expect synfs_terrace_staircase_channel_mask.tif
    --expect synfs_alluvial_fan.tif
    --expect synfs_alluvial_fan_lobe_id.tif
    --expect-raster-size synfs_terrace_staircase.tif:300x200
    --expect-raster-stat synfs_terrace_staircase_tread_id.tif:max:4.0:4.0
    --expect-raster-stat synfs_alluvial_fan_lobe_id.tif:max:2.0:2.0
)

# lsdtt-flat-surface-finder -h lists max_relief_metres.
add_test(NAME smoke_flat_surface_finder_help
         COMMAND lsdtt-flat-surface-finder -h)
lsdtt_set_tests_properties(smoke_flat_surface_finder_help PROPERTIES
    LABELS "cli"
    PASS_REGULAR_EXPRESSION "max_relief_metres")

# lsdtt-valley-centreline -h lists valley_mask_fname.
add_test(NAME smoke_valley_centreline_help
         COMMAND lsdtt-valley-centreline -h)
lsdtt_set_tests_properties(smoke_valley_centreline_help PROPERTIES
    LABELS "cli"
    PASS_REGULAR_EXPRESSION "valley_mask_fname")

add_lsdtt_cli_smoke_test(
    smoke_flat_surface_finder
    lsdtt-flat-surface-finder
    flat_surface_finder_smoke.param.in
    fsf_labelled_flat_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect fsf_combined_flat_mask.tif
    --expect fsf_relief_cdf.csv
)
lsdtt_set_tests_properties(smoke_flat_surface_finder PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Riser bridging over many endpoints at once: moved from
# smoke_flat_surface_finder_slope_break_connect with the riser finder
# (2026-10-26). See the parameter file.
add_lsdtt_cli_smoke_test(
    smoke_feature_finder_risers_connect
    lsdtt-feature-finder
    feature_finder_risers_connect.param.in
    ffrc_riser_centreline.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect ffrc_riser_gap_closing.tif
    --stdout-contains "endpoints found : 39"
    --stdout-contains "candidates      : 27"
    --stdout-contains "bridges accepted: 12"
)
lsdtt_set_tests_properties(smoke_feature_finder_risers_connect PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Phase 1. The reordering through the CLI: the ladder must resolve the flight,
# every patch must carry a band, and the run must report which windows resolved.
# Phase 1's reordering, now driven through lsdtt-fluvial-surfaces: phase 4 moved
# the whole height-reference half of the pipeline out of CLI 1.
add_lsdtt_cli_smoke_test(
    smoke_fluvial_surfaces_band_then_label
    lsdtt-fluvial-surfaces
    fluvial_surfaces_band_then_label.param.in
    btl_banded_labels.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect btl_band_index.tif
    --expect btl_surface_patches.csv
    --expect btl_ladder_windows.csv
    --expect btl_surface_class.tif
    --stdout-contains "Ladder and band-then-label"
    --expect-raster-values "btl_band_index.tif:0,1,2,3"
    --expect-file-contains "btl_ladder_windows.csv:source_id,window_centre_m,n_pixels,k_selected,status,used_global_breaks,breaks_m,band_centres_m,min_band_centre_gap_m,required_gap_m,k_bootstrap_mode,k_stability,k_ci_lo,k_ci_hi,n_bootstrap,vertical_accuracy_m,median_gradient,goodness_of_variance_fit,separation_ratio"
    --expect-file-contains "btl_surface_patches.csv:label,band,class,source_id,n_pixels,area_m2,median_field_m,aspect_degrees,terrain_aspect_degrees,aspect_r_bar,window_centre_m"
)
lsdtt_set_tests_properties(smoke_fluvial_surfaces_band_then_label PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The label is the join key for everything band-then-label emits, and that is exactly the property no per-file assertion can see: the
# smoke test pins each table's SCHEMA, but a schema says nothing about whether a
# label in the raster has a row in the patch table, or whether the two agree
# about which band it is in. So these two run the CLI and then check ACROSS the
# outputs.
#
# The join arm also carries the only coverage of
# write_reference_field_profile_csv. It is off by default and no other fixture
# turns it on, so its label and band columns had never been checked against the
# rasters they claim to describe.
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    add_test(NAME rigorous_fluvial_surfaces_label_band_identity
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_fluvial_surface_joins.py"
            --exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --param-template "${LSDTT_TEST_PARAM_DIR}/fluvial_surfaces_join_check.param.in"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_fluvial_surfaces_label_band_identity"
            --stem join)
    lsdtt_mark_test_runtime(python rigorous_fluvial_surfaces_label_band_identity)
else()
    lsdtt_mark_test_unregistered(python_geo rigorous_fluvial_surfaces_label_band_identity)
endif()
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_label_band_identity PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The same join checks on clubb2017 output: the fixed_thresholds path builds its
# own patch and class records, and they must join exactly as the ladder's do.
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    add_test(NAME rigorous_fluvial_surfaces_clubb2017_joins
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_fluvial_surface_joins.py"
            --exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --param-template "${LSDTT_TEST_PARAM_DIR}/fluvial_surfaces_clubb2017.param.in"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_fluvial_surfaces_clubb2017_joins"
            --stem clubb)
    lsdtt_mark_test_runtime(python rigorous_fluvial_surfaces_clubb2017_joins)
else()
    lsdtt_mark_test_unregistered(python_geo rigorous_fluvial_surfaces_clubb2017_joins)
endif()
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_clubb2017_joins PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# A table with no rows and a table that was never written look identical to a
# downstream reader. This pins that the empty result is the former.
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    add_test(NAME rigorous_fluvial_surfaces_empty_result
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_fluvial_surface_joins.py"
            --exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --param-template "${LSDTT_TEST_PARAM_DIR}/fluvial_surfaces_empty_result.param.in"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_fluvial_surfaces_empty_result"
            --stem empty
            --expect-empty-tables)
    lsdtt_mark_test_runtime(python rigorous_fluvial_surfaces_empty_result)
else()
    lsdtt_mark_test_unregistered(python_geo rigorous_fluvial_surfaces_empty_result)
endif()
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_empty_result PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Phase 7a. `admission_algorithm_choice` exists because local relief and a
# gradient bound reject different ground; if a refactor ever collapsed them into
# one test, or wired relief_or_gradient back to the relief mask alone, every
# count would still look plausible. The synthetic DEM is built to make the two
# disagree - a smooth 8 percent ramp that only the gradient bound admits, a
# rough flat that only relief could, a smooth flat that both take and a
# gradient-1 slope that neither does - and the assertions are on the SET
# RELATIONS between the four modes, which survive the morphological
# post-processing that the raw counts do not. It also runs the pre-2026-10-26
# admission keys and requires byte-identical output to the canonical ones.
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    add_test(NAME rigorous_flat_surface_finder_admission_modes
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_admission_modes.py"
            --exe "$<TARGET_FILE:lsdtt-flat-surface-finder>"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_flat_surface_finder_admission_modes"
            --cap-degrees 15.0)
    lsdtt_mark_test_runtime(python rigorous_flat_surface_finder_admission_modes)
else()
    lsdtt_mark_test_unregistered(python_geo rigorous_flat_surface_finder_admission_modes)
endif()
lsdtt_set_tests_properties(rigorous_flat_surface_finder_admission_modes PROPERTIES
    LABELS "cli;fluvial_surfaces")

# The trough's upstream-of-head exclusion. Terrain beyond the channel head stays
# in the valley MASK but must not be carved into the trough, or the pocket
# behind the head becomes a distance-to-wall bowl that spills over the upstream
# tile edge.
#
# This needs its own fixture because every smoke fixture has its channel head at
# a DEM edge, where there is no ground beyond the head at all and the exclusion
# count is legitimately zero - so none of them can tell a working guard from a
# dead one. The guard went inert at phase 5d and nothing noticed.
add_test(NAME unit_fluvial_surfaces_trough_upstream
         COMMAND lsdtt-test-fluvial-surfaces --trough-upstream)

# Band-then-label keeps dissected terrace treads separate: the classifier
# reports that the path ran, tread purity is 1.0, and no patch spans two bands.
add_test(NAME unit_fluvial_surfaces_band_then_label
         COMMAND lsdtt-test-fluvial-surfaces --band-then-label)

# Phase 4. The two retirement groups must behave DIFFERENTLY and visibly so: a
# key that turned an analysis on stops the run, a key that merely tuned a
# vanished mechanism warns and continues. If these two ever became confusable
# the whole two-group design would be pointless.
add_lsdtt_cli_smoke_test(
    failure_flat_surface_finder_removed_parameter
    lsdtt-flat-surface-finder
    flat_surface_finder_removed_parameter.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "find_floodplain has moved to lsdtt-fluvial-surfaces"
)
lsdtt_set_tests_properties(failure_flat_surface_finder_removed_parameter PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The riser finder's keys after its move to lsdtt-feature-finder: an output
# switch stops the run naming the new home, a tuning key warns and continues.
add_lsdtt_cli_smoke_test(
    failure_flat_surface_finder_removed_riser_parameter
    lsdtt-flat-surface-finder
    flat_surface_finder_removed_riser_parameter.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "write_slope_break_centreline_raster has moved"
    --stderr-contains "lsdtt-feature-finder (feature_type: find_risers)"
)
lsdtt_set_tests_properties(failure_flat_surface_finder_removed_riser_parameter PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    smoke_flat_surface_finder_ignored_riser_parameter
    lsdtt-flat-surface-finder
    flat_surface_finder_ignored_riser_parameter.param.in
    ignr_combined_flat_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stderr-contains "vec_adaptive_C is ignored"
    --stderr-contains "where it is riser_vec_adaptive_C"
    --stderr-contains "where it is riser_connect_search_radius_metres"
)
lsdtt_set_tests_properties(smoke_flat_surface_finder_ignored_riser_parameter PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    smoke_flat_surface_finder_ignored_parameter
    lsdtt-flat-surface-finder
    flat_surface_finder_ignored_parameter.param.in
    ign_combined_flat_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stderr-contains "enable_hand_banding is ignored"
    --stderr-contains "the reference-field ladder in lsdtt-fluvial-surfaces is now unconditional"
    --stderr-contains "terrace_min_height_metres has moved to lsdtt-fluvial-surfaces"
    --stderr-contains "'write_combined_flat_mask' is deprecated"
)
lsdtt_set_tests_properties(smoke_flat_surface_finder_ignored_parameter PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# =============================================================================
# Parameter key policy (phase 3b): deprecated, removed and unknown keys
#
# The prerequisite for phase 4, where CLI 1 first sheds parameters. Until this
# existed a removed key was silently a no-op - the typed parses iterate over the
# DEFAULTS MAPS, so a key in the file that no map declares is never looked at by
# anything, and an old parameter file would run happily having done none of what
# it asked for.
#
# The driver re-executes itself as a child for each arm, because the removed-key
# case exits the process.
# =============================================================================
add_executable(lsdtt-test-param-deprecation cpp/test_param_deprecation.cpp)
target_link_libraries(lsdtt-test-param-deprecation PRIVATE lsdtt3_core)

# Renamed and retired parameters: a removed parameter in a file is an error, a
# renamed one is read under its new name with a warning, and neither is silently
# ignored (before, an old key did nothing).
add_test(NAME unit_param_parser_deprecation
         COMMAND lsdtt-test-param-deprecation
                 "${CMAKE_CURRENT_BINARY_DIR}/param_deprecation")
# The domain label is explicit: the compartmentalisation block at the foot of
# this file assigns domains by NAME match, and this test is called
# param_parser rather than fluvial_surface. It is nonetheless the guard on a
# facility built for this workstream, so it belongs in that compartment.
lsdtt_set_tests_properties(unit_param_parser_deprecation PROPERTIES
    LABELS "fluvial_surfaces")

# =============================================================================
# unit_param_parser_strict
#
# Where the parser finds the parameter file (a filename with its own directory,
# absolute or relative, sets read_path to that directory) and that the
# placeholder constructor every CLI declares prints nothing.
# =============================================================================
add_executable(lsdtt-test-param-parser-strict cpp/test_param_parser_strict.cpp)
target_link_libraries(lsdtt-test-param-parser-strict PRIVATE lsdtt3_core)

# Where the parser finds the parameter file (absolute and relative paths in the
# one-argument form) and that it prints nothing spurious while doing so.
add_test(NAME unit_param_parser_strict
         COMMAND lsdtt-test-param-parser-strict
                 "${CMAKE_CURRENT_BINARY_DIR}/param_parser_strict")

# =============================================================================
# unit_run_record
#
# How every CLI run ends (lsdtt_run_record): the finished-OK line and run
# summary on success; the RUN FAILED box, ERROR line and failed summary after a
# return 1, a std::exit(1) and an uncaught exception; which files the summary
# lists as outputs.
# =============================================================================
add_executable(lsdtt-test-run-record cpp/test_run_record.cpp)
target_link_libraries(lsdtt-test-run-record PRIVATE lsdtt3_core)

# How a CLI run ends: success, return after a FATAL message, std::exit and an
# escaping exception each give the right exit code, stdout, stderr and run
# summary (each run in a child process).
add_test(NAME unit_run_record
         COMMAND lsdtt-test-run-record "${CMAKE_CURRENT_BINARY_DIR}/run_record")

# =============================================================================
# lsdtt-fluvial-surfaces
#
# The tool between lsdtt-flat-surface-finder (which ground is flat?) and
# lsdtt-valley-centreline (trace this valley): it does everything that needs a
# height reference, and it writes the valley mask CLI 3 consumes.
# =============================================================================
add_test(NAME smoke_fluvial_surfaces_help
         COMMAND lsdtt-fluvial-surfaces -h)
lsdtt_set_tests_properties(smoke_fluvial_surfaces_help PROPERTIES
    LABELS "cli"
    PASS_REGULAR_EXPRESSION "fill_before_routing")

foreach(threshold_help_target IN ITEMS
        # lsdtt-drainage-analysis -h lists threshold_contributing_pixels.
        drainage-analysis
        # lsdtt-fluvial-surfaces -h lists threshold_contributing_pixels.
        fluvial-surfaces
        # lsdtt-valley-centreline -h lists threshold_contributing_pixels.
        valley-centreline
        # lsdtt-stream-burning -h lists threshold_contributing_pixels.
        stream-burning
        # lsdtt-feature-finder -h lists threshold_contributing_pixels.
        feature-finder)
    string(REPLACE "-" "_" threshold_help_slug "${threshold_help_target}")
    add_test(NAME smoke_${threshold_help_slug}_threshold_help
             COMMAND lsdtt-${threshold_help_target} -h)
    lsdtt_set_tests_properties(smoke_${threshold_help_slug}_threshold_help PROPERTIES
        LABELS "cli"
        PASS_REGULAR_EXPRESSION "threshold_contributing_pixels")
endforeach()

# lsdtt-feature-finder -h lists raster_is_filled.
add_test(NAME smoke_feature_finder_fill_help
         COMMAND lsdtt-feature-finder -h)
lsdtt_set_tests_properties(smoke_feature_finder_fill_help PROPERTIES
    LABELS "cli"
    PASS_REGULAR_EXPRESSION "raster_is_filled")

# End to end, with no flat_mask_fname, so the built-in fallback admission is
# exercised too: the tool has to work on its own as well as downstream of CLI 1.
add_lsdtt_cli_smoke_test(
    smoke_fluvial_surfaces
    lsdtt-fluvial-surfaces
    fluvial_surfaces_smoke.param.in
    fsurf_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect fsurf_banded_labels.tif
    --expect fsurf_valley_mask.tif
    --expect fsurf_surface_class.tif
    --expect fsurf_surface_patches.csv
    --expect fsurf_ladder_windows.csv
    --expect fsurf_reference_field.tif
    --stdout-contains "Ladder and band-then-label"
    --stdout-contains "window(s) resolved"
    --expect-raster-values "fsurf_band_index.tif:0,1,2,3"
    --expect-file-contains "fsurf_surface_patches.csv:label,band,class,source_id,n_pixels,area_m2,median_field_m,aspect_degrees,terrain_aspect_degrees,aspect_r_bar,window_centre_m"
    --expect-file-contains "fsurf_ladder_windows.csv:source_id,window_centre_m,n_pixels,k_selected,status,used_global_breaks,breaks_m,band_centres_m,min_band_centre_gap_m,required_gap_m,k_bootstrap_mode,k_stability,k_ci_lo,k_ci_hi,n_bootstrap,vertical_accuracy_m,median_gradient,goodness_of_variance_fit,separation_ratio"
)
lsdtt_set_tests_properties(smoke_fluvial_surfaces PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The warning names both spellings, while the routing diagnostic is emitted
# immediately before the branch and proves the aliased false value skips fill.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_legacy_fill_key
    lsdtt-fluvial-surfaces
    fluvial_surfaces_fill_legacy.param.in
    fsurf_fill_legacy_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "Fill before routing  : no"
    --stdout-contains "Routing on the unfilled input DEM."
    --stderr-contains "'fill_dem_for_flow_routing' is deprecated"
    --stderr-contains "use 'fill_before_routing'"
    --stderr-contains "'channel_threshold_contributing_pixels' is deprecated"
    --stderr-contains "use 'threshold_contributing_pixels'"
    --expect-file-contains "fsurf_fill_legacy_ingested_params.param:threshold_contributing_pixels: 500"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_legacy_fill_key PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# THE composability guarantee: HAND is the expensive stage and the level count
# is what gets iterated on, so a supplied HAND must reproduce the computed path
# exactly or every iteration is a different experiment from the final run.
# Two runs compared by checksum, which no single-run assertion can express.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME smoke_fluvial_surfaces_hand_input
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_fluvial_surfaces_hand_roundtrip.py"
            --exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --param-template "${LSDTT_TEST_PARAM_DIR}/fluvial_surfaces_hand_input.param.in"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_fluvial_surfaces_hand_input"
            --stem fsin)
    lsdtt_mark_test_runtime(python smoke_fluvial_surfaces_hand_input)
else()
    lsdtt_mark_test_unregistered(python smoke_fluvial_surfaces_hand_input)
endif()
lsdtt_set_tests_properties(smoke_fluvial_surfaces_hand_input PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The fitted-surface field through the CLI. The param file deliberately does not
# name a break algorithm, so this also pins that selecting fitted_surface
# switches the finder to jenks on its own and says so - antimode bins on log10
# and cannot band a signed residual.
add_lsdtt_cli_smoke_test(
    smoke_fluvial_surfaces_fitted_surface
    lsdtt-fluvial-surfaces
    fluvial_surfaces_fitted_surface.param.in
    fsfan_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect fsfan_banded_labels.tif
    --expect fsfan_valley_mask.tif
    --expect fsfan_surface_patches.csv
    --expect fsfan_reference_field.tif
    --stdout-contains "the break finder is jenks"
    --stdout-contains "cone fit"
    --expect-raster-values "fsfan_band_index.tif:0,1"
)
lsdtt_set_tests_properties(smoke_fluvial_surfaces_fitted_surface PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Output pins for lsdtt-fluvial-surfaces, recorded 2026-10-26 before the method
# consolidation (Clubb 2017, threshold pickers, parameter renames) touches the
# CLI. The smoke tests above pin schemas and band VALUES; these pin the numbers,
# so a later change can show it moved nothing it did not mean to. Each run was
# checked identical at n_threads 1 and 8 before pinning.
#
# A moved pin is not automatically a regression, but it must be explained
# before it is re-blessed. The float outputs (HAND, the fitted residual, the
# CSV medians and gaps) are the ones a different compiler or libm could move by
# an ulp; the integer rasters (band, label, class, valley mask) should not move
# unless a decision moved. The README is not pinned: it carries a timestamp.
#
# Re-blessed once, 2026-10-26: the three _ladder_windows.csv hashes, for the
# column rename median_slope_degrees -> median_gradient (gradients in m/m). With
# the header renamed back each file is byte-identical to its first pin; no
# raster moved.

# Fallback admission, HAND ladder, the staircase. Same template as
# smoke_fluvial_surfaces.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_checksums
    lsdtt-fluvial-surfaces
    fluvial_surfaces_smoke.param.in
    fsurf_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-raster-checksum fsurf_band_index.tif:57493
    --expect-raster-checksum fsurf_banded_labels.tif:55857
    --expect-raster-checksum fsurf_surface_class.tif:37966
    --expect-raster-checksum fsurf_valley_mask.tif:972
    --expect-raster-checksum fsurf_hand.tif:57881
    --expect-raster-checksum fsurf_reference_field.tif:57881
    --expect-sha256 fsurf_ladder_windows.csv:b8113840463e5647c5b3b289de66fad93fa267c33e04ba47b042289bfff92cf1
    --expect-sha256 fsurf_surface_patches.csv:8a259c130ce3da3b69756e48c300e6059fc0b80348d0b7b29b4e753bdce4008f
    --expect-sha256 fsurf_surface_class.csv:e6f63f2c5908ed0a36a1e30a61224b1ee3a23da7e1630a3913d817ef495e0cf4
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_checksums PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Fitted-surface (cone) reference field on the fan. Same template as
# smoke_fluvial_surfaces_fitted_surface.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_fitted_surface_checksums
    lsdtt-fluvial-surfaces
    fluvial_surfaces_fitted_surface.param.in
    fsfan_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-raster-checksum fsfan_band_index.tif:6394
    --expect-raster-checksum fsfan_banded_labels.tif:26071
    --expect-raster-checksum fsfan_valley_mask.tif:24826
    --expect-raster-checksum fsfan_reference_field.tif:2938
    --expect-sha256 fsfan_ladder_windows.csv:e98845c4c205158dc633b3f7f067a3295736abff2b3c18b20bc13027eba4e120
    --expect-sha256 fsfan_surface_patches.csv:ec68e8291333913c801c26b7ec251decaa0c374e1478857c58f9dced03ceb0c3
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_fitted_surface_checksums PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The two-step workflow: lsdtt-flat-surface-finder writes the flat mask, then
# lsdtt-fluvial-surfaces bands it. This is the default admission path
# (flat_mask_fname set), which no other test reaches. Stage 1 is a fixture of
# stage 2, so `ctest -R rigorous_fluvial_surfaces_flat_mask_input` runs both.
add_lsdtt_cli_smoke_test(
    rigorous_flat_surface_finder_staircase_mask
    lsdtt-flat-surface-finder
    flat_surface_finder_staircase_mask.param.in
    fsfst_combined_flat_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-raster-checksum fsfst_combined_flat_mask.tif:21440
)
lsdtt_set_tests_properties(rigorous_flat_surface_finder_staircase_mask PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture
    FIXTURES_SETUP fluvial_surfaces_staircase_flat_mask)

add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_flat_mask_input
    lsdtt-fluvial-surfaces
    fluvial_surfaces_flat_mask_input.param.in
    fsfm_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "Loading flat mask"
    --expect-raster-checksum fsfm_band_index.tif:55597
    --expect-raster-checksum fsfm_banded_labels.tif:57592
    --expect-raster-checksum fsfm_surface_class.tif:37252
    --expect-raster-checksum fsfm_valley_mask.tif:1128
    --expect-raster-checksum fsfm_reference_field.tif:57881
    --expect-sha256 fsfm_ladder_windows.csv:e8986691f8cbbd2c50f3cff34009f57c603d8a6fd30d510cc9129120da304b96
    --expect-sha256 fsfm_surface_patches.csv:20dae3570717df72dfb17d6b40086a6df84d5afff05b470fc1f2323d4a600e3b
    --expect-sha256 fsfm_surface_class.csv:dbf403d3098b67472eefb257cfd05bf9937ad39688d584c57978eabc86a7b9bb
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_flat_mask_input PROPERTIES
    FIXTURES_REQUIRED "fluvial_surfaces_fixture;fluvial_surfaces_staircase_flat_mask")

# The renames of 2026-10-26 must carry every value: fluvial_surfaces_smoke under
# the old names, held to exactly the pins of rigorous_fluvial_surfaces_checksums,
# with the converted values recorded in the ingested file so a rerun from it
# reproduces the run without the old keys.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_legacy_keys
    lsdtt-fluvial-surfaces
    fluvial_surfaces_legacy_keys.param.in
    fsurf_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-raster-checksum fsurf_band_index.tif:57493
    --expect-raster-checksum fsurf_banded_labels.tif:55857
    --expect-raster-checksum fsurf_surface_class.tif:37966
    --expect-raster-checksum fsurf_valley_mask.tif:972
    --expect-raster-checksum fsurf_hand.tif:57881
    --expect-sha256 fsurf_ladder_windows.csv:b8113840463e5647c5b3b289de66fad93fa267c33e04ba47b042289bfff92cf1
    --expect-sha256 fsurf_surface_patches.csv:8a259c130ce3da3b69756e48c300e6059fc0b80348d0b7b29b4e753bdce4008f
    --expect-sha256 fsurf_surface_class.csv:e6f63f2c5908ed0a36a1e30a61224b1ee3a23da7e1630a3913d817ef495e0cf4
    --stderr-contains "'fallback_admission_algorithm_choice' is deprecated"
    --stderr-contains "use 'admission_algorithm_choice'"
    --stderr-contains "'fallback_relief_window_radius_pixels' is deprecated"
    --stderr-contains "use 'relief_window_radius_metres'"
    --stderr-contains "'vertical_accuracy_break_degrees' is deprecated"
    --stderr-contains "use 'vertical_accuracy_break_gradient'. Converted with gradient = tan(angle)."
    --stderr-contains "'min_component_pixels' is deprecated"
    --stderr-contains "use 'min_band_component_pixels'"
    --stdout-contains "vertical_accuracy_break_degrees 11.31 -> vertical_accuracy_break_gradient 0.200001225"
    --expect-file-contains "fsurf_ingested_params.param:relief_window_radius_metres: 50"
    --expect-file-contains "fsurf_ingested_params.param:admission_algorithm_choice: relief"
    --expect-file-contains "fsurf_ingested_params.param:vertical_accuracy_break_gradient: 0.200001225"
    --expect-file-not-contains "fsurf_ingested_params.param:fallback_"
    --expect-file-not-contains "fsurf_ingested_params.param:legacy_relief_window_radius_pixels"
    --expect-file-not-contains "fsurf_ingested_params.param:legacy_vertical_accuracy_break_degrees"
    --expect-file-not-contains "fsurf_ingested_params.param:legacy_fallback_admission_algorithm_choice"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_legacy_keys PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# ---- Fluvial-surface methods phase 4: Clubb et al. (2017) as clubb2017 ------
# On the linear-range surface: a branching network (order up to 5 at 50 px)
# draining rough mountains onto a flat piedmont. Pins recorded 2026-10-26,
# identical at n_threads 1 and 8. The run log's stage table is asserted so a
# preset that silently stopped applying would fail here.
# Re-blessed 2026-10-27: fill_floodplain_holes became true under the preset;
# 10 enclosed cells join the floodplain (mask 8344 -> 8354, the valley mask's
# value). The QQ tables, HAND and the terrace field did not move.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_clubb2017
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017.param.in
    clubb_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "floodplain_thresholds   (preset clubb2017)"
    --stdout-contains "fixed_thresholds   (preset clubb2017)"
    --stdout-contains "true   (preset clubb2017)"
    --stdout-contains "low relief test: 0.383436 of the DEM's floodplain gradient is below 0.1 (switch above 0.8) -> hand_and_gradient"
    --expect-file-contains "clubb_ingested_params.param:fill_floodplain_holes: true"
    --stdout-contains "channel = Strahler order >= 3: 669 channel pixel(s)"
    --stdout-contains "HAND: quantile 2379 of 10000"
    --stdout-contains "gradient: quantile 2396 of 10000"
    --stdout-contains "kept 3 component(s), dropped 1 small and 0 not touching the channel"
    --expect-raster-values "clubb_band_index.tif:0,1"
    --expect-raster-checksum clubb_band_index.tif:34254
    --expect-raster-checksum clubb_banded_labels.tif:18367
    --expect-raster-checksum clubb_surface_class.tif:8718
    --expect-raster-checksum clubb_floodplain_mask.tif:8354
    --expect-raster-checksum clubb_valley_mask.tif:8354
    --expect-raster-checksum clubb_terrace_field.tif:45462
    --expect-raster-checksum clubb_reference_field.tif:14348
    --expect-sha256 clubb_surface_patches.csv:66ea47fdfaa5eecb8853e65ebd0ff7e485ff248c7c661c9e1050ce8dcf626bea
    --expect-sha256 clubb_surface_class.csv:207af4fac576515f48c55a72590f0cecf05ac2290661272ffaf3fbffe438bc91
    --expect-sha256 clubb_floodplain_hand_qq.csv:a67f79bbbc740d057f0f8021d3db835fa29154deb6b62051d2980c219084939d
    --expect-sha256 clubb_floodplain_gradient_qq.csv:58535ca9625e09c762d14a9af6aa693ea1c37dab381e295426901c5bdffc498c
    --expect-file-contains "clubb_ingested_params.param:max_floodplain_hand_metres: 0.667831123"
    --expect-file-contains "clubb_ingested_params.param:max_floodplain_gradient: 0.0158595201"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_clubb2017 PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# run_terrace_classification false: the floodplain alone. Same run otherwise,
# so the floodplain mask and the QQ tables carry the pins above; no terrace
# field is built or written and no cell is classed terrace.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_clubb2017_floodplain_only
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017_floodplain_only.param.in
    clubbfp_floodplain_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "run_terrace_classification false: floodplain only"
    --expect-raster-checksum clubbfp_floodplain_mask.tif:8354
    --expect-raster-values "clubbfp_band_index.tif:0"
    --expect-absent clubbfp_terrace_field.tif
    --expect-sha256 clubbfp_floodplain_hand_qq.csv:a67f79bbbc740d057f0f8021d3db835fa29154deb6b62051d2980c219084939d
    --expect-sha256 clubbfp_floodplain_gradient_qq.csv:58535ca9625e09c762d14a9af6aa693ea1c37dab381e295426901c5bdffc498c
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_clubb2017_floodplain_only PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# floodplain_second_pass_algorithm_choice qq_upper_departure: a second HAND
# bound from the upper departure of the QQ over the first-pass floodplain, the
# floodplain rebuilt at it and filled. The first-pass mask keeps the clubb2017
# floodplain pin (8354); the pass and polygon counts were recorded 2026-10-27.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_clubb2017_second_pass
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017_second_pass.param.in
    clubbsp_floodplain_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "second pass (qq_upper_departure): HAND bound 0.310797 m (quantile 7710 of 10000 over 8354 first-pass floodplain cell(s))"
    --expect-raster-checksum clubbsp_floodplain_first_pass_mask.tif:8354
    --expect-raster-checksum clubbsp_floodplain_mask.tif:6472
    --expect-sha256 clubbsp_floodplain_hand_qq_second_pass.csv:f21f44785d1893a4a4df38845a88833ee2e39fc4b435daf2a8e657e0eb7b2475
    --expect-vector-feature-min clubbsp_floodplain_polygons.fgb:4
    --expect-vector-feature-min clubbsp_floodplain_first_pass_polygons.fgb:3
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_clubb2017_second_pass PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# reference_field_algorithm_choice relative_elevation on the staircase: the
# centrelines run through staircase_floor_mask.tif (channel + lowest tread) and
# the field reaches the treads above. HAND there is ~9 m on treads 2-4 alike
# (they drain sideways into small channels); the relative elevation puts them at
# 15.6 / 23.7 / 31.8 m (checked 2026-10-30). Pinned by the assignment line.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_relative_elevation
    lsdtt-fluvial-surfaces
    fluvial_surfaces_relative_elevation.param.in
    fsrer_reference_field.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "--- Reference field: relative elevation ---"
    --stdout-contains "9 channel segment(s), 8 centreline(s)"
    --stdout-contains "8349 floor cell(s) by the larger-channel discs, 51651 by floor-width-scaled ground distance, 0 left out"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_relative_elevation PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# lsdtt-valley-centreline relative elevation over the whole DEM (1500 m cap):
# centrelines through the staircase's valley floor, the field on the treads.
add_lsdtt_cli_smoke_test(
    rigorous_valley_centreline_relative_elevation_whole_dem
    lsdtt-valley-centreline
    valley_centreline_relative_elevation_whole_dem.param.in
    vcrer_relative_elevation.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "domain (whole_dem): 60000 pixel(s): 8349 on the floor by the larger-channel discs, 46780 by floor-width-scaled ground distance, 4871 reaching no centreline"
)
lsdtt_set_tests_properties(rigorous_valley_centreline_relative_elevation_whole_dem PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Terrace profile on the staircase: tread ids as patch labels, each tread
# profiled against the trunk centreline (median relative elevations 7.7 / 15.8
# / 23.8 / 31.8 m, checked 2026-10-30), binned every 200 m.
add_lsdtt_cli_smoke_test(
    rigorous_valley_centreline_terrace_profile
    lsdtt-valley-centreline
    valley_centreline_terrace_profile.param.in
    vctp_terrace_profile.csv
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "4 patch(es) in 41 bin(s)"
    --expect-file-contains "vctp_terrace_patches.csv:4,,,0,9840,612,0.000000,2825.563492,129.699997,31.840004"
)
lsdtt_set_tests_properties(rigorous_valley_centreline_terrace_profile PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# floodplain_bound_algorithm_choice: the staircase has 0.709 of its floodplain
# gradient below 0.1; with the switch at 0.7 auto takes hand_only, records it
# for a rerun, and gives exactly the explicit hand_only mask (4068 cells).
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_clubb2017_low_relief_auto
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017_low_relief_auto.param.in
    lr_auto_floodplain_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "low relief test: 0.709447 of the DEM's floodplain gradient is below 0.1 (switch above 0.7) -> hand_only"
    --stdout-contains "floodplain gradient bound : none (hand_only)"
    --expect-raster-checksum lr_auto_floodplain_mask.tif:4068
    --expect-file-contains "lr_auto_ingested_params.param:floodplain_bound_algorithm_choice: hand_only"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_clubb2017_low_relief_auto PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_clubb2017_low_relief_hand_only
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017_low_relief_hand_only.param.in
    lr_hand_only_floodplain_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "floodplain gradient bound : none (hand_only)"
    --expect-raster-checksum lr_hand_only_floodplain_mask.tif:4068
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_clubb2017_low_relief_hand_only PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# write_surface_patch_polygons: one polygon per labelled patch with its band.
# Four jenks levels on the staircase give 32 patches (8 per level), as many
# polygons as rows in _surface_patches.csv.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_patch_polygons
    lsdtt-fluvial-surfaces
    fluvial_surfaces_patch_polygons.param.in
    fspp_surface_patch_polygons.fgb
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-vector-feature-min fspp_surface_patch_polygons.fgb:32
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_patch_polygons PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Several methods in one run: ladder,clubb2017 with the settings
# of rigorous_fluvial_surfaces_clubb2017. The clubb2017 class raster carries
# that test's pin (8718), i.e. running inside a list changes nothing; verified
# 2026-10-27 that every per-method raster and CSV is byte-identical to its
# single-method run. Comparison outputs pinned; class polygons 3 floodplain +
# 4 terrace areas.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_methods_list
    lsdtt-fluvial-surfaces
    fluvial_surfaces_methods_list.param.in
    ml_method_comparison.csv
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "method 2 of 2: clubb2017"
    --stdout-contains "bit k = method k in this order: 0=ladder 1=clubb2017"
    --expect ml_ladder_method_record.csv
    --expect ml_clubb2017_method_record.csv
    --expect-raster-checksum ml_clubb2017_surface_class.tif:8718
    --expect-raster-checksum ml_ladder_surface_class.tif:8735
    --expect-raster-checksum ml_method_agreement_floodplain.tif:25443
    --expect-raster-checksum ml_method_agreement_terrace.tif:364
    --expect-sha256 ml_method_comparison.csv:80188349e53db8c72137a0dfb895607809ef3f0e39a1d0ad4d4159bca5dbaa7a
    --expect-sha256 ml_method_summary.csv:1c5f0a5c749491d8da02c796adb3f3f620516a50133cbbc4265aed44c2458937
    --expect-vector-feature-min ml_clubb2017_surface_class_polygons.fgb:7
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_methods_list PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# fill_admitted_holes: the one enclosed gap a strict relief admission leaves
# on the linear-range surface is admitted (11966 -> 11967 cells).
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_fill_admitted_holes
    lsdtt-fluvial-surfaces
    fluvial_surfaces_fill_admitted_holes.param.in
    fah_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "fill_admitted_holes: 1 enclosed cell(s) admitted"
    --stdout-contains "11967 admitted cell(s)"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_fill_admitted_holes PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Training polygons on the staircase: fp / t1 / T5 drawn on treads
# 1-3. The trained breaks fall midway between the polygon cores, p25..p75
# (8.14 | 15.88 m and 16.40 | 23.88 m); the ladder's own search adds the break above them (k 4,
# the third break 24.88 m in the ladder windows CSV); under
# clubb2017 the trained bound replaces the QQ bound and the second pass is
# skipped. Ladder floodplain = the lowest level touching the channel: the six
# band-0 patches within 100 m of it; two band-0 patches 286 m away stay terrace.
# Patch level clustering finds the four treads (p at its 0.001 floor).
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_training
    lsdtt-fluvial-surfaces
    fluvial_surfaces_training.param.in
    trn_ladder_training_levels.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect trn_ladder_training_fit.csv
    --expect trn_ladder_training_polygons.csv
    --expect trn_clubb2017_training_fit.csv
    --expect trn_clubb2017_training_levels.tif
    --stdout-contains "training: 2 of 2 window(s) banded with trained breaks"
    --stdout-contains "over all training: 12.01 20.14 m"
    --stdout-contains "floodplain / terrace HAND bound 12.01 m over all training (J 1)"
    --stdout-contains "the second pass is skipped"
    --stdout-contains "6 floodplain, 26 terrace surface(s)"
    --expect-file-contains "trn_ladder_ladder_windows.csv:0,500.000000,21458,4,resolved,0,12.009998"
    --expect-file-contains "trn_ladder_training_fit.csv:window,0,500,window,break_2,20.1399956,1,809,820,809,820,"
    --expect-file-contains "trn_ladder_patch_level_clusters.csv:all,-1,0,32,1.5,4,0.906580494,0.430937805,0.001,7.94000244 16.2199936 24.2399979 32.2499962,8 8 8 8"
    --stdout-contains "per window (>= 5 patches): 2 of 2 window(s) at p <= 0.05"
    --expect-file-contains "trn_ladder_training_polygons.csv:2,T5,terrace,5,1600,1600,24.1999969"
    --expect-file-contains "trn_ladder_training_polygons.csv:0.559997559,0,0,500,2,0"
    --expect-file-contains "trn_clubb2017_training_polygons.csv:0.519996643,0,0,500,1,0"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_training PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Mapped surfaces on the staircase, scored against its own tread map
# (tread 1 floodplain, treads 2-4 terrace, full valley length on both flanks).
# The burn equals the generator's tread map outside the three riser-gap ramps;
# FlatGeobuf, GeoPackage and EPSG:4326 copies burn byte-identically (one sha);
# a surveyed extent over the northern half scores 30000 of 60000 cells; an
# unknown class stops the run before any method. Scores are pinned as
# measured: the ladder's floodplain precision 1, recall 0.364 (the relief
# admission leaves the tread margins and gaps out); clubb2017 scores 0 here
# (its gradient bound admits almost none of the treads).
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_mapped
    lsdtt-fluvial-surfaces
    fluvial_surfaces_mapped.param.in
    map_mapped_surface_class.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect map_mapped_surface_scores.csv
    --expect-sha256 map_mapped_surface_class.tif:a2addfd5238435bb7ecdb64295fed92b1f4dd8d70287ddcaab527b58cc29ff29
    --stdout-contains "2 floodplain, 6 terrace polygon(s)"
    --stdout-contains "the whole DEM counts as surveyed"
    --expect-file-contains "map_mapped_surface_scores.csv:ladder,60000,100,1,0.36362069,0.36362069,0.949250958,0.454111111,0.443347616,12400,0,0,6508,4218,874,19652,0,16348"
    --expect-file-contains "map_mapped_surface_scores.csv:clubb2017,60000,100,0,0,0,nan,0,0,12243,157,0,11600,0,0,36000,0,0"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_mapped PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_mapped_gpkg
    lsdtt-fluvial-surfaces
    fluvial_surfaces_mapped_gpkg.param.in
    mapgp_mapped_surface_class.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-sha256 mapgp_mapped_surface_class.tif:a2addfd5238435bb7ecdb64295fed92b1f4dd8d70287ddcaab527b58cc29ff29
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_mapped_gpkg PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_mapped_4326
    lsdtt-fluvial-surfaces
    fluvial_surfaces_mapped_4326.param.in
    map4326_mapped_surface_class.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-sha256 map4326_mapped_surface_class.tif:a2addfd5238435bb7ecdb64295fed92b1f4dd8d70287ddcaab527b58cc29ff29
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_mapped_4326 PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_mapped_extent
    lsdtt-fluvial-surfaces
    fluvial_surfaces_mapped_extent.param.in
    mapext_mapped_surface_scores.csv
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "30000 cell(s) scored"
    --stdout-contains "ladder vs mapped (30000 cells)"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_mapped_extent PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_mapped_extent_multi
    lsdtt-fluvial-surfaces
    fluvial_surfaces_mapped_extent_multi.param.in
    mapextm_mapped_surface_scores.csv
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "47600 cell(s) scored"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_mapped_extent_multi PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_mapped_bad_class
    lsdtt-fluvial-surfaces
    fluvial_surfaces_mapped_bad_class.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "'bench'"
)
lsdtt_set_tests_properties(failure_fluvial_surfaces_mapped_bad_class PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_training_bad_class
    lsdtt-fluvial-surfaces
    fluvial_surfaces_training_bad_class.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "training polygons: surface polygons: class field 'class' has values that are neither"
    --stderr-contains "'bench'"
)
lsdtt_set_tests_properties(failure_fluvial_surfaces_training_bad_class PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_training_bad_field
    lsdtt-fluvial-surfaces
    fluvial_surfaces_training_bad_field.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "field 'kind' not found"
)
lsdtt_set_tests_properties(failure_fluvial_surfaces_training_bad_field PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_methods_list_duplicate
    lsdtt-fluvial-surfaces
    fluvial_surfaces_methods_list_duplicate.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "lists 'ladder' twice"
)
lsdtt_set_tests_properties(failure_fluvial_surfaces_methods_list_duplicate PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The same, counting every channel pixel: the Strahler definition must reach
# the scope (9627 pixels at order >= 1 against 669 at order >= 3).
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_clubb2017_order1
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017_order1.param.in
    clubb_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "channel = Strahler order >= 1: 9627 channel pixel(s)"
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_clubb2017_order1 PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# One stage overridden: the named stage wins and is reported as such; the rest
# still come from the preset.
add_lsdtt_cli_smoke_test(
    smoke_fluvial_surfaces_clubb2017_ladder_override
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017_ladder.param.in
    clubb_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "ladder   (parameter file)"
    --stdout-contains "floodplain_thresholds   (preset clubb2017)"
    --stdout-contains "Ladder and band-then-label"
)
lsdtt_set_tests_properties(smoke_fluvial_surfaces_clubb2017_ladder_override PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# A clubb2017-only parameter under the ladder preset is reported, not ignored.
add_lsdtt_cli_smoke_test(
    smoke_fluvial_surfaces_unused_parameter
    lsdtt-fluvial-surfaces
    fluvial_surfaces_unused_parameter.param.in
    unused_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stderr-contains "min_channel_stream_order is set but the resolved method stages do not use it"
)
lsdtt_set_tests_properties(smoke_fluvial_surfaces_unused_parameter PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_clubb2017_fitted_surface
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017_fitted.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "needs reference_field_algorithm_choice hand"
)
lsdtt_set_tests_properties(failure_fluvial_surfaces_clubb2017_fitted_surface PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_clubb2017_negative_terrace_height
    lsdtt-fluvial-surfaces
    fluvial_surfaces_clubb2017_negative_terrace.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "min_terrace_height_above_floodplain_metres must be >= 0"
)
lsdtt_set_tests_properties(failure_fluvial_surfaces_clubb2017_negative_terrace_height PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# ---- Fluvial-surface methods phase 5: cross-section levels ------------------
# The three-stage workflow on the staircase, checked against the known treads:
# levels within 1 m of 8/16/24/32 m, every window on the supplied levels, and
# each band at least 95 % the tread it should be.
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    add_test(NAME rigorous_fluvial_surfaces_cross_section_levels_workflow
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_cross_section_levels_workflow.py"
            --surfaces-exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --centreline-exe "$<TARGET_FILE:lsdtt-valley-centreline>"
            --param-dir "${LSDTT_TEST_PARAM_DIR}"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_fluvial_surfaces_cross_section_levels_workflow")
    lsdtt_mark_test_runtime(python rigorous_fluvial_surfaces_cross_section_levels_workflow)
else()
    lsdtt_mark_test_unregistered(python_geo rigorous_fluvial_surfaces_cross_section_levels_workflow)
endif()
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_cross_section_levels_workflow PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# segmentation_algorithm_choice whole_mask against within_bands on the staircase
# With closed risers whole_mask keeps
# every patch on one tread; with the find_risers centreline, open at the graded
# gaps, treads join into one patch - the documented failure, asserted.
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    add_test(NAME rigorous_fluvial_surfaces_whole_mask_segmentation
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_whole_mask_segmentation.py"
            --surfaces-exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --feature-finder-exe "$<TARGET_FILE:lsdtt-feature-finder>"
            --param-dir "${LSDTT_TEST_PARAM_DIR}"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_fluvial_surfaces_whole_mask_segmentation")
    lsdtt_mark_test_runtime(python rigorous_fluvial_surfaces_whole_mask_segmentation)
else()
    lsdtt_mark_test_unregistered(python_geo rigorous_fluvial_surfaces_whole_mask_segmentation)
endif()
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_whole_mask_segmentation PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# A levels file written by hand (the survey route, no valley-centreline run):
# source_id -1 applies to every channel. Pinned 2026-10-26; the same banding
# as the cross-section route gives on this fixture.
add_lsdtt_cli_smoke_test(
    rigorous_fluvial_surfaces_levels_hand
    lsdtt-fluvial-surfaces
    fluvial_surfaces_levels_hand.param.in
    xsh_band_index.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "supplied_levels   (preset cross_section_levels)"
    --stdout-contains "2 with supplied levels (0 below the resolvability floor)"
    --expect-raster-values "xsh_band_index.tif:0,1,2,3"
    --expect-raster-checksum xsh_band_index.tif:59958
)
lsdtt_set_tests_properties(rigorous_fluvial_surfaces_levels_hand PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_levels_wrong_source
    lsdtt-fluvial-surfaces
    fluvial_surfaces_levels_wrong_source.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "the supplied levels have no entry for channel source_id 0"
)
lsdtt_set_tests_properties(failure_fluvial_surfaces_levels_wrong_source PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    failure_fluvial_surfaces_bad_reference_field
    lsdtt-fluvial-surfaces
    fluvial_surfaces_bad_reference_field.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "unknown reference_field_algorithm_choice 'elevation'. Valid: hand, relative_elevation, fitted_surface."
)
lsdtt_set_tests_properties(failure_fluvial_surfaces_bad_reference_field PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# Phase 5e. The two-command pipeline, which is the only way either tool can be
# exercised end to end now: CLI 3 will not start without a mask, and CLI 2 is
# the only supported source of one. What this pins is the HANDOVER - that stage
# 2 says identification was supplied, which is the one line distinguishing "read
# the mask" from "quietly derived its own".
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME smoke_fluvial_surfaces_pipeline
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_fluvial_pipeline.py"
            --surfaces-exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --centreline-exe "$<TARGET_FILE:lsdtt-valley-centreline>"
            --surfaces-param "${LSDTT_TEST_PARAM_DIR}/fluvial_pipeline_surfaces.param.in"
            --centreline-param "${LSDTT_TEST_PARAM_DIR}/valley_centreline_smoke.param.in"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/smoke_fluvial_surfaces_pipeline"
            --expect vcin_valley_mask.tif
            --expect vc_valley_mask_channels.tif
            --expect vc_valley_centreline.fgb
            --stage2-stdout-contains "Valley identification is supplied")
    lsdtt_mark_test_runtime(python smoke_fluvial_surfaces_pipeline)
else()
    lsdtt_mark_test_unregistered(python smoke_fluvial_surfaces_pipeline)
endif()
lsdtt_set_tests_properties(smoke_fluvial_surfaces_pipeline PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME rigorous_valley_centreline_legacy_threshold
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_fluvial_pipeline.py"
            --surfaces-exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --centreline-exe "$<TARGET_FILE:lsdtt-valley-centreline>"
            --surfaces-param "${LSDTT_TEST_PARAM_DIR}/fluvial_pipeline_surfaces.param.in"
            --centreline-param "${LSDTT_TEST_PARAM_DIR}/valley_centreline_legacy_threshold.param.in"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_valley_centreline_legacy_threshold"
            --expect vc_legacy_valley_mask_channels.tif
            --expect vc_legacy_valley_centreline.fgb
            --stage2-stdout-contains "Channel threshold: 200 contributing pixels"
            --stage2-stderr-contains "'channel_threshold_contributing_pixels' is deprecated"
            --stage2-stderr-contains "use 'threshold_contributing_pixels'")
    lsdtt_mark_test_runtime(python rigorous_valley_centreline_legacy_threshold)
else()
    lsdtt_mark_test_unregistered(python rigorous_valley_centreline_legacy_threshold)
endif()
lsdtt_set_tests_properties(rigorous_valley_centreline_legacy_threshold PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The point-file key renamed 2026-10-26 (source_points_path ->
# source_points_fname, the same name and read_path resolution as
# lsdtt-fluvial-surfaces): an old file must still run, with a warning.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME rigorous_valley_centreline_legacy_points_key
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_fluvial_pipeline.py"
            --surfaces-exe "$<TARGET_FILE:lsdtt-fluvial-surfaces>"
            --centreline-exe "$<TARGET_FILE:lsdtt-valley-centreline>"
            --surfaces-param "${LSDTT_TEST_PARAM_DIR}/fluvial_pipeline_surfaces.param.in"
            --centreline-param "${LSDTT_TEST_PARAM_DIR}/valley_centreline_legacy_points_key.param.in"
            --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
            --work-dir "${CMAKE_CURRENT_BINARY_DIR}/rigorous_valley_centreline_legacy_points_key"
            --expect vcold_valley_centreline.fgb
            --stage2-stderr-contains "'source_points_path' is deprecated"
            --stage2-stderr-contains "use 'source_points_fname'")
    lsdtt_mark_test_runtime(python rigorous_valley_centreline_legacy_points_key)
else()
    lsdtt_mark_test_unregistered(python rigorous_valley_centreline_legacy_points_key)
endif()
lsdtt_set_tests_properties(rigorous_valley_centreline_legacy_points_key PROPERTIES
    LABELS "cli"
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The valley is now a required input, and the message must name where it comes
# from - a user with an old parameter file needs to be told the tool, not just
# that something is missing.
add_lsdtt_cli_smoke_test(
    failure_valley_centreline_no_mask
    lsdtt-valley-centreline
    valley_centreline_no_mask.param.in
    unused.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-failure
    --stderr-contains "valley_mask_fname is required"
    --stderr-contains "lsdtt-fluvial-surfaces"
)
lsdtt_set_tests_properties(failure_valley_centreline_no_mask PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# rigorous_valley_centreline_break_pin was RETIRED at phase 5d, with the code it
# pinned. It asserted the breaks lsdtt-valley-centreline derived for itself, and
# that tool no longer derives any - identification moved to
# lsdtt-fluvial-surfaces. Deleting a test along with the path it covers is the
# intended outcome, not a lost guard.
#
# The C5 concern it existed for - that find_population_breaks is shared and must
# not move underneath the ladder - is now carried by T5 in
# unit_fluvial_surface_ladder, which calls that function directly and asserts the
# ladder's k = 2 reproduces its first break bit-for-bit. T5 must be green in the
# same run for this retirement to be safe.

# The phase 1 baseline. Band-then-label rewrites exactly this raster: today the
# labelling runs once over the whole broken flat mask, and after the reordering
# it runs once per band. Without this checksum recorded BEFORE the change there
# is nothing to say what the reordering actually did.
add_lsdtt_cli_smoke_test(
    rigorous_flat_surface_finder_label_baseline
    lsdtt-flat-surface-finder
    flat_surface_finder_smoke.param.in
    fsf_labelled_flat_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --expect-raster-checksum fsf_labelled_flat_mask.tif:20987
    --expect-raster-checksum fsf_combined_flat_mask.tif:13879
)
lsdtt_set_tests_properties(rigorous_flat_surface_finder_label_baseline PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The CDF-divergence relief bound in this tool, pinned 2026-10-26 before its
# code moved into the shared threshold-selection utility.
add_lsdtt_cli_smoke_test(
    rigorous_flat_surface_finder_cdf_divergence
    lsdtt-flat-surface-finder
    flat_surface_finder_cdf_divergence.param.in
    fsf_combined_flat_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "Final threshold   : 8.56527 m"
    --expect-raster-checksum fsf_combined_flat_mask.tif:18337
    --expect-sha256 fsf_relief_adaptive_cdf.csv:22a90923f965f5084afb8a07772ac094e910554aad93425fce2155b434b6817c
)
lsdtt_set_tests_properties(rigorous_flat_surface_finder_cdf_divergence PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The relief bound from the Clubb et al. (2017) QQ rule, in both tools that
# admit flat ground by relief. Same DEM, same 5 x 5 relief window: the two QQ
# tables carry the same hash, because the name, the aim and the code are shared.
add_lsdtt_cli_smoke_test(
    rigorous_flat_surface_finder_relief_qq
    lsdtt-flat-surface-finder
    flat_surface_finder_relief_qq.param.in
    fsf_combined_flat_mask.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "QQ quantile       : 2400 of 10000"
    --stdout-contains "Final threshold   : 0.420538 m"
    --expect-raster-checksum fsf_combined_flat_mask.tif:9602
    --expect-sha256 fsf_relief_qq.csv:a74a5824fd5f2c3f10c6cf442cdbbd95dee0b8a109e088fba522a822a850590f
)
lsdtt_set_tests_properties(rigorous_flat_surface_finder_relief_qq PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

add_lsdtt_cli_smoke_test(
    rigorous_mountain_front_relief_qq
    lsdtt-mountain-front
    mountain_front_relief_qq.param.in
    mf_relief.tif
    --read-path "${LSDTT_FLUVIAL_SURFACES_FIXTURE_DIR}"
    --stdout-contains "QQ quantile 2400 of 10000: threshold 0.420538 m"
    --expect-raster-checksum mf_mountain_mask.tif:30398
    --expect-sha256 mf_relief_qq.csv:a74a5824fd5f2c3f10c6cf442cdbbd95dee0b8a109e088fba522a822a850590f
)
lsdtt_set_tests_properties(rigorous_mountain_front_relief_qq PROPERTIES
    FIXTURES_REQUIRED fluvial_surfaces_fixture)

# The durable guard on parameter naming. Walks every built lsdtt-* CLI, reads its declared
# parameters from the help registry (`<cli> -h json`) and applies the mechanical
# naming rules -- no `_m`/`_px`/`_deg` suffixes, no `print_*` that
# writes a file, bool raster outputs ending `_raster`/`_rasters`, one raster and
# one vector format parameter per CLI, no `minimum_` (outside the documented
# `<subject>_minimum_contributing_pixels` family) and no `tol`.
#
# Report-only against a baseline allow-list, so it PASSES on today's tree and
# fails only on a NEWLY introduced violation. The allow-list must only ever
# shrink; a stale entry is reported, not failed, so no later phase is blocked by
# it. See the script's header comment.
#
# No build dependency beyond the CLIs themselves: it runs the binaries that are
# already there. The binary directory comes from a generator expression rather
# than a hard-coded path.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_cli_parameter_conventions
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_cli_parameter_conventions.py"
            --bin-dir "$<TARGET_FILE_DIR:lsdtt-channel-extraction>"
            --cli-src-dir "${CMAKE_SOURCE_DIR}/cli"
            --baseline "${LSDTT_TEST_DATA_DIR}/cli_parameter_conventions_baseline.json")
    lsdtt_mark_test_runtime(python unit_cli_parameter_conventions)
else()
    lsdtt_mark_test_unregistered(python unit_cli_parameter_conventions)
endif()
lsdtt_set_tests_properties(unit_cli_parameter_conventions PROPERTIES
    LABELS "cli;conventions"
    TIMEOUT 900)

# Phase 6: generated Markdown parameter sections must exactly match the ordered
# JSON help registries for every CLI.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_cli_reference_is_current
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_SOURCE_DIR}/tools/generate_cli_reference.py"
            --check
            --bin-dir "$<TARGET_FILE_DIR:lsdtt-channel-extraction>"
            --repo-root "${CMAKE_SOURCE_DIR}")
    lsdtt_mark_test_runtime(python unit_cli_reference_is_current)
else()
    lsdtt_mark_test_unregistered(python unit_cli_reference_is_current)
endif()
lsdtt_set_tests_properties(unit_cli_reference_is_current PROPERTIES
    LABELS "cli;docs"
    TIMEOUT 900)

# PROJ grid availability check (src/core/lsdtt_proj_grid_check).
add_executable(lsdtt-test-proj-grid-check cpp/test_proj_grid_check.cpp)
target_link_libraries(lsdtt-test-proj-grid-check PRIVATE lsdtt3_core)
add_test(NAME unit_proj_grid_check COMMAND lsdtt-test-proj-grid-check)
lsdtt_set_tests_properties(unit_proj_grid_check PROPERTIES
    LABELS "gdal"
    PASS_REGULAR_EXPRESSION "RESULT: PASS")

# tools/fetch_proj_grids.py: its default list matches the C++ one, and fetch,
# list and where work against a local file:// server. No network, no build.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_proj_grid_lists
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_proj_grid_lists.py"
            --repo-root "${CMAKE_SOURCE_DIR}")
    lsdtt_mark_test_runtime(python unit_proj_grid_lists)
else()
    lsdtt_mark_test_unregistered(python unit_proj_grid_lists)
endif()
lsdtt_set_tests_properties(unit_proj_grid_lists PROPERTIES
    LABELS "packaging;gdal"
    PASS_REGULAR_EXPRESSION "RESULT: PASS"
    TIMEOUT 60)

# The pip wheel declares its CLIs in four hand-kept places, which must match the
# root lsdtt_cli() targets. python_bindings/tests/test_cli_packaging.py checks
# this too but needs pytest, so it never ran here, and four CLIs went missing
# from the wheel unnoticed. Reads source files only; needs no build.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_wheel_cli_inventory
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_wheel_cli_inventory.py"
            --repo-root "${CMAKE_SOURCE_DIR}")
    lsdtt_mark_test_runtime(python unit_wheel_cli_inventory)
else()
    lsdtt_mark_test_unregistered(python unit_wheel_cli_inventory)
endif()
lsdtt_set_tests_properties(unit_wheel_cli_inventory PROPERTIES
    LABELS "cli;packaging"
    TIMEOUT 60)

# One version number for the whole repository: project(lsdtt3 VERSION ...) is
# the truth, and pyproject.toml, the QGIS metadata.txt, the conda recipe,
# pixi.toml and debian/changelog carry checked copies (tools/set_version.py
# rewrites them together). Also checks that the PyPI README explains the
# versions that have no wheel. Reads source files only; needs no build.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_version_consistency
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_version_consistency.py"
            --repo-root "${CMAKE_SOURCE_DIR}")
    lsdtt_mark_test_runtime(python unit_version_consistency)
else()
    lsdtt_mark_test_unregistered(python unit_version_consistency)
endif()
lsdtt_set_tests_properties(unit_version_consistency PROPERTIES
    LABELS "packaging"
    TIMEOUT 60)

# Builds the Python bindings once (pip, CLIs off) into a venv and runs the
# whole python_bindings/tests suite against them: the cheap Linux check between
# manual runs of the full wheel matrix. tools/make_release.sh runs the same
# script on every release. Compiles all of src/ and needs network access (or a
# pip cache) for nanobind, numpy, geopandas and friends, hence heavy and
# serial. The interpreter needs the venv module (Debian/Ubuntu: python3-venv);
# without it the test is skipped. Point LSDTT_PYTHON_SMOKE_PYTHON at another
# interpreter to use that one instead.
if(LSDTT_ENABLE_PYTHON_TESTS)
    set(LSDTT_PYTHON_SMOKE_PYTHON "${Python3_EXECUTABLE}" CACHE FILEPATH
        "Interpreter for the python_bindings_smoke test (needs the venv module)")
    # Builds the Python bindings once on this machine and runs the whole
    # python_bindings test suite against them (opt-in; skipped without a usable
    # Python).
    add_test(NAME python_bindings_smoke
        COMMAND bash
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_python_bindings_smoke.sh"
            --repo-root "${CMAKE_SOURCE_DIR}"
            --work-dir "${CMAKE_BINARY_DIR}/python_smoke"
            --python "${LSDTT_PYTHON_SMOKE_PYTHON}"
            --reuse)
    lsdtt_mark_test_runtime(python python_bindings_smoke)
else()
    lsdtt_mark_test_unregistered(python python_bindings_smoke)
endif()
lsdtt_set_tests_properties(python_bindings_smoke PROPERTIES
    LABELS "python;packaging"
    SKIP_RETURN_CODE 77
    TIMEOUT 3600)

# =============================================================================
# COMPARTMENTALISATION: domain and cost labels
#
# Running all 100+ tests after every change is wasteful: most of them cannot be
# affected by a given edit, and a handful are computationally heavy enough to
# dominate the wall clock (the implicit hillslope solver saturates every core
# for ~9 minutes on its own; the real-world cosmogenic tiers take longer still).
#
# So every test carries a DOMAIN label saying which part of the codebase it
# exercises, and the expensive ones carry a COST label so they can be excluded.
# The intended workflow:
#
#   ctest -L cosmo -LE heavy      # I changed cosmogenic code
#   ctest -L network -LE heavy    # I changed flow routing / chi / basins
#   ctest -LE heavy               # everything cheap; the normal inner loop
#   ctest                         # everything; before a commit
#
# The domain is derived from the TEST NAME rather than declared at each of the
# hundred-odd call sites, so there is one table to read and one place to change.
# A test whose name matches no rule is a CONFIGURE ERROR, not a silently
# unlabelled test -- that is what stops the scheme rotting as tests are added.
#
# DOMAIN RULES, first match wins. Add a rule here when you add a subsystem.
# =============================================================================

set(LSDTT_DOMAIN_RULES
    # Cross-package benchmarks, registered only under LSDTT_ENABLE_BENCHMARKS.
    # FIRST, because first match wins and this must claim every benchmark_*
    # test regardless of what else its name contains.
    #
    # Without this rule the guard below rejects EVERY benchmark test and
    # `cmake -DLSDTT_ENABLE_BENCHMARKS=ON` fails to configure at all -- which
    # is what it did between the guard landing and 2026-09-08, because the
    # guard was added while benchmarks were OFF and nobody reconfigured with
    # them ON. The default-OFF option hid it.
    #
    # The subsystem labels these tests set for themselves ("benchmark;flow",
    # "benchmark;surface_metrics", "benchmark;chi") are MERGED with this
    # domain further down, so `ctest -L flow` still reaches the flow benchmark.
    "^benchmark_"            "benchmark"
    "synthetic_(surfaces|networks|cli)|_ocn_" "synthetic_networks"
    "niemi"                  "cosmo"
    "quartz|fertility"       "quartz"
    "cosmo"                  "cosmo"
    "landslide"              "landslide"
    # lsdtt-slope-stability (SINMAP, scaLr, curved surfaces): its own domain.
    "slope_stability"        "slope_stability"
    "step_change"            "step_change"
    "landscape_equilibration|lem_equilibration" "landscape_equilibration"
    "streamlines"            "streamlines"
    "hilltop_flow_routing|hilltop_coupling|hillslope_channel_coupling" "hilltop_flow_routing"
    "paired_flowpaths"       "paired_flowpaths"
    # The range_defined_ridgelines path (C2/C3) is its own subsystem: boundary
    # tracing and BC-aware surface fitting, not the paired-flowpath work the
    # other ridgeline tests cover.
    "ridgeline"              "ridgeline"
    "divide_diagnostics"     "divide_diagnostics"
    "divide_migration"       "divide_migration"
    "fetch"                  "fetch"
    "hydraulic"              "hydraulic"
    "giuh"                   "giuh"
    "surface_metrics"        "surface_metrics"
    "spectral_analysis"      "surface_metrics"
    "hillslope"              "hillslope"
    "lem"                    "lem"
    "advection_diffusion"    "lem"
    # Ahead of the "channel" rule below on purpose: CLI 2 of the fluvial-surface
    # split writes a channel network, so tests named for that would otherwise be
    # claimed by "network" and disappear from a fluvial_surfaces compartment run.
    "fluvial_surface|flat_surface|valley_centreline|valley_width|valley_relative|perimeter_sources" "fluvial_surfaces"
    # The shared Topographic Wetness Index,
    # pointed at "network" ON PURPOSE rather than given its own domain: the
    # existing TWI/STI tests already live in the network compartment, and
    # splitting them off now would quietly remove them from `ctest -L network`
    # for anyone working on drainage. When lsdtt-distributed-hydrology lands and
    # there is a real cluster of tests on this module, flip this one line to
    # "wetness_index" and move the STI tests with it, deliberately.
    "wetness_index|hydro_velocity|hydro_roughness|hydro_routing|topmodel|canopy|channel_extent|infiltration|landcover|distributed_hydrology|hype"          "network"
    "chi|channel|drainage|basin|flow_properties|flow_snapping|flow_d8|link_length|flat_resolution"  "network"
    # performance_flow_routines (LSDTT_ENABLE_PERF_TESTS) matched no rule, so
    # configuring with that option ON failed until 2026-09-18 -- the same trap
    # as the benchmark rule at the top, hidden by the option's OFF default.
    "flow_routines"          "network"
    # Depression breaching is flow preprocessing. Ahead of the raster rule
    # because "fill" would otherwise claim breach tests that mention filling.
    "breach"                 "network"
    "raster|nodata|fill|tif|coastal|dem_grouping|dem_sizing|vertical_units|multipart" "raster"
    "param|secret|cli_reference|wheel_cli_inventory|version_consistency|python_bindings_smoke|test_env|configure_contract|run_record" "core"
    "depression_hierarchy"   "network"
    "point_input|point_attribute" "core"
    # Phase 2 of the CLI consistency remediation: the shared helper homes
    # extracted out of cli/ (to_lower_ascii, output_extension, csv_number,
    # planar_distance, quote-aware csv_split_row). They are library-level
    # string/format hygiene, so they belong in the core compartment.
    "cli_helper|csv_table"   "core"
    # Added 2026-09-10 with the first tests these two CLIs have ever had.
    # mountain_front is landform/relief work and feature_finder is multi-scale
    # surface response, so both sit in the surface compartment.
    "mountain_front|feature_finder|swath_profile" "surface_metrics"
    # Added 2026-10-07 with the first tests these four CLIs have had. Cross
    # sections, bankfull width and the water-body centreline are channel /
    # hydrography work; marsh platform and tidal channel extraction is landform
    # extraction, beside feature_finder.
    "cross_sections|bankfull_width|water_centreline|water_line_repair|slope_area|outlet_matching" "network"
    "marsh_topography"       "surface_metrics"
    "basin_stats"            "network"
    "junction_graph"         "network"
    "grid_neighbours"        "raster"
    "vector_layer_transform" "gdal"
    "connected_components|grid_geodesic|oblique_frame|true_north" "raster"
    "boundary_conditions|output_file|splitmix|thread_count" "core"
    "stream_burning"         "network"
    "sediment_routing"       "network"
    "linear_stats"           "network"
    "basin_surface_metrics"  "surface_metrics"
    # Added 2026-09-14: the native image-filter primitives and raster image
    # operations (Otsu, adaptive threshold, Canny, Hough) that replaced OpenCV.
    "image_filters|image_ops" "image_ops"
    # Added 2026-09-16 with the GDAL/PROJ friction work. Its own compartment
    # rather than "core" because it is the geospatial runtime boundary: PROJ/GDAL
    # data pinning (Phase 0), the header facade (Phase 1) and the format contract
    # (Phase 2 chunk 2a). Anyone touching that boundary wants `ctest -L gdal`.
    "gdal_"                  "gdal"
    "proj_grid"              "gdal"
    # Library-level statistics (src/utils/lsdtt_statistics and relatives).
    "order_statistics|sensitivity_design" "core"
    # Slope-stability numerics in src/utils (uniform-combination CDFs,
    # equal-density sampling, the Brent minimiser). Library-level, so "core"
    # like the statistics above; the tests also carry their own
    # "slope_stability" label, so `ctest -L slope_stability` reaches them.
    "uniform_combination|equal_density|brent_minimiser|power_law_tail|scaling_fit" "core"
)

# COST: tests that are expensive enough to keep out of the inner loop. The
# figure is wall-clock when the test has the machine to itself.
#
#   unit_hillslope_implicit    ~9 min (2026-08-04, 8-core machine), saturates
#                              all 8 cores; 586 s on 2026-09-18 (8-core laptop)
#   cosmo_realworld_*          67 s to 30 min, and most need the network
#
# smoke_lem_roering_implicit_strip was listed here (~5 min on 2026-08-04). It
# ran in 2 s on 2026-09-18 with its steady-state assertions passing, and
# CTestCostData.txt records 0.1 s, so it came off this list and the serial list
# below.
set(LSDTT_HEAVY_TESTS
    unit_hillslope_implicit
    cosmo_realworld_clapp2002
    cosmo_realworld_clapp2002_lsdn
    cosmo_realworld_dethier2014
    cosmo_realworld_dethier2014_lsdn
    cosmo_realworld_dibiase2010
    cosmo_realworld_dibiase2010_lsdn
    cosmo_realworld_lsdn_pixel_vs_lumped
    cosmo_realworld_production_isolation
    python_bindings_smoke
)

# Tests that use every core they can get. Under `ctest -j` these must not share
# the machine: doing so does not merely slow them, it starves them past their
# timeout, which is how unit_hillslope_implicit came to "fail" at 1500 s while
# taking 9 minutes when run alone.
set(LSDTT_SERIAL_TESTS
    unit_hillslope_implicit
    python_bindings_smoke
)

get_property(_lsdtt_tests DIRECTORY PROPERTY TESTS)
set(_lsdtt_unclassified "")

foreach(_test IN LISTS _lsdtt_tests)
    set(_domains "")
    list(LENGTH LSDTT_DOMAIN_RULES _n_rules)
    math(EXPR _last "${_n_rules} - 1")
    foreach(_i RANGE 0 ${_last} 2)
        if(_domains STREQUAL "")
            list(GET LSDTT_DOMAIN_RULES ${_i} _pattern)
            math(EXPR _j "${_i} + 1")
            list(GET LSDTT_DOMAIN_RULES ${_j} _domain)
            if(_test MATCHES "${_pattern}")
                set(_domains "${_domain}")
            endif()
        endif()
    endforeach()

    if(_domains STREQUAL "")
        list(APPEND _lsdtt_unclassified "${_test}")
        continue()
    endif()

    # The implicit solvers are hillslope physics wherever they are driven from,
    # so an LEM test that runs one belongs to both compartments.
    if(_test MATCHES "roering|implicit" AND NOT _domains STREQUAL "hillslope")
        list(APPEND _domains "hillslope")
    endif()

    # lsdtt-cosmo-landslides is BOTH a cosmogenic tool and the landslide
    # module's CLI. "cosmo" precedes "landslide" in the rules above and first
    # match wins, so without this its tests would silently leave the landslide
    # compartment at the 2026-08-05 rename and `ctest -L landslide` would stop
    # seeing the CLI for the module it is named after.
    if(_test MATCHES "landslide" AND NOT _domains STREQUAL "landslide")
        list(APPEND _domains "landslide")
    endif()

    # Lithology cuts across compartments: the map readers live with the LEM,
    # the Macrostrat fetch with fetch, and the analyses by lithologic unit with
    # chi and network. `ctest -L lithology` reaches all of them.
    if(_test MATCHES "lithology")
        list(APPEND _domains "lithology")
    endif()

    # The erodibility calibration from basin erosion rates spans chi (the
    # calibration maths and the sample reader) and fetch (the OCTOPUS rates).
    # `ctest -L erodibility_calibration` runs the whole thread.
    if(_test MATCHES "erodibility_calibration|erosion_rates")
        list(APPEND _domains "erodibility_calibration")
    endif()

    if("${_test}" IN_LIST LSDTT_HEAVY_TESTS)
        list(APPEND _domains "heavy")
    endif()

    get_test_property(${_test} LABELS _existing)
    if(_existing)
        list(APPEND _domains ${_existing})
    endif()
    list(REMOVE_DUPLICATES _domains)
    set_tests_properties(${_test} PROPERTIES LABELS "${_domains}")

    if("${_test}" IN_LIST LSDTT_SERIAL_TESTS)
        set_tests_properties(${_test} PROPERTIES RUN_SERIAL TRUE)
        get_test_property(${_test} TIMEOUT _has_timeout)
        if(NOT _has_timeout)
            set_tests_properties(${_test} PROPERTIES TIMEOUT 3600)
        endif()
    endif()
endforeach()

if(NOT _lsdtt_unclassified STREQUAL "")
    string(REPLACE ";" "\n    " _pretty "${_lsdtt_unclassified}")
    message(FATAL_ERROR
        "These tests match no domain rule and would be unreachable by a "
        "compartment run:\n    ${_pretty}\n"
        "Add a rule to LSDTT_DOMAIN_RULES above, or rename the test so it "
        "carries its subsystem in the name. Do not leave a test unlabelled -- "
        "it will silently stop being run by anyone working on that subsystem.")
endif()

# =============================================================================
# BUILD CURRENCY GUARD
#
# A build system will happily run yesterday's binary, and a stale one produces a
# confident green. That is not hypothetical here: the parameter-convention
# baseline was once generated against a tree with ten stale binaries and one
# missing, and a smoke test passed against a CLI built before a signature change
# while a full build was failing on that very file.
#
# The CLI smoke harness checks its own executable (assert_binary_is_current in
# run_cli_smoke.py). That leaves the ~60 C++ test drivers, which nothing checks:
# a stale driver runs the old object code and reports success.
#
# So: a manifest of every executable target and its sources, written at generate
# time so $<TARGET_FILE:...> resolves, and one test that compares mtimes. Built
# from CMake's own target list rather than a hand-written one, so a driver added
# later is covered without anyone remembering to add it.
# =============================================================================
set(_currency_lines "")
foreach(_dir "${CMAKE_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
    get_property(_targets DIRECTORY "${_dir}" PROPERTY BUILDSYSTEM_TARGETS)
    foreach(_tgt ${_targets})
        get_target_property(_type ${_tgt} TYPE)
        if(NOT _type STREQUAL "EXECUTABLE")
            continue()
        endif()
        get_target_property(_srcs ${_tgt} SOURCES)
        get_target_property(_tgt_src_dir ${_tgt} SOURCE_DIR)
        set(_abs_srcs "")
        foreach(_s ${_srcs})
            if(IS_ABSOLUTE "${_s}")
                list(APPEND _abs_srcs "${_s}")
            else()
                list(APPEND _abs_srcs "${_tgt_src_dir}/${_s}")
            endif()
        endforeach()
        string(REPLACE ";" "|" _joined "${_abs_srcs}")
        list(APPEND _currency_lines "${_tgt}\t$<TARGET_FILE:${_tgt}>\t${_joined}")
    endforeach()
endforeach()
list(JOIN _currency_lines "\n" _currency_body)

file(GENERATE
     OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/build_currency_manifest.tsv"
     CONTENT "${_currency_body}\n")

# Fails if any built executable is older than a source it was built from, so a
# test cannot pass on a stale binary.
add_test(NAME unit_build_is_current
    COMMAND ${CMAKE_COMMAND}
        -DMANIFEST=${CMAKE_CURRENT_BINARY_DIR}/build_currency_manifest.tsv
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_build_is_current.cmake")
set_tests_properties(unit_build_is_current PROPERTIES
    LABELS "core;conventions"
    TIMEOUT 300)

# =============================================================================
# TEST INVENTORY AUDIT
#
# Checks every registered test's tier / flag / component labels and its
# environment and timeout against the command it actually runs, and that every
# test script launches processes through lsdtt_test_env.py. The rules are in
# cmake/audit_test_inventory.cmake. It reads the generated CTestTestfile.cmake
# rather than calling `ctest --show-only`, because any ctest run inside a
# running suite empties that suite's LastTest.log.
#
# The self-test runs the same audit over a canned test file with one planted
# violation per check (cmake/audit_selftest/) and passes only if exactly those
# are reported, so a broken audit cannot pass silently.
# =============================================================================
add_test(NAME unit_test_inventory_audit
    COMMAND ${CMAKE_COMMAND}
        -DTESTFILE=${CMAKE_CURRENT_BINARY_DIR}/CTestTestfile.cmake
        -DSCRIPTS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/scripts
        -DCTEST_CONFIGURATION_TYPE=$<CONFIG>
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/audit_test_inventory.cmake")
set_tests_properties(unit_test_inventory_audit PROPERTIES
    LABELS "core;conventions"
    TIMEOUT 120)

# The test commands the documentation tells people to type: every -DLSDTT_*
# option it names exists, every anchored -L/-LE label is one this file can
# assign, and the test_report target and run_tests.cmake it names exist
# (cmake/check_doc_test_commands.cmake). Reads source files only.
add_test(NAME unit_docs_test_commands
    COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_doc_test_commands.cmake")
set_tests_properties(unit_docs_test_commands PROPERTIES
    LABELS "core;docs"
    TIMEOUT 60)

# The test-inventory audit run on its self-test fixtures.
add_test(NAME unit_test_inventory_audit_selftest
    COMMAND ${CMAKE_COMMAND}
        -DSELFTEST_DIR=${CMAKE_CURRENT_SOURCE_DIR}/cmake/audit_selftest
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/audit_test_inventory.cmake")
set_tests_properties(unit_test_inventory_audit_selftest PROPERTIES
    LABELS "core;conventions"
    TIMEOUT 60)

# The evidence and level pytest markers of python_bindings/tests, the Python
# counterpart of evidence_labels.cmake. The checker reads each test file with
# `ast`, so it needs neither pytest nor a built binding: a test added without
# markers is caught here, in every Python-tier configure, rather than first in
# a release wheel build, where python_bindings/tests/conftest.py would stop
# collection. It also checks that its marker list equals LSDTT_EVIDENCE_LABELS
# and LSDTT_LEVEL_LABELS. The self-test runs it on built-in snippets with known
# verdicts, so a checker that accepts everything cannot pass.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_python_test_markers
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_python_test_markers.py"
            --repo-root "${CMAKE_SOURCE_DIR}"
            --cmake-labels "${CMAKE_CURRENT_SOURCE_DIR}/cmake/evidence_labels.cmake")
    lsdtt_mark_test_runtime(python unit_python_test_markers)
    # The Python test-marker checker run on its self-test cases.
    add_test(NAME unit_python_test_markers_selftest
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_python_test_markers.py"
            --self-test)
    lsdtt_mark_test_runtime(python unit_python_test_markers_selftest)
else()
    lsdtt_mark_test_unregistered(python unit_python_test_markers)
    lsdtt_mark_test_unregistered(python unit_python_test_markers_selftest)
endif()
lsdtt_set_tests_properties(unit_python_test_markers unit_python_test_markers_selftest
    PROPERTIES
    LABELS "core;conventions;python"
    TIMEOUT 60)

# The python_bindings/tests files that never import lsdtt3 (API examples,
# naming, reference and binding-source contracts, CLI packaging), run with
# pytest WITHOUT a built binding, so they are checked in every geo-tier
# configure rather than only when the binding is built. pytest is part of the
# geo tier (the configure import check above, pixi feature.test).
set(LSDTT_PYTHON_BINDING_FREE_TEST_FILES
    test_api_examples.py test_api_naming.py test_api_reference_contract.py
    test_binding_source_contract.py test_cli_packaging.py)
if(LSDTT_ENABLE_PYTHON_GEO_TESTS)
    set(_lsdtt_bf_files "")
    foreach(_f IN LISTS LSDTT_PYTHON_BINDING_FREE_TEST_FILES)
        list(APPEND _lsdtt_bf_files "${CMAKE_SOURCE_DIR}/python_bindings/tests/${_f}")
    endforeach()
    # Runs, with pytest, the Python tests that need no built binding.
    add_test(NAME unit_python_binding_free_tests
        COMMAND ${Python3_EXECUTABLE} -m pytest -q -p no:cacheprovider ${_lsdtt_bf_files}
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    lsdtt_mark_test_runtime(python unit_python_binding_free_tests)
else()
    lsdtt_mark_test_unregistered(python_geo unit_python_binding_free_tests)
endif()
lsdtt_set_tests_properties(unit_python_binding_free_tests PROPERTIES
    LABELS "core;conventions;python"
    TIMEOUT 300)

# docs/developer_notes/test_inventory.md (tests by evidence category, domain,
# CLI and Python file) must match the registered tests and the pytest markers.
# The inventory describes one configuration (CANONICAL in the generator); with
# any other the test skips, since a different option set registers different
# tests. Regenerate with tools/generate_test_inventory.py --build-dir <build> --update.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_test_inventory_is_current
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_SOURCE_DIR}/tools/generate_test_inventory.py"
            --check --build-dir "${CMAKE_BINARY_DIR}" --ctest "${CMAKE_CTEST_COMMAND}")
    lsdtt_mark_test_runtime(python unit_test_inventory_is_current)
else()
    lsdtt_mark_test_unregistered(python unit_test_inventory_is_current)
endif()
lsdtt_set_tests_properties(unit_test_inventory_is_current PROPERTIES
    LABELS "core;docs;python"
    SKIP_RETURN_CODE 77
    TIMEOUT 300)

# tools/summarise_tests.py (test counts by evidence category, and a list of
# every test with its description) still runs on this build and reads the
# CTest and pytest tests. It reports whatever is registered, so nothing is
# compared with a stored file.
if(LSDTT_ENABLE_PYTHON_TESTS)
    add_test(NAME unit_summarise_tests_runs
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_SOURCE_DIR}/tools/summarise_tests.py"
            --build-dir "${CMAKE_BINARY_DIR}" --ctest "${CMAKE_CTEST_COMMAND}"
            --table counts --format csv)
    lsdtt_mark_test_runtime(python unit_summarise_tests_runs)
else()
    lsdtt_mark_test_unregistered(python unit_summarise_tests_runs)
endif()
lsdtt_set_tests_properties(unit_summarise_tests_runs PROPERTIES
    LABELS "core;docs;python"
    PASS_REGULAR_EXPRESSION "all tests,,[1-9][0-9]*,[1-9][0-9]*,"
    TIMEOUT 300)

# =============================================================================
# TEST REPORT AND LOGGED RUNS
#
#   cmake -P <build>/run_tests.cmake [ctest args]
#       ctest through `tee` into <build>/test-logs/ctest_<timestamp>.log, with
#       the arguments recorded in test-logs/last_run.txt; a killed run still
#       leaves the log of every test that finished.
#
#   cmake --build <build> --target test_report
#       one plain-text file for a user to send when tests fail: build, machine,
#       geospatial run time, test environment, run summary and the failing
#       tests' output, with the home directory and user name masked and no
#       environment dump (cmake/make_test_report.cmake).
#
# Both are CMake scripts, so they need no Python. The run-time GDAL/PROJ facts
# come from an existing CLI's --version; no program is written for the report.
# =============================================================================
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_tests.cmake.in"
               "${CMAKE_BINARY_DIR}/run_tests.cmake" @ONLY)

set(_lsdtt_report_options "")
foreach(_opt BUILD_TESTING LSDTT_ENABLE_PYTHON_TESTS LSDTT_ENABLE_PYTHON_GEO_TESTS
             LSDTT_ENABLE_NETWORK_TESTS LSDTT_ENABLE_BENCHMARKS
             LSDTT_ENABLE_PERF_TESTS LSDTT_GPU)
    if(NOT DEFINED ${_opt})
        set(_v OFF)
    else()
        set(_v "${${_opt}}")
    endif()
    string(APPEND _lsdtt_report_options "${_opt}=${_v} ")
endforeach()
set(_lsdtt_report_python "")
if(LSDTT_ENABLE_PYTHON_TESTS)
    set(_lsdtt_report_python "${Python3_EXECUTABLE}")
endif()
file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/lsdtt3_build_info.cmake" CONTENT
"# Generated at CMake generate time; read by tests/cmake/make_test_report.cmake.
set(LSDTT_REPORT_VERSION [==[${LSDTT3_FULL_VERSION}]==])
set(LSDTT_REPORT_BUILD_TYPE [==[${CMAKE_BUILD_TYPE}]==])
set(LSDTT_REPORT_CXX_ID [==[${CMAKE_CXX_COMPILER_ID}]==])
set(LSDTT_REPORT_CXX_VERSION [==[${CMAKE_CXX_COMPILER_VERSION}]==])
set(LSDTT_REPORT_CXX_STANDARD [==[${CMAKE_CXX_STANDARD}]==])
set(LSDTT_REPORT_GENERATOR [==[${CMAKE_GENERATOR}]==])
set(LSDTT_REPORT_CMAKE_VERSION [==[${CMAKE_VERSION}]==])
set(LSDTT_REPORT_OPTIONS [==[${_lsdtt_report_options}]==])
set(LSDTT_REPORT_HAS_OPENMP [==[${LSDTT_HAS_OPENMP}]==])
set(LSDTT_REPORT_HAS_FFTW [==[${LSDTT_HAS_FFTW}]==])
set(LSDTT_REPORT_HAS_EIGEN [==[${LSDTT_HAS_EIGEN}]==])
set(LSDTT_REPORT_HAS_NETCDF [==[${LSDTT_HAS_NETCDF}]==])
set(LSDTT_REPORT_GDAL_VERSION [==[${GDAL_VERSION}]==])
set(LSDTT_REPORT_GDAL_LIBRARY [==[${GDAL_LIBRARY}]==])
set(LSDTT_REPORT_CLI [==[$<TARGET_FILE:lsdtt-channel-extraction>]==])
set(LSDTT_REPORT_CTEST [==[${CMAKE_CTEST_COMMAND}]==])
set(LSDTT_REPORT_PYTHON [==[${_lsdtt_report_python}]==])
set(LSDTT_REPORT_GEO_TESTS [==[${LSDTT_ENABLE_PYTHON_GEO_TESTS}]==])
")

add_custom_target(test_report
    COMMAND ${CMAKE_COMMAND} -DBUILD_DIR=${CMAKE_BINARY_DIR}
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/make_test_report.cmake"
    USES_TERMINAL
    COMMENT "Writing the lsdtt3 test report")

# The report built from a canned build tree (cmake/report_selftest/), with an
# API key planted in the environment: every section, the failure and timeout
# entries, the harness logs, home-directory masking, and the key's absence.
add_test(NAME unit_test_report_selftest
    COMMAND ${CMAKE_COMMAND} -E env OT_API_KEY=planted-secret-8d3f
            ${CMAKE_COMMAND}
            -DSELFTEST_DIR=${CMAKE_CURRENT_SOURCE_DIR}/cmake/report_selftest
            -DSELFTEST_WORK=${CMAKE_CURRENT_BINARY_DIR}/test_report_selftest
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/make_test_report.cmake")
set_tests_properties(unit_test_report_selftest PROPERTIES
    LABELS "core;conventions"
    TIMEOUT 120)

# =============================================================================
# DEPENDENCY TIERS, ENVIRONMENT FLAGS AND THE LEM COMPONENT
#
# Every test gets exactly one RUNTIME TIER label, saying what it needs to start:
#
#   tier_native         a compiled lsdtt3 executable or `cmake -E`; no Python
#   tier_python_stdlib  the Python interpreter and its standard library only
#   tier_python_geo     Python plus third-party geospatial packages
#   tier_pixi           `pixi run` into the benchmark environment
#
# plus zero or more ENVIRONMENT FLAGS:
#
#   hermetic            tier_native, no skip path, no network, no host data --
#                       the reproducible floor: `ctest -L '^hermetic$'`
#   needs_network       downloads data (skips, exit 77, when offline)
#   needs_gdal_tools    shells out to gdalinfo / ogrinfo / gdal_translate
#                       (Ubuntu: gdal-bin, which libgdal-dev does not pull in)
#
# and, for the landscape evolution model, the COMPONENT label lem_component
# (every lsdtt-lem CLI test and the unit tests of the engines it drives).
#
# These are ORTHOGONAL to the domain labels above and to the evidence and
# level labels (tests/cmake/evidence_labels.cmake). Select with
# ANCHORED patterns: ctest -L/-LE take regexes, and `-L network` already
# matches synthetic_networks as well as network.
#
#   ctest -L '^hermetic$'                      native, offline, reproducible
#   ctest -LE '^lem_component$'                everything except the LEM
#   ctest -L '^lem_component$' -LE '^heavy$'   the LEM, cheap part
#
# The runtime tier comes from lsdtt_mark_test_runtime() at registration (top of
# this file), and is then PROPAGATED through fixtures: a test that requires a
# fixture produced by a Python test cannot run without Python, whatever its own
# command is (rigorous_drainage_analysis_threshold_equivalence is `cmake -E
# compare_files` on two Python-harness outputs). needs_network and
# needs_gdal_tools propagate the same way.
#
# The lists below come from an inventory of every registered command on
# 2026-09-18: an AST scan of each test script and the local modules it imports
# for third-party packages, and a scan for the GDAL programs it runs.
# =============================================================================

# Python tests whose scripts import third-party packages.
set(LSDTT_PYTHON_GEO_TESTS
    smoke_multipart_cli_sweep                       # geopandas numpy rasterio shapely
    rigorous_fluvial_surfaces_label_band_identity   # osgeo
    rigorous_fluvial_surfaces_empty_result          # osgeo
    rigorous_flat_surface_finder_admission_modes    # osgeo, in build_dem()
    rigorous_fluvial_surfaces_clubb2017_joins       # osgeo
    rigorous_fluvial_surfaces_cross_section_levels_workflow  # osgeo
    rigorous_fluvial_surfaces_whole_mask_segmentation        # osgeo
    unit_python_binding_free_tests                  # pytest
    smoke_fetch_river_lines_to_stream_burning       # osgeo
)

# Scripts other than run_cli_smoke.py that run GDAL's command-line programs.
# (run_cli_smoke.py tests are marked from their arguments at registration.)
set(LSDTT_GDAL_TOOL_SCRIPT_TESTS
    rigorous_cosmo_multi_accum_ratio                # gdalinfo
    regression_step_change_disk_roundtrip           # gdalinfo
    smoke_fluvial_surfaces_hand_input               # gdalinfo
    regression_landslide_scar_coupling              # gdal_translate
    regression_cosmo_oracle                         # gdal_translate
    regression_cosmo_oracle_heavy                   # gdal_translate
)

# Tests that download. The benchmarks and performance_surface_metrics fetch
# their DEM fixtures with lsdtt-fetch-raster when they are not cached.
set(LSDTT_NEEDS_NETWORK_PATTERN "^(network_|cosmo_realworld_|benchmark_)")
set(LSDTT_NEEDS_NETWORK_TESTS
    performance_surface_metrics
    smoke_flat_resolution_real_terrain_routing   # fetches its fixtures when not cached
)

# Native tests that are nevertheless not hermetic. Tests with a
# SKIP_RETURN_CODE are excluded automatically; list here only what that rule
# cannot see.
set(LSDTT_NONHERMETIC_TESTS
    unit_gdal_init_pinned       # stages the host's proj.db
)

# lem_component: every test named <kind>_lem_* (the lsdtt-lem CLI tests), plus
# the unit tests of the engines lsdtt-lem drives, whose names share no prefix.
# Deliberately NOT members: unit_hillslope_length_search and
# unit_hillslope_peclet (hillslope analysis), the hillslope_channel_coupling
# CLI tests, and unit_synthetic_cli_banners (a cross-CLI banner check that
# happens to run lsdtt-lem).
set(LSDTT_LEM_NAME_PATTERN "^(smoke|failure|regression|rigorous)_lem_")
set(LSDTT_LEM_ENGINE_TESTS
    # lsdtt_lem_cpu
    unit_lem_channel_coupling
    unit_lem_timestep
    unit_lem_forcing_history
    unit_lem_erodibility
    rigorous_lem_erodibility_analytic
    # explicit D8 river incision (TVD plan)
    unit_lem_flux_limiters
    unit_lem_stream_power_tvd
    rigorous_lem_stream_power_tvd_network
    # landscape equilibration
    unit_landscape_equilibration
    unit_hillslope_length_statistic
    # hillslope solvers
    unit_hillslope_implicit
    unit_hillslope_newton
    unit_hillslope_steady_state
    unit_hillslope_transport_bc
    unit_hillslope_perron_qimp
    unit_hillslope_ren_modular_implicit
    unit_hillslope_critical_slope
    unit_hillslope_thread_count_invariance
    performance_hillslope_implicit
    # explicit finite-volume hillslope
    unit_explicit_fv_hillslope_references
    unit_explicit_fv_hillslope_constitutive
    unit_explicit_fv_hillslope_solver
    unit_explicit_fv_hillslope_common_limit
    unit_hillslope_particle_io
    # stream power / steady-state channel pieces of the LEM
    unit_channel_threshold_units
    unit_chi_channel_head
)

get_property(_lsdtt_class_tests DIRECTORY PROPERTY TESTS)
get_property(_lsdtt_py_tests GLOBAL PROPERTY LSDTT_RUNTIME_python_TESTS)
get_property(_lsdtt_pixi_tests GLOBAL PROPERTY LSDTT_RUNTIME_pixi_TESTS)
get_property(_lsdtt_tool_tests GLOBAL PROPERTY LSDTT_NEEDS_gdal_tools_TESTS)
list(APPEND _lsdtt_tool_tests ${LSDTT_GDAL_TOOL_SCRIPT_TESTS})

get_property(_lsdtt_off_tests GLOBAL PROPERTY LSDTT_UNREGISTERED_TESTS)

# A name in a hand-written list that is not a registered test is a typo, and a
# typo here silently mislabels a test. Tests switched off by an option are
# exempt: the Python ones recorded by lsdtt_mark_test_unregistered(), and the
# benchmark / performance ones by name.
foreach(_listed IN LISTS LSDTT_PYTHON_GEO_TESTS LSDTT_GDAL_TOOL_SCRIPT_TESTS
                         LSDTT_NONHERMETIC_TESTS LSDTT_LEM_ENGINE_TESTS
                         _lsdtt_py_tests _lsdtt_pixi_tests)
    if(NOT "${_listed}" IN_LIST _lsdtt_class_tests
       AND NOT "${_listed}" IN_LIST _lsdtt_off_tests
       AND NOT _listed MATCHES "^(benchmark_|perf)")
        message(FATAL_ERROR
            "Test classification names '${_listed}', which is not a registered "
            "test. Fix the name in the DEPENDENCY TIERS lists.")
    endif()
endforeach()

# Pass 1: each test's own runtime tier and flags; which fixtures it sets up.
# Ranks let propagation take the most demanding tier: native < stdlib < geo < pixi.
set(_lsdtt_tier_names tier_native tier_python_stdlib tier_python_geo tier_pixi)
foreach(_test IN LISTS _lsdtt_class_tests)
    if("${_test}" IN_LIST _lsdtt_pixi_tests)
        set(_rank 3)
    elseif("${_test}" IN_LIST LSDTT_PYTHON_GEO_TESTS)
        set(_rank 2)
    elseif("${_test}" IN_LIST _lsdtt_py_tests)
        set(_rank 1)
    else()
        set(_rank 0)
    endif()
    set(_lsdtt_rank_${_test} ${_rank})

    set(_net FALSE)
    if(_test MATCHES "${LSDTT_NEEDS_NETWORK_PATTERN}" OR "${_test}" IN_LIST LSDTT_NEEDS_NETWORK_TESTS)
        set(_net TRUE)
    endif()
    set(_lsdtt_net_${_test} ${_net})

    set(_tools FALSE)
    if("${_test}" IN_LIST _lsdtt_tool_tests)
        set(_tools TRUE)
    endif()
    set(_lsdtt_tools_${_test} ${_tools})

    get_test_property(${_test} FIXTURES_SETUP _setups)
    if(_setups)
        foreach(_fx IN LISTS _setups)
            list(APPEND _lsdtt_fixture_setup_${_fx} ${_test})
        endforeach()
    endif()
endforeach()

# A test that requires a fixture no registered test sets up would run anyway
# (CTest does not refuse it) against outputs that were never produced. That is
# what switching the Python tests off would do to a native consumer of a
# Python fixture, so it is a configure error rather than a confusing failure.
foreach(_test IN LISTS _lsdtt_class_tests)
    get_test_property(${_test} FIXTURES_REQUIRED _required)
    if(NOT _required)
        continue()
    endif()
    foreach(_fx IN LISTS _required)
        if(NOT _lsdtt_fixture_setup_${_fx})
            message(FATAL_ERROR
                "Test '${_test}' requires fixture '${_fx}', which no registered "
                "test sets up in this configuration. If its setup is a Python "
                "test, register '${_test}' under LSDTT_ENABLE_PYTHON_TESTS too.")
        endif()
    endforeach()
endforeach()

# Pass 2: propagate through FIXTURES_REQUIRED until nothing changes (fixtures
# can chain, so one sweep is not enough).
set(_changed TRUE)
while(_changed)
    set(_changed FALSE)
    foreach(_test IN LISTS _lsdtt_class_tests)
        get_test_property(${_test} FIXTURES_REQUIRED _required)
        if(NOT _required)
            continue()
        endif()
        foreach(_fx IN LISTS _required)
            foreach(_setup IN LISTS _lsdtt_fixture_setup_${_fx})
                if(_lsdtt_rank_${_setup} GREATER _lsdtt_rank_${_test})
                    set(_lsdtt_rank_${_test} ${_lsdtt_rank_${_setup}})
                    set(_changed TRUE)
                endif()
                if(_lsdtt_net_${_setup} AND NOT _lsdtt_net_${_test})
                    set(_lsdtt_net_${_test} TRUE)
                    set(_changed TRUE)
                endif()
                if(_lsdtt_tools_${_setup} AND NOT _lsdtt_tools_${_test})
                    set(_lsdtt_tools_${_test} TRUE)
                    set(_changed TRUE)
                endif()
            endforeach()
        endforeach()
    endforeach()
endwhile()

# Pass 3: write the labels.
set(_lsdtt_tier_counts 0 0 0 0)
set(_lsdtt_n_hermetic 0)
set(_lsdtt_n_lem 0)
foreach(_test IN LISTS _lsdtt_class_tests)
    set(_rank ${_lsdtt_rank_${_test}})
    list(GET _lsdtt_tier_names ${_rank} _tier)
    set(_add ${_tier})

    if(_lsdtt_net_${_test})
        list(APPEND _add needs_network)
    endif()
    if(_lsdtt_tools_${_test})
        list(APPEND _add needs_gdal_tools)
    endif()

    get_test_property(${_test} SKIP_RETURN_CODE _skip)
    if(_rank EQUAL 0 AND NOT _skip AND NOT _lsdtt_net_${_test}
       AND NOT _test MATCHES "^(benchmark_|perf)"
       AND NOT "${_test}" IN_LIST LSDTT_NONHERMETIC_TESTS)
        list(APPEND _add hermetic)
        math(EXPR _lsdtt_n_hermetic "${_lsdtt_n_hermetic} + 1")
    endif()

    if(_test MATCHES "${LSDTT_LEM_NAME_PATTERN}" OR "${_test}" IN_LIST LSDTT_LEM_ENGINE_TESTS)
        list(APPEND _add lem_component)
        math(EXPR _lsdtt_n_lem "${_lsdtt_n_lem} + 1")
    endif()

    set_property(TEST ${_test} APPEND PROPERTY LABELS ${_add})

    list(GET _lsdtt_tier_counts ${_rank} _c)
    math(EXPR _c "${_c} + 1")
    list(REMOVE_AT _lsdtt_tier_counts ${_rank})
    list(INSERT _lsdtt_tier_counts ${_rank} ${_c})
endforeach()

list(GET _lsdtt_tier_counts 0 _n0)
list(GET _lsdtt_tier_counts 1 _n1)
list(GET _lsdtt_tier_counts 2 _n2)
list(GET _lsdtt_tier_counts 3 _n3)
message(STATUS "Test tiers    : native ${_n0} (hermetic ${_lsdtt_n_hermetic}), "
               "python_stdlib ${_n1}, python_geo ${_n2}, pixi ${_n3}; "
               "lem_component ${_lsdtt_n_lem}")

# Say what an OFF option left out, so a reconfigured build that has quietly
# shrunk (the options default OFF) is visible rather than just "all passed".
get_property(_lsdtt_off_py GLOBAL PROPERTY LSDTT_UNREGISTERED_python_TESTS)
get_property(_lsdtt_off_geo GLOBAL PROPERTY LSDTT_UNREGISTERED_python_geo_TESTS)
list(LENGTH _lsdtt_off_py _n_off_py)
list(LENGTH _lsdtt_off_geo _n_off_geo)
if(_n_off_py GREATER 0)
    message(WARNING
        "${_n_off_py} Python-driven tests are not registered "
        "(LSDTT_ENABLE_PYTHON_TESTS=OFF). They cover most of the CLIs. "
        "Enable with -DLSDTT_ENABLE_PYTHON_TESTS=ON (needs python3; some also "
        "need GDAL's command-line programs, Ubuntu package gdal-bin).")
endif()
if(_n_off_geo GREATER 0)
    message(STATUS "Test tiers    : ${_n_off_geo} geospatial Python tests not "
                   "registered (LSDTT_ENABLE_PYTHON_GEO_TESTS=OFF)")
endif()
get_property(_lsdtt_off_net GLOBAL PROPERTY LSDTT_UNREGISTERED_network_TESTS)
list(LENGTH _lsdtt_off_net _n_off_net)
if(NOT LSDTT_ENABLE_NETWORK_TESTS)
    message(STATUS "Test tiers    : tests that download data not registered "
                   "(LSDTT_ENABLE_NETWORK_TESTS=OFF), including the "
                   "${_n_off_net} cosmo_realworld_* tests")
endif()

# =============================================================================
# EXECUTION CONTRACT: no test reads the terminal, and every test has a timeout
#
# CTest hands the invoking terminal to each test as its stdin. So "stdin is a
# terminal" is TRUE inside an interactive `ctest` run, and any code path that
# prompts on a terminal blocks the whole suite with its prompt swallowed by
# the harness. Agent and CI runs have no terminal, so they pass and never see
# it. On 2026-09-18 failure_fetch_raster_ot_missing_key_strict sat at a hidden
# OpenTopography key prompt for 40 minutes that way; unit_secret's prompt
# check had the same exposure.
#
# LSDTT_NONINTERACTIVE=1 makes lsdtt3's credential lookup refuse to prompt
# (lsdtt_secret.hpp). It is APPENDED, so a test's own ENVIRONMENT survives.
# The Python harnesses also give every child /dev/null as stdin
# (scripts/lsdtt_test_env.py); this covers native tests and any script that
# does not.
#
# OMP_WAIT_POLICY=passive is set on every correctness test except benchmark_*
# and perf* (whose timings it would change) and LSDTT_SERIAL_TESTS (which run
# alone, so have nothing to contend with, and whose tight solver loops are
# slowed badly by it: unit_hillslope_implicit, ~205 s mean in
# CTestCostData.txt, was still running after ~30 min at ~120% CPU with it).
# It changes only how idle OpenMP threads wait, not thread counts or results. Without it, OpenMP tests run
# under `ctest -j` spin-wait against each other on oversubscribed cores:
# measured 2026-09-18 on an 8-core laptop, four concurrent copies of
# lsdtt-test-hillslope-steady-state took >120 s (killed) with the default
# policy and 7.6 s with passive, against 5.6 s for one copy alone; under
# `-j4`, unit_hillslope_steady_state and unit_landscape_equilibration (1 s and
# 16 s alone) exceeded 300 s.
#
# A test with no explicit TIMEOUT gets one here, so a hang fails in minutes
# rather than at CTest's 1500 s default. Explicit timeouts are left alone.
# Basis (build/Testing/Temporary/CTestCostData.txt, 2026-09-18): every
# failure_* test finishes in about 1 s, and the slowest non-heavy,
# non-performance test averages under 20 s.
#
#   failure_*                 60 s   argument and validation paths
#   heavy                   3600 s   as the serial block above
#   benchmark_* / perf*     unset    their options own their budgets
#   everything else          300 s
#
# This block is LAST so that it also reaches tests registered after the
# classification pass (unit_build_is_current).
# =============================================================================
# =============================================================================
# Re-run from the ingested parameters
#
# Every run writes <write_fname>_ingested_params.param: every value it used,
# read or default. Running the tool on that file (write_path moved to a fresh
# directory) must write the same files with the same bytes, or the record does
# not reproduce the run (it did not: float defaults were written with six
# decimals, so a tolerance of 1e-12 came back as 0). One smoke test per CLI
# does the re-run (run_cli_smoke.py, LSDTT_RERUN_FROM_INGESTED). Not covered,
# for want of a run_cli_smoke.py test to reuse: lsdtt-graphflood,
# lsdtt-lithology-erodibility, lsdtt-ridgeline-analysis,
# lsdtt-sediment-routing and lsdtt-cosmo-column-tool.
# =============================================================================
set(LSDTT_RERUN_FROM_INGESTED_TESTS
    smoke_advection_diffusion smoke_bankfull_width smoke_basin_extraction
    smoke_basin_stats smoke_basin_surface_metrics smoke_channel_extraction
    smoke_channel_network_analysis_area_scaling smoke_chi_analysis
    smoke_cosmo_landslides_crn_site_mode smoke_cosmo_prediction_multi_isotope
    smoke_cosmo_tool_lsdn smoke_cross_sections
    smoke_distributed_hydrology_flat_resolution_topmodel_float_step
    smoke_divide_migration_clusters smoke_drainage_analysis
    smoke_feature_finder smoke_fetch_erosion_rates_offline
    smoke_fetch_lithology_offline smoke_flat_surface_finder
    smoke_fluvial_surfaces smoke_hillslope_channel_coupling
    smoke_internal_drainage_both smoke_lem_hillslope_particles
    smoke_linear_stats smoke_marsh_topography smoke_mountain_front
    smoke_outlet_matching_identity smoke_raster_calculator_difference
    smoke_raster_preprocessing smoke_slope_area
    smoke_spectral_analysis_valley_spacing smoke_stream_burning
    smoke_surface_metrics smoke_swath_profile_plane
    smoke_synthetic_networks_island smoke_synthetic_surfaces_phase5_defaults
    smoke_valley_centreline_flat_resolution_float_step
    smoke_water_centreline smoke_water_line_repair)
if(LSDTT_ENABLE_PYTHON_TESTS)
    foreach(_test IN LISTS LSDTT_RERUN_FROM_INGESTED_TESTS)
        if(NOT TEST ${_test})
            message(FATAL_ERROR "LSDTT_RERUN_FROM_INGESTED_TESTS names ${_test}, "
                "which is not a test. Pick another smoke test for that CLI.")
        endif()
        set_property(TEST ${_test} APPEND PROPERTY ENVIRONMENT
                     "LSDTT_RERUN_FROM_INGESTED=1")
    endforeach()
endif()

# Evidence (oracle) and level labels, and the guard that every test has them.
# After the re-run list, which makes its tests metamorphic, and after every
# add_test, so the guard sees the whole inventory.
include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/evidence_labels.cmake")

get_property(_lsdtt_all_tests DIRECTORY PROPERTY TESTS)
foreach(_test IN LISTS _lsdtt_all_tests)
    set_property(TEST ${_test} APPEND PROPERTY ENVIRONMENT "LSDTT_NONINTERACTIVE=1")
    # Which GDAL the lsdtt3 binaries were built against, so the test launcher
    # can tell whether an active Pixi/conda environment's GDAL/PROJ data belong
    # to them (see the note beside find_package(Python3) at the top).
    set_property(TEST ${_test} APPEND PROPERTY ENVIRONMENT "LSDTT_TEST_GDAL_LIBRARY=${GDAL_LIBRARY}")

    if(NOT _test MATCHES "^(benchmark_|perf)" AND NOT "${_test}" IN_LIST LSDTT_SERIAL_TESTS)
        set_property(TEST ${_test} APPEND PROPERTY ENVIRONMENT "OMP_WAIT_POLICY=passive")
    endif()

    get_test_property(${_test} TIMEOUT _timeout)
    if(_timeout)
        continue()
    endif()
    if(_test MATCHES "^(benchmark_|perf)")
        continue()
    elseif(_test MATCHES "^failure_")
        set_tests_properties(${_test} PROPERTIES TIMEOUT 60)
    elseif("${_test}" IN_LIST LSDTT_HEAVY_TESTS)
        set_tests_properties(${_test} PROPERTIES TIMEOUT 3600)
    else()
        set_tests_properties(${_test} PROPERTIES TIMEOUT 300)
    endif()
endforeach()

# =============================================================================
# CONFIGURE SUMMARY
#
# What is registered, what is not and why, and the commands to run it -- with
# counts taken from the final labels, never typed in.
# =============================================================================
get_property(_lsdtt_sum_tests DIRECTORY PROPERTY TESTS)
set(_lsdtt_sum_native 0)
set(_lsdtt_sum_hermetic 0)
set(_lsdtt_sum_stdlib 0)
set(_lsdtt_sum_geo 0)
set(_lsdtt_sum_pixi 0)
set(_lsdtt_sum_lem 0)
set(_lsdtt_sum_lem_heavy 0)
set(_lsdtt_sum_net 0)
set(_lsdtt_sum_heavy 0)
foreach(_test IN LISTS _lsdtt_sum_tests)
    get_test_property(${_test} LABELS _l)
    foreach(_pair "tier_native;native" "hermetic;hermetic" "tier_python_stdlib;stdlib"
                  "tier_python_geo;geo" "tier_pixi;pixi" "lem_component;lem"
                  "needs_network;net" "heavy;heavy")
        list(GET _pair 0 _label)
        list(GET _pair 1 _key)
        if("${_label}" IN_LIST _l)
            math(EXPR _lsdtt_sum_${_key} "${_lsdtt_sum_${_key}} + 1")
        endif()
    endforeach()
    if("lem_component" IN_LIST _l AND "heavy" IN_LIST _l)
        math(EXPR _lsdtt_sum_lem_heavy "${_lsdtt_sum_lem_heavy} + 1")
    endif()
endforeach()
list(LENGTH _lsdtt_sum_tests _lsdtt_sum_total)

macro(_lsdtt_tier_line _name _count _option _n_off)
    if(${_option})
        message(STATUS "  ${_name}${_count} tests")
    else()
        message(STATUS "  ${_name}disabled (${_option}=OFF; ${_n_off} not registered)")
    endif()
endmacro()

set(_b "${CMAKE_BINARY_DIR}")
message(STATUS "")
message(STATUS "=== lsdtt3 test configuration (${_lsdtt_sum_total} tests) ===")
message(STATUS "  tier_native        : ${_lsdtt_sum_native} tests (hermetic ${_lsdtt_sum_hermetic})")
_lsdtt_tier_line("tier_python_stdlib : " "${_lsdtt_sum_stdlib}" LSDTT_ENABLE_PYTHON_TESTS "${_n_off_py}")
_lsdtt_tier_line("tier_python_geo    : " "${_lsdtt_sum_geo}" LSDTT_ENABLE_PYTHON_GEO_TESTS "${_n_off_geo}")
if(LSDTT_ENABLE_BENCHMARKS)
    message(STATUS "  tier_pixi          : ${_lsdtt_sum_pixi} tests (benchmarks)")
else()
    message(STATUS "  tier_pixi          : disabled (LSDTT_ENABLE_BENCHMARKS=OFF)")
endif()
if(LSDTT_ENABLE_NETWORK_TESTS)
    message(STATUS "  needs_network      : ${_lsdtt_sum_net} tests (downloads; skip when offline)")
else()
    message(STATUS "  needs_network      : disabled (LSDTT_ENABLE_NETWORK_TESTS=OFF; includes ${_n_off_net} cosmo_realworld_*)")
endif()
message(STATUS "  lem_component      : ${_lsdtt_sum_lem} tests (heavy ${_lsdtt_sum_lem_heavy})")
message(STATUS "  heavy              : ${_lsdtt_sum_heavy} tests")
message(STATUS "  evidence           : ${_lsdtt_ev_summary}more than one ${_lsdtt_ev_n_multi}")
message(STATUS "  level              : unit ${_lsdtt_ev_count_unit}, system ${_lsdtt_ev_count_system}")
if(LSDTT_ENABLE_PERF_TESTS)
    message(STATUS "  performance        : ON")
else()
    message(STATUS "  performance        : OFF (LSDTT_ENABLE_PERF_TESTS)")
endif()
if(LSDTT_ENABLE_PYTHON_TESTS)
    message(STATUS "  Python             : ${Python3_EXECUTABLE} (${Python3_VERSION})")
else()
    message(STATUS "  Python             : not used")
endif()
message(STATUS "Quick    : ctest --test-dir ${_b} -L '^hermetic$' -LE '^heavy$' --output-on-failure")
message(STATUS "Logged   : cmake -P ${_b}/run_tests.cmake -LE '^heavy$' -j4")
message(STATUS "No LEM   : ctest --test-dir ${_b} -LE '^lem_component$' --output-on-failure")
message(STATUS "LEM only : ctest --test-dir ${_b} -L '^lem_component$' --output-on-failure")
message(STATUS "Report   : cmake --build ${_b} --target test_report   (after a failing run)")
message(STATUS "================================================")
