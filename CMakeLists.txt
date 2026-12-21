cmake_minimum_required(VERSION 3.15)
project(lsdtt3 VERSION 0.11.1 LANGUAGES CXX)

include(CTest)

# =============================================================================
# Full package version string (release vs development build)
# =============================================================================
# A build made exactly on the matching release tag (v<PROJECT_VERSION>)
# reports the plain version. Any other build reports a -dev version plus
# the git describe string (last tag, commits since, commit hash, -dirty).
# Captured at configure time: rerun cmake to refresh after new commits.
set(LSDTT3_FULL_VERSION "${PROJECT_VERSION}")
find_package(Git QUIET)
if(GIT_EXECUTABLE AND EXISTS "${CMAKE_SOURCE_DIR}/.git")
    execute_process(
        COMMAND "${GIT_EXECUTABLE}" describe --tags --dirty --always
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        RESULT_VARIABLE LSDTT3_GIT_RC
        OUTPUT_VARIABLE LSDTT3_GIT_DESCRIBE
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
    if(LSDTT3_GIT_RC EQUAL 0 AND NOT LSDTT3_GIT_DESCRIBE STREQUAL "v${PROJECT_VERSION}")
        set(LSDTT3_FULL_VERSION "${PROJECT_VERSION}-dev, git ${LSDTT3_GIT_DESCRIBE}")
    endif()
endif()
message(STATUS "lsdtt3 package version: ${LSDTT3_FULL_VERSION}")

# =============================================================================
# C++ standard
# =============================================================================
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# =============================================================================
# Build type default
# =============================================================================
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# =============================================================================
# Compiler warnings - all targets inherit these
# =============================================================================
if(MSVC)
    add_compile_definitions(
        _USE_MATH_DEFINES
        _CRT_SECURE_NO_WARNINGS  # getenv etc.: portable C, not the _s variants
        NOMINMAX                 # stop <windows.h> defining min/max macros
    )
    add_compile_options(
        /W4
        /wd4100              # unreferenced formal parameter
        /wd4189              # local variable initialized but not referenced
        /wd4244              # double -> float / int narrowing: deliberate in
                             # this code (float rasters); GCC and Clang do not
                             # warn on it at -Wall -Wextra either
    )
else()
    add_compile_options(
        -Wall
        -Wextra
        -Wpedantic
    )
endif()

# =============================================================================
# Options
# =============================================================================
option(LSDTT_GPU "Build GPU backends (requires CUDA)" OFF)

# =============================================================================
# Required: GDAL
# =============================================================================
find_package(GDAL REQUIRED)
if(NOT GDAL_FOUND)
    message(FATAL_ERROR "GDAL not found. Install libgdal-dev and try again.")
endif()
# -----------------------------------------------------------------------------
# GDAL headers and library MUST come from the same installation.
#
# CMake's FindGDAL locates the headers and the library in separate searches.
# With a conda environment active (needed on some machines for Eigen), those
# searches can land in DIFFERENT installations: seen on forth01 as
# GDAL_INCLUDE_DIR=/usr/include/gdal but GDAL_LIBRARY=<env>/lib/libgdal.so.
# Everything then compiles against one GDAL's headers and fails to LINK against
# the other's library, with undefined references to functions whose signatures
# changed between versions (GDALDataset::GetRasterXSize(),
# OGRCoordinateTransformation::Transform(int, ...)). The same mix also puts the
# env's lib/ on every target's runtime path, which is what produces the
# "Cannot generate a safe runtime search path ... libgomp.so.1" warnings.
#
# The code compiles against the headers, so the headers win: if the library is
# from a different prefix, the library next to the headers is used instead.
# This also repairs a build directory whose cache already holds the mix.
# -----------------------------------------------------------------------------
function(lsdtt_install_prefix_of path out_var)
    # <prefix>/include/gdal, <prefix>/include, <prefix>/lib[64][/<triplet>]/x
    get_filename_component(_p "${path}" REALPATH)
    if(NOT IS_DIRECTORY "${_p}")
        get_filename_component(_p "${_p}" DIRECTORY)
    endif()
    string(REGEX REPLACE "/(include/gdal|include|lib64|lib(/[^/]+-[^/]+-[^/]+)?|Library/(include|lib))$" "" _p "${_p}")
    set(${out_var} "${_p}" PARENT_SCOPE)
endfunction()

if(GDAL_INCLUDE_DIR AND GDAL_LIBRARY AND NOT WIN32)
    lsdtt_install_prefix_of("${GDAL_INCLUDE_DIR}" _lsdtt_gdal_inc_prefix)
    lsdtt_install_prefix_of("${GDAL_LIBRARY}"     _lsdtt_gdal_lib_prefix)
    if(NOT _lsdtt_gdal_inc_prefix STREQUAL _lsdtt_gdal_lib_prefix)
        unset(_lsdtt_gdal_matching_lib CACHE)
        find_library(_lsdtt_gdal_matching_lib
            NAMES gdal
            PATHS "${_lsdtt_gdal_inc_prefix}/lib/${CMAKE_LIBRARY_ARCHITECTURE}"
                  "${_lsdtt_gdal_inc_prefix}/lib64"
                  "${_lsdtt_gdal_inc_prefix}/lib"
            NO_DEFAULT_PATH)
        if(_lsdtt_gdal_matching_lib)
            message(STATUS
                "GDAL headers are from ${_lsdtt_gdal_inc_prefix} but the library "
                "found was ${GDAL_LIBRARY}; using ${_lsdtt_gdal_matching_lib} so "
                "headers and library match")
            set(GDAL_LIBRARY "${_lsdtt_gdal_matching_lib}" CACHE FILEPATH
                "GDAL library (matched to GDAL_INCLUDE_DIR)" FORCE)
            set(GDAL_LIBRARIES "${_lsdtt_gdal_matching_lib}")
            if(TARGET GDAL::GDAL)
                set_target_properties(GDAL::GDAL PROPERTIES
                    IMPORTED_LOCATION "${_lsdtt_gdal_matching_lib}")
            endif()
        else()
            message(FATAL_ERROR
                "GDAL headers (${GDAL_INCLUDE_DIR}) and GDAL library "
                "(${GDAL_LIBRARY}) come from different installations, and no "
                "libgdal was found next to the headers under "
                "${_lsdtt_gdal_inc_prefix}. Mixing them fails at link time. "
                "Point both at one installation, e.g. "
                "-DGDAL_INCLUDE_DIR=<prefix>/include -DGDAL_LIBRARY=<prefix>/lib/libgdal.so")
        endif()
        unset(_lsdtt_gdal_matching_lib CACHE)
    endif()
endif()

message(STATUS "GDAL version : ${GDAL_VERSION}")
message(STATUS "GDAL include : ${GDAL_INCLUDE_DIRS}")
message(STATUS "GDAL libs    : ${GDAL_LIBRARIES}")

# gdal_utils.h (needed by lsdtt_raster_reproject for GDALWarpAppOptions)
# is part of the standard GDAL dev package but lives in a subdirectory on
# some distributions.  Add the GDAL include path; CMake's GDAL finder
# already puts it in GDAL_INCLUDE_DIRS.

# =============================================================================
# Optional: OpenMP
# =============================================================================
option(LSDTT_OPENMP "Build with OpenMP parallelism" ON)
set(LSDTT_HAS_OPENMP OFF)

if(LSDTT_OPENMP)
    # Apple Clang + keg-only Homebrew libomp: point FindOpenMP at the keg first.
    include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/lsdtt_homebrew_openmp.cmake")
    find_package(OpenMP)
    if(OpenMP_CXX_FOUND)
        set(LSDTT_HAS_OPENMP ON)
        message(STATUS "OpenMP found - parallel CPU operations enabled")

        # MSVC's plain /openmp switch selects OpenMP 2.0 (2002), which rejects
        # unsigned loop indices, silently ignores `collapse`, and has no
        # min/max reductions - all of which this codebase uses. The build will
        # fail with C3016 / C4849 / C7660. Say so at configure time rather than
        # leaving it to be discovered a hundred objects into the compile.
        if(MSVC)
            message(WARNING
                "MSVC defaults to OpenMP 2.0, which cannot compile this "
                "codebase (C3016 unsigned index, C4849 collapse ignored, "
                "C7660 min/max reduction).\n"
                "  Configure with -DLSDTT_OPENMP=OFF for a single-threaded "
                "build (recommended for the QGIS bundle), or arrange for "
                "/openmp:llvm - note that switches the runtime DLL from "
                "vcomp140 to libomp140, which the packaging script does not "
                "yet bundle.")
        endif()
    else()
        message(WARNING "OpenMP not found - CPU operations will be single-threaded")
    endif()
else()
    message(STATUS "OpenMP disabled (LSDTT_OPENMP=OFF) - CPU operations will be single-threaded")
endif()

# =============================================================================
# Optional: FFTW3 (double, non-threaded)
#
# Two discovery paths:
# 1) CMake config package (vcpkg, some Linux distros): provides the imported
#    target FFTW3::fftw3. This is the path used by the Windows/vcpkg build.
# 2) pkg-config (typical Linux apt install of libfftw3-dev; Homebrew fftw).
#    Linked through the IMPORTED_TARGET, which carries the full library path.
#    The bare FFTW3_LIBRARIES list holds only "fftw3" with no -L, which links
#    on Linux (/usr/lib is a default search path) but not on Apple Silicon,
#    where Homebrew's /opt/homebrew/lib is not.
# =============================================================================
set(LSDTT_HAS_FFTW OFF)
set(LSDTT_FFTW_TARGET "")
find_package(FFTW3 CONFIG QUIET)
if(FFTW3_FOUND AND TARGET FFTW3::fftw3)
    set(LSDTT_HAS_FFTW ON)
    set(LSDTT_FFTW_TARGET FFTW3::fftw3)
    message(STATUS "FFTW3 found (CMake config) - spectral analysis enabled")
else()
    find_package(PkgConfig)
    if(PkgConfig_FOUND)
        pkg_check_modules(FFTW3 IMPORTED_TARGET fftw3)
        if(FFTW3_FOUND)
            set(LSDTT_HAS_FFTW ON)
            set(LSDTT_FFTW_TARGET PkgConfig::FFTW3)
            message(STATUS "FFTW3 found (pkg-config) - spectral analysis enabled")
        endif()
    endif()
endif()
if(NOT LSDTT_HAS_FFTW)
    message(WARNING "FFTW3 not found - spectral analysis will throw at runtime")
endif()

# =============================================================================
# Optional: netCDF-C (required by lsdtt_crn_parameters ERA40 / paleomagnetic)
# =============================================================================
set(LSDTT_HAS_NETCDF OFF)
find_path(NETCDF_INCLUDE_DIR NAMES netcdf.h)
find_library(NETCDF_LIBRARY  NAMES netcdf)
if(NETCDF_INCLUDE_DIR AND NETCDF_LIBRARY)
    set(LSDTT_HAS_NETCDF ON)
    message(STATUS "netCDF-C found: ${NETCDF_LIBRARY} - ERA40 / paleomagnetic correction enabled")
else()
    message(STATUS "netCDF-C not found - ERA40 atmosphere and paleomagnetic correction disabled")
endif()

# =============================================================================
# Optional: Eigen3 (required by lsdtt_chi_ksn_inversion_cpu)
# =============================================================================
option(LSDTT_EIGEN "Build Eigen-based inversion and sparse linear-algebra routines" ON)
set(LSDTT_HAS_EIGEN OFF)

if(LSDTT_EIGEN)
    find_package(Eigen3 QUIET NO_MODULE)
    if(Eigen3_FOUND)
        set(LSDTT_HAS_EIGEN ON)
        message(STATUS "Eigen3 found - chi ksn inversion enabled")
    else()
        message(WARNING "Eigen3 not found - lsdtt_chi_ksn_inversion_cpu will not be built "
                        "(install libeigen3-dev or pass -DLSDTT_EIGEN=OFF to silence)")
    endif()
endif()




# =============================================================================
# Optional: CUDA
# =============================================================================
if(LSDTT_GPU)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    message(STATUS "CUDA toolkit: ${CUDAToolkit_VERSION}")
endif()

# =============================================================================
# lsdtt3_core  (static library)
#
# Abstract interfaces, factories, shared types, I/O.
# Depends only on GDAL.  No CPU arrays.  No CUDA.
# =============================================================================
set(LSDTT3_CORE_SOURCES
    src/core/lsdtt_gdal_init.cpp
    src/core/lsdtt_proj_grid_check.cpp
    src/core/lsdtt_pixel_type.cpp
    src/core/lsdtt_raster_meta.cpp
    src/core/lsdtt_raster_base.cpp
    src/core/lsdtt_data_loader.cpp
    src/core/lsdtt_backend_factory.cpp
    src/core/lsdtt_param_parser.cpp
    src/core/lsdtt_run_record.cpp
    src/core/lsdtt_crs_suggest.cpp
    src/core/lsdtt_oblique_frame.cpp
    src/core/lsdtt_rotation_frame_file.cpp
    src/core/lsdtt_true_north.cpp
    src/core/lsdtt_raster_reproject.cpp
    src/core/lsdtt_vector_utils.cpp
    src/core/lsdtt_raster_warp.cpp
    src/core/lsdtt_raster_fetch.cpp
    src/core/lsdtt_http_fetch.cpp
    src/core/lsdtt_macrostrat_fetch.cpp
    src/core/lsdtt_octopus_fetch.cpp
    src/core/lsdtt_river_line_fetch.cpp
    src/core/lsdtt_secret.cpp
    src/core/lsdtt_point_input.cpp
    src/core/lsdtt_point_attribute_output.cpp
    src/core/lsdtt_outlet_bounds_discovery.cpp
    src/core/lsdtt_coastal_mask.cpp
    src/core/lsdtt_dem_grouping.cpp
    src/core/lsdtt_csv_table.cpp
    src/core/lsdtt_channel_attribute_input.cpp
    src/core/lsdtt_channel_network_ingest.cpp
    src/core/lsdtt_vertical_datum.cpp
    src/core/lsdtt_distributed_hydrology_forcing.cpp
    src/core/lsdtt_stat_csv.cpp
    src/core/lsdtt_outlet_clusters.cpp
    src/core/lsdtt_common_parameters.cpp
)

add_library(lsdtt3_core STATIC ${LSDTT3_CORE_SOURCES})

target_compile_definitions(lsdtt3_core
    PRIVATE
        LSDTT3_VERSION="${LSDTT3_FULL_VERSION}"
)

target_include_directories(lsdtt3_core
    PUBLIC
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/src/core
        ${GDAL_INCLUDE_DIRS}
)

target_link_libraries(lsdtt3_core
    PUBLIC
        ${GDAL_LIBRARIES}
)

# The PROJ C API, for the grid-availability warning only
# (src/core/lsdtt_proj_grid_check). Everything else goes through GDAL. Only the
# PROJ beside GDAL's own library is used (see the helper); otherwise the check
# is compiled out and `-v` says so.
include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/lsdtt_find_proj_api.cmake")
if(LSDTT_PROJ_API_FOUND)
    target_include_directories(lsdtt3_core PRIVATE ${LSDTT_PROJ_INCLUDE_DIR})
    target_link_libraries(lsdtt3_core PUBLIC ${LSDTT_PROJ_LIBRARY})
    target_compile_definitions(lsdtt3_core PRIVATE LSDTT_HAS_PROJ_API=1)
endif()

# =============================================================================
# lsdtt3_utils  (static library)
#
# Generic mathematical / utility code that is not GDAL-specific and not tied
# to a particular backend implementation.
# Header-only utilities in src/utils/ remain header-only; only compiled utility
# sources are listed here.
# =============================================================================
set(LSDTT3_UTILS_SOURCES
    src/utils/lsdtt_statistics.cpp
    src/utils/lsdtt_histogram.cpp
    src/utils/lsdtt_statistical_tests.cpp
    src/utils/lsdtt_distributions.cpp
    src/utils/lsdtt_scaling_fit.cpp
    src/utils/lsdtt_splines.cpp
    src/utils/lsdtt_regression.cpp
    src/utils/lsdtt_binary_array2d_tracing.cpp
    src/utils/lsdtt_signal1d.cpp
    src/utils/lsdtt_natural_breaks.cpp
    src/utils/lsdtt_threshold_selection.cpp
    src/utils/lsdtt_sensitivity.cpp
    src/utils/lsdtt_image_filters.cpp
)

add_library(lsdtt3_utils STATIC ${LSDTT3_UTILS_SOURCES})

# The explicit finite-volume kernel takes a square root on every face; without
# this, setting errno for a negative argument (impossible there) stops the loop
# from being vectorised. Contraction off keeps its fluxes identical across CPUs.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set_source_files_properties(
        src/cpu/lsdtt_hillslope_explicit_fv_kernel_cpu.cpp
        PROPERTIES COMPILE_OPTIONS "-fno-math-errno;-ffp-contract=off")
endif()

# The image-filter primitives reproduce OpenCV's float32 accumulation order bit
# for bit, and least-cost breaching reproduces Whitebox's f64 arithmetic (Rust
# never contracts). Compilers that target hardware with FMA (e.g. Apple
# Silicon) may otherwise fuse a*b+c into one instruction and change the rounding.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set_source_files_properties(
        src/utils/lsdtt_image_filters.cpp
        src/cpu/lsdtt_raster_image_ops_cpu.cpp
        src/cpu/lsdtt_raster_breach_least_cost_cpu.cpp
        PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
endif()

target_include_directories(lsdtt3_utils
    PUBLIC
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/src/utils
)


# =============================================================================
# lsdtt3_cpu  (static library)
#
# All CPU-side implementations.
# Depends on lsdtt3_core, OpenMP (optional), FFTW (optional).
# =============================================================================
set(LSDTT3_CPU_SOURCES
    src/cpu/lsdtt_hillslope_peclet_cpu.cpp
    src/cpu/lsdtt_hillslope_length_search_cpu.cpp
    src/cpu/lsdtt_usgs_elevation.cpp
    src/cpu/lsdtt_raster_cpu.cpp
    src/cpu/lsdtt_raster_algebra.cpp
    src/cpu/lsdtt_raster_resampling_cpu.cpp
    src/cpu/lsdtt_raster_hierarchy_cpu.cpp
    src/cpu/lsdtt_raster_coregistration_cpu.cpp
    src/cpu/lsdtt_raster_sampling_cpu.cpp
    src/cpu/lsdtt_raster_surface_metrics_cpu.cpp
    src/cpu/lsdtt_surface_texture_cpu.cpp
    src/cpu/lsdtt_raster_surface_fitting_cpu.cpp
    src/cpu/lsdtt_raster_flow_preprocessing_cpu.cpp
    src/cpu/lsdtt_raster_breach_least_cost_cpu.cpp
    src/cpu/lsdtt_raster_flat_resolution_cpu.cpp
    src/cpu/lsdtt_fill_flat_resolution_reporting_cpu.cpp
    src/cpu/lsdtt_raster_nodata_filling_cpu.cpp
    src/cpu/lsdtt_raster_fetch_void_fill_cpu.cpp
    src/cpu/lsdtt_raster_spectral_cpu.cpp
    src/cpu/lsdtt_holder_exponent_cpu.cpp
    src/cpu/lsdtt_holder_hypsometry_cpu.cpp
    src/cpu/lsdtt_raster_synthetic_surfaces_cpu.cpp
    src/cpu/lsdtt_synthetic_network_cpu.cpp
    src/cpu/lsdtt_synthetic_domain_cpu.cpp
    src/cpu/lsdtt_flowinfo_cpu.cpp
    src/cpu/lsdtt_arcmap_d8_cpu.cpp
    src/cpu/lsdtt_flow_base.cpp
    src/cpu/lsdtt_junction_network_cpu.cpp
    src/cpu/lsdtt_junction_network_base.cpp
    src/cpu/lsdtt_raster_feature_finder_cpu.cpp
    src/cpu/lsdtt_mountain_front_cpu.cpp
    src/cpu/lsdtt_depression_hierarchy_cpu.cpp
    src/cpu/lsdtt_internal_drainage_cpu.cpp
    src/cpu/lsdtt_fill_spill_merge_cpu.cpp
    src/cpu/lsdtt_flow_snapping_cpu.cpp
    src/cpu/lsdtt_outlet_basin_verification_cpu.cpp
    src/cpu/lsdtt_channel_scope_cpu.cpp
    src/cpu/lsdtt_flat_surface_channel_classify_cpu.cpp
    src/cpu/lsdtt_floodplain_thresholds_cpu.cpp
    src/cpu/lsdtt_valley_centreline_cpu.cpp
    src/cpu/lsdtt_valley_cross_sections_cpu.cpp
    src/cpu/lsdtt_valley_width_network_cpu.cpp
    src/cpu/lsdtt_valley_relative_elevation_cpu.cpp
    src/cpu/lsdtt_valley_terrace_profile_cpu.cpp
    src/cpu/lsdtt_perimeter_sources_cpu.cpp
    src/cpu/lsdtt_basin_cpu.cpp
    src/cpu/lsdtt_junction_basin_cpu.cpp
    src/cpu/lsdtt_junction_basin_manager_cpu.cpp
    src/cpu/lsdtt_zero_order_basin_manager_cpu.cpp
    src/cpu/lsdtt_basin_outline_cpu.cpp
    src/cpu/lsdtt_basin_outline_metrics_cpu.cpp
    src/cpu/lsdtt_basin_stats_cpu.cpp
    src/cpu/lsdtt_outlet_resolution_cpu.cpp
    src/cpu/lsdtt_flat_surface_finder.cpp
    src/cpu/lsdtt_slope_break_finder_cpu.cpp
    src/cpu/lsdtt_flat_surface_plane_analysis.cpp
    src/cpu/lsdtt_reference_field_ladder_cpu.cpp
    src/cpu/lsdtt_vector_rasterise_cpu.cpp
    src/cpu/lsdtt_sti_cpu.cpp
    src/cpu/lsdtt_wetness_index_cpu.cpp
    src/cpu/lsdtt_hydro_velocity_field_cpu.cpp
    src/cpu/lsdtt_topmodel_cpu.cpp
    src/cpu/lsdtt_topmodel_dynamic_cpu.cpp
    src/cpu/lsdtt_infiltration_excess_cpu.cpp
    src/cpu/lsdtt_landcover_scenario_cpu.cpp
    src/cpu/lsdtt_hydro_roughness_cpu.cpp
    src/cpu/lsdtt_canopy_interception_cpu.cpp
    src/cpu/lsdtt_hydro_routing_cpu.cpp
    src/cpu/lsdtt_hype_parameters.cpp
    src/cpu/lsdtt_hype_column_cpu.cpp
    src/cpu/lsdtt_hype_routing_cpu.cpp
    src/cpu/lsdtt_hype_model_cpu.cpp
    src/cpu/lsdtt_hype_raster_setup_cpu.cpp
    src/cpu/lsdtt_subbasin_partition_cpu.cpp
    src/cpu/lsdtt_channel_extent_cpu.cpp
    src/cpu/lsdtt_proximity_cpu.cpp
    src/cpu/lsdtt_swath_cpu.cpp
    src/cpu/lsdtt_streamlines_cpu.cpp
    src/cpu/lsdtt_flowgraph_cpu.cpp
    src/cpu/lsdtt_raster_vectorise_cpu.cpp
    src/cpu/lsdtt_raster_mosaic_cpu.cpp
    src/cpu/lsdtt_connectivity_cpu.cpp
    src/cpu/lsdtt_hydraulic_graph_cpu.cpp
    src/cpu/lsdtt_graphflood_optimised_cpu.cpp
    src/cpu/lsdtt_chi_extraction_cpu.cpp
    src/cpu/lsdtt_chi_network_analysis_cpu.cpp
    src/cpu/lsdtt_chi_knickpoints_cpu.cpp
    src/cpu/lsdtt_chi_step_changes_cpu.cpp
    src/cpu/lsdtt_channel_gradient_cpu.cpp
    src/cpu/lsdtt_slope_area_cpu.cpp
    src/cpu/lsdtt_slope_stability_sinmap_cpu.cpp
    src/cpu/lsdtt_slope_stability_rupture_cpu.cpp
    src/cpu/lsdtt_slope_stability_catalogue_cpu.cpp
    src/cpu/lsdtt_slope_stability_dem_change_cpu.cpp
    src/cpu/lsdtt_slope_stability_hazard_area_cpu.cpp
    src/cpu/lsdtt_slope_stability_scar_drape_cpu.cpp
    src/cpu/lsdtt_slope_stability_slip_surface_cpu.cpp
    src/cpu/lsdtt_slope_stability_columns_cpu.cpp
    src/cpu/lsdtt_groundwater_dupuit_cpu.cpp
    src/cpu/lsdtt_hillslope_channel_tagging_cpu.cpp
    src/cpu/lsdtt_channel_point_attributes_cpu.cpp
    src/cpu/lsdtt_sea_mask_cpu.cpp
    src/cpu/lsdtt_chi_disorder_cpu.cpp
    src/cpu/lsdtt_chi_data_maps_cpu.cpp
    src/cpu/lsdtt_channel_network_analysis_cpu.cpp
    src/cpu/lsdtt_channel_bearing_statistics_cpu.cpp
    src/cpu/lsdtt_channel_network_grouping_cpu.cpp
    src/cpu/lsdtt_strahler_tokunaga_analysis_cpu.cpp
    src/cpu/lsdtt_raster_skeleton_graph_cpu.cpp
    src/cpu/lsdtt_raster_binary_mask_vectorise_cpu.cpp
    src/cpu/lsdtt_raster_binary_mask_cpu.cpp
    src/cpu/lsdtt_raster_linear_features_cpu.cpp
    src/cpu/lsdtt_raster_image_ops_cpu.cpp
    src/cpu/lsdtt_burn_streams_cpu.cpp
    src/cpu/lsdtt_least_cost_path.cpp
    src/cpu/lsdtt_terrace_edge_tracer_cpu.cpp
    src/cpu/lsdtt_riser_finder_cpu.cpp
    src/cpu/lsdtt_surface_method_comparison_cpu.cpp
    src/cpu/lsdtt_surface_training_cpu.cpp
    src/cpu/lsdtt_surface_level_clustering_cpu.cpp
    src/cpu/lsdtt_raster_contours_cpu.cpp
    src/cpu/lsdtt_labelled_raster_stats_cpu.cpp
    src/cpu/lsdtt_cross_sections_cpu.cpp
    src/cpu/lsdtt_crn_parameters.cpp
    src/cpu/lsdtt_crn_column.cpp
    src/cpu/lsdtt_crn_diagnostics.cpp
    src/cpu/lsdtt_cosmo_raster_cpu.cpp
    src/cpu/lsdtt_cosmo_site_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_detectability_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_stratigraphy_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_network_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_reach_capacity_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_active_layer_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_scenario_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_well_mixed_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_hollow_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_benda_dunne_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_benda_dunne_routing_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_event_fill_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_grain_history_cpu.cpp
    src/cpu/lsdtt_cosmo_storage_attribution_cpu.cpp
    src/cpu/lsdtt_cronus_v3_input.cpp
    src/cpu/lsdtt_landslide_size_cpu.cpp
    src/cpu/lsdtt_landslide_placement_cpu.cpp
    src/cpu/lsdtt_landslide_event_cpu.cpp
    src/cpu/lsdtt_landslide_crn_cpu.cpp
    src/cpu/lsdtt_step_change_cpu.cpp
    src/cpu/lsdtt_critical_slope_cpu.cpp
    src/cpu/lsdtt_hilltop_flow_routing_cpu.cpp
    src/cpu/lsdtt_quartz_fertility_cpu.cpp
    src/cpu/lsdtt_niemi_ensemble_cpu.cpp
    src/cpu/lsdtt_vector_to_junction_network.cpp
    src/cpu/lsdtt_vector_ops_cpu.cpp
    src/cpu/lsdtt_river_line_prepare_cpu.cpp
    src/cpu/lsdtt_burn_corridor_cpu.cpp
    src/cpu/lsdtt_vector_line_repair_cpu.cpp
    src/cpu/lsdtt_vector_network_d8_clean_cpu.cpp
    src/cpu/lsdtt_burn_vectormap_cpu.cpp
    src/cpu/lsdtt_water_area_centreline_cpu.cpp
    src/cpu/lsdtt_marsh_platform_cpu.cpp
    src/cpu/lsdtt_tidal_channel_cpu.cpp
    src/cpu/lsdtt_tidal_skeleton_metrics_cpu.cpp
    src/cpu/lsdtt_landscape_drape_cpu.cpp
    src/cpu/lsdtt_stream_power_cpu.cpp
    src/cpu/lsdtt_stream_power_tvd_cpu.cpp
    src/cpu/lsdtt_hillslope_transport_cpu.cpp
    src/cpu/lsdtt_hillslope_implicit_cpu.cpp
    src/cpu/lsdtt_lem_cpu.cpp
    src/cpu/lsdtt_lem_parameter_rasters_cpu.cpp
    src/cpu/lsdtt_lem_input_grid_cpu.cpp
    src/cpu/lsdtt_lithology_map_cpu.cpp
    src/cpu/lsdtt_potential_lithology_cpu.cpp
    src/cpu/lsdtt_potential_stratigraphy_cpu.cpp
    src/cpu/lsdtt_lithology_channel_stats_cpu.cpp
    src/cpu/lsdtt_lithology_relative_erodibility_cpu.cpp
    src/cpu/lsdtt_erodibility_calibration_cpu.cpp
    src/cpu/lsdtt_sample_basins_cpu.cpp
    src/cpu/lsdtt_sample_basin_dams_cpu.cpp
    src/cpu/lsdtt_outlet_dem_sizing_cpu.cpp
    src/cpu/lsdtt_chi_steady_state_cpu.cpp
    src/cpu/lsdtt_steady_state_cpu.cpp
    src/cpu/lsdtt_hillslope_steady_state_cpu.cpp
    src/cpu/lsdtt_hillslope_newton_cpu.cpp
    src/cpu/lsdtt_perron_qimp_cpu.cpp
    src/cpu/lsdtt_ren_modular_implicit_cpu.cpp
    src/cpu/lsdtt_hillslope_explicit_fv_cpu.cpp
    src/cpu/lsdtt_hillslope_explicit_fv_kernel_cpu.cpp
    src/cpu/lsdtt_hillslope_particle_io.cpp
    src/cpu/lsdtt_valley_spacing_cpu.cpp
    src/cpu/lsdtt_lem_timestep_cpu.cpp
    src/cpu/lsdtt_sediment_transport_cpu.cpp
    src/cpu/lsdtt_giuh_cpu.cpp
    src/cpu/lsdtt_side_tributary_basins_cpu.cpp
    src/cpu/lsdtt_ridgeline_cpu.cpp
    src/cpu/lsdtt_channel_sources_wiener_cpu.cpp
    src/cpu/lsdtt_divide_migration_cpu.cpp
    src/cpu/lsdtt_divide_diagnostics_cpu.cpp
    src/cpu/lsdtt_paired_flowpaths_cpu.cpp
    src/cpu/lsdtt_landscape_equilibration_cpu.cpp
    src/cpu/lsdtt_manning_hydraulics_cpu.cpp
)

if(LSDTT_HAS_EIGEN)
    list(APPEND LSDTT3_CPU_SOURCES
        src/cpu/lsdtt_chi_ksn_inversion_cpu.cpp
    )
endif()


add_library(lsdtt3_cpu STATIC ${LSDTT3_CPU_SOURCES})

target_include_directories(lsdtt3_cpu
    PUBLIC
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/src/core
        ${CMAKE_SOURCE_DIR}/src/cpu
        ${GDAL_INCLUDE_DIRS}
)

target_link_libraries(lsdtt3_cpu
    PUBLIC
        lsdtt3_core
        lsdtt3_utils
)

if(LSDTT_HAS_OPENMP)
    target_link_libraries(lsdtt3_cpu PUBLIC OpenMP::OpenMP_CXX)
endif()

if(LSDTT_HAS_FFTW)
    # Give FFTW to the CPU library and the Utils library (signal1d code)
    target_compile_definitions(lsdtt3_cpu PUBLIC LSDTT_HAS_FFTW=1)
    target_compile_definitions(lsdtt3_utils PUBLIC LSDTT_HAS_FFTW=1)
    # Both discovery paths give an imported target carrying includes and libs.
    target_link_libraries(lsdtt3_cpu PUBLIC ${LSDTT_FFTW_TARGET})
    target_link_libraries(lsdtt3_utils PUBLIC ${LSDTT_FFTW_TARGET})
endif()

if(LSDTT_HAS_NETCDF)
    target_compile_definitions(lsdtt3_cpu PUBLIC LSDTT_HAS_NETCDF=1)
    target_include_directories(lsdtt3_cpu PUBLIC ${NETCDF_INCLUDE_DIR})
    target_link_libraries(lsdtt3_cpu PUBLIC ${NETCDF_LIBRARY})
endif()

if(LSDTT_HAS_EIGEN)
    target_compile_definitions(lsdtt3_cpu PUBLIC LSDTT_HAS_EIGEN=1)
    target_link_libraries(lsdtt3_cpu PUBLIC Eigen3::Eigen)
endif()



# =============================================================================
# lsdtt3_gpu  (static library, LSDTT_GPU=ON only)
#
# GPU compute kernels for the selective-dispatch path (currently the surface-
# fitting kernels). Self-contained: a plain-C++ POD interface (lsdtt_surface_gpu
# .hpp) backed by CUDA implementations, with no GDAL or lsdtt3_core dependency.
#
# This is the GPU *compute kernel* axis (LSDTT_GPU_KERNELS), distinct from the
# future GPU *raster-engine backend* used by make_raster_engine().
# =============================================================================
if(LSDTT_GPU)
    set(LSDTT3_GPU_SOURCES
        src/gpu/lsdtt_surface_gpu.cu
    )
    add_library(lsdtt3_gpu STATIC ${LSDTT3_GPU_SOURCES})
    # NVCC generates intermediary host C++ with GCC-style #line directives.
    # With global -Wpedantic this triggers noisy, non-actionable warnings like:
    # "style of line directive is a GCC extension".
    target_compile_options(lsdtt3_gpu
        PRIVATE
            $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-Wno-pedantic>
    )
    target_include_directories(lsdtt3_gpu
        PUBLIC
            ${CMAKE_SOURCE_DIR}/src
    )
    target_link_libraries(lsdtt3_gpu
        PUBLIC
            CUDA::cudart
    )

    # The dispatch seam lives in lsdtt3_cpu (e.g. direct_polyfit). Enable the
    # GPU branch there and link the kernel library so its symbols resolve and
    # propagate to every CLI that links lsdtt3_cpu.
    target_compile_definitions(lsdtt3_cpu PUBLIC LSDTT_GPU_KERNELS=1)
    target_link_libraries(lsdtt3_cpu PUBLIC lsdtt3_gpu)
endif()

# =============================================================================
# Helper macro - add a CLI executable
#
# Usage: lsdtt_cli(target_name source_file)
# Links against lsdtt3_cpu and lsdtt3_core automatically.
# =============================================================================
macro(lsdtt_cli TARGET SOURCE)
    add_executable(${TARGET} ${SOURCE})
    target_include_directories(${TARGET}
        PRIVATE
            ${CMAKE_SOURCE_DIR}/src
            ${CMAKE_SOURCE_DIR}/src/core
            ${CMAKE_SOURCE_DIR}/src/cpu
            ${GDAL_INCLUDE_DIRS}
    )
    target_link_libraries(${TARGET}
        PRIVATE
            lsdtt3_cpu
            lsdtt3_core
    )
    if(LSDTT_GPU)
        target_link_libraries(${TARGET} PRIVATE lsdtt3_gpu)
    endif()
    # Install to bin/
    install(TARGETS ${TARGET} RUNTIME DESTINATION bin)
endmacro()

# =============================================================================
# CLI executables
# =============================================================================
lsdtt_cli(lsdtt-raster-preprocessing   cli/lsdtt-raster-preprocessing.cpp)
lsdtt_cli(lsdtt-synthetic-surfaces cli/lsdtt-synthetic-surfaces.cpp)
lsdtt_cli(lsdtt-synthetic-networks     cli/lsdtt-synthetic-networks.cpp)
lsdtt_cli(lsdtt-surface-metrics        cli/lsdtt-surface-metrics.cpp)
lsdtt_cli(lsdtt-slope-area             cli/lsdtt-slope-area.cpp)
lsdtt_cli(lsdtt-slope-stability        cli/lsdtt-slope-stability.cpp)
lsdtt_cli(lsdtt-channel-extraction     cli/lsdtt-channel-extraction.cpp)
lsdtt_cli(lsdtt-internal-drainage      cli/lsdtt-internal-drainage.cpp)
lsdtt_cli(lsdtt-hillslope-channel-coupling cli/lsdtt-hillslope-channel-coupling.cpp)
lsdtt_cli(lsdtt-hillslope-channel-tagging cli/lsdtt-hillslope-channel-tagging.cpp)
lsdtt_cli(lsdtt-drainage-analysis      cli/lsdtt-drainage-analysis.cpp)
lsdtt_cli(lsdtt-distributed-hydrology  cli/lsdtt-distributed-hydrology.cpp)
lsdtt_cli(lsdtt-feature-finder         cli/lsdtt-feature-finder.cpp)
lsdtt_cli(lsdtt-mountain-front         cli/lsdtt-mountain-front.cpp)
lsdtt_cli(lsdtt-basin-stats            cli/lsdtt-basin-stats.cpp)
lsdtt_cli(lsdtt-basin-extraction       cli/lsdtt-basin-extraction.cpp)
lsdtt_cli(lsdtt-flat-surface-finder    cli/lsdtt-flat-surface-finder.cpp)
lsdtt_cli(lsdtt-fluvial-surfaces       cli/lsdtt-fluvial-surfaces.cpp)
lsdtt_cli(lsdtt-valley-centreline      cli/lsdtt-valley-centreline.cpp)
lsdtt_cli(lsdtt-graphflood             cli/lsdtt-graphflood.cpp)
lsdtt_cli(lsdtt-channel-network-analysis cli/lsdtt-channel-network-analysis.cpp)
lsdtt_cli(lsdtt-cross-sections         cli/lsdtt-cross-sections.cpp)
lsdtt_cli(lsdtt-stream-burning         cli/lsdtt-stream-burning.cpp)
lsdtt_cli(lsdtt-water-line-repair      cli/lsdtt-water-line-repair.cpp)
lsdtt_cli(lsdtt-water-centreline       cli/lsdtt-water-centreline.cpp)
lsdtt_cli(lsdtt-cosmo-tool             cli/lsdtt-cosmo-tool.cpp)
lsdtt_cli(lsdtt-cosmo-prediction       cli/lsdtt-cosmo-prediction.cpp)
lsdtt_cli(lsdtt-cosmo-landslides       cli/lsdtt-cosmo-landslides.cpp)
lsdtt_cli(lsdtt-cosmo-column-tool      cli/lsdtt-cosmo-column-tool.cpp)
lsdtt_cli(lsdtt-cosmo-storage          cli/lsdtt-cosmo-storage.cpp)
lsdtt_cli(lsdtt-marsh-topography       cli/lsdtt-marsh-topography.cpp)
lsdtt_cli(lsdtt-linear-stats           cli/lsdtt-linear-stats.cpp)
lsdtt_cli(lsdtt-swath-profile          cli/lsdtt-swath-profile.cpp)
lsdtt_cli(lsdtt-lithology-erodibility  cli/lsdtt-lithology-erodibility.cpp)
lsdtt_cli(lsdtt-fetch-lithology        cli/lsdtt-fetch-lithology.cpp)
lsdtt_cli(lsdtt-fetch-river-lines      cli/lsdtt-fetch-river-lines.cpp)
lsdtt_cli(lsdtt-fetch-erosion-rates    cli/lsdtt-fetch-erosion-rates.cpp)
lsdtt_cli(lsdtt-lem                    cli/lsdtt-lem.cpp)
lsdtt_cli(lsdtt-advection-diffusion    cli/lsdtt-advection-diffusion.cpp)
lsdtt_cli(lsdtt-litho-lem              cli/lsdtt-litho-lem.cpp)
lsdtt_cli(lsdtt-sediment-routing       cli/lsdtt-sediment-routing.cpp)
lsdtt_cli(lsdtt-ridgeline-analysis     cli/lsdtt-ridgeline-analysis.cpp)
lsdtt_cli(lsdtt-basin-surface-metrics  cli/lsdtt-basin-surface-metrics.cpp)
lsdtt_cli(lsdtt-divide-migration       cli/lsdtt-divide-migration.cpp)
lsdtt_cli(lsdtt-raster-calculator      cli/lsdtt-raster-calculator.cpp)
lsdtt_cli(lsdtt-fetch-raster           cli/lsdtt-fetch-raster.cpp)
lsdtt_cli(lsdtt-bankfull-width         cli/lsdtt-bankfull-width.cpp)

if(LSDTT_HAS_FFTW)
    lsdtt_cli(lsdtt-spectral-analysis cli/lsdtt-spectral-analysis.cpp)
endif()

lsdtt_cli(lsdtt-chi-analysis cli/lsdtt-chi-analysis.cpp)
lsdtt_cli(lsdtt-outlet-matching cli/lsdtt-outlet-matching.cpp)

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()



# =============================================================================
# Install libraries and headers (optional - useful for packaging)
# =============================================================================
install(TARGETS lsdtt3_core lsdtt3_utils lsdtt3_cpu
    ARCHIVE DESTINATION lib
)


install(DIRECTORY src/core/ DESTINATION include/lsdtt3
    FILES_MATCHING PATTERN "*.hpp"
)

install(DIRECTORY src/utils/ DESTINATION include/lsdtt3/utils
    FILES_MATCHING PATTERN "*.hpp"
)

# =============================================================================
# Bundled runtime data (share/lsdtt3)
# =============================================================================
# crn_parameters.nc ships with lsdtt3 so the cosmo tools work with no download.
# Copy it into the build tree (so in-build binaries find <exe>/share/lsdtt3/...)
# and install it to share/lsdtt3 (so installed binaries find <exe>/../share/lsdtt3/...).
file(COPY ${CMAKE_SOURCE_DIR}/data/crn_parameters.nc
     DESTINATION ${CMAKE_BINARY_DIR}/share/lsdtt3)

install(FILES data/crn_parameters.nc DESTINATION share/lsdtt3)


# =============================================================================
# Summary
# =============================================================================
message(STATUS "")
message(STATUS "=== lsdtt3 build configuration ===")
message(STATUS "  Build type  : ${CMAKE_BUILD_TYPE}")
message(STATUS "  C++ std     : ${CMAKE_CXX_STANDARD}")
message(STATUS "  GDAL        : ${GDAL_VERSION}")
message(STATUS "  OpenMP      : ${LSDTT_HAS_OPENMP}")
message(STATUS "  FFTW3       : ${LSDTT_HAS_FFTW}")
message(STATUS "  GPU (CUDA)  : ${LSDTT_GPU}")
message(STATUS "  Eigen3      : ${LSDTT_HAS_EIGEN}")
message(STATUS "===================================")
message(STATUS "")
