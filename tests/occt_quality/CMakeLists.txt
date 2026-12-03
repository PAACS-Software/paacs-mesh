# PAACS Mesh
# Project author: Paul LeDewhurst
# Copyright PAACS Software Ltd.
# SPDX-License-Identifier: MPL-2.0

cmake_minimum_required(VERSION 3.30)
# Match the isolated native STEP build: system MSBuild package integration
# must not add unrelated dependencies or replace its app-local runtime.
set(CMAKE_VS_GLOBALS "VcpkgEnabled=false;VcpkgApplocalDeps=false")
project(PAACSNativeQualityQualification LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
get_property(paacs_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT paacs_multi_config AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build configuration" FORCE)
endif()

set(PAACS_NATIVE_BUILD "" CACHE PATH "Existing Release PAACS native build directory")
if(NOT PAACS_NATIVE_BUILD)
    message(FATAL_ERROR "Set PAACS_NATIVE_BUILD to the existing PAACS native build directory")
endif()
get_filename_component(PAACS_NATIVE_BUILD "${PAACS_NATIVE_BUILD}" ABSOLUTE)
get_filename_component(paacs_source "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
set(PAACS_NATIVE_RUNTIME_DIR "${PAACS_NATIVE_BUILD}/../bin" CACHE PATH
    "Optional native tool directory supplying matching Windows CRT DLLs")

find_package(Threads REQUIRED)
find_package(OpenCASCADE REQUIRED CONFIG)

# Import the already-built engine rather than reconfiguring it or requiring
# optional dependencies used only by the full project test suite.
foreach(component IN ITEMS mesh occt)
    set(paacs_library_name "${CMAKE_STATIC_LIBRARY_PREFIX}paacs_${component}${CMAKE_STATIC_LIBRARY_SUFFIX}")
    set(paacs_library "")
    foreach(directory IN ITEMS "${PAACS_NATIVE_BUILD}/Release" "${PAACS_NATIVE_BUILD}")
        if(EXISTS "${directory}/${paacs_library_name}")
            set(paacs_library "${directory}/${paacs_library_name}")
            break()
        endif()
    endforeach()
    if(NOT paacs_library)
        message(FATAL_ERROR "Missing ${paacs_library_name} in ${PAACS_NATIVE_BUILD}/Release or ${PAACS_NATIVE_BUILD}")
    endif()
    add_library(qualified_${component} STATIC IMPORTED)
    set_target_properties(qualified_${component} PROPERTIES IMPORTED_LOCATION "${paacs_library}")
endforeach()

# The existing Apple build records whether its public stop_token/jthread
# headers require libc++'s experimental-library flag. Carry that choice into
# these consumers of its static libraries.
if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    load_cache("${PAACS_NATIVE_BUILD}" READ_WITH_PREFIX PAACS_NATIVE_
        PAACS_APPLE_EXPERIMENTAL_STOP_TOKEN)
endif()
get_filename_component(paacs_occt_prefix "${OpenCASCADE_DIR}/../../.." ABSOLUTE)
if(WIN32)
    file(GLOB paacs_crt_dlls "${PAACS_NATIVE_RUNTIME_DIR}/*140*.dll")
endif()

enable_testing()
foreach(name IN ITEMS delaunay_cavity delaunay_quality delaunay_recone interior_sites
        interior_front initial_point_front native_sweep thin_region_ordering tet_candidate_limits
        experimental_volume boundary_export tet10 prism_layers hex_choices box_contact)
    if(name STREQUAL "tet_candidate_limits")
        add_executable(${name} "${paacs_source}/tests/${name}.cpp")
    else()
        add_executable(${name} "${paacs_source}/tests/occt_${name}.cpp")
    endif()
    target_include_directories(${name} PRIVATE
        "${paacs_source}/include" "${paacs_source}/src/geometry")
    target_include_directories(${name} SYSTEM PRIVATE ${OpenCASCADE_INCLUDE_DIR})
    if(MSVC)
        target_compile_options(${name} PRIVATE /fp:strict)
    else()
        target_compile_options(${name} PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    if(PAACS_NATIVE_PAACS_APPLE_EXPERIMENTAL_STOP_TOKEN)
        target_compile_options(${name} PRIVATE -fexperimental-library)
        target_link_options(${name} PRIVATE -fexperimental-library)
    endif()
    if(name STREQUAL "tet_candidate_limits")
        target_link_libraries(${name} PRIVATE qualified_mesh Threads::Threads)
        add_test(NAME paacs.core.${name} COMMAND ${name})
        set_tests_properties(paacs.core.${name} PROPERTIES TIMEOUT 120 LABELS "core;hardening")
    else()
        target_link_libraries(${name} PRIVATE qualified_occt qualified_mesh Threads::Threads
            TKernel TKMath TKG2d TKG3d TKGeomBase TKBRep TKGeomAlgo TKTopAlgo TKPrim TKBO TKBool TKMesh TKXSBase TKDESTEP)
        set(fixture_args "")
        if(name STREQUAL "tet10")
            set(fixture_args "${paacs_source}/tests/fixtures/cad")
        elseif(name STREQUAL "prism_layers")
            set(fixture_args "${paacs_source}/tests/fixtures")
        elseif(name STREQUAL "hex_choices")
            set(fixture_args "${paacs_source}/tests/fixtures/cad/box.step"
                "${paacs_source}/tests/fixtures/curved-reference/tube.step")
        endif()
        add_test(NAME paacs.occt.${name} COMMAND ${name} ${fixture_args})
        set_tests_properties(paacs.occt.${name} PROPERTIES TIMEOUT 120 LABELS "occt;quality;regression")
        if(name STREQUAL "native_sweep")
            # The owned cap regression writes and reopens STEP. Bind its
            # translation resources to the same SDK as the imported libraries.
            set_tests_properties(paacs.occt.${name} PROPERTIES ENVIRONMENT
                "CSF_STEPDefaults=${OpenCASCADE_RESOURCE_DIR}/XSTEPResource;CSF_XSMessage=${OpenCASCADE_RESOURCE_DIR}/XSMessage;CSF_SHMessage=${OpenCASCADE_RESOURCE_DIR}/SHMessage")
        endif()
    endif()
    if(WIN32)
        if(NOT name STREQUAL "tet_candidate_limits")
            set_tests_properties(paacs.occt.${name} PROPERTIES
                ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:${paacs_occt_prefix}/bin")
        endif()
        if(paacs_crt_dlls)
            add_custom_command(TARGET ${name} POST_BUILD
                COMMAND "${CMAKE_COMMAND}" -E copy_if_different
                    ${paacs_crt_dlls} "$<TARGET_FILE_DIR:${name}>"
                VERBATIM)
        endif()
    endif()
endforeach()
