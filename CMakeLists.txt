cmake_minimum_required(VERSION 3.20)
project(earth LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(EARTH_BUILD_TESTS "Build offline core unit tests" ON)

find_package(CURL REQUIRED)
find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)
find_package(glm QUIET)

file(GLOB_RECURSE EARTH_ALL_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
set(EARTH_GUI_AND_CLI_SRCS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/cli_main.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/ui_overlay.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/hud.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/label_renderer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/tile_atlas.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/tile_cache.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/tile_geometry.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/wind_particles.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/data_overlay.cpp"
)

set(EARTH_CORE_SRCS ${EARTH_ALL_SOURCES})
list(REMOVE_ITEM EARTH_CORE_SRCS ${EARTH_GUI_AND_CLI_SRCS})

add_library(earth_core STATIC ${EARTH_CORE_SRCS})
target_include_directories(earth_core PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
    "${CMAKE_CURRENT_SOURCE_DIR}/lib"
)
if(TARGET glm::glm)
    target_link_libraries(earth_core PUBLIC glm::glm)
endif()
target_link_libraries(earth_core PUBLIC CURL::libcurl ZLIB::ZLIB Threads::Threads)
target_compile_options(earth_core PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra -Wpedantic>
)

add_executable(earth-cli "${CMAKE_CURRENT_SOURCE_DIR}/src/cli_main.cpp")
target_link_libraries(earth-cli PRIVATE earth_core)

if(EARTH_BUILD_TESTS)
    enable_testing()
    set(EARTH_UNIT_TESTS
        test_phase1_hardening
        test_math_rigor
        test_phase3_credibility
        test_vws_and_hybrid
        test_multifidelity_and_providers
        test_data_layers
        test_solar_pv_analysis
        test_pressure_baseline
        test_humidity_baseline
        test_wind_vector_baseline
        test_precip_baseline
        test_cloud_baseline
        test_kriging_pipeline
        test_global_providers
        test_forensic_physics
        test_dynamical_baseline
        test_dem_covariates
        test_advection_geostrophic
        test_station_calibration
    )
    foreach(tname ${EARTH_UNIT_TESTS})
        add_executable(${tname} "${CMAKE_CURRENT_SOURCE_DIR}/tests/${tname}.cpp")
        target_link_libraries(${tname} PRIVATE earth_core)
        add_test(NAME ${tname} COMMAND ${tname} WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
    endforeach()
endif()
