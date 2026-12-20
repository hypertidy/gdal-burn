cmake_minimum_required(VERSION 3.16)
project(gdal_burn VERSION 0.0.1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(GDAL 3.12 CONFIG REQUIRED)

include(FetchContent)
set(CONTROLLEDBURN_GIT_TAG "52cd376647bf2b93b79b9b29c5438f106267af4e"
    CACHE STRING "controlledburn commit providing the C++ core (cpp/)")
set(CONTROLLEDBURN_SOURCE_DIR "" CACHE PATH
    "Local controlledburn checkout to use instead of fetching")
set(CONTROLLEDBURN_BUILD_TESTS OFF CACHE BOOL "" FORCE)
if(CONTROLLEDBURN_SOURCE_DIR)
  add_subdirectory(${CONTROLLEDBURN_SOURCE_DIR}/cpp controlledburn EXCLUDE_FROM_ALL)
else()
  FetchContent_Declare(controlledburn
    GIT_REPOSITORY https://github.com/hypertidy/controlledburn.git
    GIT_TAG ${CONTROLLEDBURN_GIT_TAG}
    SOURCE_SUBDIR cpp)
  FetchContent_MakeAvailable(controlledburn)
endif()

# GDAL loads plugins named gdal_<NAME> from GDAL_DRIVER_PATH and calls
# GDALRegisterMe().
add_library(gdal_BURN MODULE
  src/burndriver.cpp
  src/burndataset.cpp
  src/burnalg_create.cpp
  src/burnalg_materialize.cpp
  src/burnalg_zonal.cpp
  src/burnalg_convert.cpp
  src/burnalg_info.cpp
  src/burnio.cpp)
set_target_properties(gdal_BURN PROPERTIES PREFIX "")
target_link_libraries(gdal_BURN PRIVATE GDAL::GDAL controlledburn)
target_compile_options(gdal_BURN PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>)

include(GNUInstallDirs)
set(GDAL_BURN_PLUGIN_DIR "${CMAKE_INSTALL_LIBDIR}/gdalplugins" CACHE STRING
    "Install directory for the plugin, relative to the install prefix or absolute (point GDAL_DRIVER_PATH at it)")
# Install with --component plugin to leave out the controlledburn core's own
# install rules.
install(TARGETS gdal_BURN LIBRARY DESTINATION ${GDAL_BURN_PLUGIN_DIR}
        COMPONENT plugin)

enable_testing()
# Setting GDAL_DRIVER_PATH hides GDAL's own plugin directory (where
# conda-forge puts Parquet), so the tests list it too.
find_program(GDAL_BURN_GDAL_CONFIG gdal-config)
if(GDAL_BURN_GDAL_CONFIG)
  execute_process(COMMAND ${GDAL_BURN_GDAL_CONFIG} --plugindir
                  OUTPUT_VARIABLE GDAL_OWN_PLUGIN_DIR
                  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
add_test(NAME roundtrip
  COMMAND ${CMAKE_COMMAND} -E env
          "GDAL_DRIVER_PATH=$<TARGET_FILE_DIR:gdal_BURN>:${GDAL_OWN_PLUGIN_DIR}"
          sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/roundtrip.sh
          ${CMAKE_CURRENT_BINARY_DIR}/test-roundtrip)
add_test(NAME features
  COMMAND ${CMAKE_COMMAND} -E env
          "GDAL_DRIVER_PATH=$<TARGET_FILE_DIR:gdal_BURN>:${GDAL_OWN_PLUGIN_DIR}"
          sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/features.sh
          ${CMAKE_CURRENT_BINARY_DIR}/test-features)
