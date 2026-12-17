# SPDX-License-Identifier: MIT OR BSD-3-Clause
cmake_minimum_required(VERSION 3.20)

project(lusol-cpp
  VERSION 0.2.0
  DESCRIPTION "C++ port of LUSOL, the sparse LU factorization package (MIT OR BSD-3-Clause)"
  HOMEPAGE_URL "https://github.com/GrantHecht/lusol-cpp"
  LANGUAGES CXX)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(LUSOL_IS_TOP_LEVEL ON)
else()
  set(LUSOL_IS_TOP_LEVEL OFF)
endif()

option(LUSOL_BUILD_TESTS "Build the lusol-cpp tests" ${LUSOL_IS_TOP_LEVEL})
option(LUSOL_BUILD_EXAMPLES "Build the lusol-cpp examples" ${LUSOL_IS_TOP_LEVEL})
option(LUSOL_INSTALL "Generate the install target" ${LUSOL_IS_TOP_LEVEL})

include(GNUInstallDirs)

add_library(lusol
  src/lusol1.cpp
  src/lusol6.cpp
  src/lusol7.cpp
  src/lusol6b.cpp
  src/lusol7b.cpp
  src/lusol8a.cpp
  src/lusol8b.cpp
  src/lusol_check.cpp
  src/factorization.cpp)
add_library(lusol::lusol ALIAS lusol)

target_compile_features(lusol PUBLIC cxx_std_20)
set_target_properties(lusol PROPERTIES CXX_EXTENSIONS OFF POSITION_INDEPENDENT_CODE ON)
target_include_directories(lusol
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(MSVC)
  # /EHsc explicitly: the library throws, and CMAKE_CXX_FLAGS given on the command
  # line replaces CMake's default that holds it (without it objects are not
  # destroyed when an exception passes through).
  target_compile_options(lusol PRIVATE /W4 /EHsc)
else()
  target_compile_options(lusol PRIVATE -Wall -Wextra -Wpedantic)
  # No fused multiply-add contraction: LUSOL's code paths depend on where the
  # factors lie in storage, and a*b + c contracted on one path but not on
  # another rounds differently, so results would depend on the storage.
  target_compile_options(lusol PRIVATE -ffp-contract=off)
endif()

if(LUSOL_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

if(LUSOL_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

if(LUSOL_INSTALL)
  include(CMakePackageConfigHelpers)
  install(TARGETS lusol EXPORT lusolTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(DIRECTORY include/lusol DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(EXPORT lusolTargets
    FILE lusolTargets.cmake
    NAMESPACE lusol::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/lusol)
  configure_package_config_file(cmake/lusolConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/lusolConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/lusol)
  write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/lusolConfigVersion.cmake
    COMPATIBILITY SameMinorVersion)
  install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/lusolConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/lusolConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/lusol)
  install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/doc/lusol-cpp)
endif()
