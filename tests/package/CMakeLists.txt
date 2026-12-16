# SPDX-License-Identifier: MIT OR BSD-3-Clause
# Consumer check: builds against an installed lusol-cpp via find_package.
cmake_minimum_required(VERSION 3.20)
project(lusol_package_test LANGUAGES CXX)
find_package(lusol REQUIRED)
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE lusol::lusol)
