# SPDX-License-Identifier: MIT OR BSD-3-Clause
add_executable(lusol_tests test_lusol.cpp)
target_link_libraries(lusol_tests PRIVATE lusol::lusol)
target_compile_features(lusol_tests PRIVATE cxx_std_20)
add_test(NAME lusol_tests COMMAND lusol_tests)
