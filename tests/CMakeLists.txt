# SPDX-License-Identifier: MIT OR BSD-3-Clause
add_executable(lusol_tests test_lusol.cpp)
target_link_libraries(lusol_tests PRIVATE lusol::lusol)
target_compile_features(lusol_tests PRIVATE cxx_std_20)
add_test(NAME lusol_tests COMMAND lusol_tests)

add_executable(lusol_factorization_tests test_factorization.cpp)
find_package(Threads REQUIRED)
target_link_libraries(lusol_factorization_tests PRIVATE lusol::lusol Threads::Threads)
target_compile_features(lusol_factorization_tests PRIVATE cxx_std_20)
add_test(NAME lusol_factorization_tests COMMAND lusol_factorization_tests)
