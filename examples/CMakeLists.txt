# SPDX-License-Identifier: MIT OR BSD-3-Clause
add_executable(lusol_example example.cpp)
target_link_libraries(lusol_example PRIVATE lusol::lusol)
target_compile_features(lusol_example PRIVATE cxx_std_20)

add_executable(lusol_factorization_example factorization_example.cpp)
target_link_libraries(lusol_factorization_example PRIVATE lusol::lusol)
target_compile_features(lusol_factorization_example PRIVATE cxx_std_20)
