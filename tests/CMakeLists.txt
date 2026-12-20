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

# NaN and Inf arising inside a factorization or an update (overflow).
add_executable(lusol_nonfinite_tests test_nonfinite.cpp)
target_link_libraries(lusol_nonfinite_tests PRIVATE lusol::lusol)
target_compile_features(lusol_nonfinite_tests PRIVATE cxx_std_20)
add_test(NAME lusol_nonfinite_tests COMMAND lusol_nonfinite_tests)

# std::bad_alloc: a test executable of its own, because it replaces operator new.
# Not built with ThreadSanitizer (its runtime defines operator new too); the test
# is single-threaded.
if(NOT CMAKE_CXX_FLAGS MATCHES "fsanitize=thread")
  add_executable(lusol_allocation_failure_tests test_allocation_failure.cpp)
  target_link_libraries(lusol_allocation_failure_tests PRIVATE lusol::lusol)
  target_compile_features(lusol_allocation_failure_tests PRIVATE cxx_std_20)
  add_test(NAME lusol_allocation_failure_tests COMMAND lusol_allocation_failure_tests)
endif()

# The tests throw and catch: /EHsc, see the top-level CMakeLists.txt.
if(MSVC)
  foreach(t lusol_tests lusol_factorization_tests lusol_nonfinite_tests)
    target_compile_options(${t} PRIVATE /EHsc)
  endforeach()
  if(TARGET lusol_allocation_failure_tests)
    target_compile_options(lusol_allocation_failure_tests PRIVATE /EHsc)
  endif()
endif()

# The tests redo some of the library's arithmetic and compare bitwise, so they
# are built without contraction too (as the library).
if(NOT MSVC)
  target_compile_options(lusol_tests PRIVATE -ffp-contract=off)
  target_compile_options(lusol_factorization_tests PRIVATE -ffp-contract=off)
  target_compile_options(lusol_nonfinite_tests PRIVATE -ffp-contract=off)
endif()
