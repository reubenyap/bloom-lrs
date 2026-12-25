cmake_minimum_required(VERSION 3.22)
project(bloom_lrs CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release) # Firo's release builds: -O2-class, no -march
endif()

add_library(bloom_lrs src/arith.cpp src/shake.cpp src/lrs.cpp src/pqspark.cpp)
# The challenge-norm test in lrs.cpp uses doubles; keep results identical across compilers and CPUs.
set_source_files_properties(src/lrs.cpp PROPERTIES COMPILE_OPTIONS -ffp-contract=off)
target_include_directories(bloom_lrs PUBLIC include)
target_compile_options(bloom_lrs PRIVATE -Wall -Wextra)

enable_testing()
add_executable(test_arith tests/test_arith.cpp)
target_link_libraries(test_arith bloom_lrs)
add_test(NAME arith COMMAND test_arith)
add_executable(test_lrs tests/test_lrs.cpp)
target_link_libraries(test_lrs bloom_lrs)
add_test(NAME lrs COMMAND test_lrs)

add_executable(test_pqspark tests/test_pqspark.cpp)
target_link_libraries(test_pqspark bloom_lrs)
target_compile_definitions(test_pqspark PRIVATE PQSPARK_VECTOR_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/vectors")
add_test(NAME pqspark COMMAND test_pqspark)
add_executable(test_pqspark_gauss tests/test_pqspark_gauss.cpp)
target_link_libraries(test_pqspark_gauss bloom_lrs)
target_compile_definitions(test_pqspark_gauss PRIVATE PQSPARK_VECTOR_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/vectors")
add_test(NAME pqspark_gauss COMMAND test_pqspark_gauss)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND) # independent decoder of the proof layout, on the same vectors
  add_test(NAME pqspark_layout_ref COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/pqspark_proof_ref.py)
endif()

add_executable(bench_kernels bench/bench_kernels.cpp)
target_link_libraries(bench_kernels bloom_lrs)

add_executable(bench_lrs bench/bench_lrs.cpp)
target_link_libraries(bench_lrs bloom_lrs)

add_executable(bench_pqspark bench/bench_pqspark.cpp)
target_link_libraries(bench_pqspark bloom_lrs)

add_executable(ct_pqspark_gauss bench/ct_pqspark_gauss.cpp)
target_link_libraries(ct_pqspark_gauss bloom_lrs)
