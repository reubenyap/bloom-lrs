cmake_minimum_required(VERSION 3.22)
project(bloom_core_consumer LANGUAGES CXX)

# Check the tested installation, even if another copy is on the system.
find_package(bloom_lrs 0.0.1 CONFIG QUIET PATHS "${prefix}" NO_DEFAULT_PATH)
if(bloom_lrs_FOUND OR NOT "0.1.0" IN_LIST bloom_lrs_CONSIDERED_VERSIONS)
  message(FATAL_ERROR "Expected the installed 0.1.0 package to reject a different version")
endif()

find_package(bloom_lrs 0.1.0 EXACT CONFIG QUIET COMPONENTS application PATHS "${prefix}" NO_DEFAULT_PATH)
if(bloom_lrs_FOUND OR TARGET bloom::lrs)
  message(FATAL_ERROR "A core-only package must reject an application import without creating a target")
endif()

find_package(bloom_lrs 0.1.0 EXACT CONFIG REQUIRED COMPONENTS core PATHS "${prefix}" NO_DEFAULT_PATH)
add_executable(core main.cpp)
target_link_libraries(core PRIVATE bloom::lrs)
