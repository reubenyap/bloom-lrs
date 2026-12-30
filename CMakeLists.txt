cmake_minimum_required(VERSION 3.22)
project(bloom_lrs VERSION 0.1.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
if(PROJECT_IS_TOP_LEVEL)
  include(CTest)
  if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
  endif()
endif()
option(BLOOM_LRS_BUILD_BENCHMARKS "Build the BLOOM benchmark executables" OFF)
option(BLOOM_LRS_INSTALL "Install BLOOM headers, library and CMake package" ${PROJECT_IS_TOP_LEVEL})

include(CheckCXXSymbolExists)
check_cxx_symbol_exists(getentropy "sys/random.h;unistd.h" BLOOM_LRS_HAVE_GETENTROPY)
option(BLOOM_LRS_BUILD_APP "Build the v1 wallet/node API" ${BLOOM_LRS_HAVE_GETENTROPY})

find_package(Threads REQUIRED)
add_library(bloom_lrs src/arith.cpp src/shake.cpp src/lrs.cpp)
if(BLOOM_LRS_BUILD_APP)
  if(NOT BLOOM_LRS_HAVE_GETENTROPY)
    message(FATAL_ERROR "The application API requires getentropy()")
  endif()
  target_sources(bloom_lrs PRIVATE src/application.cpp)
endif()
add_library(bloom::lrs ALIAS bloom_lrs)
# Use the full version for the shared library until the binary ABI is stable.
set_target_properties(bloom_lrs PROPERTIES EXPORT_NAME lrs
  VERSION "${PROJECT_VERSION}" SOVERSION "${PROJECT_VERSION}")
target_compile_features(bloom_lrs PUBLIC cxx_std_20)
target_include_directories(bloom_lrs PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
  "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")
target_link_libraries(bloom_lrs PRIVATE Threads::Threads)
target_compile_options(bloom_lrs PRIVATE -Wall -Wextra)
# Preserve the reference implementation's floating-point compilation settings.
set_source_files_properties(src/lrs.cpp PROPERTIES COMPILE_OPTIONS -ffp-contract=off)

if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  # Keep the same relative path for CTest and direct runs from the source tree.
  configure_file(tests/vectors/set1-k1.sig tests/vectors/set1-k1.sig COPYONLY)
  add_executable(test_arith tests/test_arith.cpp)
  target_link_libraries(test_arith PRIVATE bloom::lrs)
  add_test(NAME arith COMMAND test_arith)
  add_executable(test_lrs tests/test_lrs.cpp)
  target_link_libraries(test_lrs PRIVATE bloom::lrs Threads::Threads)
  add_test(NAME lrs COMMAND test_lrs)
  if(BLOOM_LRS_BUILD_APP)
    configure_file(tests/vectors/set1-k2.sig tests/vectors/set1-k2.sig COPYONLY)
    add_executable(test_application tests/test_application.cpp)
    target_link_libraries(test_application PRIVATE bloom::lrs Threads::Threads)
    add_test(NAME application COMMAND test_application)
    # Only this executable wraps getentropy. The linker needs the static library.
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT BUILD_SHARED_LIBS)
      add_executable(test_failures tests/test_failures.cpp)
      target_link_libraries(test_failures PRIVATE bloom::lrs)
      target_link_options(test_failures PRIVATE "LINKER:--wrap=getentropy")
      add_test(NAME failures COMMAND test_failures)
    endif()
  endif()
endif()

if(BLOOM_LRS_BUILD_BENCHMARKS)
  add_executable(bench_kernels bench/bench_kernels.cpp)
  target_link_libraries(bench_kernels PRIVATE bloom::lrs)
  add_executable(bench_ring bench/bench_ring.cpp)
  target_link_libraries(bench_ring PRIVATE bloom::lrs)
  add_executable(bench_lrs bench/bench_lrs.cpp)
  target_link_libraries(bench_lrs PRIVATE bloom::lrs)
endif()

if(BLOOM_LRS_INSTALL)
  set(bloom_package_dir "${CMAKE_INSTALL_LIBDIR}/cmake/bloom_lrs")
  configure_package_config_file(cmake/bloom_lrsConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/bloom_lrsConfig.cmake"
    INSTALL_DESTINATION "${bloom_package_dir}")
  write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/bloom_lrsConfigVersion.cmake"
    COMPATIBILITY ExactVersion)
  install(TARGETS bloom_lrs EXPORT bloom_lrsTargets
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
  # lrs.h currently includes arith.h. The SHAKE implementation is private.
  install(FILES include/bloom/lrs.h include/bloom/arith.h
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/bloom")
  if(BLOOM_LRS_BUILD_APP)
    install(FILES include/bloom/application.h DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/bloom")
  endif()
  install(EXPORT bloom_lrsTargets NAMESPACE bloom:: DESTINATION "${bloom_package_dir}")
  install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/bloom_lrsConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/bloom_lrsConfigVersion.cmake"
    DESTINATION "${bloom_package_dir}")
endif()
