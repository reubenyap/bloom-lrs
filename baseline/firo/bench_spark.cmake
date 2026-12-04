# Appended to firo/src/CMakeLists.txt by build.sh. Builds only what the Spark baseline needs.
add_executable(bench_spark EXCLUDE_FROM_ALL
  ${BENCH_SPARK_SOURCE}
  ${CMAKE_CURRENT_SOURCE_DIR}/libspark/chaum.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libspark/grootle.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libspark/hash.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libspark/kdf.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libspark/transcript.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libspark/util.cpp
)
target_include_directories(bench_spark PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(bench_spark core_interface bitcoin_crypto secp256k1pp secp256k1 OpenSSL::Crypto Boost::headers)
