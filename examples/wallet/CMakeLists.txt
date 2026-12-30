cmake_minimum_required(VERSION 3.22)
project(bloom_wallet_demo LANGUAGES CXX)

find_package(bloom_lrs 0.1.0 EXACT CONFIG REQUIRED COMPONENTS application)
add_executable(bloom-wallet main.cpp)
target_link_libraries(bloom-wallet PRIVATE bloom::lrs)
