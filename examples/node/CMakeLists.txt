cmake_minimum_required(VERSION 3.22)
project(bloom_node_demo LANGUAGES CXX)

find_package(bloom_lrs CONFIG REQUIRED COMPONENTS application)
add_executable(bloom-node main.cpp)
target_link_libraries(bloom-node PRIVATE bloom::lrs)
