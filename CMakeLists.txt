cmake_minimum_required(VERSION 3.14)
project(MultiSolutionJumpPointSearch LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# MS-JPS itself: no dependency beyond the C++17 standard library
add_library(msjps STATIC src/JumpPointGrid.cpp src/MSJPS.cpp)
target_include_directories(msjps PUBLIC src)

add_executable(msjps_benchmark tools/msjps_benchmark.cpp tools/MovingAI.cpp)
target_link_libraries(msjps_benchmark PRIVATE msjps)

enable_testing()
add_executable(msjps_test test/msjps_test.cpp)
target_include_directories(msjps_test PRIVATE tools)
target_link_libraries(msjps_test PRIVATE msjps)
add_test(NAME msjps_test COMMAND msjps_test)
add_test(NAME example COMMAND msjps_benchmark --verify
         ${CMAKE_CURRENT_SOURCE_DIR}/examples/figure1.map ${CMAKE_CURRENT_SOURCE_DIR}/examples/figure1.map.scen)
