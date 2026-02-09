cmake_minimum_required(VERSION 3.16)
project(Simulations_STOMP LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(stomp_sim
    src/grid.cpp
    src/fluids.cpp
    src/solver.cpp
)

target_include_directories(stomp_sim PUBLIC include)

target_compile_options(stomp_sim PRIVATE -Wall -Wextra -Wpedantic)

add_executable(run_co2_eor examples/run_co2_eor_case.cpp)
target_link_libraries(run_co2_eor PRIVATE stomp_sim)
