cmake_minimum_required (VERSION 2.8)
project (temporal-betweenness)

#set(CMAKE_CXX_COMPILER "/usr/bin/g++-9")
#include (cmake/libs.cmake)

#set(CMAKE_CXX_FLAGS " -std=c++17 -g -fsanitize=address -fsanitize=undefined -fsanitize=signed-integer-overflow -pedantic -Wall -Wextra ${CMAKE_CXX_FLAGS}")
message("Compiler Version: ${CMAKE_CXX_FLAGS}")
set(CMAKE_CXX_FLAGS " -std=c++17 -lpthread -pthread -pedantic -Wall -Wextra -O3 ${CMAKE_CXX_FLAGS}")

find_package(Boost REQUIRED COMPONENTS program_options)
include_directories(/opt/homebrew/opt/boost/include)
link_directories(/opt/homebrew/opt/boost/lib)

add_executable(onbra 
    btwBenchmark.cpp
    algorithms.cpp
    adjList.cpp
    graph.cpp
)

target_link_libraries(onbra Boost::program_options)
