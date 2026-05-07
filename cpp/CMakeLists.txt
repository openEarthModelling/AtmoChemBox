cmake_minimum_required(VERSION 3.14)
project(cantera_sim_cpp LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find Cantera via pkg-config
find_package(PkgConfig REQUIRED)
pkg_check_modules(Cantera REQUIRED cantera)

# Find yaml-cpp (for simulator config parsing)
find_package(yaml-cpp REQUIRED)

# Include directories for Cantera
include_directories(${Cantera_INCLUDE_DIRS})
link_directories(${Cantera_LIBRARY_DIRS})

# Shared compile options
add_compile_options(${Cantera_CFLAGS_OTHER})

add_subdirectory(custom_rates_cpp)
add_subdirectory(cantera_sim_cpp)
