set(SIMULATOR_SRC
    src/config.cpp
    src/simulator.cpp
    src/environment.cpp
    src/utils.cpp
)

add_library(cantera_sim_lib STATIC ${SIMULATOR_SRC})
target_include_directories(cantera_sim_lib PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${Cantera_INCLUDE_DIRS}
)
target_link_libraries(cantera_sim_lib PRIVATE
    geoschem_rates
    yaml-cpp
    ${Cantera_LIBRARIES}
)

add_executable(cantera_sim_cpp src/main.cpp)
target_include_directories(cantera_sim_cpp PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${Cantera_INCLUDE_DIRS}
)
target_link_libraries(cantera_sim_cpp PRIVATE
    cantera_sim_lib
)
set_target_properties(cantera_sim_cpp PROPERTIES
    BUILD_RPATH "${Cantera_LIBRARY_DIRS}"
)

# Test executable
add_executable(test_simulator tests/test_simulator.cpp)
target_include_directories(test_simulator PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${Cantera_INCLUDE_DIRS}
)
target_link_libraries(test_simulator PRIVATE
    cantera_sim_lib
)
set_target_properties(test_simulator PROPERTIES
    BUILD_RPATH "${Cantera_LIBRARY_DIRS}"
)
