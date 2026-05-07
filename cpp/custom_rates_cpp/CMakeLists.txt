# Collect all source files
set(GEOSCHEM_RATES_SRC
    src/GeoschemRateData.cpp
    src/GCNitAlkRate.cpp
    src/GCEpoRate.cpp
    src/GCRO2NoAdditionalCarbonRate.cpp
    src/GCRO2HO2Rate.cpp
    src/GCHO2HO2Rate.cpp
    src/GCTemperatureBranchRate.cpp
    src/GCTunnelingPlusRate.cpp
    src/GCISORate.cpp
    src/GCJPLAcRate.cpp
    src/GCJPLEqRate.cpp
    src/GCDMSOhRate.cpp
    src/GCGlyxNO3Rate.cpp
    src/GCGlycohRate.cpp
    src/GCHacohRate.cpp
    src/registry.cpp
)

# Static library for custom rates
add_library(geoschem_rates STATIC ${GEOSCHEM_RATES_SRC})
target_include_directories(geoschem_rates PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${Cantera_INCLUDE_DIRS}
)
target_link_libraries(geoschem_rates PUBLIC
    ${Cantera_LIBRARIES}
)

# Test executable
add_executable(test_geoschem_rates tests/test_geoschem_rates.cpp)
target_link_libraries(test_geoschem_rates PRIVATE geoschem_rates)
set_target_properties(test_geoschem_rates PROPERTIES
    BUILD_RPATH "${Cantera_LIBRARY_DIRS}"
)
