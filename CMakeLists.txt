cmake_minimum_required(VERSION 3.20)

project(dsmc LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(MPI REQUIRED)

add_library(dsmc_core STATIC
    src/Simulation.cpp
    src/Initialization.cpp
    src/Collision.cpp
    src/Boundary.cpp
    src/Injection.cpp
    src/Geometry.cpp
    src/Sampling.cpp
    src/MPIManager.cpp
    rng/BRNG.cxx
    rng/DiscreteUniformRNG.cxx
    rng/PoissonRNG.cxx
    rng/RayleighRNG.cxx
    rng/IsotropicVectorRNG.cxx
)

target_include_directories(dsmc_core PUBLIC include rng)

target_compile_definitions(dsmc_core PRIVATE
    DSMC_RESULTS_DIRECTORY="${CMAKE_CURRENT_SOURCE_DIR}/results"
)

target_link_libraries(dsmc_core PUBLIC MPI::MPI_CXX)

add_executable(dsmc src/main.cpp)
target_link_libraries(dsmc PRIVATE dsmc_core)

add_executable(dsmc_diffuse setups/diffuse.cpp)
target_link_libraries(dsmc_diffuse PRIVATE dsmc_core)

include(CTest)
if(BUILD_TESTING)
    add_executable(vibration_tests tests/VibrationTests.cpp)
    target_link_libraries(vibration_tests PRIVATE dsmc_core)
    add_test(NAME larsen_borgnakke_vibration COMMAND vibration_tests)
    add_executable(rotation_tests tests/RotationTests.cpp)
    target_link_libraries(rotation_tests PRIVATE dsmc_core)
    add_test(NAME larsen_borgnakke_rotation COMMAND rotation_tests)
    add_executable(geometry_tests tests/GeometryTests.cpp)
    target_link_libraries(geometry_tests PRIVATE dsmc_core)
    add_test(NAME box_geometry_and_reflection COMMAND geometry_tests)
    add_executable(cll_tests tests/CLLTests.cpp)
    target_link_libraries(cll_tests PRIVATE dsmc_core)
    add_test(NAME cll_scattering COMMAND cll_tests)
    add_executable(field_output_tests tests/FieldOutputTests.cpp)
    target_link_libraries(field_output_tests PRIVATE dsmc_core)
    add_test(NAME combined_field_output COMMAND field_output_tests)
    add_executable(injection_tests tests/InjectionTests.cpp)
    target_link_libraries(injection_tests PRIVATE dsmc_core)
    add_test(NAME boundary_particle_injection COMMAND injection_tests)
    add_test(NAME boundary_particle_injection_mpi
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
                $<TARGET_FILE:injection_tests> ${MPIEXEC_POSTFLAGS})
    add_executable(periodic_tests tests/PeriodicTests.cpp)
    target_link_libraries(periodic_tests PRIVATE dsmc_core)
    add_test(NAME periodic_boundaries COMMAND periodic_tests)
    add_test(NAME periodic_boundaries_mpi
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
                $<TARGET_FILE:periodic_tests> ${MPIEXEC_POSTFLAGS})
endif()
