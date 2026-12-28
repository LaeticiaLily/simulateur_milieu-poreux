cmake_minimum_required(VERSION 3.20)

project(porous_transport
    VERSION 0.1.0
    DESCRIPTION "2D solute transport in a saturated sandy porous medium"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(POROUS_BUILD_TESTS "Build the unit tests" ON)

# Strict warnings shared by every target of the project.
add_library(porous_warnings INTERFACE)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(porous_warnings INTERFACE
        -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion)
endif()

add_library(porous
    src/grid.cpp
    src/field.cpp
    src/transport_model.cpp
    src/stability.cpp
    src/solver.cpp)
target_include_directories(porous PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(porous PRIVATE porous_warnings)

if(POROUS_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
