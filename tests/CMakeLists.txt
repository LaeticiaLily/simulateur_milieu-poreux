# Use an installed GoogleTest when available, otherwise download a pinned release.
find_package(GTest 1.12 QUIET)
if(NOT GTest_FOUND)
    include(FetchContent)
    FetchContent_Declare(googletest
        URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.tar.gz
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)
endif()

include(GoogleTest)

add_executable(porous_tests
    test_grid.cpp
    test_field.cpp
    test_transport_model.cpp
    test_stability.cpp
    test_solver.cpp)
target_link_libraries(porous_tests PRIVATE porous porous_warnings GTest::gtest_main)
gtest_discover_tests(porous_tests)
