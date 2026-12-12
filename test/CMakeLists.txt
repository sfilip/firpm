include(FetchContent)

FetchContent_Declare(
  googletest
  GIT_REPOSITORY https://github.com/google/googletest.git
  GIT_TAG        v1.18.0
)
FetchContent_MakeAvailable(googletest)
add_library(GTest::GTest INTERFACE IMPORTED)
target_link_libraries(GTest::GTest INTERFACE gtest_main)

enable_testing()
set(PROJECT_TEST_SCALING ${PROJECT_NAME_STR}_scaling_test)
set(PROJECT_TEST_EXTENSIVE ${PROJECT_NAME_STR}_extensive_test)
set(PROJECT_TEST_NUMERICS ${PROJECT_NAME_STR}_numerics_test)

set(CMAKE_CTEST_COMMAND ctest -V)
# Search the fetched googletest headers first: a system-wide gtest living in
# the same prefix as GMP/MPFR (e.g. Homebrew's /opt/homebrew/include) would
# otherwise shadow them and not match the gtest library linked below. This
# must be a plain -I: the compiler searches every -I before any -isystem, so
# drop the SYSTEM marking googletest puts on its own include directories.
set_target_properties(gtest gtest_main PROPERTIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES "")
include_directories(BEFORE ${googletest_SOURCE_DIR}/googletest/include)
include_directories(${COMMON_INCLUDES})

set(TEST_SRC_SCALING scaling_tests.cpp)
set(TEST_SRC_EXTENSIVE ${PROJECT_SOURCE_DIR}/test/extensive_tests.cpp)
set(TEST_SRC_NUMERICS numerics_tests.cpp)

add_executable(${PROJECT_TEST_SCALING} ${TEST_SRC_SCALING})
add_executable(${PROJECT_TEST_EXTENSIVE} ${TEST_SRC_EXTENSIVE})
add_executable(${PROJECT_TEST_NUMERICS} ${TEST_SRC_NUMERICS})


if( MPFR_FOUND AND GMP_FOUND )
    target_link_libraries(${PROJECT_TEST_SCALING}
        GTest::GTest pthread
        OpenMP::OpenMP_CXX
        ${GMP_LIBRARIES}
        ${MPFR_LIBRARIES} firpm
    )

    target_link_libraries(${PROJECT_TEST_EXTENSIVE}
        GTest::GTest pthread
        OpenMP::OpenMP_CXX
        ${GMP_LIBRARIES}
        ${MPFR_LIBRARIES} firpm
    )

    target_link_libraries(${PROJECT_TEST_NUMERICS}
        GTest::GTest pthread
        OpenMP::OpenMP_CXX
        ${GMP_LIBRARIES}
        ${MPFR_LIBRARIES} firpm
    )

else()
    target_link_libraries(${PROJECT_TEST_SCALING}
        GTest::GTest pthread
        OpenMP::OpenMP_CXX
        firpm
    )

    target_link_libraries(${PROJECT_TEST_EXTENSIVE}
        GTest::GTest pthread
        OpenMP::OpenMP_CXX
        firpm
    )

    target_link_libraries(${PROJECT_TEST_NUMERICS}
        GTest::GTest pthread
        OpenMP::OpenMP_CXX
        firpm
    )

endif()



add_test(ScalingTests ${PROJECT_TEST_SCALING})
add_test(ExtensiveTests ${PROJECT_TEST_EXTENSIVE})
add_test(NumericsTests ${PROJECT_TEST_NUMERICS})