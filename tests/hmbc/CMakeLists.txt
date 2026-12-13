add_executable(arise_hmbc_tests
    partners_test.cpp)

target_link_libraries(arise_hmbc_tests
    PRIVATE
        arise::hmbc
        GTest::gtest_main)
arise_set_warnings(arise_hmbc_tests)

gtest_discover_tests(arise_hmbc_tests)
