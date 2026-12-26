add_executable(arise_predict_tests
    assignment_test.cpp
    code_examples_test.cpp
    hmbc_score_test.cpp
    hsqc_score_test.cpp
    nmrexp_labels_test.cpp
    proton_holdout_test.cpp
    proton_score_test.cpp
    score_test.cpp
    self_training_test.cpp
    shift_holdout_test.cpp
    shift_table_test.cpp
    table_coverage_test.cpp)

target_link_libraries(arise_predict_tests
    PRIVATE
        arise::predict
        arise_self_training
        arise_table_coverage_lib
        arise_group_shifts
        arise_test_fixtures
        GTest::gtest_main)
arise_set_warnings(arise_predict_tests)

gtest_discover_tests(arise_predict_tests)
