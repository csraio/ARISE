add_library(arise_predict
    assignment.cpp
    hsqc_score.cpp
    score.cpp
    shift_table.cpp)
add_library(arise::predict ALIAS arise_predict)

target_link_libraries(arise_predict PUBLIC arise::chem)
arise_set_warnings(arise_predict)
