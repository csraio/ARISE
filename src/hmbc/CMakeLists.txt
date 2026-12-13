add_library(arise_hmbc
    partners.cpp)
add_library(arise::hmbc ALIAS arise_hmbc)

target_link_libraries(arise_hmbc PUBLIC arise::nmr1d)
arise_set_warnings(arise_hmbc)
