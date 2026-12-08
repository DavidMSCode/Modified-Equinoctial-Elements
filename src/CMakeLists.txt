include("${PROJECT_SOURCE_DIR}/cmake/mee_build_info.cmake")

add_library(MEE MEE.cpp)

mee_add_build_info(MEE)

target_include_directories(MEE
    PUBLIC
        ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(MEE
    PRIVATE
        Eigen3::Eigen
)

