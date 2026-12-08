add_executable(mee_version_test version.cpp)
target_link_libraries(mee_version_test PRIVATE MEE)

add_test(NAME mee_version COMMAND mee_version_test)
set_tests_properties(mee_version PROPERTIES
    PASS_REGULAR_EXPRESSION "Modified Equinoctial Elements [(]MEE[)] Library"
)

add_executable(mee_rv2mee_test rv2mee.cpp)
target_link_libraries(mee_rv2mee_test PRIVATE MEE)
add_test(NAME mee_rv2mee COMMAND mee_rv2mee_test)

add_executable(mee_mee2rv_test mee2rv.cpp)
target_link_libraries(mee_mee2rv_test PRIVATE MEE)
add_test(NAME mee_mee2rv COMMAND mee_mee2rv_test)

add_executable(mee_inertial2rtn_test inertial2rtn.cpp)
target_link_libraries(mee_inertial2rtn_test PRIVATE MEE)
add_test(NAME mee_inertial2rtn COMMAND mee_inertial2rtn_test)

add_executable(mee_rates_test mee_rates.cpp)
target_link_libraries(mee_rates_test PRIVATE MEE)
add_test(NAME mee_rates COMMAND mee_rates_test)
