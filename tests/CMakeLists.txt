add_executable(mee_version_test version.cpp)
target_link_libraries(mee_version_test PRIVATE MEE)

add_test(NAME mee_version COMMAND mee_version_test)
set_tests_properties(mee_version PROPERTIES
    PASS_REGULAR_EXPRESSION "Modified Equinoctial Elements [(]MEE[)] Library"
)
