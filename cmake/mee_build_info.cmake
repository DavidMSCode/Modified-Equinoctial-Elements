function(mee_add_build_info target_name)
    find_package(Git QUIET)

    set(commit_count "0")
    set(commit_hash "unknown")

    if(GIT_FOUND)
        execute_process(
            COMMAND "${GIT_EXECUTABLE}" -C "${PROJECT_SOURCE_DIR}" rev-list --count HEAD
            OUTPUT_VARIABLE commit_count
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
            RESULT_VARIABLE count_result
        )
        if(NOT count_result EQUAL 0)
            set(commit_count "0")
        endif()

        execute_process(
            COMMAND "${GIT_EXECUTABLE}" -C "${PROJECT_SOURCE_DIR}" rev-parse --short=8 HEAD
            OUTPUT_VARIABLE commit_hash
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
            RESULT_VARIABLE hash_result
        )
        if(NOT hash_result EQUAL 0)
            set(commit_hash "unknown")
        endif()
    endif()

    target_compile_definitions("${target_name}"
        PUBLIC
            MEE_BUILD_COMMIT_COUNT=${commit_count}
            MEE_BUILD_COMMIT_HASH="${commit_hash}"
            MEE_BUILD_NUMBER="${commit_count}-${commit_hash}"
    )
endfunction()
