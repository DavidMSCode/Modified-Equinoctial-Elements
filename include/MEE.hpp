#pragma once

namespace mee
{
inline constexpr unsigned int build_commit_count = MEE_BUILD_COMMIT_COUNT;
inline constexpr const char* build_commit_hash = MEE_BUILD_COMMIT_HASH;
inline constexpr const char* build_number = MEE_BUILD_NUMBER;

/**
 * @brief Prints the version information of the MEE library to the standard output.
 */
void printVersion();
}