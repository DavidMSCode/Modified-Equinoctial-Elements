#pragma once

#include <Eigen/Dense>


namespace mee
{
inline constexpr unsigned int build_commit_count = MEE_BUILD_COMMIT_COUNT;
inline constexpr const char* build_commit_hash = MEE_BUILD_COMMIT_HASH;
inline constexpr const char* build_number = MEE_BUILD_NUMBER;

/**
 * @brief Prints the version information of the MEE library to the standard output.
 */
void printVersion();
Eigen::VectorXd rv2mee(const Eigen::Vector3d &r, const Eigen::Vector3d &v, double mu);
std::pair<Eigen::Vector3d, Eigen::Vector3d> mee2rv(const Eigen::VectorXd &mee, double mu);
Eigen::VectorXd inertial2rtn(const Eigen::Vector3d &r, const Eigen::Vector3d &v, const Eigen::Vector3d &a);
Eigen::VectorXd mee_rates(const Eigen::VectorXd &mee, const Eigen::Vector3d &a_rtn, double mu);
}