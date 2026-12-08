// Implementation file for the modified equinoctial elements module.
#include "MEE.hpp"
#include <Eigen/Dense>
#include <iostream>



void mee::printVersion()
{
    std::cout << "Modified Equinoctial Elements (MEE) Library" << std::endl;
    std::cout << "Build Commit Count: " << mee::build_commit_count << std::endl;
    std::cout << "Build Commit Hash: " << mee::build_commit_hash << std::endl;
    std::cout << "Build Number: " << mee::build_number << std::endl;
}