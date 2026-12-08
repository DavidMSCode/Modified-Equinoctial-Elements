#include "MEE.hpp"

#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
void checkComponents(const char* name, const Eigen::Vector3d& r,
                     const Eigen::Vector3d& v, const Eigen::Vector3d& a,
                     const Eigen::Vector3d& expected)
{
    const auto actual = mee::inertial2rtn(r, v, a);
    constexpr double tolerance = 1e-12;
    if (actual.size() != expected.size() || !actual.allFinite() ||
        (actual - expected).cwiseAbs().maxCoeff() > tolerance) {
        std::cerr << name << "\nExpected: " << expected.transpose()
                  << "\nActual:   " << actual.transpose() << '\n';
        throw std::runtime_error("unexpected RTN acceleration");
    }
}

void checkInvalid(const char* name, const Eigen::Vector3d& r,
                  const Eigen::Vector3d& v, const Eigen::Vector3d& a)
{
    try {
        mee::inertial2rtn(r, v, a);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error(name);
}
}

int main()
{
    try {
        const Eigen::Vector3d r(2.0, 0.0, 0.0);
        const Eigen::Vector3d v(0.0, 3.0, 0.0);
        const Eigen::Vector3d a(5.0, 10.0, 7.0);
        checkComponents("Axis-aligned frame", r, v, a, a);

        // The radial velocity component leaves T = (0, 0, 1).
        // The other axes are R = (3, 4, 0)/5 and N = (4, -3, 0)/5.
        const Eigen::Vector3d inclinedR(3.0, 4.0, 0.0);
        const Eigen::Vector3d inclinedV(3.0, 4.0, 5.0);
        checkComponents("Inclined frame", inclinedR, inclinedV, a, {11.0, 7.0, -2.0});
        checkComponents("Reversed velocity", inclinedR, -inclinedV, a, {11.0, -7.0, 2.0});
        checkComponents("Zero acceleration", inclinedR, inclinedV,
                        Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero());

        const double infinity = std::numeric_limits<double>::infinity();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        checkInvalid("non-finite position was accepted", {nan, 0.0, 0.0}, v, a);
        checkInvalid("non-finite velocity was accepted", r, {0.0, infinity, 0.0}, a);
        checkInvalid("non-finite acceleration was accepted", r, v, {0.0, 0.0, nan});
        checkInvalid("zero position was accepted", Eigen::Vector3d::Zero(), v, a);
        checkInvalid("zero velocity was accepted", r, Eigen::Vector3d::Zero(), a);
        checkInvalid("radial velocity was accepted", r, {3.0, 0.0, 0.0}, a);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
