#include "MEE.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
using Elements = Eigen::Matrix<double, 6, 1>;

void checkElements(const char* name, const Eigen::Vector3d& r,
                   const Eigen::Vector3d& v, double mu, const Elements& expected)
{
    const auto actual = mee::rv2mee(r, v, mu);
    constexpr double tolerance = 1e-12;
    if (actual.size() != expected.size() || !actual.allFinite() ||
        (actual - expected).cwiseAbs().maxCoeff() > tolerance) {
        std::cerr << name << "\nExpected: " << expected.transpose()
                  << "\nActual:   " << actual.transpose() << '\n';
        throw std::runtime_error("unexpected modified equinoctial elements");
    }
}

void checkInvalid(const char* name, const Eigen::Vector3d& r,
                  const Eigen::Vector3d& v, double mu)
{
    try {
        mee::rv2mee(r, v, mu);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error(name);
}
}

int main()
{
    try {
        const double halfPi = std::acos(0.0);
        const Eigen::Vector3d r(0.0, 4.0, 0.0);
        const Eigen::Vector3d v(-2.0, 0.0, 0.0);
        constexpr double mu = 16.0;
        Elements expected;
        expected << 4.0, 0.0, 0.0, 0.0, 0.0, halfPi;
        checkElements("Circular equatorial orbit", r, v, mu, expected);

        // At L = -pi/2, h = k = 1 gives the in-plane axes below.
        // With p = mu = 6 and g = 1/4, the radius is 6 / (1 - 1/4) = 8.
        const Eigen::Vector3d fAxis = Eigen::Vector3d(1.0, 2.0, -2.0) / 3.0;
        const Eigen::Vector3d gAxis = Eigen::Vector3d(2.0, 1.0, 2.0) / 3.0;
        expected << 6.0, 0.125, 0.25, 1.0, 1.0, -halfPi;
        checkElements("Eccentric inclined retrograde orbit", -8.0 * gAxis,
                      0.75 * fAxis + 0.125 * gAxis, 6.0, expected);

        const double infinity = std::numeric_limits<double>::infinity();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        checkInvalid("zero mu was accepted", r, v, 0.0);
        checkInvalid("negative mu was accepted", r, v, -mu);
        checkInvalid("infinite mu was accepted", r, v, infinity);
        checkInvalid("non-finite position was accepted", {nan, 4.0, 0.0}, v, mu);
        checkInvalid("non-finite velocity was accepted", r, {-2.0, infinity, 0.0}, mu);
        checkInvalid("zero position was accepted", Eigen::Vector3d::Zero(), v, mu);
        checkInvalid("radial velocity was accepted", r, {0.0, 2.0, 0.0}, mu);
        checkInvalid("retrograde equatorial orbit was accepted", r, -v, mu);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
