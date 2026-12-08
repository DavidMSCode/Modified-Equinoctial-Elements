#include "MEE.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
void checkVector(const char* name, const Eigen::Vector3d& actual,
                 const Eigen::Vector3d& expected)
{
    constexpr double tolerance = 1e-12;
    if (!actual.allFinite() || (actual - expected).cwiseAbs().maxCoeff() > tolerance) {
        std::cerr << name << "\nExpected: " << expected.transpose()
                  << "\nActual:   " << actual.transpose() << '\n';
        throw std::runtime_error("unexpected Cartesian vector");
    }
}

void checkInvalid(const char* name, const Eigen::VectorXd& elements, double mu)
{
    try {
        mee::mee2rv(elements, mu);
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
        Eigen::VectorXd circular(6);
        circular << 4.0, 0.0, 0.0, 0.0, 0.0, halfPi;
        const auto [circularR, circularV] = mee::mee2rv(circular, 16.0);
        checkVector("Circular equatorial position", circularR, {0.0, 4.0, 0.0});
        checkVector("Circular equatorial velocity", circularV, {-2.0, 0.0, 0.0});

        // The inclined retrograde fixture from the forward conversion test.
        Eigen::VectorXd retrograde(6);
        retrograde << 6.0, 0.125, 0.25, 1.0, 1.0, -halfPi;
        const auto [retrogradeR, retrogradeV] = mee::mee2rv(retrograde, 6.0);
        checkVector("Inclined retrograde position", retrogradeR,
                    {-16.0 / 3.0, -8.0 / 3.0, -16.0 / 3.0});
        checkVector("Inclined retrograde velocity", retrogradeV,
                    {1.0 / 3.0, 13.0 / 24.0, -5.0 / 12.0});

        const Eigen::Vector3d r(2.0, 1.0, 3.0);
        const Eigen::Vector3d v(-2.0, 3.0, 1.0);
        constexpr double mu = 4.0;
        const auto [roundTripR, roundTripV] = mee::mee2rv(mee::rv2mee(r, v, mu), mu);
        checkVector("Round-trip position", roundTripR, r);
        checkVector("Round-trip velocity", roundTripV, v);

        const double infinity = std::numeric_limits<double>::infinity();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        checkInvalid("five elements were accepted", Eigen::VectorXd::Zero(5), mu);
        checkInvalid("seven elements were accepted", Eigen::VectorXd::Zero(7), mu);
        checkInvalid("zero mu was accepted", circular, 0.0);
        checkInvalid("negative mu was accepted", circular, -mu);
        checkInvalid("infinite mu was accepted", circular, infinity);

        Eigen::VectorXd invalid = circular;
        invalid(0) = 0.0;
        checkInvalid("zero p was accepted", invalid, mu);
        invalid(0) = -1.0;
        checkInvalid("negative p was accepted", invalid, mu);
        invalid(0) = infinity;
        checkInvalid("infinite p was accepted", invalid, mu);
        for (Eigen::Index index = 1; index < circular.size(); ++index) {
            invalid = circular;
            invalid(index) = nan;
            checkInvalid("non-finite orbital element was accepted", invalid, mu);
        }

        invalid = circular;
        invalid(5) = 0.0;
        invalid(1) = -1.0;
        checkInvalid("zero radius denominator was accepted", invalid, mu);
        invalid(1) = -2.0;
        checkInvalid("negative radius denominator was accepted", invalid, mu);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
