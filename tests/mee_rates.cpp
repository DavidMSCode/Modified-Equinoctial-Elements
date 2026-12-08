#include "MEE.hpp"

#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
using Elements = Eigen::Matrix<double, 6, 1>;

void checkRates(const char* name, const Eigen::VectorXd& actual,
                const Elements& expected, double tolerance)
{
    if (actual.size() != expected.size() || !actual.allFinite() ||
        (actual - expected).cwiseAbs().maxCoeff() > tolerance) {
        std::cerr << name << "\nExpected: " << expected.transpose()
                  << "\nActual:   " << actual.transpose() << '\n';
        throw std::runtime_error("unexpected modified equinoctial element rates");
    }
}

void checkInvalid(const char* name, const Eigen::VectorXd& elements,
                  const Eigen::Vector3d& acceleration, double mu)
{
    try {
        mee::mee_rates(elements, acceleration, mu);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error(name);
}

void checkCartesianDerivative()
{
    constexpr double mu = 16.0;
    constexpr double dt = 1e-5;
    const Eigen::Vector3d r(2.0, 1.0, 3.0);
    const Eigen::Vector3d v(-2.0, 3.0, 1.0);
    const Eigen::Vector3d perturbation(0.2, -0.3, 0.4);
    const Eigen::Vector3d totalAcceleration = perturbation - (mu / r.squaredNorm()) * r.normalized();
    const Elements elements = mee::rv2mee(r, v, mu);
    const Eigen::Vector3d rtn = mee::inertial2rtn(r, v, perturbation);

    // Estimate the rates by perturbing the Cartesian state in both time directions.
    const Elements before = mee::rv2mee(r - dt * v, v - dt * totalAcceleration, mu);
    const Elements after = mee::rv2mee(r + dt * v, v + dt * totalAcceleration, mu);
    const Elements expected = (after - before) / (2.0 * dt);
    checkRates("Cartesian finite difference", mee::mee_rates(elements, rtn, mu), expected, 1e-8);
}
}

int main()
{
    try {
        constexpr double mu = 16.0;
        const Eigen::Vector3d zero = Eigen::Vector3d::Zero();
        Elements circular;
        circular << 4.0, 0.0, 0.0, 0.0, 0.0, 0.0;
        Elements expected;
        expected << 0.0, 0.0, 0.0, 0.0, 0.0, 0.5;
        checkRates("Unperturbed circular orbit", mee::mee_rates(circular, zero, mu), expected, 1e-12);
        checkCartesianDerivative();

        const double infinity = std::numeric_limits<double>::infinity();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        checkInvalid("wrong element count was accepted", Eigen::VectorXd::Zero(5), zero, mu);
        checkInvalid("non-finite RTN acceleration was accepted", circular, {0.0, nan, 0.0}, mu);
        checkInvalid("zero mu was accepted", circular, zero, 0.0);
        checkInvalid("negative mu was accepted", circular, zero, -mu);
        checkInvalid("infinite mu was accepted", circular, zero, infinity);

        Elements invalid = circular;
        invalid(0) = 0.0;
        checkInvalid("zero p was accepted", invalid, zero, mu);
        invalid(0) = infinity;
        checkInvalid("infinite p was accepted", invalid, zero, mu);
        invalid = circular;
        invalid(3) = nan;
        checkInvalid("non-finite inclination element was accepted", invalid, zero, mu);
        invalid = circular;
        invalid(1) = -1.0;
        checkInvalid("zero w was accepted", invalid, zero, mu);
        invalid(1) = -2.0;
        checkInvalid("negative w was accepted", invalid, zero, mu);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
