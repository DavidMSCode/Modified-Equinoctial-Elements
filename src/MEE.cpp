// Implementation file for the modified equinoctial elements module.
#include "MEE.hpp"
#include <iostream>
#include <utility>




void mee::printVersion()
{
    std::cout << "Modified Equinoctial Elements (MEE) Library" << std::endl;
    std::cout << "Build Commit Count: " << mee::build_commit_count << std::endl;
    std::cout << "Build Commit Hash: " << mee::build_commit_hash << std::endl;
    std::cout << "Build Number: " << mee::build_number << std::endl;
}

Eigen::VectorXd mee::rv2mee(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu)
{
   if (!std::isfinite(mu) || mu <= 0.0) {
    throw std::invalid_argument("rv2mee: Gravitational parameter (mu) must be a positive finite value.");
   }

   if (!r.allFinite() || !v.allFinite()) {
    throw std::invalid_argument("rv2mee: Position and velocity vectors must contain finite values.");
   }

   double radius = r.norm();
    if (radius == 0.0) {
     throw std::invalid_argument("rv2mee: Position vector cannot be the zero vector.");
    }

    Eigen::Vector3d H = r.cross(v);
    double Hmag = H.norm();
    if (Hmag == 0.0) {
        throw std::invalid_argument("rv2mee: Angular momentum cannot be zero.");
    }

   Eigen::VectorXd mee(6);
   // Compute the modified equinoctial elements from position and velocity vectors.

   double plane_sine = (Hmag/radius)/v.norm();

   Eigen::Vector3d R = r/radius;
   Eigen::Vector3d N = H/Hmag;


   double h;
   double k;
   if (N(2) >= 0.0){
    h = -N(1)/(1.0 + N(2)); 
    k = N(0)/(1.0 + N(2)); 
   }
   else{
    double sigma = std::hypot(N(0), N(1));
    if (sigma == 0.0) {
        throw std::invalid_argument("rv2mee: Retrograde equatorial orbit is not supported.");
    }
    double tan_half_i = (1.0 - N(2)) / sigma;
    h = -N(1)/sigma * tan_half_i;
    k = N(0)/sigma * tan_half_i;
   }

   if(!std::isfinite(h) || !std::isfinite(k)) {
    throw std::invalid_argument("rv2mee: Inclination parameters (h, k) must be finite values.");
   }

    double p = Hmag*Hmag/mu;
   if (p <= 0.0 || !std::isfinite(p)) {
    throw std::invalid_argument("rv2mee: Semi-latus rectum (p) must be a positive finite value.");
   }

    double scale = std::hypot(1,h,k);
    double u = 1.0/scale;
    double a = h/scale;
    double b = k/scale;

    Eigen::Vector3d F = {
        1-2*b*b,
        2*a*b,
        -2*b*u
    };

    Eigen::Vector3d G = {
        2*a*b,
        1-2*a*a,
        2*a*u
    };

    Eigen::Vector3d e = v.cross(H)/mu - R;
    double f = e.dot(F);
    double g = e.dot(G);
    double L = std::atan2(R.dot(G), R.dot(F));

    if (!std::isfinite(f) || !std::isfinite(g) || !std::isfinite(L)) {
        throw std::invalid_argument("rv2mee: Eccentricity parameters (f, g) and true longitude (L) must be finite values.");
    }

    mee << p, f, g, h, k, L;

    return mee;
}

std::pair<Eigen::Vector3d, Eigen::Vector3d> mee::mee2rv(const Eigen::VectorXd& mee, double mu)
{
    if (mee.size() != 6) {
        throw std::invalid_argument("mee2rv: Input vector must have exactly 6 elements.");
    }

    if (!std::isfinite(mu) || mu <= 0.0) {
        throw std::invalid_argument("mee2rv: Gravitational parameter (mu) must be a positive finite value.");
    }

    double p = mee(0);
    double f = mee(1);
    double g = mee(2);
    double h = mee(3);
    double k = mee(4);
    double L = mee(5);

    if (p <= 0.0 || !std::isfinite(p)) {
        throw std::invalid_argument("mee2rv: Semi-latus rectum (p) must be a positive finite value.");
    }

    if (!std::isfinite(f) || !std::isfinite(g) || !std::isfinite(h) || !std::isfinite(k) || !std::isfinite(L)) {
        throw std::invalid_argument("mee2rv: Modified equinoctial elements must be finite values.");
    }

    double c = std::cos(L);
    double s = std::sin(L);
    double w = 1 + f*c + g*s; //longitude of periapsis factor

    if (w <= 0.0 || !std::isfinite(w)) {
        throw std::invalid_argument("mee2rv: Longitude of periapsis factor (w) must be a positive finite value.");
    }

    double scale = std::hypot(1,h,k);
    if (!std::isfinite(scale)) {
        throw std::invalid_argument("mee2rv: Inclination scale factor must be a finite value.");
    }

    double u = 1.0/scale;
    double a = h/scale;
    double b = k/scale;

    Eigen::Vector3d F = {
        1-2*b*b,
        2*a*b,
        -2*b*u
    };

    Eigen::Vector3d G = {
        2*a*b,
        1-2*a*a,
        2*a*u
    };

    double radius = p/w;
    double speed_scale = std::sqrt(mu/p);
    if (!std::isfinite(radius) || !std::isfinite(speed_scale)) {
        throw std::invalid_argument("mee2rv: Radius and speed scale must be finite values.");
    }

    Eigen::Vector3d r = radius * (F*c + G*s);
    Eigen::Vector3d v = speed_scale * (-(s+g)*F + (c+f)*G);

    if (!r.allFinite() || !v.allFinite()) {
        throw std::invalid_argument("mee2rv: Computed position and velocity vectors must contain finite values.");
    }

    return std::make_pair(r, v);
}

Eigen::VectorXd mee::inertial2rtn(const Eigen::Vector3d& r, const Eigen::Vector3d& v, const Eigen::Vector3d& a)
{
    if (!r.allFinite() || !v.allFinite() || !a.allFinite()) {
        throw std::invalid_argument("inertial2rtn: Position, velocity, and acceleration vectors must contain finite values.");
    }

    double radius = r.norm();
    if (radius == 0.0) {
        throw std::invalid_argument("inertial2rtn: Position vector cannot be the zero vector.");
    }

    Eigen::Vector3d H = r.cross(v);
    double Hmag = H.norm();
    if (Hmag == 0.0) {
        throw std::invalid_argument("inertial2rtn: Angular momentum cannot be zero.");
    }

    Eigen::Vector3d R = r / radius;
    Eigen::Vector3d N = H / Hmag;
    Eigen::Vector3d T = N.cross(R);

    Eigen::Matrix3d rotation_matrix;
    rotation_matrix.col(0) = R;
    rotation_matrix.col(1) = T;
    rotation_matrix.col(2) = N;

    Eigen::Vector3d a_rtn = rotation_matrix.transpose() * a;

    if (!a_rtn.allFinite()) {
        throw std::invalid_argument("inertial2rtn: Computed RTN acceleration vector must contain finite values.");
    }
    return a_rtn;
}

