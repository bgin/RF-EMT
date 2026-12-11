/* Copyright (C) Bernard Gingold, 2020-2026 
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

#ifndef __GMS_ANALYTIC_REFRACTION_H__
#define __GMS_ANALYTIC_REFRACTION_H__ 241120260626

namespace file_info {

const unsigned int GMS_ANALYTIC_REFRACTION_MAJOR = 1;
const unsigned int GMS_ANALYTIC_REFRACTION_MINOR = 1;
const unsigned int GMS_ANALYTIC_REFRACTION_MICRO = 0;
const unsigned int GMS_ANALYTIC_REFRACTION_FULLVER =
    1000U * GMS_ANALYTIC_REFRACTION_MAJOR + 100U * GMS_ANALYTIC_REFRACTION_MINOR +
    10U * GMS_ANALYTIC_REFRACTION_MICRO;
const char *const GMS_ANALYTIC_REFRACTION_CREATION_DATE =
    "24-11-2026 06:27 +00200 (TUE 24 NOV 2026 GMT+2)";
const char *const GMS_ANALYTIC_REFRACTION_BUILD_DATE = __DATE__ " " __TIME__;
const char *const GMS_ANALYTIC_REFRACTION_AUTHOR   = "Programmer:Bernard Gingold, contact: beniekg@gmail.com";
const char *const GMS_ANALYTIC_REFRACTION_SYNOPSIS =
    "Various characteristics and formulae of atmospheric refraction (radio waves and visible light/IR wavelengths)  \
     Based mainly on Колосов М.А. Шабельников А.В. -- Рефракция электромагнитных волн в атмосферах Земли, Венеры и Марса-Советское Радио (1976)";

} // namespace file_info

#include <cstdint>
#include <cmath>
#include <cstring>
#include <omp.h>
#include <limits>
#include <type_traits>
#include "GMS_config.h"

// Enable for the basic PMC tracing (wall-clock) readout (not statistically rigorous)!!
// *** Warning *** -- An access for the PM hardware counters must be enabled for the user-mode space!!
// 
#if !defined (ANALYTIC_REFRACTION_USE_PMC_INSTRUMENTATION)
#define ANALYTIC_REFRACTION_USE_PMC_INSTRUMENTATION 0
#endif 

#if (ANALYTIC_REFRACTION_USE_PMC_INSTRUMENTATION) == 1
#include "GMS_hw_perf_macros.h"

#define PMC_VARS\
    uint64_t prog_counters_start[4] = {};\
    uint64_t prog_counters_stop[4]  = {};\
    uint64_t tsc_start,tsc_stop;\
    uint64_t act_cyc_start,act_cyc_stop;\
    uint64_t ref_cyc_start,ref_cyc_stop;\
    [[maybe_unused]] uint64_t dummy1;\
    [[maybe_unused]] uint64_t dummy2;\
    [[maybe_unused]] uint64_t dummy3;\
    std::int32_t core_counter_width;\
    double utilization,nom_ghz,avg_ghz;
#endif 

namespace gms
{

namespace radiolocation
{

namespace 
{

#pragma omp declare simd simdlen(SimdLen)
template<typename T, std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline
constexpr T cos_estrin_scheme(T x) noexcept 
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point_v<T>, "T must be a floating-point type");

    // Handle NaN and Infinity cleanly
    if (!std::isfinite(x)) {
        return std::numeric_limits<T>::quiet_NaN();
    }

    // Cosine is an even function: cos(-x) == cos(x)
    x = std::abs(x);

    // High-precision constants for Cody-Waite range reduction
    // PI/2 split into high and low parts to preserve precision near multiples of PI/2
    constexpr T INV_PI_2 = static_cast<T>(0.636619772367581343075535053490057448);
    constexpr T PI_2_HI  = static_cast<T>(1.570796326794896557998981734272092581);
    constexpr T PI_2_LO  = static_cast<T>(6.123233995736766035868820147291983023e-17);

    // 1. Range Reduction: Find quadrant k = round(x / (pi/2))
    const T kf = std::rint(x * INV_PI_2);
    const auto k = static_cast<std::int64_t>(kf);

    // Reduced argument r in [-pi/4, pi/4]
    // r = (x - k * PI_2_HI) - k * PI_2_LO
    T r = std::fma(-kf, PI_2_HI, x);
    r = std::fma(-kf, PI_2_LO, r);

    const T r2 = r * r;
    const T r4 = r2 * r2;
    const T r8 = r4 * r4;

    // Quadrant selection:
    // k % 4 == 0 -> +cos(r)
    // k % 4 == 1 -> -sin(r)
    // k % 4 == 2 -> -cos(r)
    // k % 4 == 3 -> +sin(r)
    const bool use_sin = (k & 1) != 0;
    const bool negate  = ((k + 1) & 2) != 0;

    T poly{};

    if (!use_sin) {
        // Minimax/Taylor coefficients for cos(r) on [-pi/4, pi/4]
        // P(r^2) = c0 + c1*r^2 + c2*r^4 + c3*r^6 + c4*r^8 + c5*r^10 + c6*r^12 + c7*r^14
        constexpr T c0 = static_cast<T>( 1.0);
        constexpr T c1 = static_cast<T>(-0.5);
        constexpr T c2 = static_cast<T>( 4.16666666666666666667e-02);  //  1 / 2! * ... -> 1/24
        constexpr T c3 = static_cast<T>(-1.38888888888888888889e-03);  // -1 / 720
        constexpr T c4 = static_cast<T>( 2.48015873015873015873e-05);  //  1 / 40320
        constexpr T c5 = static_cast<T>(-2.75573192239858906526e-07);  // -1 / 3628800
        constexpr T c6 = static_cast<T>( 2.08767569878680989792e-09);  //  1 / 479001600
        constexpr T c7 = static_cast<T>(-1.14707455977297247139e-11);  // -1 / 87178291200

        // Estrin's scheme parallel tree evaluation
        const T p01 = std::fma(c1, r2, c0);
        const T p23 = std::fma(c3, r2, c2);
        const T p45 = std::fma(c5, r2, c4);
        const T p67 = std::fma(c7, r2, c6);

        const T p03 = std::fma(p23, r4, p01);
        const T p47 = std::fma(p67, r4, p45);

        poly = std::fma(p47, r8, p03);
    } else {
        // Minimax/Taylor coefficients for sin(r) = r * Q(r^2) on [-pi/4, pi/4]
        // Q(r^2) = s0 + s1*r^2 + s2*r^4 + s3*r^6 + s4*r^8 + s5*r^10 + s6*r^12 + s7*r^14
        constexpr T s0 = static_cast<T>( 1.0);
        constexpr T s1 = static_cast<T>(-1.66666666666666666667e-01);  // -1 / 6
        constexpr T s2 = static_cast<T>( 8.33333333333333333333e-03);  //  1 / 120
        constexpr T s3 = static_cast<T>(-1.98412698412698412698e-04);  // -1 / 5040
        constexpr T s4 = static_cast<T>( 2.75573192239858906526e-06);  //  1 / 362880
        constexpr T s5 = static_cast<T>(-2.50521083854417187751e-08);  // -1 / 39916800
        constexpr T s6 = static_cast<T>( 1.60590438368216145994e-10);  //  1 / 6227020800
        constexpr T s7 = static_cast<T>(-7.64716373181981647590e-13);  // -1 / 1307674368000

        // Estrin's scheme parallel tree evaluation
        const T q01 = std::fma(s1, r2, s0);
        const T q23 = std::fma(s3, r2, s2);
        const T q45 = std::fma(s5, r2, s4);
        const T q67 = std::fma(s7, r2, s6);

        const T q03 = std::fma(q23, r4, q01);
        const T q47 = std::fma(q67, r4, q45);

        poly = r * std::fma(q47, r8, q03);
    }

    return negate ? -poly : poly;
}

#pragma omp declare simd simdlen(SimdLen)
template<typename T, std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline
constexpr T sin_horner_scheme(T x) noexcept 
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");

    constexpr T two_over_pi = static_cast<T>(0.6366197723675813430755350534900574);
    
    constexpr T pi_over_2_hi = static_cast<T>(1.57079637050628662109375);
    constexpr T pi_over_2_lo = static_cast<T>(-4.37113900018624283e-8);

    T scaled = x * two_over_pi;
    auto k = static_cast<std::int64_t>(scaled + (scaled >= T(0) ? T(0.5) : T(-0.5)));
    T kf = static_cast<T>(k);

    T r = (x - kf * pi_over_2_hi) - kf * pi_over_2_lo;
    T r2 = r * r;

    T result{};
    if ((k & 1) == 0) {
        // Even quadrant: evaluate sin(r) ≈ r + c3*r^3 + c5*r^5 + c7*r^7
        constexpr T c3 = static_cast<T>(-0.166666666666666324348);
        constexpr T c5 = static_cast<T>( 0.00833333333332248946124);
        constexpr T c7 = static_cast<T>(-0.000198412698298579493134);

        result = r * (T(1) + r2 * (c3 + r2 * (c5 + r2 * c7)));
    } else {
        // Odd quadrant: evaluate cos(r) ≈ 1 + c2*r^2 + c4*r^4 + c6*r^6
        constexpr T c2 = static_cast<T>(-0.499999999999999944489);
        constexpr T c4 = static_cast<T>( 0.0416666666666666019037);
        constexpr T c6 = static_cast<T>(-0.00138888888888741095749);

        result = T(1) + r2 * (c2 + r2 * (c4 + r2 * c6));
    }

    return (k & 2) ? -result : result;
}

// Reduces any angle in radians to the range [-pi/4, pi/4] for fast convergence
#pragma omp declare simd simdlen(SimdLen)
template<typename T, std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T approximated_tan(T x, std::int32_t terms = 10) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    constexpr T PI          = static_cast<T>(3.1415926535897932384626433832795);
    constexpr T HALF_PI     = static_cast<T>(1.5707963267948966192313216916398);
    constexpr T QUARTER_PI  = static_cast<T>(0.7853981633974483096156608458199);
    bool invert{};
    // 1. Reduce x to [-pi/2, pi/2] using periodicity: tan(x + pi) = tan(x)
    x = std::fmod(x, PI);
    if (x > HALF_PI) x -= PI;
    if (x > QUARTER_PI) {
        x = HALF_PI - x;
        invert = true;
    } else if (x < -QUARTER_PI) {
        x = -HALF_PI - x;
        invert = true;
    }

    T sin_val  = x;
    T cos_val  = static_cast<T>(1.0);
    T sin_term = x;
    T cos_term = static_cast<T>(1.0);
    T x_sq     = x * x;

    for (std::int32_t n = 1; n < terms; ++n) {
        const T two_n = static_cast<T>(2*n);
        sin_term  *= -x_sq / (two_n * (two_n + static_cast<T>(1.0)));
        sin_val   += sin_term;
        cos_term *= -x_sq / ((two_n - 1) * two_n);
        cos_val += cos_term;
    }

    T result = sin_val / cos_val;
    return invert ? (static_cast<T>(1.0) / result) : result;
}

/* For std::bit_cast substitute
   Adapted from: https://en.cppreference.com/cpp/numeric/bit_cast
*/
template<class To, class From>
std::enable_if_t<
    sizeof(To) == sizeof(From) &&
    std::is_trivially_copyable_v<From> &&
    std::is_trivially_copyable_v<To>,
    To>
// constexpr support needs compiler magic
bit_cast(const From& src) noexcept
{
    static_assert(std::is_trivially_constructible_v<To>,
        "This implementation additionally requires "
        "destination type to be trivially constructible");
    
    To dst;
    std::memcpy(&dst, &src, sizeof(To));
    return dst;
}

#pragma omp declare simd simdlen(SimdLen)
template<typename T, std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline
T exp_estrin_scheme(T x) noexcept
{
    
    constexpr T MAX_X = static_cast<T>(709.782712893384);
    constexpr T MIN_X = static_cast<T>(-708.3964185322641);
    x = (x > MAX_X) ? MAX_X : ((x < MIN_X) ? MIN_X : x); // Compiles to branchless MINSD/MAXSD

    constexpr T INV_LN2 = static_cast<T>(1.44269504088896340736);
    constexpr T LN2_HI  = static_cast<T>(0.69314718036912381649); // High bits of ln(2)
    constexpr T LN2_LO  = static_cast<T>(1.90821492927058770002e-10); // Low bits for precision

    T kf = std::round(x * INV_LN2);
    std::int64_t k = static_cast<int64_t>(kf);

    T r = (x - kf * LN2_HI) - kf * LN2_LO;

    constexpr T c0  = static_cast<T>(1.0);
    constexpr T c1  = static_cast<T>(1.0);
    constexpr T c2  = static_cast<T>(0.5);
    constexpr T c3  = static_cast<T>(1.0 / 6.0);
    constexpr T c4  = static_cast<T>(1.0 / 24.0);
    constexpr T c5  = static_cast<T>(1.0 / 120.0);
    constexpr T c6  = static_cast<T>(1.0 / 720.0);
    constexpr T c7  = static_cast<T>(1.0 / 5040.0);
    constexpr T c8  = static_cast<T>(1.0 / 40320.0);
    constexpr T c9  = static_cast<T>(1.0 / 362880.0);
    constexpr T c10 = static_cast<T>(1.0 / 3628800.0);
    constexpr T c11 = static_cast<T>(1.0 / 39916800.0);

    T r2 = r * r;
    T r4 = r2 * r2;
    T r8 = r4 * r4;

    T p01  = std::fma(c1,  r, c0);
    T p23  = std::fma(c3,  r, c2);
    T p45  = std::fma(c5,  r, c4);
    T p67  = std::fma(c7,  r, c6);
    T p89  = std::fma(c9,  r, c8);
    T p1011 = std::fma(c11, r, c10);

    T p03  = std::fma(p23,   r2, p01);
    T p47  = std::fma(p67,   r2, p45);
    T p811 = std::fma(p1011, r2, p89);

    T p07  = std::fma(p47,  r4, p03);
    T poly = std::fma(p811, r8, p07);

    // Double exponent bias is 1023, shifted to bits [62:52]
    std::uint64_t exp_bits{};
    if constexpr(std::is_same<T,double>::value)
    {
        exp_bits = static_cast<uint64_t>(k + 1023) << 52;
    }
    else if constexpr(std::is_same<T,float>::value)
    {
        exp_bits = static_cast<uint64_t>(k + 127) << 23;
    }
    T scale = bit_cast<T>(exp_bits);
    return poly * scale;
}

} // anonymous namespace 

/*
    Formula 2.43, page 46
    n    refractive index at dest (observation point)
    n0   refractive index at source
    z    'z' angle at dest
    z0   'z' angle at source
    r    upper limit of integration (radius)
    R0   lower limit of integration (radius)
    phi  'phi' angle at dest
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T, std::int32_t which_tan,std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T n_refract_tht_f243(const T n,const T n0,
                     T z,T z0,
                     const T r,const T R0,
                     T phi,T phi0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan ==1 || which_tan ==2,
                  "Invalid template argument: accepting only values: 1 or 2.");
    constexpr T one = static_cast<T>(1.0);
    T tgz, tgz0, tgphi, tgphi0; 
    T num_d, num_s, den_d, den_s; 
    T rat_s, rat_d;
    T stgz, stgphi, stgz0, stgphi0;
    T n_over_tht;
    if constexpr(which_tan == 1)
    {
       tgz    = std::tan(z);
       stgz   = tgz*tgz;
       tgz0   = std::tan(z0);
       stgz0  = tgz0*tgz0;
       num_d  = n*r*tgz; 
       tgphi  = std::tan(phi);
       stgphi = tgphi*tgphi; 
       tgphi0 = std::tan(phi0);
       stgphi0= tgphi0*tgphi0;
       num_s  = n0*R0*tgz0; 
       den_d  = std::sqrt(one+stgz+stgphi); 
       den_s  = std::sqrt(one+stgz0+stgphi0);
       rat_s  = num_s/den_s; 
       rat_d  = num_d/den_d; 
       n_over_tht = rat_d-rat_s; 
       return (n_over_tht);
    }
    else if constexpr(which_tan == 2)
    {
       tgz    = approximated_tan<T,reg_width>(z);
       stgz   = tgz*tgz;
       tgz0   = approximated_tan<T,reg_width>(z0);
       stgz0  = tgz0*tgz0;
       num_d  = n*r*tgz; 
       tgphi  = approximated_tan<T,reg_width>(phi);
       stgphi = tgphi*tgphi; 
       tgphi0 = approximated_tan<T,reg_width>(phi0);
       stgphi0= tgphi0*tgphi0;
       num_s  = n0*R0*tgz0; 
       den_d  = std::sqrt(one+stgz+stgphi); 
       den_s  = std::sqrt(one+stgz0+stgphi0);
       rat_s  = num_s/den_s; 
       rat_d  = num_d/den_d; 
       n_over_tht = rat_d-rat_s; 
       return (n_over_tht);
    }
}

/*
    Formula 2.43, page 46
    n    refractive index at dest (observation point)
    n0   refractive index at source
    z    'z' angle at dest
    z0   'z' angle at source
    r    upper limit of integration (radius)
    R0   lower limit of integration (radius)
    phi  'phi' angle at dest
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T, std::int32_t which_tan,std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T n_refract_phi_f243(const T n,const T n0,
                     T z,T z0,
                     const T r,const T R0,
                     T phi,T phi0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan ==1 || which_tan ==2,
                  "Invalid template argument: accepting only values: 1 or 2.");
    constexpr T one = static_cast<T>(1.0);
    T n_over_phi; 
    T tgz, tgz0, tgphi, tgphi0; 
    T num_d, num_s, den_d, den_s; 
    T rat_s, rat_d; 
    T stgz, stgphi, stgz0, stgphi0;
    if constexpr(which_tan == 1)
    {
        tgz        = std::tan(z);
        stgz       = tgz*tgz;
        tgz0       = std::tan(z0);
        stgz0      = tgz0*tgz0;
        tgphi      = std::tan(phi);
        stgphi     = tgphi*tgphi; 
        tgphi0     = std::tan(phi0);
        stgphi0    = tgphi0*tgphi0;
        num_d      = n*r*tgphi; 
        num_s      = n0*R0*tgphi0; 
        den_d      = std::sqrt(one+stgz+stgphi); 
        den_s      = std::sqrt(one+stgz0+stgphi0);
        rat_s      = num_s/den_s; 
        rat_d      = num_d/den_d; 
        n_over_phi = rat_d-rat_s;
        return (n_over_phi);
    }
    else if constexpr(which_tan == 2)
    {
        tgz        = approximated_tan<T,reg_width>(z);
        stgz       = tgz*tgz;
        tgz0       = approximated_tan<T,reg_width>(z0);
        stgz0      = tgz0*tgz0;
        tgphi      = approximated_tan<T,reg_width>(phi);
        stgphi     = tgphi*tgphi; 
        tgphi0     = approximated_tan<T,reg_width>(phi0);
        stgphi0    = tgphi0*tgphi0;
        num_d      = n*r*tgphi; 
        num_s      = n0*R0*tgphi0; 
        den_d      = std::sqrt(one+stgz+stgphi); 
        den_s      = std::sqrt(one+stgz0+stgphi0);
        rat_s      = num_s/den_s; 
        rat_d      = num_d/den_d; 
        n_over_phi = rat_d-rat_s;
        return (n_over_phi);
    }
}

/*
    !Радиус кривизны траектории луча, formula 2.51, page: 47
    n refractive index
    z angle
    dndr derivative of refractive index at r
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T rad_ray_curvature_f251(const T n,const T z,
                         const T dndr) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    T rho,t0,sinz;
    sinz = std::sin(z);
    t0   = -n/sinz; 
    rho  = t0*dndr;
    return (rho);
}

/*
    formula: 2.54, page: 48
    n refractive index
    z angle
    dndr derivative of refractive index at r
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T key_relative_f254(const T n, const T z,
                    const T dndr) noexcept
{   
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    constexpr T inv_erad = static_cast<T>(0.00015678896205707118218877391);
    T inv_rho,k_rel;
    inv_rho = static_cast<T>(1.0)/rad_ray_curvature_f251<T,reg_width>(n,z,dndr);
    k_rel   = inv_erad*inv_rho;
    return (k_rel);
}

/*
    formula 2.67, page: 52
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T rho_to_a_f267(const T dndh) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    constexpr T inv_erad = static_cast<T>(0.00015678896205707118218877391);
    T R;
    R = inv_erad*dndh;
    return (R);
}

/*
   formula: 1.45, page 29
   dn0  coefficient of refreaction near the Earth surface i.e. dn0 = (240*10e-6->380*10e-6)
   beta coefficient describing the diminishing of 'n' as function of height, i.e. 0.10->0.14 1/km
   h    height 
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp,std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T n_avg_h_f145(const T dn0,const T beta,
               const T h) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only 1 or 2.");
    T nah,earg;
    earg = beta*h;
    if constexpr(which_exp == 1)
    {
        nah  = static_cast<T>(1.0)+dn0*std::exp(-earg);
    }
    else if constexpr(which_exp == 2)
    {
        nah  = static_cast<T>(1.0)+dn0*exp_estrin_scheme<T,reg_width>(-earg);
    }
    return (nah);
}

/*
   formula 1.46, page: 29
   dn0  ! coefficient of refreaction near the Earth surface i.e. dn0 = (240*10e-6->380*10e-6)
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T approx_beta_coeff_f146(const T dn0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only 1 or 2.");
    T beta,t0,earg;
    t0   = static_cast<T>(0.00000732)/dn0; 
    earg = static_cast<T>(5577.0)*dn0; 
    if constexpr(which_exp == 1)
    {
        beta = t0*std::exp(earg);
    }
    else if constexpr(which_exp) 
    {
        beta = t0*exp_estrin_scheme<T,reg_width>(earg);
    }
    return (beta);
}

/*
      probability integral
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T prob_integral(const T x) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    constexpr T C0707106781186547524400844362105 = static_cast<T>(0.707106781186547524400844362105);
    constexpr T half = static_cast<T>(0.5);
    T result;
    result = half*(static_cast<T>(1.0)*std::erf(x*C0707106781186547524400844362105));
    return (result);
}

/*
   formula 3.37, page: 68
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_tan, std::int32_t which_exp,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T  analytic_solution_L1_f337(const T beta,const T dn0,
                        T z0, const T H) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
     static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T a   = static_cast<T>(6378.0);
    T L1;
    T cosz0,ctgz0,ea1;
    T ea2,exp1,exp2,num2;
    T den2,num1,den1,sdn0;
    T stgz0,rat1,rat2,tgz0;
    ea1   = -two*beta*H;
    ea2   = -beta*H; 
    if constexpr(which_tan == 1)
    {
       tgz0  = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
       tgz0 = approximated_tan<T,reg_width>(z0); 
    }
    ctgz0 = one/tgz0; 
    sdn0  = dn0*dn0; 
    if constexpr(which_exp == 1)
    {
        exp1  = std::exp(ea1);
    }
    else if constexpr(which_exp == 2)
    {
        exp1  = exp_estrin_scheme<T,reg_width>(ea1);
    }
    num1  = beta*a*sdn0*ctgz0;
    cosz0 = std::cos(z0);
    den1  = cosz0*cosz0;
    if constexpr(which_exp == 1)
    { 
        exp2  = std::exp(ea2);
    }
    else if constexpr(which_exp == 2)
    {
        exp2  = exp_estrin_scheme<T,reg_width>(ea2);
    }
    rat1  = num1/den1; 
    stgz0 = two*(tgz0*tgz0); 
    den2  = std::sqrt(one+stgz0*(H/a));
    num2  = exp1-exp2; 
    rat2  = num2/den2; 
    L1    = rat1*rat2;
    return (L1); 
}

/*
    Formula: 3.41, page: 68
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_tan, std::int32_t which_exp,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_solution_L2_f341(const T dn0,const T beta,
                            T z0, const T H) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
     static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T half= static_cast<T>(0.5);
    constexpr T a   = static_cast<T>(6378.0);
    constexpr T C1253314137315500251207882642406 = static_cast<T>(1.253314137315500251207882642406);
    T L2;
    T sba, ctgz0;
    T sctgz0, tbH, phi1, phi2; 
    T exp1, bactgz0, t0, t1;
    sba    = std::sqrt(beta*a);
    if constexpr(which_tan == 1)
    {
        ctgz0  = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0  = one/approximated_tan<T,reg_width>(z0);
    }
    sctgz0 = ctgz0*ctgz0; 
    bactgz0= beta*a*sctgz0; 
    tbH    = two*beta*H; 
    t0     = dn0*std::sqrt(beta*a*ctgz0);
    if constexpr(which_exp == 1)
    {
         exp1 = std::exp(sctgz0*half)*C1253314137315500251207882642406;
    }  
    else if constexpr(which_exp == 2)
    {
         exp1 = exp_estrin_scheme<T,reg_width>(sctgz0*half)*C1253314137315500251207882642406;
    }             
    phi1   = prob_integral<T,reg_width>(std::sqrt(bactgz0*tbH));
    phi2   = prob_integral<T,reg_width>(std::sqrt(bactgz0));
    t1     = phi1-phi2; 
    L2     = t0*exp1*t1;
    return (L2);
}

/*
    Formula: 3.42, page: 68
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_tan, std::int32_t which_exp,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_solution_L3_f342(const T dn0,const T beta,
                            T z0, const T H) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T four= static_cast<T>(4.5);
    constexpr T a   = static_cast<T>(6378.0);
    constexpr T C1253314137315500251207882642406 = static_cast<T>(1.253314137315500251207882642406);
    T L3;
    T sba, ctgz0;
    T sctgz0, tbH, phi1, phi2; 
    T exp1, bactgz0, t0, t1;
    sba   = std::sqrt(two*beta*a);
    if constexpr(which_tan == 1)
    {
        ctgz0  = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0  = one/approximated_tan<T,reg_width>(z0);
    }
    sctgz0 = ctgz0*ctgz0; 
    bactgz0= two*beta*a*sctgz0; 
    tbH    = four*beta*H; 
    t0     = dn0*std::sqrt(beta*a*ctgz0);
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(sctgz0)*C1253314137315500251207882642406;
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(sctgz0)*C1253314137315500251207882642406;
    }               
    phi1   = prob_integral<T,reg_width>(std::sqrt(bactgz0+tbH));
    phi2   = prob_integral<T,reg_width>(std::sqrt(bactgz0));
    t1     = phi1-phi2; 
    L3     = t0*exp1*t1;
    return (L3);
}

/*
   Formula: 3.45, computing the angle of Refraction (0 < z0 < 90(deg)) for
   arbitrary value of n(h)
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_sin, std::int32_t which_tan,
         std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_f345(const T n0, const T nh,
                        T z0, const T dn0, const T beta,
                        const T H) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_sin == 1 || which_sin == 2,
                  "Invalid argument passed: accepting only: which_sin == 1 or which_sin == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T a = static_cast<T>(6378.0);
    constexpr T zero = static_cast<T>(0.0);
    constexpr T one = static_cast<T>(1.0);
    T alpha;
    T ctgz0, ln0nh, ssecz0,badn0, ctgzsec0;
    T t0, t1, t2; 
    T L1, L2, L3;
    badn0  = beta*a*dn0;
    L1     = zero;
    if constexpr(which_tan == 1)
    { 
        ctgz0  = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0  = one/approximated_tan<T,reg_width>(z0);
    }
    L2       = zero; 
    ln0nh    = std::log(n0/nh); 
    L3       = zero; 
    if constexpr(which_sin == 1)
    {
        t0 = one/std::sin(z0);
    }
    else if constexpr(which_sin == 2)
    {
        t0 = one/sin_horner_scheme<T,reg_width>(z0);
    }
    ssecz0   = t0*t0;
    L1       = analytic_solution_L1_f337<T,reg_width,which_tan,which_exp>(beta,dn0,z0,H);
    t0       = -ctgz0*ln0nh+L1; 
    ctgzsec0 = ctgz0*ssecz0;
    L2       = analytic_solution_L2_f341<T,reg_width,which_tan,which_exp>(dn0,beta,z0,H);
    t1       = ctgzsec0*L2;
    L3       = analytic_solution_L3_f342<T,reg_width,which_tan,which_exp>(dn0,beta,z0,H);
    t2       = badn0*ctgzsec0*(L3-L2);
    alpha    = t0+t1+t2;
    return (alpha);
}

/*
       ! The angle of arrival close to horizon.
       ! formula 3.51, page: 70
       ! analytic solution L2 for angle near 90 (deg)
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp, std::int32_t which_tan,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_solution_n90_L2_f351(const T dn0, const T beta, T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T a = static_cast<T>(6378.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T one = static_cast<T>(1.0);
    constexpr T C1253314137315500251207882642406 = static_cast<T>(1.253314137315500251207882642406);
    constexpr T C0318309886183790671537767526745 = static_cast<T>(0.318309886183790671537767526745);
    T sba, tgz0, ctgz0;
    T earg, exp1, t0, t1, strm;
    T L2;
    sba  = std::sqrt(beta*a);
    if constexpr(which_tan == 1)
    {
        tgz0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }
    ctgz0= one/tgz0;
    earg = beta*a/(two*tgz0*tgz0);
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(earg);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }
    t0   = dn0*(sba/tgz0)*exp1; 
    strm = std::sqrt(two*beta*a*C0318309886183790671537767526745);
    t1   = C1253314137315500251207882642406*(one-strm*ctgz0);                   
    L2   = t0*t1;
    return (L2);
}

/*
       ! The angle of arrival close to horizon.
       ! formula 3.51, page: 70
       ! analytic solution L3 for angle near 90 (deg)
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp, std::int32_t which_tan,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_solution_n90_L3_f351(const T dn0, const T beta, T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T a = static_cast<T>(6378.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T one = static_cast<T>(1.0);
    constexpr T four = static_cast<T>(4.0);
    constexpr T C1253314137315500251207882642406 = static_cast<T>(1.253314137315500251207882642406);
    constexpr T C0318309886183790671537767526745 = static_cast<T>(0.318309886183790671537767526745);
    T sba, tgz0, ctgz0;
    T earg, exp1, t0, t1, strm;
    T L3;
    sba  = std::sqrt(two*beta*a);
    if constexpr(which_tan == 1)
    {
        tgz0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }
    ctgz0 = one/tgz0;
    earg = beta*a/(tgz0*tgz0);
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(earg);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }       
    t0   = dn0*(sba/tgz0)*exp1; 
    strm = std::sqrt(four*beta*a*C0318309886183790671537767526745);
    t1   = C1253314137315500251207882642406* (one-strm*ctgz0);          
    L3   = t0*t1;
    return (L3);
}

/*
    ! The angle of arrival close to horizon.
    ! formula 3.51, page: 70
    ! The whole solution for angle alpha near 90 (deg)
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp, std::int32_t which_tan,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T  refraction_angle_n90_f351(const T dn0,const T beta,
                             T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T a   = static_cast<T>(6378.0);
    constexpr T one = static_cast<T>(1.0);
    T ctgz0, badn0, cosz0, scosz0;
    T L2, L3, t0, t1, rat;
    T alpha;
    cosz0 = std::cos(z0);
    badn0 = beta*dn0*a;
    if constexpr(which_tan == 1)
    {
        ctgz0 = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0 = one/approximated_tan<T,reg_width>(z0);
    }
    scosz0= cosz0*cosz0; 
    L2  = analytic_solution_n90_L2_f351<T,reg_width,which_exp,which_tan>(dn0,beta,z0);
    rat = ctgz0/scosz0; 
    t0  = -dn0*ctgz0+(one-badn0);
    L3  = analytic_solution_n90_L3_f351<T,reg_width,which_exp,which_tan>(dn0,beta,z0);
    t1  = rat*L2+badn0*rat*L3; 
    alpha = t0*t1;
    return (alpha); 
}

/*
 z0 = 90°
 ! formula: 3.52, page: 71
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_at90_f352(const T dn0, const T beta)
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    constexpr T a = static_cast<T>(6378.0);
    constexpr T half = static_cast<T>(2.0);
    constexpr T one = static_cast<T>(1.0);
    T constexpr C041421356237309504880168872421 = static_cast<T>(0.41421356237309504880168872421);
    T constexpr C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    T t0, t1;
    T alpha;
    t0 = dn0*std::sqrt((C314159265358979323846264338328*beta*a)*half);
    t1 = one+C041421356237309504880168872421*beta*a*dn0; 
    alpha = t0*t1;
    return (alpha);
}

/*
   ! formula: 4.2, page 73.
   For the wavelengths <= 5cm.
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp, std::int32_t which_tan,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L1_gl5cm_f42(const T dn0, const T beta,
                            T z0, const T H) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T a   = static_cast<T>(6378.0);
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    T ctgz0, secz0, tgz0, betaH; 
    T t0, t1, exp1, exp2; 
    T sdn0ba, trm1, trm2, trm3;
    T L1; 
    betaH  = beta*H;
    if constexpr(which_tan == 1)
    {
        t0     = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0     = approximated_tan<T,reg_width>(z0);
    }
    ctgz0  = one/t0;
    sdn0ba = -dn0*dn0*beta*a;
    tgz0   = t0*t0;
    t1     = one/std::cos(z0); 
    secz0  = t1*t1; 
    if constexpr (which_exp == 1)
    {
        exp1   = std::exp(-betaH);
    }
    else if constexpr(which_exp == 2)
    {
        exp1   = exp_estrin_scheme<T,reg_width>(-betaH);
    }
    ctgz0  = one/t0; 
    if constexpr(which_exp == 1)
    {
        exp2   = std::exp(-two*betaH);
    }
    else if constexpr(which_exp == 2)
    {
        exp2   = exp_estrin_scheme<T,reg_width>(-two*betaH);
    }
    trm1   = sdn0ba*ctgz0*secz0; 
    trm2   = exp1-exp2; 
    trm3   = std::sqrt(one+two*tgz0*(H/a));
    L1     = trm1*trm2*trm3;
    return (L1);
}

/*
   ! formula: 4.3, page 73.
   For the wavelengths <= 5cm.
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp,
         std::int32_t which_tan, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L2_gl5cm_f43(const T dn0, const T beta,
                            T z0, const T H) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    T constexpr C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    constexpr T a   = static_cast<T>(6378.0);
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T half= static_cast<T>(0.5);
    T piba2, ctgz0, bactgz0, exp1; 
    T t0, t1, trm1, trm2, trm3;
    T L2;
    piba2  = std::sqrt((C314159265358979323846264338328*beta*a)*half);
    if constexpr(which_exp == 1)
    {
        ctgz0  = one/std::tan(z0);
    }
    else if constexpr(which_exp == 2)
    {
        ctgz0  = one/approximated_tan<T,reg_width>(z0);
    }
    bactgz0= beta*a*ctgz0*ctgz0; 
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(bactgz0*half);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(bactgz0*half);
    }
    trm1   = dn0*std::sqrt(piba2)*ctgz0;
    t0     = prob_integral<T,reg_width>(std::sqrt(bactgz0+two*beta*H));
    t1     = prob_integral<T,reg_width>(std::sqrt(bactgz0));
    trm3   = t0-t1; 
    trm2   = trm1*exp1; 
    L2     = trm2*trm3;
    return (L2);
}

/*
   ! formula: 4.3, page 73.
   For the wavelengths <= 5cm.
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp,
         std::int32_t which_tan, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L3_gl5cm_f43(const T dn0,const T beta,
                            T z0, const T H) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    T constexpr C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    T constexpr a    = static_cast<T>(6378.0);
    T constexpr two  = static_cast<T>(2.0);
    T constexpr one  = static_cast<T>(1.0);
    T constexpr four = static_cast<T>(4.0);
    T piba, ctgz0, bactgz0, exp1; 
    T t0, t1, trm1, trm2, trm3;
    T L3;
    piba   = std::sqrt(C314159265358979323846264338328*beta*a);
    if constexpr(which_tan == 1)
    {
        ctgz0  = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0  = one/approximated_tan<T,reg_width>(z0);
    }
    bactgz0= beta*a*ctgz0*ctgz0;
    if constexpr(which_exp == 1)
    { 
        exp1 = std::exp(bactgz0);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(bactgz0);
    }
    trm1   = dn0*sqrt(piba)*ctgz0; 
    t0     = prob_integral<T,reg_width>(std::sqrt(two*bactgz0+four*beta*H));
    t1     = prob_integral<T,reg_width>(std::sqrt(two*bactgz0));
    trm3   = t0-t1; 
    trm2   = trm1*exp1; 
    L3     = trm2*trm3;
    return (L3);
}


/*
   ! formula: 4.1, page 73.
   For the wavelengths <= 5cm.
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width, std::int32_t which_exp,
         std::int32_t which_tan, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_gl5cm_f41(const T n0,const T nh, T z0,
                             const T beta, const T dn0,
                             const T H) noexcept 
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2."); 
    constexpr T a   = static_cast<T>(6378.0);
    constexpr T one = static_cast<T>(1.0);
    T L1, L2, L3, alpha; 
    T ctgz0, lnn0nh, ssecz, badn0; 
    T t0, t1, trm1, trm2, trm3;
    badn0  = beta*a*dn0; 
    if constexpr(which_tan == 1)
    {
        ctgz0  = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0  = one/approximated_tan<T,reg_width>(z0);
    }
    lnn0nh = std::log(n0/nh);
    L1     = analytic_sol_L1_gl5cm_f42<T,reg_width,which_exp,which_tan>(dn0,beta,z0,H);
    t0     = one/std::cos(z0);
    ssecz  = t0*t0; 
    t1     = ctgz0*ssecz; 
    L2     = analytic_sol_L2_gl5cm_f43<T,reg_width,which_exp,which_tan>(dn0,beta,z0,H);
    trm1   = -ctgz0*lnn0nh+L1; 
    L3     = analytic_sol_L3_gl5cm_f43<T,reg_width,which_exp,which_tan>(dn0,beta,z0,H);
    trm2   = t1*L2; 
    trm3   = badn0*t1*(L3-L2);
    alpha  = trm1+trm2+trm3; 
    return (alpha);
}

/*
   Averaged refractive index, formula: 4.12
   h     ! height 
   d     ! height a maximum of layer F2
   f     ! center signal frequency
   Nmf   ! electron density in layer F2
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refractive_idx_lo_ionosphere_f412(const T h,const T d, const T f,
                                    const T Nmf) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    T n;
    T dnm, hd, hhdd, fcr;
    fcr = std::sqrt(static_cast<T>(80.8)*Nmf);
    hd  = h/d; 
    dnm = fcr*fcr/(two*f*f);
    hhdd= hd*hd; 
    n   = one-dnm*(two*hd-hhdd);
    return (n);
}

/*
    Averaged refractive index, formula: 4.13
    h     ! height 
    d     ! height a maximum of layer F2
    f     ! center signal frequency
    Nmf   ! electron density in layer F2
    beta  ! diminishing speed of electron concentration in layer F2
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_exp,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refractive_idx_hi_ionosphere_f413(const T h, const T d,
                                    const T f, const T Nmf,
                                    const T beta) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    T n; 
    T dnm, fcr, earg, exp1; 
    fcr = std::sqrt(static_cast<T>(80.8)*Nmf);
    dnm = fcr*fcr/(two*f*f);
    earg= -beta*(h-d);
    if constexpr (which_exp == 1)
    {
        exp1 = std::exp(earg);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }
    n   = one-dnm*exp1;
    return (n);
}

/*
   Compute `delta-nM` value, formula 4.14, page: 77
   fc -- centered carrier frequency
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T compute_delnM_f414(const T fc, const T Nmf) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    T dnM;
    T fcr,sfc;
    sfc = static_cast<T>(2.0)*fc*fc; 
    fcr = std::sqrt(static_cast<T>(80.8)*Nmf);
    dnM = (fcr*fcr)/sfc;
    return (dnM); 
}

/*
    Formula: 4.21
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_exp,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T compute_delnEps_f421(const T fc,const T Nmf,
                       const T beta, const T d) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T dnE; 
    T dnM, earg, exp1; 
    earg = beta*d; 
    dnM  = compute_delnM_f414<T,reg_width>(fc,Nmf);
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(earg);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }
    dnE  = dnM*exp1;
    return (dnE);
}

/*
   ! An analytic solution of `L1` component integral
   Low Ionosphere
   Formula: 4.18
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,
         std::int32_t which_cos,std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L1_lo_iono_f418(const T fc,const T Nmf,
                               T z0,const T d, const T R0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    T C10 = static_cast<T>(10.0); 
    T C19 = static_cast<T>(19.0);
    T C1  = static_cast<T>(1.0);
    T C2  = static_cast<T>(2.0);
    T C3  = static_cast<T>(3.0);
    T C5  = static_cast<T>(5.0);
    T C6  = static_cast<T>(6.0);
    T C12 = static_cast<T>(12.0);
    T delnM, m, c2mm, c12m; 
    T ctgz0, cos2z0, c3m, tgz0; 
    T c5mm, sqr, t0, t1, t2, t3; 
    T trm1, trm2, trm3, trm4;
    T L1;
    delnM = compute_delnM_f414<T,reg_width>(fc,Nmf);
    if constexpr(which_tan == 1)
    {
        tgz0  = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0  = approximated_tan<T,reg_width>(z0);
    }
    ctgz0 = C1/tgz0; 
    m     = (tgz0*tgz0*d)/R0;
    sqr   = std::sqrt(C1+C2*m);
    if constexpr(which_cos == 1)
    {
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    cos2z0= t0*t0; 
    t1    = ctgz0/cos2z0;
    t2    = (-C2*delnM)/m;
    c5mm  = C5*m*m; 
    trm1  = t2*t1; 
    c3m   = 3*m;
    trm2  = (C1-sqr)+(C1/c3m)*m-C1*sqr+C1;
    t2    = (C2*delnM*delnM)/c5mm;
    t3    = tgz0/cos2z0; 
    trm3  = t2*t3; 
    c2mm  = C2/(m*m);
    c12m  = C12/m; 
    t1    = c2mm+c12m+C19+C6*m; 
    t2    = c2mm+(C10/m)+C10; 
    trm4  = (C1/sqr)*t1-t2;
    L1    = trm1*trm2+trm3*trm4;
    return (L1);
}  

/*
   ! Formula: 4.22, page: 78
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,
         std::int32_t which_cos,std::int32_t which_exp, 
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L01_hi_iono_f422(const T fc, const T Nmf,
                                const T beta, const T d,
                                const T R0, T z0, const T D1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T L01; 
    T sdnE, ctgz0, sec2z0, bd;
    T bD1,  strm,  exp1,  exp2; 
    T exp3, exp4, trm1, trm2; 
    T t0, t1, tg2z0, trm3;
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    t0    = compute_delnEps_f421<T,reg_width>(fc,Nmf,beta,d);
    bd    = beta*d; 
    bD1   = beta*D1; 
    if constexpr(which_tan == 1)
    {
        ctgz0 = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0 = one/approximated_tan<T,reg_width>(z0);
    }
    sdnE  = t0*t0; 
    if constexpr(which_cos == 1)
    {
        t1 = one/std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t1 = one/cos_estrin_scheme<T,reg_width>(z0);
    }
    sec2z0= t1*t1; 
    if constexpr(which_tan == 1)
    {
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    tg2z0 = t0*t0; 
    strm  = std::sqrt((one+two*tg2z0*d)/R0);
    trm1  = sdnE*beta*R0*ctgz0*sec2z0;
    if constexpr(which_exp == 1)
    {
        exp1  = std::exp(-bd);
        exp2  = std::exp(-two*bd);
        exp3  = std::exp(-bD1);
        exp4  = std::exp(-two*bD1);
    }
    else if constexpr(which_exp == 2)
    {
        exp1  = exp_estrin_scheme<T,reg_width>(-bd);
        exp2  = exp_estrin_scheme<T,reg_width>(-two*bd);
        exp3  = exp_estrin_scheme<T,reg_width>(-bD1);
        exp4  = exp_estrin_scheme<T,reg_width>(-two*bD1);
    }
    trm2  = (exp1-exp2)*strm;
    trm3  = (exp3-exp4)*strm;
    L01   = trm1*(trm2-trm3);
    return (L01);
}

/*
   ! Formula 4.23, page: 78
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_exp, 
         std::int32_t which_tan, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L02_hi_iono_f423(const T fc, const T Nmf,
                                const T beta, const T d,
                                const T R0, T z0, const T D1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    constexpr T C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T half= static_cast<T>(0.5);
    T dnEps, ctgz0, sctgz0, sqr;
    T bRctgz0, sqr1, sqr2, exp1; 
    T prob1, prob2, trm1, trm2; 
    T L02;
    sqr     = std::sqrt(C314159265358979323846264338328*beta*R0*half);
    if constexpr(which_tan == 1)
    {
        ctgz0   = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0   = one/approximated_tan<T,reg_width>(z0);
    }
    dnEps   = compute_delnEps_f421<T,reg_width,which_exp>(fc,Nmf,beta,d);
    sctgz0  = ctgz0*ctgz0; 
    bRctgz0 = beta*R0*sctgz0;
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(bRctgz0*half); 
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(bRctgz0*half);
    }
    sqr1 = std::sqrt(bRctgz0+two*beta*D1);
    sqr2 = std::sqrt(bRctgz0+two*beta*d);
    trm1 = dnEps*sqr*ctgz0*exp1; 
    prob1 = prob_integral<T,reg_width>(sqr1);
    prob2 = prob_integral<T,reg_width>(sqr2);
    trm2  = prob1-prob2;
    L02   = trm1*trm2;
    return (L02);
}

/*
    ! formula 4.24, page: 78
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_exp, 
         std::int32_t which_tan, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L03_hi_iono_f424(const T fc, const T Nmf,
                                const T beta, const T d,
                                const T R0, T z0, const T D1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    constexpr T C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T four= static_cast<T>(4.0);
    T L03;
    T dnEps, ctgz0, sctgz0, sqr;
    T bRctgz0, sqr1, sqr2, exp1; 
    T prob1, prob2, trm1, trm2; 
    sqr = std::sqrt(C314159265358979323846264338328*beta*R0);
    if constexpr(which_tan == 1)
    {
        ctgz0   = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0   = one/approximated_tan<T,reg_width>(z0);
    }
    dnEps   = compute_delnEps_f421<T,reg_width,which_exp>(fc,Nmf,beta,d);
    sctgz0  = ctgz0*ctgz0; 
    bRctgz0 = beta*R0*sctgz0;
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(bRctgz0); 
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(bRctgz0);
    }
    sqr1 = std::sqrt(two*bRctgz0+four*beta*D1);
    sqr2 = std::sqrt(two*bRctgz0+four*beta*d);
    trm1 = dnEps*sqr*ctgz0*exp1; 
    prob1= prob_integral<T,reg_width>(sqr1);
    prob2= prob_integral<T,reg_width>(sqr2);
    trm2 = prob1-prob2; 
    L03  = trm1*trm2;
    return (L03);
}

/*
   ! formula: 4.20, page: 78
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,
         std::int32_t which_cos,std::int32_t which_exp, 
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L2_hi_iono_f420(const T fc, const T Nmf,
                                const T beta, const T d,
                                const T R0, T z0, const T D1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T L2; 
    T L01, L02, L03; 
    T dnEps, ctgz0, i2cosz0, ssecz0; 
    T trm1, trm2, trm3, t0, t1;
    constexpr T one = static_cast<T>(1.0);
    if constexpr(which_tan == 1)
    {
        ctgz0  = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0  = one/approximated_tan<T,reg_width>(z0);
    } 
    dnEps  = compute_delnEps_f421<T,reg_width,which_exp>(fc,Nmf,beta,d);
    if constexpr(which_cos == 1)
    {
        t0     = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0     = cos_estrin_scheme<T,reg_width>(z0);
    }
    t1     = one/t0; 
    ssecz0 = t1*t1; 
    i2cosz0= one/(t0*t0); 
    L01    = analytic_sol_L01_hi_iono_f422<T,reg_width,which_tan,which_cos,which_exp>(fc,Nmf,beta,d,R0,z0,D1);
    trm1   = L01+(one-beta*R0*dnEps);
    L02    = analytic_sol_L02_hi_iono_f423<T,reg_width,which_exp,which_tan>(fc,Nmf,beta,d,R0,z0,D1);
    trm2   = ctgz0*ssecz0*L02; 
    L03    = analytic_sol_L03_hi_iono_f424<T,reg_width,which_exp,which_tan>(fc,Nmf,beta,d,R0,z0,D1);
    trm3   = dnEps*beta*R0*ctgz0*i2cosz0*L03; 
    L2     = trm1+trm2+trm3;
    return (L2); 
}

/*
   ! formula: 4.15, page: 77
   L1 -- the lower Ionospheric refraction angle
   L2 -- the upper Ionospheric refraction angle
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,
         std::int32_t which_cos,std::int32_t which_exp, 
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_in_iono_f415(const T fc, const T Nmf,
                                const T beta, const T d,
                                const T R0, T z0, const T D1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T L;
    T L1, L2;
    L1 = analytic_sol_L1_lo_iono_f418<T,reg_width,which_tan,which_cos>(fc,Nmf,z0,d,R0);
    L2 = analytic_sol_L2_hi_iono_f420<T,reg_width,which_tan,which_cos,which_exp>(fc,Nmf,beta,d,R0,z0,D1);
    L  = L1+L2;
    return (L);   
}

/*
   ! 1. m<t 1 и z0 <60°.
      ! formula: 4.25, page: 79
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,
        std::int32_t which_cos, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_iono_z0le60_f425(const T fc,const T Nmf,
                                    const T d, const T R0,
                                    T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    constexpr T half = static_cast<T>(0.5);
    constexpr T C0666666666666666666666666666667 = static_cast<T>(0.666666666666666666666666666667);
    T delnM, dR0, tgz0, scosz0;
    T trm1, trm2, t0;
    T alpha;
    dR0    = d/R0; 
    if constexpr(which_tan == 1)
    {
        tgz0 = std::tan(z0); 
    }
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }
    if constexpr(which_cos == 1)
    {
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    scosz0 = t0*t0; 
    delnM  = compute_delnM_f414<T,reg_width>(fc,Nmf);
    trm2   = tgz0/scosz0;
    t0     = delnM*half; 
    trm1   = C0666666666666666666666666666667*delnM*dR0; 
    alpha  = (trm1+t0)*trm2;
    return (alpha);
}

/*
   ! m > 1 и z0=90°.
    ! formula: 4.28, page: 79
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,
        std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_iono_z0eq90_f428(const T fc,const T Nmf,
                                    const T d, const T R0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    T alpha; 
    constexpr T C1666666666666666666666666666667 = static_cast<T>(1.666666666666666666666666666667);
    constexpr T C48                              = static_cast<T>(4.8); 
    T delnM, R02d, sqr, sqrp3;
    T trm1, trm2;
    R02d   = R0/(d+d);
    delnM  = compute_delnM_f414<T,reg_width>(fc,Nmf);
    sqr    = std::sqrt(R02d);
    trm1   = C1666666666666666666666666666667*delnM*sqr; 
    sqrp3  = sqr*sqr*sqr; 
    trm2   = C48*delnM*delnM*sqrp3; 
    alpha  = trm1+trm2;
    return (alpha); 
}

/*
  An averaged refraction index
 ! 0<=h<=H1
 ! formula: 4.29, page: 80
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_exp,
        std::size_t SimdLen = reg_width / sizeof(T)>
static inline
T n_avg_0_h_H1_f429(const T deln0, const T beta, const T h) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    T n; 
    T bh, exp1; 
    bh  = -beta*h; 
    if constexpr(which_exp == 1)
    {
        exp1= std::exp(bh);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(bh);
    }
    n   = one+deln0*exp1;
    return (n);
}

/*  
    Averaged refractive index
   ! H1<=h<=H2
   ! formula: 4.30, page: 80
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,
        std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T n_avg_H1_h_H2_f430(const T fc, const T Nmf,
                     const T h, const T H1,
                     const T H2) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    T n; 
    T delNm, rat1;
    T rat2, trm1, trm2, t0, t1;  
    t0   = h-H1; 
    t1   = H2-H1; 
    rat1 = t0/t1; 
    delNm= compute_delnM_f414<T,reg_width>(fc,Nmf);
    rat2 = (t0*t0)/(t1*t1);
    trm1 = one-delNm; 
    trm2 = two*rat1-rat2; 
    n    = trm1*trm2;
    return (n); 
}

/*   
     Averaged refractive index.
    ! H2<=h<=H3
    ! formula: 4.31, page: 80
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_exp,
        std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T n_avg_H2_h_H3_f431(const T fc,const T Nmf,const T beta,
                     const T h,const T H2) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    T n; 
    T hH2, earg, exp1, delnM;
    hH2  =  h-H2; 
    earg = -beta*hH2;
    delnM=  compute_delnM_f414<T,reg_width>(fc,Nmf);
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(earg);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }
    n    = one-delnM*exp1;
    return (n);
}

/*
    Averaged refractive index.
    Formula: 4.39
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,
         std::int32_t which_cos,std::int32_t which_exp, 
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L11_lo_iono_f439(const T deln0,const T beta, const T a,
                                T z0, const T H1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    T L11; 
    T ctgz0, ssecz0, stgz0, delba;
    T bH1, sqr, sqrtrm, t0, t1; 
    T exp1, exp2, trm1, trm2;
    bH1    = beta*H1; 
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(-bH1);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(-bH1);
    }
    if constexpr(which_cos == 1)
    {
        t0  = one/std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0  = one/cos_estrin_scheme<T,reg_width>(z0);
    }
    ssecz0 = t0*t0; 
    delba  = deln0*deln0*beta*a;
    if constexpr(which_tan == 1)
    { 
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    stgz0  = t0*t0; 
    t1     = one/t0; 
    ctgz0  = t1*t1; 
    trm1   = delba*ctgz0*ssecz0;
    if constexpr(which_exp == 1)
    { 
        exp2 = std::exp(-two*bH1);
    }
    else if constexpr(which_exp == 2)
    {
        exp2 = exp_estrin_scheme<T,reg_width>(-two*bH1);
    }
    sqrtrm = one+(two*stgz0*H1)/a; 
    sqr    = std::sqrt(sqrtrm);
    trm2   = (exp1-exp2)*sqr; 
    L11    = trm1*trm2;
    return (L11);
}

#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp,std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L12_lo_iono_f440(const T deln0,const T beta, const T a,
                                T z0, const T H1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T L12;
    constexpr T C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    constexpr T one = static_cast<T>(1.0);
    constexpr T half= static_cast<T>(0.5);
    constexpr T two = static_cast<T>(2.0);
    T ctgz0, piba, bactgz0, sctgz0;  
    T prob1, prob2; 
    T trm1, trm2, exp1, t0, t1; 
    piba    = C314159265358979323846264338328*beta*a*half; 
    if constexpr(which_tan == 1)
    {
        ctgz0 = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0 = one/approximated_tan<T,reg_width>(z0);
    }
    sctgz0  = ctgz0*ctgz0; 
    bactgz0 = beta*a*sctgz0;
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(bactgz0*half);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(bactgz0*half);
    }
    trm1 = deln0*std::sqrt(piba)*ctgz0*exp1; 
    t0   = std::sqrt(bactgz0+two*beta*H1);
    t1   = std::sqrt(bactgz0);
    prob1 = prob_integral<T,reg_width>(t0);
    prob2 = prob_integral<T,reg_width>(t1);
    trm2  = prob1-prob2; 
    L12   = trm1*trm2;
    return (L12); 
}

#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp,std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L13_lo_iono_f441(const T deln0,const T beta, const T a,
                                T z0, const T H1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T four= static_cast<T>(4.0);
    T ctgz0, piba, bactgz0, sctgz0;  
    T prob1, prob2;
    T trm1, trm2, exp1, t0, t1;
    T L13;
    piba  = C314159265358979323846264338328*beta*a;
    if constexpr(which_tan == 1)
    {
        ctgz0 = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0 = one/approximated_tan<T,reg_width>(z0);
    }
    sctgz0  = ctgz0*ctgz0; 
    bactgz0 = beta*a*sctgz0;
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(bactgz0);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(bactgz0);
    }
    trm1 = deln0*std::sqrt(piba)*ctgz0*exp1; 
    t0   = std::sqrt((two*bactgz0)+four*beta*H1);
    t1   = std::sqrt(two*bactgz0);
    prob1 = prob_integral<T,reg_width>(t0);
    prob2 = prob_integral<T,reg_width>(t1);
    trm2  = prob1-prob2; 
    L13   = trm1*trm2;
    return (L13); 
}

/*
   ! refraction angle whole atmosphere (lower part).
      ! formula: 4.38, page: 82
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, std::int32_t which_cos, 
         std::int32_t which_exp,std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T  refraction_angle_atmos_L1_lo_f438(const T deln0,const T beta, const T a,
                                     T z0, const T H1) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    constexpr T one = static_cast<T>(1.0);
    T L1; 
    T L11, L12, L13; 
    T badln0, ctgz0, ssecz0; 
    T trm1, trm2, trm3, t0;  
    badln0 = beta*a*deln0; 
    if constexpr(which_tan == 1)
    {
        ctgz0  = one/std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        ctgz0  = one/approximated_tan<T,reg_width>(z0);
    }
    if constexpr(which_cos == 1)
    {
        t0     = one/std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0     = one/cos_estrin_scheme<T,reg_width>(z0);
    }
    ssecz0 = t0*t0; 
    L11    = analytic_sol_L11_lo_iono_f439<T,reg_width,which_tan,which_cos,which_exp>(deln0,beta,a,z0,H1);
    trm1   = L11+(one-badln0);
    L12    = analytic_sol_L12_lo_iono_f440<T,reg_width,which_tan,which_exp>(deln0,beta,a,z0,H1);
    trm2   = ctgz0*ssecz0*L12; 
    L13    = analytic_sol_L13_lo_iono_f441<T,reg_width,which_tan,which_exp>(deln0,beta,a,z0,H1);
    trm3   = badln0*ctgz0*ssecz0*L13; 
    L1     = L11*L12+L13;
    return (L1);
}

/*
   Formula: 4.43, page: 82
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_sin, 
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L21_med_iono_f443(const T fc,const T Nmf,const T H1,
                                 const T H2,const T a, T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_sin == 1 || which_sin == 2,
                  "Invalid argument passed: accepting only: which_sin == 1 or which_sin == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T third = static_cast<T>(0.3333333333333333333333333333333333333333);
    constexpr T C000015678896205707118218877391 = static_cast<T>(0.00015678896205707118218877391);
    T L21; 
    T delnM, ctgz0, stgz0, issinz0; 
    T sqrtrm1, sqrtrm2, t0, t1, athrd; 
    T trm1, trm2, trm3, trm4, trm5;
    if constexpr(which_tan == 1)
    {
        t1 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t1 = approximated_tan<T,reg_width>(z0);
    }
    ctgz0 = one/t1;
    if constexpr(which_sin == 1)
    {
        t0  = std::sin(z0);
    }
    else if constexpr(which_sin == 2)
    {
        t0  = sin_horner_scheme<T,reg_width>(z0);
    }
    issinz0= one/(t0*t0);
    athrd  = a*third;
    stgz0  = t1*t1; 
    delnM  = compute_delnM_f414<T,reg_width>(fc,Nmf);
    t0     = one/((H2-H1)*(H2-H1));
    trm1   = two*delnM*a*t0*ctgz0*issinz0;
    sqrtrm1= (stgz0*H1)*C000015678896205707118218877391;
    sqrtrm2= (stgz0*H2)*C000015678896205707118218877391;
    t0     = std::sqrt(one+two*sqrtrm2);
    t1     = std::sqrt(one+two*sqrtrm1);
    trm2   = H2*(t0-t1);
    trm4   = one-sqrtrm1*t1; 
    trm3   = one-sqrtrm2*t0; 
    trm5   = ctgz0*ctgz0*(trm3-trm4)*athrd; 
    L21    = trm1*trm2+trm5;
    return (L21);
}

/*
   Formula: 4.44, page: 82
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, std::int32_t which_cos, 
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L22_med_iono_f444(const T deln0, const T fc, const T Nmf,
                                 const T H1, const T H2, const T a, T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    T L22; 
    T stgz0, delnM, b4, tgz0;  
    T b2, b3, H1s, H2s; 
    T p, q, g, b, H2H1p4; 
    T trm1, trm2, lrat, rrat; 
    T t0, t1, t2, t3, cosz, t4;
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T half= static_cast<T>(0.5);
    constexpr T five= static_cast<T>(5.0);
    constexpr T ten = static_cast<T>(10.0);
    constexpr T eight= static_cast<T>(8.0);
    if constexpr(which_tan == 1)
    {
        tgz0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }
    stgz0   = tgz0*tgz0; 
    delnM   = compute_delnM_f414<T,reg_width>(fc,Nmf);
    b       = (two*stgz0)/a;
    H2s     = H2*H2; 
    b4      = b*b*b*b; 
    H1s     = H1*H1; 
    t1      = (H2-H1)*(H2-H1);
    H2H1p4  = t1*t1; 
    g       = H2s-t1*(one+deln0/delnM);
    b2      = b*b; 
    b3      = b2*b; 
    t0      = eight+static_cast<T>(24.0)*b*H2;
    t1      = static_cast<T>(19.0)*b2*H2s; 
    t2      = static_cast<T>(3.0)*b3*H2s*H2; 
    if constexpr(which_cos == 1)
    {
        cosz = std::cos(z0); 
    }
    else if constexpr(which_cos == 2)
    {
        cosz = cos_estrin_scheme<T,reg_width>(z0);
    }
    t3      = five*b2*g; 
    t4      = one+b*H2; 
    p       = t0+t1+t2+t3+t4; 
    t0      = eight+static_cast<T>(4.0)*b*H1-b2*H2s;  
    t1      = b3*(H2s*H2)*half+static_cast<T>(20.0)*b*H2;
    t2      = ten*b2*H2s+ten*b2*H1*H2; 
    t3      = five*b3*H1s*H2*half+five*b3*H1*H2s; 
    t4      = five*b2*g+five*b3*g*(H1+H2)*half; 
    q       = t0+t1+t2-t3+t4; 
    lrat    = p/std::sqrt(one+b*H2);
    rrat    = q/std::sqrt(one+b*H1);
    trm2    = lrat-rrat; 
    t0      = eight*tgz0*delnM*delnM; 
    t1      = five*cosz*cosz*b4*H2H1p4; 
    trm1    = t0/t1; 
    L22     = trm1*trm2;
    return (L22); 
}

/*
   ! refraction angle whole atmosphere (medium part).
      ! formula: 4.42, page: 82
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, std::int32_t which_cos, 
         std::int32_t which_sin, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_atmos_L2_med_f442(const T deln0, const T fc, const T Nmf,
                                     const T H1, const T H2, const T a, T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_sin == 1 || which_sin == 2,
                  "Invalid argument passed: accepting only: which_sin == 1 or which_sin == 2.");
    T L2;
    T L21, L22;
    L21  = analytic_sol_L21_med_iono_f443<T,reg_width,which_tan,which_sin>(fc,Nmf,H1,H2,a,z0);
    L22  = analytic_sol_L22_med_iono_f444<T,reg_width,which_tan,which_cos>(deln0,fc,Nmf,H1,H2,a,z0);
    L2   = L21+L22;
    return (L2);
}

/*
    ! Analytic solution upper ionosphere.
      ! Formula: 4.46, page: 83
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, std::int32_t which_cos, 
         std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L31_up_iono_f446(const T fc, const T Nmf,const T H2,
                                const T H3, const T beta,const T a,
                                T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T L31; 
    T delNm, stgz0, ctgz0, earg; 
    T trm1, trm2, exp1, ssecz0; 
    T sqrtrm1, sqrtrm2, t0, t1;
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    earg   = -two*beta*(H3-H2);
    delNm = compute_delnM_f414<T,reg_width>(fc,Nmf);
    if constexpr(which_tan == 1)
    {
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    stgz0  = t0*t0; 
    ctgz0  = one/t0;
    if constexpr(which_cos == 1)
    { 
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    t1     = one/t0; 
    ssecz0 = t1*t1; 
    if constexpr(which_tan == 1)
    {
        exp1 = std::exp(earg);
    }
    else if constexpr(which_tan == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }
    trm1   = -delNm*delNm*beta*ctgz0*ssecz0; 
    sqrtrm1= one+two*stgz0*(H2/a);
    sqrtrm2= one+two*stgz0*(H3/a);
    t0     = std::sqrt(sqrtrm1);
    t1     = std::sqrt(sqrtrm2);
    trm2   = t0-exp1*t1; 
    L31    = trm1*trm2;
    return (L31); 
}

/*
   ! Formula: 4.47, page: 83
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L32_up_iono_f447(const T fc, const T Nmf,const T H2,
                                const T H3, const T beta,const T a,
                                T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T half= static_cast<T>(0.5);
    T delNm, piba, earg, bactgz0; 
    T prob1, prob2, trm1, trm2; 
    T ctgz0, sctgz0, exp1, t0, t1;
    T L32;
    piba  = C314159265358979323846264338328*beta*(a*half);
    if constexpr(which_tan == 1)
    {
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    ctgz0 = one/t0; 
    sctgz0= ctgz0*ctgz0; 
    delNm = compute_delnM_f414<T,reg_width>(fc,Nmf);
    bactgz0 = beta*a*sctgz0;
    trm1    = -delNm*std::sqrt(piba)*ctgz0; 
    earg    = beta*(H2+a*(sctgz0*half));
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(earg);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }
    t0      = std::sqrt(bactgz0+two*beta*H3);
    t1      = std::sqrt(bactgz0+two*beta*H2);
    prob1   = prob_integral<T,reg_width>(t0);
    prob2   = prob_integral<T,reg_width>(t1);
    trm2    = exp1*(prob1-prob2);
    L32     = trm1*trm2;
    return (L32); 
}

/*
   Formula: 4.48, page: 83
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L33_up_iono_f448(const T fc, const T Nmf,const T H2,
                                const T H3, const T beta,const T a,
                                T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T C314159265358979323846264338328 = static_cast<T>(3.14159265358979323846264338328);
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T four= static_cast<T>(4.0);
    T delNm, piba, earg, bactgz0; 
    T prob1, prob2, trm1, trm2; 
    T ctgz0, sctgz0, exp1, t0, t1;
    T L33;
    piba  = C314159265358979323846264338328*beta*a;
    if constexpr(which_tan == 1)
    {
        t0  = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0  = approximated_tan<T,reg_width>(z0);
    }
    ctgz0 = one/t0; 
    sctgz0= ctgz0*ctgz0; 
    delNm = compute_delnM_f414<T,reg_width>(fc,Nmf);
    bactgz0 = beta*a*sctgz0;
    trm1    = -delNm*std::sqrt(piba)*ctgz0; 
    earg    = beta*(H2+a*sctgz0);
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(earg);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }
    t0 = std::sqrt(two*bactgz0+four*beta*H3);
    t1 = std::sqrt(two*bactgz0+four*beta*H2);
    prob1 = prob_integral<T,reg_width>(t0);
    prob2 = prob_integral<T,reg_width>(t1);
    trm2  = exp1*(prob1-prob2);
    L33   = trm1*trm2;
    return (L33);
}

/*
   ! Formula: 4.49, page: 83
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_cos,std::int32_t which_exp, 
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L34_up_iono_f449(const T deln0,const T fc,const T Nmf,
                                const T H2,const T H3,const T beta,
                                const T a, T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T L34; 
    T delNm, stgz0, ctgz0, earg; 
    T trm1, trm2, exp1, ssecz0; 
    T sqrtrm1, sqrtrm2, t0, t1;
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    earg   = beta*(H3-H2);
    delNm  = compute_delnM_f414<T,reg_width>(fc,Nmf);
    if constexpr(which_tan == 1)
    {
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    stgz0  = t0*t0; 
    ctgz0  = one/t0; 
    if constexpr(which_cos == 1)
    {
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    t1     = one/t0; 
    ssecz0 = t1*t1;
    if constexpr(which_exp == 1)
    { 
        exp1 = std::exp(earg);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(earg);
    }
    trm1   = -deln0*delNm*beta*ctgz0*ssecz0; 
    sqrtrm1= one+two*stgz0*(H2/a);
    sqrtrm2= one+two*stgz0*(H3/a);
    t0     = std::sqrt(sqrtrm1);
    t1     = std::sqrt(sqrtrm2);
    trm2   = t0-exp1*t1; 
    L34    = trm1*trm2;
    return (L34); 
}

/*
   ! refraction angle whole atmosphere (upper part).
       ! formula: 4.49, page: 83
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_cos,std::int32_t which_exp, 
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_atmos_L3_upper_f449(const T deln0,const T fc,const T Nmf,
                                       const T H2,const T H3, const T beta,
                                       const T a, T z0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T L3; 
    T L31, L32, L33, L34; 
    T delNm, ctgz0, ssecz0, exp1; 
    T t0, t1, trm1, trm2, trm3;
    constexpr T one = static_cast<T>(1.0);
    L32   = analytic_sol_L32_up_iono_f447<T,reg_width,which_tan,which_exp>(fc,Nmf,H2,H3,beta,a,z0); 
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(beta*H2);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(z0);
    }
    if constexpr(which_tan == 1)
    {
        t0 =  std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    ctgz0 = one/t0;
    if constexpr(which_cos == 1)
    { 
        t1 = one/std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t1 = one/cos_estrin_scheme<T,reg_width>(z0);
    }
    ssecz0= t1*t1; 
    delNm = compute_delnM_f414<T,reg_width>(fc,Nmf);
    trm2  = delNm*beta*a*exp1; 
    L31   = analytic_sol_L31_up_iono_f446<T,reg_width,which_tan,which_cos,which_exp>(fc,Nmf,H2,H3,beta,a,z0); 
    trm1  = L31+(one-deln0*beta*a)*ctgz0*ssecz0*L32; 
    L33   = analytic_sol_L33_up_iono_f448<T,reg_width,which_tan,which_exp>(fc,Nmf,H2,H3,beta,a,z0); 
    L34   = analytic_sol_L34_up_iono_f449<T,reg_width,which_tan,which_cos,which_exp>(deln0,fc,Nmf,H2,H3,beta,a,z0);
    trm3  = ctgz0*ssecz0*L33+L34; 
    L3    = trm1-trm2*trm3;
    return (L3);  
}

/*
   ! 2*tg^2(z0)*H2/a«1, z0<60°.
       ! Formula: 4.50, page: 84
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_cos, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T  refract_ang_z0le60_med_atmos_f450(const T fc,const T Nmf,T z0,
                                     const T deln0,const T g,
                                     const T H1,const T H2) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    constexpr T one   = static_cast<T>(1.0);
    constexpr T two   = static_cast<T>(2.0);
    constexpr T three = static_cast<T>(3.0);
    constexpr T half  = static_cast<T>(0.5);
    constexpr T quart = static_cast<T>(0.25);
    constexpr T inva  = static_cast<T>(0.000156985871271585557299843014);
    T alpha;
    T delNm, tgz0, scosz0, rat1;
    T H1s, H2s, rat2, rat3; 
    T ghlf, trm1, trm2, trm3; 
    T t0, t1, t2, t3;
    H1s    = H1*H1; 
    H2s    = H2*H2; 
    if constexpr(which_tan == 1)
    {
        tgz0   = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0   = approximated_tan<T,reg_width>(z0);
    }
    ghlf = g*half;
    if constexpr(which_cos == 1)
    { 
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    scosz0 = t0*t0; 
    delNm  = compute_delnM_f414<T,reg_width>(fc,Nmf);
    rat1   = tgz0/scosz0;
    trm1   = deln0*tgz0+delNm*rat1*inva; 
    t1     = two*H2s+two*H2*H1-H2s; 
    t0     = three*(H2-H1);
    rat2   = H2-(t1/t0);
    t2     = (H2-H1);
    t3     = t2*t2*t2*t2; 
    trm1   = trm1*rat2; 
    t0     = two*(delNm*delNm);
    trm2   = t0/t3*rat1; 
    t1     = (H2s*H2s)*quart-ghlf*H2s; 
    t2     = (H2s*H2s)*quart-H2*H1s*H1+H2s*H1s;
    t3     = ghlf*H1s-g*H2*H1; 
    trm3   = t1-t2+t3; 
    alpha  = trm1+trm2*trm3;
    return (alpha);
}

/*
     ! 2*tgz^2(z0)*H2/a >> 1, z0~90°.
       ! 
       ! Formula: 4.51, page: 84
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,
        std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T  refract_ang_z0eq90_med_atmos_f451(const T fc,const T Nmf,const T beta,
                                     T z0,const T deln0,const T g,
                                     const T H1,const T H2) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    constexpr T a = static_cast<T>(6370.0); 
    constexpr T C314159265358979323846264338328       = static_cast<T>(3.14159265358979323846264338328);
    constexpr T C141421356237309504880168872421       = static_cast<T>(1.41421356237309504880168872421);
    constexpr T C112871608476179695133132585224253    = static_cast<T>(112.871608476179695133132585224253);                                                              
    constexpr T C508404222051705624896764260500215822 = static_cast<T>(508404.222051705624896764260500215822);
    constexpr T one   = static_cast<T>(1.0);
    constexpr T two   = static_cast<T>(2.0);
    T H2s, H1s, piba, sH2H1;
    T sqrH1, sqrH2, t0, t1;
    T t2, t3, trm1, trm2; 
    T delNm, alpha;
    H1s  = H1*H1;
    piba = std::sqrt((C314159265358979323846264338328*beta*a)*static_cast<T>(0.5));
    H2s  = H2*H2; 
    sqrH1= std::sqrt(H1);
    delNm= compute_delnM_f414<T,reg_width>(fc,Nmf);
    sqrH2= std::sqrt(H2);
    trm1 = deln0*piba*(one*(C141421356237309504880168872421-one)*deln0*beta*a);
    sH2H1= (H2-H1)*(H2-H1);
    t0   = two*delNm*C112871608476179695133132585224253/sH2H1;
    t1   = H2*(sqrH2-sqrH1)-static_cast<T>(0.3333333333333333333333)*(H2*sqrH2-H1*sqrH1); 
    trm1 = t0*t1; 
    t2   = C141421356237309504880168872421*delNm*delNm*C508404222051705624896764260500215822/(sH2H1*sH2H1);       
    t3   = one/(sqrH2*(static_cast<T>(1.2)*H2s*H2+two*g*H2));
    t0   = one/(sqrH1*((H1s*H1)*static_cast<T>(0.2)-H2*H1s+two*H2s*H1+g*H1+g*H2));           
    t1   = delNm*std::sqrt(a/(two*H2));
    trm2 = t2*t3-t1; 
    alpha= trm1+trm2;
    return (alpha);                                                                 
}

/*
   ! Formula: 5.4, page: 93
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,std::int32_t which_cos, 
         std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L1_tropo_wvle5cm_f54(const T beta,const T R0,const T delnA,
                                    T z0,const T Hc0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");  
    constexpr T one   = static_cast<T>(1.0);
    constexpr T two   = static_cast<T>(2.0);
    constexpr T a     = static_cast<T>(6370.0);
    T L1;
    T stgz0, ctgz0, btHc0, scosz0; 
    T rat1, rat2, exp1, exp2; 
    T t0, t1;
    if constexpr(which_tan == 1)
    {
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    if constexpr(which_cos == 1)
    {
        t1 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t1 = cos_estrin_scheme<T,reg_width>(z0);
    }
    ctgz0  = one/t0; 
    scosz0 = t1*t1; 
    stgz0  = t0*t0; 
    btHc0  = beta*Hc0;
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(-two*btHc0); 
        exp2 = std::exp(-btHc0);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(-two*btHc0); 
        exp2 = exp_estrin_scheme<T,reg_width>(-btHc0);
    }
    rat1 = (beta*R0*delnA*delnA*ctgz0)/scosz0;
    t0   = (one+two*stgz0*Hc0)/R0;
    t1   = std::sqrt(t0);
    rat2 = (exp1-exp2)/t1; 
    L1   = rat1*rat2;
    return (L1); 
}

/*
   ! Formula: 5.5, page: 93
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,
         std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_L2_tropo_wvle5cm_f55(const T beta,const T R0,const T delnA,
                                    T z0,const T Hc0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");  
    constexpr T one   = static_cast<T>(1.0);
    constexpr T two   = static_cast<T>(2.0);
    constexpr T C157079632679489661923132169164 = static_cast<T>(1.57079632679489661923132169164);
    T tgz0, stgz0, sctgz0, btR0; 
    T prob1, prob2, exp1, bRctgz0; 
    T t0, t1, trm1, trm2;
    T L2;
    btR0 = beta*R0; 
    if constexpr(which_tan == 1)
    {
        tgz0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }
    stgz0 = tgz0*tgz0; 
    t0    = one/tgz0; 
    sctgz0 = t0*t0; 
    exp1   = (btR0/(two*stgz0));
    t1     = delnA*sqrt(btR0/tgz0);   
    bRctgz0= btR0*sctgz0;  
    trm1   = t1*exp1*C157079632679489661923132169164;
    t0     = std::sqrt(bRctgz0+two*beta*Hc0);
    t1     = std::sqrt(bRctgz0);
    prob1  = prob_integral<T,reg_width>(t0);
    prob2  = prob_integral<T,reg_width>(t1);
    trm2   = prob1-prob2; 
    L2     = trm1*trm2;
    return (L2); 
}

/*
    formula: 5.56
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,
        std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T  analytic_sol_L3_tropo_wvle5cm_f56(const T beta,const T R0,const T delnA,
                                     T z0,const T Hc0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2."); 
    constexpr T one   = static_cast<T>(1.0);
    constexpr T two   = static_cast<T>(2.0);
    constexpr T C157079632679489661923132169164 = static_cast<T>(1.57079632679489661923132169164);
    T tgz0, stgz0, sctgz0, btR0; 
    T prob1, prob2, exp1, bRctgz0; 
    T t0, t1, trm1, trm2;
    T L3;
    btR0 = beta*R0;
    if constexpr(which_tan == 1) 
    {
        tgz0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }
    stgz0  = tgz0*tgz0; 
    t0     = one/tgz0; 
    sctgz0 = t0*t0; 
    exp1   = btR0/stgz0;
    t1     = delnA*std::sqrt((two*btR0)/tgz0);   
    bRctgz0= btR0*sctgz0;  
    trm1   = t1*exp1*C157079632679489661923132169164;
    t0     = std::sqrt(two*bRctgz0+static_cast<T>(4.0)*beta*Hc0);
    t1     = std::sqrt(two*bRctgz0);
    prob1  = prob_integral<T,reg_width>(t0);
    prob2  = prob_integral<T,reg_width>(t1);
    trm2   = prob1-prob2; 
    L3     = trm1*trm2;
    return (L3); 
}

/*
  ! Formula 5.3, page: 93
        ! An angle of atmospheric (troposheric) refraction for wavelength <= 5cm (different TX,RX height)
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan,std::int32_t which_cos, 
         std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refract_angle_tropo_wvle5cm_f53(const T na,const T nc,const T beta,
                                  const T R0,const T delnA, T z0, const T Hc0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T alpha; 
    T lnanc, ctgz0, L1;
    T scosz0, btRdna, rat1, L2; 
    T t0, t1, L3, trm1, trm2;
    constexpr T one = static_cast<T>(1.0);
    if constexpr(which_cos == 1)
    {
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    scosz0 = t0*t0; 
    btRdna = beta*R0*delnA; 
    L1     = analytic_sol_L1_tropo_wvle5cm_f54<T,reg_width,which_tan,which_cos,which_exp>(beta,R0,delnA,z0,Hc0);
    if constexpr(which_tan == 1)
    {
        t1 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t1 = approximated_tan<T,reg_width>(z0);
    }
    ctgz0  = one/t1; 
    lnanc  = -std::log(na/nc);
    L2     = analytic_sol_L2_tropo_wvle5cm_f55<T,reg_width,which_tan,which_exp>(beta,R0,delnA,z0,Hc0);
    rat1   = ctgz0/scosz0;
    trm1   = lnanc*ctgz0+L1+rat1; 
    L3     = analytic_sol_L3_tropo_wvle5cm_f56<T,reg_width,which_tan>(beta,R0,delnA,z0,Hc0);
    trm2   = btRdna*rat1*(L3-L2);
    alpha  = trm1+trm2;
    return (alpha);
}

/*
   ! formula: 5.22, page: 96
*/

template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp, std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del1_wvle5cm_deg0_80_f52(const T delnA, T z0, 
                                              const T beta, const T Hc0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    T del1; 
    T tgz0, btHc0, exp1, rat;
    constexpr T one = static_cast<T>(1.0);
    btHc0  = beta*Hc0; 
    if constexpr(which_tan == 1)
    {
       tgz0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(-btHc0);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = approximated_tan<T,reg_width>(-btHc0);
    }
    rat    = (one-exp1)/btHc0;
    del1   = delnA*tgz0*(one-rat);
    return (del1); 
}

/*
   !formula: 5.24, page: 97
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp, std::int32_t which_cos,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del21_wvle5cm_deg0_80_f524(const T delnA, T z0, 
                                               const T beta, const T Hc0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    constexpr T one = static_cast<T>(1.0);
    T del21; 
    T ctgz0, scosz0, btHc0, exp1, rat; 
    T t0; 
    btHc0 = beta*Hc0;
    if constexpr(which_tan == 1)
    { 
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    ctgz0  = one/t0;
    if constexpr(which_exp == 1)
    { 
        exp1 = std::exp(-btHc0);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(-btHc0);
    }
    if constexpr(which_cos == 1)
    {
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    scosz0 = t0*t0; 
    rat    = (one-exp1)/btHc0;
    del21  = -delnA*(ctgz0/scosz0)*(one-rat);
    return (del21);
}

/*
! formula: 5.25, page: 97
*/

template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp, std::int32_t which_sin,
         std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del22_wvle5cm_deg0_80_f525(const T delnA,T z0,
                                               const T beta,const T Hc0,
                                               const T R0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_sin == 1 || which_sin == 2,
                  "Invalid argument passed: accepting only: which_sin == 1 or which_sin == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T C1253314137315500251207882642406 = static_cast<T>(1.253314137315500251207882642406);
    T del22;
    T ctgz0, ssinz0, exp1, exp2, stgz0;  
    T ps,q,btR0, btHc0; 
    T prob1, prob2, t0, t1;
    T trm1, trm2, trm3, trm4, sqr2q;
    if constexpr(which_tan == 1)
    {
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    btR0 = beta*R0; 
    btHc0  = beta*Hc0;
    if constexpr(which_sin == 1)
    { 
        t1 = std::sin(z0);
    }
    else if constexpr(which_sin == 2)
    {
        t1 = sin_horner_scheme<T,reg_width>(z0);
    }
    stgz0 = t0*t0; 
    ps    = one+two*stgz0*(Hc0/R0);
    q     = (btR0*static_cast<T>(0.5))*stgz0; 
    ssinz0 = t1*t1;
    if constexpr(which_exp == 1)
    { 
        exp1 = std::exp(q);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(q);
    }
    ctgz0  = one/t0; 
    sqr2q  = std::sqrt(q+q);
    trm1   = delnA*(ctgz0/ssinz0)*exp1; 
    t1     = one+(q/btHc0)-one/(two*btHc0);
    trm2   = t1*(one/sqr2q);
    prob1  = prob_integral<T,reg_width>(ps*sqr2q);
    prob2  = prob_integral<T,reg_width>(sqr2q);
    trm3   = C1253314137315500251207882642406*(prob1-prob2);
    t0     = exp1/(btHc0+btHc0);
    if constexpr(which_exp == 1)
    {
        exp2 = std::exp(q-q*ps)-one;
    }
    else if constexpr(which_exp == 2)
    {
        exp2 = exp_estrin_scheme<T,reg_width>(q-q*ps)-one;
    }
    trm4   = t0*exp2; 
    del22  = trm1*(trm2*trm3+trm4);
    return (del22);
}

/*
   ! formula: 5.27, page: 97
*/

template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp,std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del231_wvle5cm_deg0_80_f527(const T delnA,T z0,
                                               const T beta,const T Hc0,
                                               const T R0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T C1253314137315500251207882642406 = static_cast<T>(1.253314137315500251207882642406);
    T del231;
    T stgz0, btHc0, exp1, sqr2q; 
    T prob1, prob2, trm1, trm2,ps;  
    T t0, t1, ps2, q, exp2, trm3;    
    btHc0   = beta*Hc0;
    if constexpr(which_tan == 1)
    { 
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    stgz0 = t0*t0; 
    ps    = one+two*stgz0*(Hc0/R0);
    q     = (beta*R0*static_cast<T>(0.5))*stgz0;
    if constexpr(which_exp == 1)
    { 
        exp1 = std::exp(q-q*ps);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(q-q*ps);
    }
    t0  = one+(q/btHc0);
    trm1 = t0*(one-exp1/q); 
    sqr2q = std::sqrt(q+q);
    prob1 = prob_integral<T,reg_width>(q*sqr2q);
    prob2 = prob_integral<T,reg_width>(sqr2q);
    if constexpr(which_exp == 1)
    {
        exp2 = std::exp(q);
    }
    else if constexpr(which_exp == 2)
    {
        exp2 = exp_estrin_scheme<T,reg_width>(q);
    }
    t0  = two*q+q/btHc0+(two*q*q)/btHc0;
    t1  = exp2/(sqr2q*C1253314137315500251207882642406);
    trm2 = t0*t1; 
    trm3 = prob1-prob2; 
    del231  = trm1-trm2*trm3;
    return (del231);
}

/*
  ! formula: 5.28, page: 97
*/
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp,std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del232_wvle5cm_deg0_80_f528(const T delnA,T z0,
                                               const T beta,const T Hc0,
                                               const T R0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    constexpr T four= static_cast<T>(4.0);
    constexpr T C1253314137315500251207882642406 = static_cast<T>(1.253314137315500251207882642406);
    T del232;
    T stgz0, btHc0, exp1, sqr2q; 
    T prob1, prob2, trm1, trm2; 
    T t0, t1, ps2, q, exp2, trm3;    
    btHc0 = beta*Hc0;
    if constexpr(which_tan == 1)
    { 
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    stgz0 = t0*t0; 
    ps2 = one+two*stgz0*(Hc0/R0);
    q = (beta*R0*static_cast<T>(0.5))*stgz0; 
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(two*q-two*q*ps2);
    }
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(two*q-two*q*ps2);
    }
    t0 = one+(q/btHc0);
    trm1 = t0*(one-exp1/q); 
    sqr2q = std::sqrt(four*q);
    prob1 = prob_integral<T,reg_width>(q*sqr2q);
    prob2 = prob_integral<T,reg_width>(sqr2q);
    if constexpr(which_exp == 1)
    {
        exp2 = std::exp(q);
    }
    else if constexpr(which_exp == 2)
    {
        exp2 = exp_estrin_scheme<T,reg_width>(q);
    }
    t0 = four*q+q/btHc0+(four*q*q)/btHc0;
    t1 = exp2/(sqr2q*C1253314137315500251207882642406);
    trm2 = t0*t1; 
    trm3 = prob1-prob2; 
    del232 = trm1-trm2*trm3;
    return (del232); 
}

/*
    ! formula: 5.26, page: 97
*/
template<typename T ,std::size_t reg_width,
          std::int32_t which_tan,
          std::int32_t which_exp,
          std::int32_t which_cos,
          std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del23_wvle5cm_deg0_80_f526(const T delnA, T z0,
                                                const T beta,const T Hc0,
                                                const T R0) noexcept
{   
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    constexpr T one = static_cast<T>(1.0);
    T del23;
    T ctgz0, scosz0, del231, del232; 
    T sdelnA, t0, btR0, rat;  
    btR0 = beta*R0; 
    sdelnA = delnA*delnA;
    if constexpr(which_tan == 1)
    { 
        t0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        t0 = approximated_tan<T,reg_width>(z0);
    }
    ctgz0 = one/t0; 
    del231 = analytic_sol_tropo_del231_wvle5cm_deg0_80_f527<T,reg_width,which_tan,which_exp>(delnA,z0,beta,Hc0,R0);
    if constexpr(which_cos == 1)
    {
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    scosz0 = t0*t0; 
    del232 = analytic_sol_tropo_del232_wvle5cm_deg0_80_f528<T,reg_width,which_tan,which_exp>(delnA,z0,beta,Hc0,R0);
    rat = ctgz0/scosz0; 
    t0 = del231-del232; 
    del23 = sdelnA*btR0*rat*t0;
    return (del23);
}

/*
   ! formula: 5.23, page: 96
*/
template<typename T ,std::size_t reg_width,
          std::int32_t which_tan,
          std::int32_t which_exp,
          std::int32_t which_cos,
          std::int32_t which_sin,
          std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del2_wvle5cm_deg0_80_f523(const T delnA, T z0,
                                                const T beta,const T Hc0,
                                                const T R0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_sin == 1 || which_sin == 2,
                  "Invalid argument passed: accepting only: which_sin == 1 or which_sin == 2.");
    T del2;
    T del21, del22, del23; 
    del21 =  analytic_sol_tropo_del21_wvle5cm_deg0_80_f524<T,reg_width,which_tan,which_exp,which_cos>(delnA,z0,beta,Hc0); 
    del22 =  analytic_sol_tropo_del22_wvle5cm_deg0_80_f525<T,reg_width,which_tan,which_exp,which_sin>(delnA,z0,beta,Hc0,R0);
    del23 =  analytic_sol_tropo_del23_wvle5cm_deg0_80_f526<T,reg_width,which_tan,which_exp,which_cos>(delnA,z0,beta,Hc0,R0); 
    del2  = del21+del22+del23;
    return (del2); 
}

/*
   ! formula: 5.22, page: 96
*/
template<typename T ,std::size_t reg_width,std::int32_t which_tan, 
         std::int32_t which_exp,std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del1_wvle5cm_deg0_80_f522(const T delnA,T z0,
                                               const T beta,const T Hc0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    constexpr T one = static_cast<T>(1.0);
    T del1; 
    T tgz0, btHc0, exp1, rat; 
    btHc0  = beta*Hc0;
    if constexpr(which_tan == 1)
    {
        tgz0 = std::tan(z0);
    } 
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }    
    if constexpr(which_exp == 1)
    {
        exp1 = std::exp(-btHc0);
    }  
    else if constexpr(which_exp == 2)
    {
        exp1 = exp_estrin_scheme<T,reg_width>(-btHc0);
    }       
    rat = (one-exp1)/btHc0;
    del1 = delnA*tgz0*(one-rat);
    return (del1);
}

/*
    ! Final calculation of refractive angle.
        ! Formula 5.17, page: 95
*/
template<typename T ,std::size_t reg_width,
          std::int32_t which_tan,
          std::int32_t which_exp,
          std::int32_t which_cos,
          std::int32_t which_sin,
          std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T refraction_angle_tropo_wvle5cm_f517(const T delnA, T z0,
                                      const T beta,const T Hc0,
                                      const T R0) noexcept
{
    static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    static_assert(which_sin == 1 || which_sin == 2,
                  "Invalid argument passed: accepting only: which_sin == 1 or which_sin == 2.");
    T alpha;
    T del1, del2; 
    del1 = analytic_sol_tropo_del1_wvle5cm_deg0_80_f522<T,reg_width,which_tan,which_exp>(delnA,z0,beta,Hc0);
    del2 = analytic_sol_tropo_del2_wvle5cm_deg0_80_f523<T,reg_width,which_tan,which_exp,which_cos,which_sin>(delnA,z0,beta,Hc0,R0);
    alpha = del1+del2;
    return (alpha); 
}

/*
   ! For: z0<=80(deg), p*sqrt(2*q) >= 1, sqrt(2*q) >= 1, ***can be used instead of 5.23***
        ! Formula: 5.29, page: 95
*/
#pragma omp declare simd simdlen(SimdLen) notinbranch
template<typename T ,std::size_t reg_width,
          std::int32_t which_tan,
          std::int32_t which_exp,
          std::int32_t which_cos,
          std::size_t SimdLen = reg_width / sizeof(T)>
static inline 
T analytic_sol_tropo_del2_wvle5cm_deg0_80_f529(const T delnA,T z0,const T beta,
                                               const T Hc0,const T R0) noexcept
{
     static_assert(reg_width == 32ull || reg_width == 64ull,
                  "Invalid argument passed: accepting only 32ull or 64ull.");
    static_assert(SimdLen > 0, "SimdLen must be greater than 0.");
    static_assert(std::is_floating_point<T>::value == true, 
                  "Invalid template argument: accepting only float types!!");
    static_assert(which_tan == 1 || which_tan == 2,
                  "Invalid argument passed: accepting only: which_tan == 1 or which_tan == 2.");
    static_assert(which_exp == 1 || which_exp == 2,
                  "Invalid argument passed: accepting only: which_exp == 1 or which_exp == 2.");
    static_assert(which_cos == 1 || which_cos == 2,
                  "Invalid argument passed: accepting only: which_cos == 1 or which_cos == 2.");
    constexpr T one = static_cast<T>(1.0);
    constexpr T two = static_cast<T>(2.0);
    T del2;
    T tgz0, scosz0, btHc0, ebtHc0;
    T rat1, rat2, rat3, rat4; 
    T t0, t1, t2; 
    T trm1, trm2, trm3;
    btHc0  = beta*Hc0;
    if constexpr(which_tan == 1)
    {
        tgz0 = std::tan(z0);
    }
    else if constexpr(which_tan == 2)
    {
        tgz0 = approximated_tan<T,reg_width>(z0);
    }
    if constexpr(which_cos == 1)
    {
        t0 = std::cos(z0);
    }
    else if constexpr(which_cos == 2)
    {
        t0 = cos_estrin_scheme<T,reg_width>(z0);
    }
    if constexpr(which_exp == 1)
    {
        ebtHc0 = std::exp(-btHc0);
    }
    else if constexpr(which_exp == 2)
    {
        ebtHc0 = exp_estrin_scheme<T,reg_width>(-btHc0);
    }
    scosz0 = t0*t0; 
    trm1   = delnA*(tgz0/scosz0);
    t0     = (Hc0/R0)*ebtHc0;
    t1     = one-ebtHc0/(two*beta*beta*Hc0*R0);
    t2     = one+ebtHc0/(beta*R0);
    trm2   = t0+t1-t2; 
    t0     = static_cast<T>(0.5)+one-ebtHc0/(two*btHc0);
    t2     = static_cast<T>(8.0)*btHc0;
    if constexpr(which_exp == 1) 
    {
        t1 = one-std::exp(-two*btHc0)/t2;
    }
    else if constexpr(which_exp == 2)
    {
        t1 = one-exp_estrin_scheme<T,reg_width>(-two*btHc0)/t2;
    }
    trm3   = delnA*(t0-t1);
    del2   = trm1*(trm2+trm3);
    return (del2);
}

}

}

#endif /*__GMS_ANALYTIC_REFRACTION_H__*/