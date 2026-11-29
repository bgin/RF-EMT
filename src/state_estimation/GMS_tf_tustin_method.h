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

#ifndef __GMS_TF_TUSTIN_METHOD_H__
#define __GMS_TF_TUSTIN_METHOD_H__ 291120260559

#include <cstdint>
#include <cmath>
#include <algorithm>
#include <vector>
#include "GMS_config.h

namespace file_info {

const unsigned int GMS_TF_TUSTIN_METHOD_MAJOR = 1;
const unsigned int GMS_TF_TUSTIN_METHOD_MINOR = 1;
const unsigned int GMS_TF_TUSTIN_METHOD_MICRO = 0;
const unsigned int GMS_TF_TUSTIN_METHOD_FULLVER =
    1000U * GMS_TF_TUSTIN_METHOD_MAJOR + 100U * GMS_TF_TUSTIN_METHOD_MINOR +
    10U * GMS_TF_TUSTIN_METHOD_MICRO;
const char *const GMS_TF_TUSTIN_METHOD_CREATION_DATE =
    "29-11-2026 06:00 +00200 (SUN 29 NOV 2026 GMT+2)";
const char *const GMS_TF_TUSTIN_METHOD_BUILD_DATE = __DATE__ " " __TIME__;
const char *const GMS_TF_TUSTIN_METHOD_AUTHOR     = "Programmer: Bernard Gingold, contact: beniekg@gmail.com";
const char *const GMS_TF_TUSTIN_METHOD_SYNOPSIS =
    "Transfer-Function -- Implementation of the Tustin Method.";

} // namespace file_info

#if !defined(TF_TUSTIN_METHOD_VERBOSE)
#define TF_TUSTIN_METHOD_VERBOSE 1
#endif 

#if (TF_TUSTIN_METHOD_VERBOSE) == 1
#include <iostream>
#endif 

namespace gms
{

namespace state_space
{

template<typename T>
struct alignas(32) transfer_function_t 
{
    std::vector<T> m_num;
    std::vector<T> m_den;
};

template<typename T>
static inline 
std::vector<T> polynomial_mul(const std::vector<T> &A,
                              const std::vector<T> &B) noexcept(false)
{
    const std::size_t Asize = A.size();
    const std::size_t Bsize = B.size();
    std::vector<T> res(Asize+Bsize-1ull,static_cast<T>(0.0));
    for (std::size_t i = 0ull; i < Asize; ++i) {
        const T A_val = A[i];
        for (std::size_t j = 0ull; j < Bsize; ++j) {
            res[i + j] += A_val * B[j];
        }
    }
    return res;
}

template<typename T>
static inline 
std::vector<T> polynomial_pow(const T a,const T b,
                              std::int32_t power) noexcept(false)
{
    std::vector<T> res =  {static_cast<T>(1.0)};
    std::vector<T> base = {a,b};
    for(std::int32_t i = 0; i<power; ++i)
    {
        res = polynomial_mul(res,base);
    }
    return res;
}

template<typename T>
static inline
transfer_function_t<T> 
apply_tustin_method(const transfer_function_t<T>& sys_c, 
                    const T Ts, T prewarp_freq = static_cast<T>(0.0)) noexcept(false)
{
    constexpr zero = static_cast<T>(0.0);
    if (__builtin_expect(Ts<=zero,0)) { return (transfer_function_t<T>());}

    const std::size_t N = std::max(sys_c.m_num.size(), sys_c.m_den.size()) - 1ull;
    std::vector<double> num_padded(N + 1ull, zero);
    std::vector<double> den_padded(N + 1ull, zero);
    
    std::copy(sys_c.m_num.begin(), sys_c.m_num.end(), num_padded.end() - sys_c.m_num.size());
    std::copy(sys_c.m_den.begin(), sys_c.m_den.end(), den_padded.end() - sys_c.m_den.size());

    double c = (prewarp_freq > zero) 
               ? prewarp_freq / std::tan(prewarp_freq * Ts * static_cast<T>(0.5)) 
               : static_cast<T>(2.0) / Ts;

    std::vector<double> num_d(N + 1, zero);
    std::vector<double> den_d(N + 1, zero);

    std::vector<T> term;
    T one = static_cast<T>(1.0);
    for (std::size_t i = 0ull; i <= N; ++i) {
        std::int32_t k = static_cast<std::int32_t>(N - i); // Power of s for this index
        const T num_padded_val = num_padded[i];
        T c_pow = std::pow(c, k);
        const T den_padded_val = den_padded[i];
        term = polynomial_mul(polynomial_pow(one, -one, k), polynomial_pow(one, one, static_cast<std::int32_t>(N - k)));
        for (std::size_t j = 0ull; j <= N; ++j) {
            num_d[j] += num_padded_val * c_pow * term[j];
            den_d[j] += den_padded_val * c_pow * term[j];
        }
    }

    T a0 = den_d[0];
    if (std::abs(a0) < static_cast<T>(1e-15))
    {
        return (transfer_function_t<T>());
    }
    
    for (std::size_t j = 0ull; j <= N; ++j) {
        num_d[j] /= a0;
        den_d[j] /= a0;
    }
    return {num_d, den_d};
}

#if (TF_TUSTIN_METHOD_VERBOSE) == 1
std::int32_t test_apply_tustin_method() noexcept(false)
{
     // Example: G(s) = 2 / (s + 1), Ts = 0.1s
    std::int32_t ret_status = -9999;
    transfer_function_t<double> sys_c = {{2.0}, {1.0, 1.0}};
    transfer_function_t<double> sys_d = apply_tustin_method<double>(sys_c, 0.1);
    std::cout << "Discrete Num: ";
    for (double v : sys_d.m_num) std::cout << v << " "; 
    std::cout << "\nDiscrete Den: ";
    for (double v : sys_d.m_den) std::cout << v << " "; 
    std::cout << std::endl;
    ret_status = 0;
    return 0;
}
#endif 

}

}

#endif /*__GMS_TF_TUSTIN_METHOD_H__*/