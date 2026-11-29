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
#include <valarray>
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



namespace gms
{

namespace state_space
{

template<typename T>
struct alignas(32) transfer_function_t 
{
    std::valarray<T> m_num;
    std::valarray<T> m_den;
};

template<typename T>
static inline 
std::valarray<T> polynomial_mul(const std::valarray<T>& A, const std::valarray<T>& B) 
{
    std::valarray<T> res(A.size() + B.size() - 1ull, static_cast<T>(0.0));
    const std::size_t Asize = A.size();
    const std::size_t Bsize = B.size();
    for (std::size_t i = 0ull; i < Asize; ++i) {
        const T A_val = A[i];
        for (std::size_t j = 0ull; j < Bsize; ++j) {
            res[i + j] += A_val * B[j];
        }
    }
    return res;
}


}

}

#endif /*__GMS_TF_TUSTIN_METHOD_H__*/