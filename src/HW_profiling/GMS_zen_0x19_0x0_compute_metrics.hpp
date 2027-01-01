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
#ifndef __GMS_ZEN_0x19_0x0_COMPUTE_METRICS_HPP__
#define __GMS_ZEN_0x19_0x0_COMPUTE_METRICS_HPP__ 190520260555


#include <cstdint>
#include <immintrin.h>
#include "GMS_config.h"

namespace file_info 
{

     static const unsigned int GMS_ZEN_0x19_0x0_COMPUTE_METRICS_MAJOR = 1;
     static const unsigned int GMS_ZEN_0x19_0x0_COMPUTE_METRICS_MINOR = 1;
     static const unsigned int GMS_ZEN_0x19_0x0_COMPUTE_METRICS_MICRO = 0;
     static const unsigned int GMS_ZEN_0x19_0x0_COMPUTE_METRICS_FULLVER =
       1000U*GMS_ZEN_0x19_0x0_COMPUTE_METRICS_MAJOR+100U*GMS_ZEN_0x19_0x0_COMPUTE_METRICS_MINOR+
       10U*GMS_ZEN_0x19_0x0_COMPUTE_METRICS_MICRO;
     static const char GMS_ZEN_0x19_0x0_COMPUTE_METRICS_CREATION_DATE[]  = "19-05-2026 05:55AM +00200 (TUE 19 MAY 2026 GMT+2)";
     static const char GMS_ZEN_0x19_0x0_COMPUTE_METRICS_BUILD_DATE[]    = __DATE__; 
     static const char GMS_ZEN_0x19_0x0_COMPUTE_METRICS_BUILD_TIME[]    = __TIME__;
     static const char GMS_ZEN_0x19_0x0_COMPUTE_METRICS_AUTHOR[]        = "Programmer: Bernard Gingold, beniekg@gmail.com";
     static const char GMS_ZEN_0x19_0x0_COMPUTE_METRICS_SYNOPSIS[]      = "Zen family: 0x19 model: 0x0 core metrics SIMD(AVX512F)-computed.";
}

namespace gms
{

namespace hw_profiling
{

/*
Abbreviation	"Ipc1"
Name	"Avg IPC (w/ halt)"
Expression	"(OsUserInst)/((tsc)*(aperf)/(mperf))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_IPC_halted_avx512(const double * __restrict__ os_user_inst,
                           const double * __restrict__ tsc,
                           const double * __restrict__ aperf,
                           const double * __restrict__ mperf,
                           double * __restrict__ metric,
                           const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = os_user_inst[i];
            const double b = tsc[i];
            const double c = aperf[i];
            const double d = mperf[i];
            metric[i] = a/(b*c/d);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d a1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d a2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d a3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d b0 = _mm512_loadu_pd(tsc+idx0);
            __m512d b1 = _mm512_loadu_pd(tsc+idx8);
            __m512d b2 = _mm512_loadu_pd(tsc+idx16);
            __m512d b3 = _mm512_loadu_pd(tsc+idx24);
            __m512d c0 = _mm512_loadu_pd(aperf+idx0);
            __m512d c1 = _mm512_loadu_pd(aperf+idx8);
            __m512d c2 = _mm512_loadu_pd(aperf+idx16);
            __m512d c3 = _mm512_loadu_pd(aperf+idx24);
            __m512d d0 = _mm512_loadu_pd(mperf+idx0);
            __m512d d1 = _mm512_loadu_pd(mperf+idx8);
            __m512d d2 = _mm512_loadu_pd(mperf+idx16);
            __m512d d3 = _mm512_loadu_pd(mperf+idx24);
            __m512d ratio0 = _mm512_div_pd(a0,_mm512_div_pd(_mm512_mul_pd(b0,c0),d0));
            __m512d ratio1 = _mm512_div_pd(a1,_mm512_div_pd(_mm512_mul_pd(b1,c1),d1));
            __m512d ratio2 = _mm512_div_pd(a2,_mm512_div_pd(_mm512_mul_pd(b2,c2),d2));
            __m512d ratio3 = _mm512_div_pd(a3,_mm512_div_pd(_mm512_mul_pd(b3,c3),d3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(os_user_inst+i);
        __m512d b = _mm512_loadu_pd(tsc+i);
        __m512d c = _mm512_loadu_pd(aperf+i);
        __m512d d = _mm512_loadu_pd(mperf+i);
        __m512d ratio = _mm512_div_pd(a,_mm512_div_pd(_mm512_mul_pd(b,c),d));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,mperf+i);
        __m512d ratio = _mm512_div_pd(a_tail,_mm512_div_pd(_mm512_mul_pd(b_tail,c_tail),d_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"Upc1"
Name	"Avg UPC (w/ halt)"
Expression	"((ex_ret_ops:k)+(ex_ret_ops:u))/((tsc)*(aperf)/(mperf))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_UPC_halted_avx512(const double * __restrict__ ex_ret_ops_k,
                           const double * __restrict__ ex_ret_ops_u,
                           const double * __restrict__ tsc,
                           const double * __restrict__ aperf,
                           const double * __restrict__ mperf,
                           double * __restrict__ metric,
                           const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ops_k[i];
            const double b = ex_ret_ops_u[i];
            const double c = tsc[i];
            const double d = aperf[i];
            const double e = mperf[i];
            metric[i] = (a+b)/(c*d/e);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ops_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ops_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ops_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ops_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_ops_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_ops_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_ops_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_ops_u+idx24);
            __m512d c0 = _mm512_loadu_pd(tsc+idx0);
            __m512d c1 = _mm512_loadu_pd(tsc+idx8);
            __m512d c2 = _mm512_loadu_pd(tsc+idx16);
            __m512d c3 = _mm512_loadu_pd(tsc+idx24);
            __m512d d0 = _mm512_loadu_pd(aperf+idx0);
            __m512d d1 = _mm512_loadu_pd(aperf+idx8);
            __m512d d2 = _mm512_loadu_pd(aperf+idx16);
            __m512d d3 = _mm512_loadu_pd(aperf+idx24);
            __m512d e0 = _mm512_loadu_pd(mperf+idx0);
            __m512d e1 = _mm512_loadu_pd(mperf+idx8);
            __m512d e2 = _mm512_loadu_pd(mperf+idx16);
            __m512d e3 = _mm512_loadu_pd(mperf+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_add_pd(a0,b0),_mm512_div_pd(_mm512_mul_pd(c0,d0),e0));
            __m512d ratio1 = _mm512_div_pd(_mm512_add_pd(a1,b1),_mm512_div_pd(_mm512_mul_pd(c1,d1),e1));
            __m512d ratio2 = _mm512_div_pd(_mm512_add_pd(a2,b2),_mm512_div_pd(_mm512_mul_pd(c2,d2),e2));
            __m512d ratio3 = _mm512_div_pd(_mm512_add_pd(a3,b3),_mm512_div_pd(_mm512_mul_pd(c3,d3),e3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ops_k+i);
        __m512d b = _mm512_loadu_pd(ex_ret_ops_u+i);
        __m512d c = _mm512_loadu_pd(tsc+i);
        __m512d d = _mm512_loadu_pd(aperf+i);
        __m512d e = _mm512_loadu_pd(mperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_add_pd(a,b),_mm512_div_pd(_mm512_mul_pd(c,d),e));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_u+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d e_tail = _mm512_maskz_loadu_pd(mask,mperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_add_pd(a_tail,b_tail),_mm512_div_pd(_mm512_mul_pd(c_tail,d_tail),e_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"Cpi1"
Name	"Avg CPI (w/ halt)"
Expression	"((tsc)*(aperf)/(mperf))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_CPI_halted_avx512(const double * __restrict__ os_user_inst,
                           const double * __restrict__ tsc,
                           const double * __restrict__ aperf,
                           const double * __restrict__ mperf,
                           double * __restrict__ metric,
                           const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = os_user_inst[i];
            const double b = tsc[i];
            const double c = aperf[i];
            const double d = mperf[i];
            metric[i] = (b*c/d)/a;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d a1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d a2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d a3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d b0 = _mm512_loadu_pd(tsc+idx0);
            __m512d b1 = _mm512_loadu_pd(tsc+idx8);
            __m512d b2 = _mm512_loadu_pd(tsc+idx16);
            __m512d b3 = _mm512_loadu_pd(tsc+idx24);
            __m512d c0 = _mm512_loadu_pd(aperf+idx0);
            __m512d c1 = _mm512_loadu_pd(aperf+idx8);
            __m512d c2 = _mm512_loadu_pd(aperf+idx16);
            __m512d c3 = _mm512_loadu_pd(aperf+idx24);
            __m512d d0 = _mm512_loadu_pd(mperf+idx0);
            __m512d d1 = _mm512_loadu_pd(mperf+idx8);
            __m512d d2 = _mm512_loadu_pd(mperf+idx16);
            __m512d d3 = _mm512_loadu_pd(mperf+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(b0,c0),d0),a0);
            __m512d ratio1 = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(b1,c1),d1),a1);
            __m512d ratio2 = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(b2,c2),d2),a2);
            __m512d ratio3 = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(b3,c3),d3),a3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(os_user_inst+i);
        __m512d b = _mm512_loadu_pd(tsc+i);
        __m512d c = _mm512_loadu_pd(aperf+i);
        __m512d d = _mm512_loadu_pd(mperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(b,c),d),a);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,mperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(b_tail,c_tail),d_tail),a_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"Cpu1"
Name	"Avg CPU (w/ halt)"
Expression	"((tsc)*(aperf)/(mperf))/((ex_ret_ops:k)+(ex_ret_ops:u))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_CPU_halted_avx512(const double * __restrict__ ex_ret_ops_k,
                           const double * __restrict__ ex_ret_ops_u,
                           const double * __restrict__ tsc,
                           const double * __restrict__ aperf,
                           const double * __restrict__ mperf,
                           double * __restrict__ metric,
                           const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ops_k[i];
            const double b = ex_ret_ops_u[i];
            const double c = tsc[i];
            const double d = aperf[i];
            const double e = mperf[i];
            metric[i] = (c*d/e)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ops_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ops_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ops_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ops_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_ops_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_ops_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_ops_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_ops_u+idx24);
            __m512d c0 = _mm512_loadu_pd(tsc+idx0);
            __m512d c1 = _mm512_loadu_pd(tsc+idx8);
            __m512d c2 = _mm512_loadu_pd(tsc+idx16);
            __m512d c3 = _mm512_loadu_pd(tsc+idx24);
            __m512d d0 = _mm512_loadu_pd(aperf+idx0);
            __m512d d1 = _mm512_loadu_pd(aperf+idx8);
            __m512d d2 = _mm512_loadu_pd(aperf+idx16);
            __m512d d3 = _mm512_loadu_pd(aperf+idx24);
            __m512d e0 = _mm512_loadu_pd(mperf+idx0);
            __m512d e1 = _mm512_loadu_pd(mperf+idx8);
            __m512d e2 = _mm512_loadu_pd(mperf+idx16);
            __m512d e3 = _mm512_loadu_pd(mperf+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(c0,d0),e0),_mm512_add_pd(a0,b0));
            __m512d ratio1 = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(c1,d1),e1),_mm512_add_pd(a1,b1));
            __m512d ratio2 = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(c2,d2),e2),_mm512_add_pd(a2,b2));
            __m512d ratio3 = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(c3,d3),e3),_mm512_add_pd(a3,b3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ops_k+i);
        __m512d b = _mm512_loadu_pd(ex_ret_ops_u+i);
        __m512d c = _mm512_loadu_pd(tsc+i);
        __m512d d = _mm512_loadu_pd(aperf+i);
        __m512d e = _mm512_loadu_pd(mperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(c,d),e),_mm512_add_pd(a,b));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_u+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d e_tail = _mm512_maskz_loadu_pd(mask,mperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_div_pd(_mm512_mul_pd(c_tail,d_tail),e_tail),_mm512_add_pd(a_tail,b_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"Ipc2"
Name	"Avg IPC (w/o halt)"
Expression	"(OsUserInst)/(aperf)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_IPC_unhalted_avx512(const double * __restrict__ os_user_inst,
                           const double * __restrict__ aperf,
                           double * __restrict__ metric,
                           const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = os_user_inst[i];
            const double b = aperf[i];
            metric[i] = a/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d a1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d a2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d a3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d b0 = _mm512_loadu_pd(aperf+idx0);
            __m512d b1 = _mm512_loadu_pd(aperf+idx8);
            __m512d b2 = _mm512_loadu_pd(aperf+idx16);
            __m512d b3 = _mm512_loadu_pd(aperf+idx24);
            __m512d ratio0 = _mm512_div_pd(a0,b0);
            __m512d ratio1 = _mm512_div_pd(a1,b1);
            __m512d ratio2 = _mm512_div_pd(a2,b2);
            __m512d ratio3 = _mm512_div_pd(a3,b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(os_user_inst+i);
        __m512d b = _mm512_loadu_pd(aperf+i);
        __m512d ratio = _mm512_div_pd(a,b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d ratio = _mm512_div_pd(a_tail,b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"Upc2"
Name	"Avg UPC (w/o halt)"
Expression	"((ex_ret_ops:k)+(ex_ret_ops:u))/(aperf)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_UPC_unhalted_avx512(const double * __restrict__ ex_ret_ops_k,
                           const double * __restrict__ ex_ret_ops_u,
                           const double * __restrict__ aperf,
                           double * __restrict__ metric,
                           const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ops_k[i];
            const double b = ex_ret_ops_u[i];
            const double c = aperf[i];
            metric[i] = (a+b)/c;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ops_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ops_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ops_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ops_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_ops_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_ops_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_ops_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_ops_u+idx24);
            __m512d c0 = _mm512_loadu_pd(aperf+idx0);
            __m512d c1 = _mm512_loadu_pd(aperf+idx8);
            __m512d c2 = _mm512_loadu_pd(aperf+idx16);
            __m512d c3 = _mm512_loadu_pd(aperf+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_add_pd(a0,b0),c0);
            __m512d ratio1 = _mm512_div_pd(_mm512_add_pd(a1,b1),c1);
            __m512d ratio2 = _mm512_div_pd(_mm512_add_pd(a2,b2),c2);
            __m512d ratio3 = _mm512_div_pd(_mm512_add_pd(a3,b3),c3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ops_k+i);
        __m512d b = _mm512_loadu_pd(ex_ret_ops_u+i);
        __m512d c = _mm512_loadu_pd(aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_add_pd(a,b),c);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_u+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_add_pd(a_tail,b_tail),c_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"Cpi2"
Name	"Avg CPI (w/o halt)"
Expression	"(aperf)/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_CPI_unhalted_avx512(const double * __restrict__ os_user_inst,
                           const double * __restrict__ aperf,
                           double * __restrict__ metric,
                           const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = os_user_inst[i];
            const double b = aperf[i];
            metric[i] = b/a;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d a1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d a2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d a3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d b0 = _mm512_loadu_pd(aperf+idx0);
            __m512d b1 = _mm512_loadu_pd(aperf+idx8);
            __m512d b2 = _mm512_loadu_pd(aperf+idx16);
            __m512d b3 = _mm512_loadu_pd(aperf+idx24);
            __m512d ratio0 = _mm512_div_pd(b0,a0);
            __m512d ratio1 = _mm512_div_pd(b1,a1);
            __m512d ratio2 = _mm512_div_pd(b2,a2);
            __m512d ratio3 = _mm512_div_pd(b3,a3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(os_user_inst+i);
        __m512d b = _mm512_loadu_pd(aperf+i);
        __m512d ratio = _mm512_div_pd(b,a);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d ratio = _mm512_div_pd(b_tail,a_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"Cpu2"
Name	"Avg CPU (w/o halt)"
Expression	"(aperf)/((ex_ret_ops:k)+(ex_ret_ops:u))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_CPU_unhalted_avx512(const double * __restrict__ ex_ret_ops_k,
                           const double * __restrict__ ex_ret_ops_u,
                           const double * __restrict__ aperf,
                           double * __restrict__ metric,
                           const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ops_k[i];
            const double b = ex_ret_ops_u[i];
            const double c = aperf[i];
            metric[i] = c/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ops_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ops_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ops_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ops_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_ops_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_ops_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_ops_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_ops_u+idx24);
            __m512d c0 = _mm512_loadu_pd(aperf+idx0);
            __m512d c1 = _mm512_loadu_pd(aperf+idx8);
            __m512d c2 = _mm512_loadu_pd(aperf+idx16);
            __m512d c3 = _mm512_loadu_pd(aperf+idx24);
            __m512d ratio0 = _mm512_div_pd(c0,_mm512_add_pd(a0,b0));
            __m512d ratio1 = _mm512_div_pd(c1,_mm512_add_pd(a1,b1));
            __m512d ratio2 = _mm512_div_pd(c2,_mm512_add_pd(a2,b2));
            __m512d ratio3 = _mm512_div_pd(c3,_mm512_add_pd(a3,b3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ops_k+i);
        __m512d b = _mm512_loadu_pd(ex_ret_ops_u+i);
        __m512d c = _mm512_loadu_pd(aperf+i);
        __m512d ratio = _mm512_div_pd(c,_mm512_add_pd(a,b));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_u+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d ratio = _mm512_div_pd(c_tail,_mm512_add_pd(a_tail,b_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"UserIpc"
Name	"User IPC"
Expression	"(ex_ret_instr:u)/(ls_not_halted_cyc:u)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void user_IPC_avx512(const double * __restrict__ ex_ret_instr_u,
                     const double * __restrict__ ls_not_halted_cyc_u,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_instr_u[i];
            const double b = ls_not_halted_cyc_u[i];
            metric[i] = a/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_instr_u+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_instr_u+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_instr_u+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_instr_u+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx24);
            __m512d ratio0 = _mm512_div_pd(a0,b0);
            __m512d ratio1 = _mm512_div_pd(a1,b1);
            __m512d ratio2 = _mm512_div_pd(a2,b2);
            __m512d ratio3 = _mm512_div_pd(a3,b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_instr_u+i);
        __m512d b = _mm512_loadu_pd(ls_not_halted_cyc_u+i);
        __m512d ratio = _mm512_div_pd(a,b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_u+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_u+i);
        __m512d ratio = _mm512_div_pd(a_tail,b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"UserUpc"
Name	"User UPC"
Expression	"(ex_ret_ops:u)/(ls_not_halted_cyc:u)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void user_UPC_avx512(const double * __restrict__ ex_ret_ops_u,
                     const double * __restrict__ ls_not_halted_cyc_u,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ops_u[i];
            const double b = ls_not_halted_cyc_u[i];
            metric[i] = a/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ops_u+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ops_u+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ops_u+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ops_u+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx24);
            __m512d ratio0 = _mm512_div_pd(a0,b0);
            __m512d ratio1 = _mm512_div_pd(a1,b1);
            __m512d ratio2 = _mm512_div_pd(a2,b2);
            __m512d ratio3 = _mm512_div_pd(a3,b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ops_u+i);
        __m512d b = _mm512_loadu_pd(ls_not_halted_cyc_u+i);
        __m512d ratio = _mm512_div_pd(a,b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_u+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_u+i);
        __m512d ratio = _mm512_div_pd(a_tail,b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OsIpc"
Name	"System IPC"
Expression	"(ex_ret_instr:k)/(ls_not_halted_cyc:k)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void system_IPC_avx512(const double * __restrict__ ex_ret_instr_k,
                     const double * __restrict__ ls_not_halted_cyc_k,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_instr_k[i];
            const double b = ls_not_halted_cyc_k[i];
            metric[i] = a/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_instr_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_instr_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_instr_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_instr_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx24);
            __m512d ratio0 = _mm512_div_pd(a0,b0);
            __m512d ratio1 = _mm512_div_pd(a1,b1);
            __m512d ratio2 = _mm512_div_pd(a2,b2);
            __m512d ratio3 = _mm512_div_pd(a3,b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_instr_k+i);
        __m512d b = _mm512_loadu_pd(ls_not_halted_cyc_k+i);
        __m512d ratio = _mm512_div_pd(a,b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_k+i);
        __m512d ratio = _mm512_div_pd(a_tail,b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OsUpc"
Name	"System UPC"
Expression	"(ex_ret_ops:k)/(ls_not_halted_cyc:k)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void system_UPC_avx512(const double * __restrict__ ex_ret_ops_k,
                     const double * __restrict__ ls_not_halted_cyc_k,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ops_k[i];
            const double b = ls_not_halted_cyc_k[i];
            metric[i] = a/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ops_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ops_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ops_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ops_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx24);
            __m512d ratio0 = _mm512_div_pd(a0,b0);
            __m512d ratio1 = _mm512_div_pd(a1,b1);
            __m512d ratio2 = _mm512_div_pd(a2,b2);
            __m512d ratio3 = _mm512_div_pd(a3,b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ops_k+i);
        __m512d b = _mm512_loadu_pd(ls_not_halted_cyc_k+i);
        __m512d ratio = _mm512_div_pd(a,b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_k+i);
        __m512d ratio = _mm512_div_pd(a_tail,b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"UserCpi"
Name	"User CPI"
Expression	"(ls_not_halted_cyc:u)/(ex_ret_instr:u)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
void user_CPI_avx512(const double * __restrict__ ex_ret_instr_u,
                     const double * __restrict__ ls_not_halted_cyc_u,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_instr_u[i];
            const double b = ls_not_halted_cyc_u[i];
            metric[i] = b/a;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_instr_u+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_instr_u+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_instr_u+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_instr_u+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx24);
            __m512d ratio0 = _mm512_div_pd(b0,a0);
            __m512d ratio1 = _mm512_div_pd(b1,a1);
            __m512d ratio2 = _mm512_div_pd(b2,a2);
            __m512d ratio3 = _mm512_div_pd(b3,a3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_instr_u+i);
        __m512d b = _mm512_loadu_pd(ls_not_halted_cyc_u+i);
        __m512d ratio = _mm512_div_pd(b,a);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_u+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_u+i);
        __m512d ratio = _mm512_div_pd(b_tail,a_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"UserCpu"
Name	"User CPU"
Expression	"(ls_not_halted_cyc:u)/(ex_ret_ops:u)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void user_CPU_avx512(const double * __restrict__ ex_ret_ops_u,
                     const double * __restrict__ ls_not_halted_cyc_u,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ops_u[i];
            const double b = ls_not_halted_cyc_u[i];
            metric[i] = b/a;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ops_u+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ops_u+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ops_u+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ops_u+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx24);
            __m512d ratio0 = _mm512_div_pd(b0,a0);
            __m512d ratio1 = _mm512_div_pd(b1,a1);
            __m512d ratio2 = _mm512_div_pd(b2,a2);
            __m512d ratio3 = _mm512_div_pd(b3,a3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ops_u+i);
        __m512d b = _mm512_loadu_pd(ls_not_halted_cyc_u+i);
        __m512d ratio = _mm512_div_pd(b,a);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_u+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_u+i);
        __m512d ratio = _mm512_div_pd(b_tail,a_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OsCpu"
Name	"System CPU"
Expression	"(ls_not_halted_cyc:k)/(ex_ret_ops:k)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void system_CPU_avx512(const double * __restrict__ ex_ret_ops_k,
                     const double * __restrict__ ls_not_halted_cyc_k,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ops_k[i];
            const double b = ls_not_halted_cyc_k[i];
            metric[i] = b/a;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ops_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ops_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ops_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ops_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx24);
            __m512d ratio0 = _mm512_div_pd(b0,a0);
            __m512d ratio1 = _mm512_div_pd(b1,a1);
            __m512d ratio2 = _mm512_div_pd(b2,a2);
            __m512d ratio3 = _mm512_div_pd(b3,a3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ops_k+i);
        __m512d b = _mm512_loadu_pd(ls_not_halted_cyc_k+i);
        __m512d ratio = _mm512_div_pd(b,a);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_k+i);
        __m512d ratio = _mm512_div_pd(b_tail,a_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"ClkTotal"
Name	"Total clocks         (M)"
Expression	"(EventSets)*(tsc)/(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void total_clocks_avx512(const double * __restrict__ event_sets,
                     const double * __restrict__ tsc,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = tsc[i];
            metric[i] = a*b*0.000001;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d vC000001 = _mm512_set1_pd(0.000001);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(event_sets+idx0);
            __m512d a1 = _mm512_loadu_pd(event_sets+idx8);
            __m512d a2 = _mm512_loadu_pd(event_sets+idx16);
            __m512d a3 = _mm512_loadu_pd(event_sets+idx24);
            __m512d b0 = _mm512_loadu_pd(tsc+idx0);
            __m512d b1 = _mm512_loadu_pd(tsc+idx8);
            __m512d b2 = _mm512_loadu_pd(tsc+idx16);
            __m512d b3 = _mm512_loadu_pd(tsc+idx24);
            __m512d ratio0 = _mm512_mul_pd(_mm512_mul_pd(a0,b0),vC000001);
            __m512d ratio1 = _mm512_mul_pd(_mm512_mul_pd(a1,b1),vC000001);
            __m512d ratio2 = _mm512_mul_pd(_mm512_mul_pd(a2,b2),vC000001);
            __m512d ratio3 = _mm512_mul_pd(_mm512_mul_pd(a3,b3),vC000001);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(event_sets+i);
        __m512d b = _mm512_loadu_pd(tsc+i);
        __m512d ratio = _mm512_mul_pd(_mm512_mul_pd(a,b),vC000001);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,event_sets+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d ratio = _mm512_mul_pd(_mm512_mul_pd(a_tail,b_tail),vC000001);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"InstTotal"
Name	"Total inst           (M)"
Expression	"(EventSets)*((ex_ret_instr:k)+(ex_ret_instr:u))/(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void total_instructions_avx512(const double * __restrict__ event_sets,
                     const double * __restrict__ ex_ret_instr_k,
                     const double * __restrict__ ex_ret_instr_u,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = ex_ret_instr_k[i];
            const double c = ex_ret_instr_u[i];
            metric[i] = a*(b+c)*0.000001;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d vC000001 = _mm512_set1_pd(0.000001);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(event_sets+idx0);
            __m512d a1 = _mm512_loadu_pd(event_sets+idx8);
            __m512d a2 = _mm512_loadu_pd(event_sets+idx16);
            __m512d a3 = _mm512_loadu_pd(event_sets+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_instr_k+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_instr_k+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_instr_k+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_instr_k+idx24);
            __m512d c0 = _mm512_loadu_pd(ex_ret_instr_u+idx0);
            __m512d c1 = _mm512_loadu_pd(ex_ret_instr_u+idx8);
            __m512d c2 = _mm512_loadu_pd(ex_ret_instr_u+idx16);
            __m512d c3 = _mm512_loadu_pd(ex_ret_instr_u+idx24);
            __m512d ratio0 = _mm512_mul_pd(a0,_mm512_mul_pd(_mm512_add_pd(b0,c0),vC000001));
            __m512d ratio1 = _mm512_mul_pd(a1,_mm512_mul_pd(_mm512_add_pd(b1,c1),vC000001));
            __m512d ratio2 = _mm512_mul_pd(a2,_mm512_mul_pd(_mm512_add_pd(b2,c2),vC000001));
            __m512d ratio3 = _mm512_mul_pd(a3,_mm512_mul_pd(_mm512_add_pd(b3,c3),vC000001));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(event_sets+i);
        __m512d b = _mm512_loadu_pd(ex_ret_instr_k+i);
        __m512d c = _mm512_loadu_pd(ex_ret_instr_u+i);
        __m512d ratio = _mm512_mul_pd(a,_mm512_mul_pd(_mm512_add_pd(b,c),vC000001));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,event_sets+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_k+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_u+i);
        __m512d ratio = _mm512_mul_pd(a_tail,_mm512_mul_pd(_mm512_add_pd(b_tail,c_tail),vC000001));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"InstTotal_native"
Name	"Total inst_native    (M)"
Expression	"((ex_ret_instr:k)+(ex_ret_instr:u))/(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void total_inst_native_avx512( const double * __restrict__ ex_ret_instr_k,
                               const double * __restrict__ ex_ret_instr_u,
                               double * __restrict__ metric,
                               const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_instr_k[i];
            const double b = ex_ret_instr_u[i];
            metric[i] = (a+b)*0.000001;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d vC000001 = _mm512_set1_pd(0.000001);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_instr_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_instr_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_instr_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_instr_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_instr_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_instr_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_instr_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_instr_u+idx24);
            __m512d ratio0 = _mm512_mul_pd(_mm512_add_pd(a0,b0),vC000001);
            __m512d ratio1 = _mm512_mul_pd(_mm512_add_pd(a1,b1),vC000001);
            __m512d ratio2 = _mm512_mul_pd(_mm512_add_pd(a2,b2),vC000001);
            __m512d ratio3 = _mm512_mul_pd(_mm512_add_pd(a3,b3),vC000001);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_instr_k+i);
        __m512d b = _mm512_loadu_pd(ex_ret_instr_u+i);
        __m512d ratio = _mm512_mul_pd(_mm512_add_pd(a,b),vC000001);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_u+i);
        __m512d ratio = _mm512_mul_pd(_mm512_add_pd(a_tail,b_tail),vC000001);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"UopTotal"
Name	"Total uops           (M)"
Expression	"(EventSets)*((ex_ret_ops:k)+(ex_ret_ops:u))/(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void total_uops_avx512(const double * __restrict__ event_sets,
                     const double * __restrict__ ex_ret_ops_k,
                     const double * __restrict__ ex_ret_ops_u,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = ex_ret_ops_k[i];
            const double c = ex_ret_ops_u[i];
            metric[i] = a*(b+c)*0.000001;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d vC000001 = _mm512_set1_pd(0.000001);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(event_sets+idx0);
            __m512d a1 = _mm512_loadu_pd(event_sets+idx8);
            __m512d a2 = _mm512_loadu_pd(event_sets+idx16);
            __m512d a3 = _mm512_loadu_pd(event_sets+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_ops_k+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_ops_k+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_ops_k+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_ops_k+idx24);
            __m512d c0 = _mm512_loadu_pd(ex_ret_ops_u+idx0);
            __m512d c1 = _mm512_loadu_pd(ex_ret_ops_u+idx8);
            __m512d c2 = _mm512_loadu_pd(ex_ret_ops_u+idx16);
            __m512d c3 = _mm512_loadu_pd(ex_ret_ops_u+idx24);
            __m512d ratio0 = _mm512_mul_pd(a0,_mm512_mul_pd(_mm512_add_pd(b0,c0),vC000001));
            __m512d ratio1 = _mm512_mul_pd(a1,_mm512_mul_pd(_mm512_add_pd(b1,c1),vC000001));
            __m512d ratio2 = _mm512_mul_pd(a2,_mm512_mul_pd(_mm512_add_pd(b2,c2),vC000001));
            __m512d ratio3 = _mm512_mul_pd(a3,_mm512_mul_pd(_mm512_add_pd(b3,c3),vC000001));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(event_sets+i);
        __m512d b = _mm512_loadu_pd(ex_ret_ops_k+i);
        __m512d c = _mm512_loadu_pd(ex_ret_ops_u+i);
        __m512d ratio = _mm512_mul_pd(a,_mm512_mul_pd(_mm512_add_pd(b,c),vC000001));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,event_sets+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_k+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ops_u+i);
        __m512d ratio = _mm512_mul_pd(a_tail,_mm512_mul_pd(_mm512_add_pd(b_tail,c_tail),vC000001));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"McInstrTotal"
Name	"Total microcode inst (M)"
Expression	"(EventSets)*((ex_ret_ucode_instr))/(1000000.0)"
Description	""
Child	"McInstrPct"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void total_microcode_inst_avx512(const double * __restrict__ event_sets,
                     const double * __restrict__ ex_ret_ucode_instr,
                     double * __restrict__ metric,
                     const std::size_t size)
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = ex_ret_ucode_instr[i];
            metric[i] = a*b*0.000001;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d vC000001 = _mm512_set1_pd(0.000001);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(event_sets+idx0);
            __m512d a1 = _mm512_loadu_pd(event_sets+idx8);
            __m512d a2 = _mm512_loadu_pd(event_sets+idx16);
            __m512d a3 = _mm512_loadu_pd(event_sets+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_ucode_instr+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_ucode_instr+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_ucode_instr+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_ucode_instr+idx24);
            __m512d ratio0 = _mm512_mul_pd(a0,_mm512_mul_pd(b0,vC000001));
            __m512d ratio1 = _mm512_mul_pd(a1,_mm512_mul_pd(b1,vC000001));
            __m512d ratio2 = _mm512_mul_pd(a2,_mm512_mul_pd(b2,vC000001));
            __m512d ratio3 = _mm512_mul_pd(a3,_mm512_mul_pd(b3,vC000001));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(event_sets+i);
        __m512d b = _mm512_loadu_pd(ex_ret_ucode_instr+i);
        __m512d ratio = _mm512_mul_pd(a,_mm512_mul_pd(b,vC000001));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,event_sets+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ucode_instr+i);
        __m512d ratio = _mm512_mul_pd(a_tail,_mm512_add_pd(b_tail,vC000001));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"UserInstPct"
Name	"User inst (%)"
Expression	"(ex_ret_instr:u)*(100.0)/((ex_ret_instr:u)+(ex_ret_instr:k))"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
void user_inst_pct_avx512(  const double * __restrict__ ex_ret_instr_k,
                            const double * __restrict__ ex_ret_instr_u,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_instr_k[i];
            const double b = ex_ret_instr_u[i];
            metric[i] = (b*100.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_instr_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_instr_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_instr_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_instr_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_instr_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_instr_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_instr_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_instr_u+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(b0,v100),_mm512_add_pd(a0,b0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(b1,v100),_mm512_add_pd(a1,b1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(b2,v100),_mm512_add_pd(a2,b2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(b3,v100),_mm512_add_pd(a3,b3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_instr_k+i);
        __m512d b = _mm512_loadu_pd(ex_ret_instr_u+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(b,v100),_mm512_add_pd(a,b));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_u+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(b_tail,v100),_mm512_add_pd(a_tail,b_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OsInstPct"
Name	"System inst (%)"
Expression	"((ex_ret_instr:k))*(100.0)/((ex_ret_instr:u)+((ex_ret_instr:k)))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void system_inst_pct_avx512(  const double * __restrict__ ex_ret_instr_k,
                            const double * __restrict__ ex_ret_instr_u,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_instr_k[i];
            const double b = ex_ret_instr_u[i];
            metric[i] = (a*100.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_instr_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_instr_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_instr_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_instr_k+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_instr_u+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_instr_u+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_instr_u+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_instr_u+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v100),_mm512_add_pd(a0,b0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v100),_mm512_add_pd(a1,b1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v100),_mm512_add_pd(a2,b2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v100),_mm512_add_pd(a3,b3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_instr_k+i);
        __m512d b = _mm512_loadu_pd(ex_ret_instr_u+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v100),_mm512_add_pd(a,b));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_instr_u+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v100),_mm512_add_pd(a_tail,b_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"UserTimePct"
Name	"User time (%)"
Expression	"(ls_not_halted_cyc:u)*(100.00)/(aperf)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
void user_time_pct_avx512(  const double * __restrict__ ls_not_halted_cyc_u,
                            const double * __restrict__ aperf,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_not_halted_cyc_u[i];
            const double b = aperf[i];
            metric[i] = a*100.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_not_halted_cyc_u+idx24);
            __m512d b0 = _mm512_loadu_pd(aperf+idx0);
            __m512d b1 = _mm512_loadu_pd(aperf+idx8);
            __m512d b2 = _mm512_loadu_pd(aperf+idx16);
            __m512d b3 = _mm512_loadu_pd(aperf+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v100),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v100),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v100),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v100),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_not_halted_cyc_u+i);
        __m512d b = _mm512_loadu_pd(aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v100),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_u+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v100),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OsTimePct"
Name	"System time (%)"
Expression	"(ls_not_halted_cyc:k)*(100.00)/(aperf)"
Description	""
Child	""
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
void system_time_pct_avx512(  const double * __restrict__ ls_not_halted_cyc_k,
                            const double * __restrict__ aperf,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_not_halted_cyc_k[i];
            const double b = aperf[i];
            metric[i] = a*100.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_not_halted_cyc_k+idx24);
            __m512d b0 = _mm512_loadu_pd(aperf+idx0);
            __m512d b1 = _mm512_loadu_pd(aperf+idx8);
            __m512d b2 = _mm512_loadu_pd(aperf+idx16);
            __m512d b3 = _mm512_loadu_pd(aperf+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v100),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v100),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v100),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v100),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_not_halted_cyc_k+i);
        __m512d b = _mm512_loadu_pd(aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v100),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_not_halted_cyc_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v100),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OverallUtil"
Name	"Overall utilization (%)"
Expression	"((mperf))*(100.0)/(tsc)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
void overall_utilization_avx512(  const double * __restrict__ mperf,
                                  const double * __restrict__ tsc,
                                  double * __restrict__ metric,
                                  const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = mperf[i];
            const double b = tsc[i];
            metric[i] = a*100.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(mperf+idx0);
            __m512d a1 = _mm512_loadu_pd(mperf+idx8);
            __m512d a2 = _mm512_loadu_pd(mperf+idx16);
            __m512d a3 = _mm512_loadu_pd(mperf+idx24);
            __m512d b0 = _mm512_loadu_pd(tsc+idx0);
            __m512d b1 = _mm512_loadu_pd(tsc+idx8);
            __m512d b2 = _mm512_loadu_pd(tsc+idx16);
            __m512d b3 = _mm512_loadu_pd(tsc+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v100),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v100),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v100),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v100),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(mperf+i);
        __m512d b = _mm512_loadu_pd(tsc+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v100),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,mperf+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v100),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"EffFreq"
Name	"CPU effective (Mhz)"
Expression	"((aperf)/(mperf))*(CpuMhz)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void cpu_effective_freq_avx512( const double * __restrict__ aperf,
                                const double * __restrict__ mperf,
                                const double * __restrict__ cpu_mhz,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = aperf[i];
            const double b = mperf[i];
            const double c = cpu_mhz[i];
            metric[i] = (a/b)*c;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(aperf+idx0);
            __m512d a1 = _mm512_loadu_pd(aperf+idx8);
            __m512d a2 = _mm512_loadu_pd(aperf+idx16);
            __m512d a3 = _mm512_loadu_pd(aperf+idx24);
            __m512d b0 = _mm512_loadu_pd(mperf+idx0);
            __m512d b1 = _mm512_loadu_pd(mperf+idx8);
            __m512d b2 = _mm512_loadu_pd(mperf+idx16);
            __m512d b3 = _mm512_loadu_pd(mperf+idx24);
            __m512d c0 = _mm512_loadu_pd(cpu_mhz+idx0);
            __m512d c1 = _mm512_loadu_pd(cpu_mhz+idx8);
            __m512d c2 = _mm512_loadu_pd(cpu_mhz+idx16);
            __m512d c3 = _mm512_loadu_pd(cpu_mhz+idx24);
            __m512d ratio0 = _mm512_mul_pd(_mm512_div_pd(a0,b0),c0);
            __m512d ratio1 = _mm512_mul_pd(_mm512_div_pd(a1,b1),c1);
            __m512d ratio2 = _mm512_mul_pd(_mm512_div_pd(a2,b2),c2);
            __m512d ratio3 = _mm512_mul_pd(_mm512_div_pd(a3,b3),c3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(aperf+i);
        __m512d b = _mm512_loadu_pd(mperf+i);
        __m512d c = _mm512_loadu_pd(cpu_mhz+i);
        __m512d ratio = _mm512_mul_pd(_mm512_div_pd(a,b),c);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,mperf+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,cpu_mhz+i);
        __m512d ratio = _mm512_mul_pd(_mm512_div_pd(a_tail,b_tail),c_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrEx"
Name	"Branches Retired"
Expression	"((ex_ret_brn)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExMispred,BrExTakn,BrExNotTakn,BrExJcc,BrExIndirJmp,BrExNearRet,BrExFarCntlTrnsfr"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_avx512(   const double * __restrict__ ex_ret_brn,
                                const double * __restrict__ os_user_inst,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExMispred"
Name	"... mispred"
Expression	"((ex_ret_brn_misp)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExMispredPct"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_mispred_avx512(   const double * __restrict__ ex_ret_brn_misp,
                                const double * __restrict__ os_user_inst,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn_misp[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn_misp+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn_misp+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn_misp+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn_misp+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn_misp+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_misp+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExMispredPct"
Name	"... ... %"
Expression	"(100.0)*(ex_ret_brn_misp)/(ex_ret_brn)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_mispred_pct_avx512(const double * __restrict__ ex_ret_brn_misp,
                                         const double * __restrict__ ex_ret_brn,
                                         double * __restrict__ metric,
                                         const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn_misp[i];
            const double b = ex_ret_brn[i];
            metric[i] = 100.0*a/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn_misp+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn_misp+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn_misp+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn_misp+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_brn+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_brn+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_brn+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_brn+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v100),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v100),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v100),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v100),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn_misp+i);
        __m512d b = _mm512_loadu_pd(ex_ret_brn+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v100),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_misp+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v100),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExTakn"
Name	"... taken"
Expression	"((ex_ret_brn_tkn)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExTaknMispred"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_taken_avx512( const double * __restrict__ ex_ret_brn_tkn,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn_tkn[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn_tkn+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn_tkn+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn_tkn+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn_tkn+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn_tkn+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_tkn+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExTaknMispred"
Name	"... ... mispred"
Expression	"((ex_ret_brn_tkn_misp)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_taken_mispred_avx512( const double * __restrict__ ex_ret_brn_tkn_misp,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn_tkn_misp[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn_tkn_misp+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn_tkn_misp+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn_tkn_misp+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn_tkn_misp+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn_tkn_misp+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_tkn_misp+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExNotTakn"
Name	"... not-taken"
Expression	"((NonPrintingBp0RetBrNotTak)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExNotTaknMispred"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_not_taken_avx512( const double * __restrict__ ex_ret_brn,
                                        const double * __restrict__ ex_ret_brn_tkn,           
                                        const double * __restrict__ os_user_inst,
                                        double * __restrict__ metric,
                                        const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn[i];
            const double b = ex_ret_brn_tkn[i];
            const double c = os_user_inst[i];
            metric[i] = ((a-b)*1000.0)/c;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_brn_tkn+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_brn_tkn+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_brn_tkn+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_brn_tkn+idx24);
            __m512d c0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d c1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d c2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d c3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a0,b0),v1000),c0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a1,b1),v1000),c1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a2,b2),v1000),c2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a3,b3),v1000),c3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn+i);
        __m512d b = _mm512_loadu_pd(ex_ret_brn_tkn+i);
        __m512d c = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a,b),v1000),c);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_tkn+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a_tail,b_tail),v1000),c_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExNotTaknMispred"
Name	"... ... mispred"
Expression	"((NonPrintingBp0RetBrNotTakMispd)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_not_taken_mispred_avx512( const double * __restrict__ ex_ret_brn_misp,
                                        const double * __restrict__ ex_ret_brn_tkn_misp,           
                                        const double * __restrict__ os_user_inst,
                                        double * __restrict__ metric,
                                        const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn_misp[i];
            const double b = ex_ret_brn_tkn_misp[i];
            const double c = os_user_inst[i];
            metric[i] = ((a-b)*1000.0)/c;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn_misp+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn_misp+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn_misp+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn_misp+idx24);
            __m512d b0 = _mm512_loadu_pd(ex_ret_brn_tkn_misp+idx0);
            __m512d b1 = _mm512_loadu_pd(ex_ret_brn_tkn_misp+idx8);
            __m512d b2 = _mm512_loadu_pd(ex_ret_brn_tkn_misp+idx16);
            __m512d b3 = _mm512_loadu_pd(ex_ret_brn_tkn_misp+idx24);
            __m512d c0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d c1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d c2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d c3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a0,b0),v1000),c0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a1,b1),v1000),c1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a2,b2),v1000),c2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a3,b3),v1000),c3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn_misp+i);
        __m512d b = _mm512_loadu_pd(ex_ret_brn_tkn_misp+i);
        __m512d c = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a,b),v1000),c);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_misp+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_tkn_misp+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(a_tail,b_tail),v1000),c_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExJcc"
Name	"... conditional"
Expression	"((ex_ret_cond)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExJccMisPred"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_cond_avx512(  const double * __restrict__ ex_ret_cond,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_cond[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_cond+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_cond+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_cond+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_cond+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_cond+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_cond+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExJccMisPred"
Name	"... ... mispred"
Expression	"((ex_ret_msprd_brnch_instr_dir_msmtch)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_cond_mispred_avx512(  const double * __restrict__ ex_ret_msprd_brnch_instr_dir_msmtch,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_msprd_brnch_instr_dir_msmtch[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_msprd_brnch_instr_dir_msmtch+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_msprd_brnch_instr_dir_msmtch+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_msprd_brnch_instr_dir_msmtch+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_msprd_brnch_instr_dir_msmtch+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_msprd_brnch_instr_dir_msmtch+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_msprd_brnch_instr_dir_msmtch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExIndirJmp"
Name	"... indirect jump"
Expression	"((ex_ret_ind_brch_instr)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExMispredIndirJmp"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_indir_avx512(const double * __restrict__ ex_ret_ind_brch_instr,
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_ind_brch_instr[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_ind_brch_instr+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_ind_brch_instr+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_ind_brch_instr+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_ind_brch_instr+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_ind_brch_instr+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_ind_brch_instr+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExMispredIndirJmp"
Name	"... ... mispred"
Expression	"((ex_ret_brn_ind_misp)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_indir_mispred_avx512(const double * __restrict__ ex_ret_brn_ind_misp,
                                           const double * __restrict__ os_user_inst,
                                           double * __restrict__ metric,
                                           const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn_ind_misp[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn_ind_misp+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn_ind_misp+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn_ind_misp+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn_ind_misp+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn_ind_misp+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_ind_misp+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExNearRet"
Name	"... near return"
Expression	"((ex_ret_near_ret)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExMispredNearRet"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_near_ret_avx512(const double * __restrict__ ex_ret_near_ret,
                                           const double * __restrict__ os_user_inst,
                                           double * __restrict__ metric,
                                           const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_near_ret[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_near_ret+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_near_ret+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_near_ret+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_near_ret+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_near_ret+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_near_ret+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExMispredNearRet"
Name	"... ... mispred"
Expression	"((ex_ret_near_ret_mispred)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_near_ret_mispred_avx512(const double * __restrict__ ex_ret_near_ret_mispred,
                                              const double * __restrict__ os_user_inst,
                                              double * __restrict__ metric,
                                              const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_near_ret_mispred[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_near_ret_mispred+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_near_ret_mispred+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_near_ret_mispred+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_near_ret_mispred+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_near_ret_mispred+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_near_ret_mispred+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExFarCntlTrnsfr"
Name	"... far-ctrl-trnsfr"
Expression	"((ex_ret_brn_far)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_far_ctrl_transfer_avx512(const double * __restrict__ ex_ret_brn_far,
                                              const double * __restrict__ os_user_inst,
                                              double * __restrict__ metric,
                                              const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_brn_far[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_brn_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_brn_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_brn_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_brn_far+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_brn_far+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_brn_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"BrExFused"
Name	"Branches Fused"
Expression	"((ex_ret_fused_instr)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void branches_retired_fused_avx512( const double * __restrict__ ex_ret_fused_instr,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_fused_instr[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_fused_instr+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_fused_instr+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_fused_instr+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_fused_instr+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_fused_instr+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_fused_instr+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"InstInOCMode"
Name	"... Inst In OC Mode"
Expression	"((de_src_op_disp.op_cache)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void instrs_op_cache_mode_avx512(   const double * __restrict__ de_src_op_disp_op_cache,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_src_op_disp_op_cache[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_src_op_disp_op_cache+idx0);
            __m512d a1 = _mm512_loadu_pd(de_src_op_disp_op_cache+idx8);
            __m512d a2 = _mm512_loadu_pd(de_src_op_disp_op_cache+idx16);
            __m512d a3 = _mm512_loadu_pd(de_src_op_disp_op_cache+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_src_op_disp_op_cache+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_src_op_disp_op_cache+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"InstInDeMode"
Name	"... Inst In DE Mode"
Expression	"((de_src_op_disp.decoder)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void instrs_decoder_mode_avx512(    const double * __restrict__ de_src_op_disp_decoder,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_src_op_disp_decoder[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_src_op_disp_decoder+idx0);
            __m512d a1 = _mm512_loadu_pd(de_src_op_disp_decoder+idx8);
            __m512d a2 = _mm512_loadu_pd(de_src_op_disp_decoder+idx16);
            __m512d a3 = _mm512_loadu_pd(de_src_op_disp_decoder+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_src_op_disp_decoder+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_src_op_disp_decoder+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"IcMissL2Fill"
Name	".. ... ... L2 fill"
Expression	"((ic_cache_fill_l2)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void instr_cache_miss_L2_fill_avx512(const double * __restrict__ ic_cache_fill_l2,
                                     const double * __restrict__ os_user_inst,
                                     double * __restrict__ metric,
                                     const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_cache_fill_l2[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ic_cache_fill_l2+idx0);
            __m512d a1 = _mm512_loadu_pd(ic_cache_fill_l2+idx8);
            __m512d a2 = _mm512_loadu_pd(ic_cache_fill_l2+idx16);
            __m512d a3 = _mm512_loadu_pd(ic_cache_fill_l2+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ic_cache_fill_l2+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ic_cache_fill_l2+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"IcMissL3MemFill"
Name	".. ... ... L3/Mem fill"
Expression	"((ic_cache_fill_sys)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void instr_cache_miss_L3Mem_fill_avx512(const double * __restrict__ ic_cache_fill_sys,
                                        const double * __restrict__ os_user_inst,
                                        double * __restrict__ metric,
                                        const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_cache_fill_sys[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ic_cache_fill_sys+idx0);
            __m512d a1 = _mm512_loadu_pd(ic_cache_fill_sys+idx8);
            __m512d a2 = _mm512_loadu_pd(ic_cache_fill_sys+idx16);
            __m512d a3 = _mm512_loadu_pd(ic_cache_fill_sys+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ic_cache_fill_sys+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ic_cache_fill_sys+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"IcReq32B"
Name	"L1I fetch req  (32B)"
Expression	"((NonPrintingIcInstrFetch)*(1000.0))/(OsUserInst)"
Description	""
Child	"IcHit32B,IcMiss64B"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1I_fetch_reqs_32B_avx512(const double * __restrict__ bp_l1_tlb_miss_l2_tlb_hit,
                              const double * __restrict__ l1_itlb_miss_l2_itlb_miss,
                              const double * __restrict__ ic_instr_fetch_itlb_hit,
                              const double * __restrict__ os_user_inst,
                              double * __restrict__ metric,
                              const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = bp_l1_tlb_miss_l2_tlb_hit[i];
            const double b = l1_itlb_miss_l2_itlb_miss[i];
            const double c = ic_instr_fetch_itlb_hit[i];
            const double d = os_user_inst[i];
            metric[i] = (a+b+c)*1000.0/d;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx0);
            __m512d b1 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx8);
            __m512d b2 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx16);
            __m512d b3 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx24);
            __m512d c0 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx0);
            __m512d c1 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx8);
            __m512d c2 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx16);
            __m512d c3 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx24);
            __m512d d0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d d1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d d2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d d3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a0,_mm512_add_pd(b0,c0)),v1000),d0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a1,_mm512_add_pd(b1,c1)),v1000),d1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a2,_mm512_add_pd(b2,c2)),v1000),d2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a3,_mm512_add_pd(b3,c3)),v1000),d3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+i);
        __m512d b = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+i);
        __m512d c = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+i);
        __m512d d = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a,_mm512_add_pd(b,c)),v1000),d);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,bp_l1_tlb_miss_l2_tlb_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,l1_itlb_miss_l2_itlb_miss+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ic_instr_fetch_itlb_hit+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a_tail,_mm512_add_pd(b_tail,c_tail)),v1000),d_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"IcHit32B"
Name	".. hit (32B)"
Expression	"((NonPrintingIcHit32B)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void InstrCache_hits_32B_avx512(const double * __restrict__ bp_l1_tlb_miss_l2_tlb_hit,
                                const double * __restrict__ l1_itlb_miss_l2_itlb_miss,
                                const double * __restrict__ ic_instr_fetch_itlb_hit,
                                const double * __restrict__ ic_fill,
                                const double * __restrict__ os_user_inst,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = bp_l1_tlb_miss_l2_tlb_hit[i];
            const double b = l1_itlb_miss_l2_itlb_miss[i];
            const double c = ic_instr_fetch_itlb_hit[i];
            const double d = ic_fill[i];
            const double e = os_user_inst[i];
            metric[i] = (a+b+c-d)*1000.0/e;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx0);
            __m512d b1 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx8);
            __m512d b2 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx16);
            __m512d b3 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx24);
            __m512d c0 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx0);
            __m512d c1 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx8);
            __m512d c2 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx16);
            __m512d c3 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx24);
            __m512d d0 = _mm512_loadu_pd(ic_fill+idx0);
            __m512d d1 = _mm512_loadu_pd(ic_fill+idx8);
            __m512d d2 = _mm512_loadu_pd(ic_fill+idx16);
            __m512d d3 = _mm512_loadu_pd(ic_fill+idx24);
            __m512d e0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d e1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d e2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d e3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(_mm512_add_pd(a0,_mm512_add_pd(b0,c0)),d0),v1000),e0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(_mm512_add_pd(a1,_mm512_add_pd(b1,c1)),d1),v1000),e1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(_mm512_add_pd(a2,_mm512_add_pd(b2,c2)),d2),v1000),e2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(_mm512_add_pd(a3,_mm512_add_pd(b3,c3)),d3),v1000),e3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+i);
        __m512d b = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+i);
        __m512d c = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+i);
        __m512d d = _mm512_loadu_pd(ic_fill+i);
        __m512d e = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(_mm512_add_pd(a,_mm512_add_pd(b,c)),d),v1000),e);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,bp_l1_tlb_miss_l2_tlb_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,l1_itlb_miss_l2_itlb_miss+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ic_instr_fetch_itlb_hit+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,ic_fill+i);
        __m512d e_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_sub_pd(_mm512_add_pd(a_tail,_mm512_add_pd(b_tail,c_tail)),d_tail),v1000),e_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"IcMiss64B"
Name	".. miss (64B)"
Expression	"((ic_fill)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
void InstrCache_miss_64B_avx512(const double * __restrict__ ic_fill,
                                const double * __restrict__ os_user_inst,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_fill[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ic_fill+idx0);
            __m512d a1 = _mm512_loadu_pd(ic_fill+idx8);
            __m512d a2 = _mm512_loadu_pd(ic_fill+idx16);
            __m512d a3 = _mm512_loadu_pd(ic_fill+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ic_fill+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ic_fill+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1ItlbReq"
Name	"Itlb Req"
Expression	"((NonPrintingIcInstrFetch)*(1000.0))/(OsUserInst)"
Description	""
Child	"L1ItlbHit,L1ItlbMiss"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1I_ITLB_req_avx512(const double * __restrict__ bp_l1_tlb_miss_l2_tlb_hit,
                         const double * __restrict__ l1_itlb_miss_l2_itlb_miss,
                         const double * __restrict__ ic_instr_fetch_itlb_hit,
                         const double * __restrict__ os_user_inst,
                         double * __restrict__ metric,
                         const std::size_t size)             
{   
    L1I_fetch_reqs_32B_avx512(bp_l1_tlb_miss_l2_tlb_hit,
                              l1_itlb_miss_l2_itlb_miss,
                              ic_instr_fetch_itlb_hit,
                              os_user_inst,metric,size);
}

/*
Abbreviation	"L1ItlbHit"
Name	"...  Hit"
Expression	"((ic_instr_fetch_itlb_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1I_ITLB_hit_avx512(const double * __restrict__ ic_instr_fetch_itlb_hit,
                         const double * __restrict__ os_user_inst,
                         double * __restrict__ metric,
                         const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_instr_fetch_itlb_hit[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ic_instr_fetch_itlb_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1ItlbMiss"
Name	"...  Miss"
Expression	"((NonPrintingItlbMiss64B)*(1000.0))/(OsUserInst)"
Description	""
Child	"L1ItlbMissL2Hit"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1I_ITLB_miss_avx512(const double * __restrict__ bp_l1_tlb_miss_l2_tlb_hit,
                          const double * __restrict__ l1_itlb_miss_l2_itlb_miss,
                          const double * __restrict__ os_user_inst,
                          double * __restrict__ metric,
                          const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = bp_l1_tlb_miss_l2_tlb_hit[i];
            const double b = l1_itlb_miss_l2_itlb_miss[i];
            const double c = os_user_inst[i];
            metric[i] = ((a+b)*1000.0)/c;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx0);
            __m512d b1 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx8);
            __m512d b2 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx16);
            __m512d b3 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx24);
            __m512d c0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d c1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d c2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d c3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a0,b0),v1000),c0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a1,b1),v1000),c1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a2,b2),v1000),c2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a3,b3),v1000),c3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+i);
        __m512d b = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+i);
        __m512d c = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a,b),v1000),c);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,bp_l1_tlb_miss_l2_tlb_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,l1_itlb_miss_l2_itlb_miss+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a_tail,b_tail),v1000),c_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1ItlbHit"
Name	"...  Hit"
Expression	"((ic_instr_fetch_itlb_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1I_ITLB_hit_v2_avx512( const double * __restrict__ ic_instr_fetch_itlb_hit,
                             const double * __restrict__ os_user_inst,
                             double * __restrict__ metric,
                             const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_instr_fetch_itlb_hit[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ic_instr_fetch_itlb_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ic_instr_fetch_itlb_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1ItlbMissL2Hit"
Name	"...  ... L2 Itlb Hit"
Expression	"((bp_l1_tlb_miss_l2_tlb_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	"L1ItlbMissL2Miss"
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1I_ITLB_miss_L2_hit_avx512( const double * __restrict__ bp_l1_tlb_miss_l2_tlb_hit,
                                  const double * __restrict__ os_user_inst,
                                  double * __restrict__ metric,
                                  const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = bp_l1_tlb_miss_l2_tlb_hit[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(bp_l1_tlb_miss_l2_tlb_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,bp_l1_tlb_miss_l2_tlb_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1ItlbMissL2Miss"
Name	"...  ... .. .... Miss"
Expression	"((l1_itlb_miss_l2_itlb_miss)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1I_ITLB_miss_L2_miss_avx512( const double * __restrict__ l1_itlb_miss_l2_itlb_miss,
                                  const double * __restrict__ os_user_inst,
                                  double * __restrict__ metric,
                                  const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l1_itlb_miss_l2_itlb_miss[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx0);
            __m512d a1 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx8);
            __m512d a2 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx16);
            __m512d a3 = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l1_itlb_miss_l2_itlb_miss+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l1_itlb_miss_l2_itlb_miss+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"RetInstrRetired"
Name	"RETURN Inst Retired"
Expression	"(((ex_ret_near_ret)*(1000.0))/(OsUserInst))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void retired_instr_return_avx512( const double * __restrict__ ex_ret_near_ret,
                                  const double * __restrict__ os_user_inst,
                                  double * __restrict__ metric,
                                  const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_near_ret[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_near_ret+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_near_ret+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_near_ret+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_near_ret+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_near_ret+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_near_ret+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OcPartialHit"
Name	"OC Partial Hit"
Expression	"((oc_partial_hit)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void opcode_cache_partial_hit_avx512( const double * __restrict__ oc_partial_hit,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = oc_partial_hit[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(oc_partial_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(oc_partial_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(oc_partial_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(oc_partial_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(oc_partial_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,oc_partial_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OcFullMiss"
Name	"OC Full Miss"
Expression	"((op_cache_hit_miss.op_cache_accesses.op_cache_miss)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void opcode_cache_full_miss_avx512( const double * __restrict__ op_cache_hit_miss_op_cache_accesses_op_cache_miss,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = op_cache_hit_miss_op_cache_accesses_op_cache_miss[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(op_cache_hit_miss_op_cache_accesses_op_cache_miss+idx0);
            __m512d a1 = _mm512_loadu_pd(op_cache_hit_miss_op_cache_accesses_op_cache_miss+idx8);
            __m512d a2 = _mm512_loadu_pd(op_cache_hit_miss_op_cache_accesses_op_cache_miss+idx16);
            __m512d a3 = _mm512_loadu_pd(op_cache_hit_miss_op_cache_accesses_op_cache_miss+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(op_cache_hit_miss_op_cache_accesses_op_cache_miss+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,op_cache_hit_miss_op_cache_accesses_op_cache_miss+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"IcTagMultiHit"
Name	"IC Tag Multi Hit"
Expression	"((ic_tag_multi_hit)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void InstrCache_tag_multi_hit_avx512( const double * __restrict__ ic_tag_multi_hit,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_tag_multi_hit[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ic_tag_multi_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ic_tag_multi_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ic_tag_multi_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ic_tag_multi_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ic_tag_multi_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ic_tag_multi_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"IcMicroTagMultiHit"
Name	"IC MicroTag Multi Hit"
Expression	"((ic_micro_tag_multi_hit)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void InstrCache_microtag_multi_hit_avx512( const double * __restrict__ ic_microtag_multi_hit,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_microtag_multi_hit[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ic_microtag_multi_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ic_microtag_multi_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ic_microtag_multi_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ic_microtag_multi_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ic_microtag_multi_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ic_microtag_multi_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DsInstDispPerClk"
Name	"DSP IPC (w/o halt)"
Expression	"(((OsUserInst)))/(aperf)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void dispatcher_IPC_unhalted_avx512( const double * __restrict__ aperf,
                                     const double * __restrict__ os_user_inst,
                                     double * __restrict__ metric,
                                     const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = aperf[i];
            const double b = os_user_inst[i];
            metric[i] = b/a;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(aperf+idx0);
            __m512d a1 = _mm512_loadu_pd(aperf+idx8);
            __m512d a2 = _mm512_loadu_pd(aperf+idx16);
            __m512d a3 = _mm512_loadu_pd(aperf+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(b0,a0);
            __m512d ratio1 = _mm512_div_pd(b1,a1);
            __m512d ratio2 = _mm512_div_pd(b2,a2);
            __m512d ratio3 = _mm512_div_pd(b3,a3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(aperf+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(b,a);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(b_tail,a_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DsCopDispPerClk"
Name	"DSP COP PER CCLK (w/o halt)"
Expression	"(((NonPrintingDsTokStall2IntFpCopsDispatched)))/(aperf)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void dispatcher_cops_cclk_unhalt_avx512( const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                         const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                         const double * __restrict__ aperf,
                                         double * __restrict__ metric,
                                         const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = aperf[i];
            metric[i] = (a+b)/c;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(aperf+idx0);
            __m512d c1 = _mm512_loadu_pd(aperf+idx8);
            __m512d c2 = _mm512_loadu_pd(aperf+idx16);
            __m512d c3 = _mm512_loadu_pd(aperf+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_add_pd(b0,a0),c0);
            __m512d ratio1 = _mm512_div_pd(_mm512_add_pd(b1,a1),c1);
            __m512d ratio2 = _mm512_div_pd(_mm512_add_pd(b2,a2),c2);
            __m512d ratio3 = _mm512_div_pd(_mm512_add_pd(b3,a3),c3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_add_pd(b,a),c);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_add_pd(b_tail,a_tail),c_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"NonPrintingClksPtcopBbqStall"
Name	"NonPrintingClksPtcopBbqStall"
Expression	"(((de_dis_dispatch_token_stalls1.taken_brnch_buffer_rsrc))*(1000.0))/((NonPrintingDsTokStall0IntFpUopsDispatched))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_cops_stalls_Bbq_avx512( const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                  const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                  const double * __restrict__ de_dis_dispatch_token_stalls1_taken_brnch_buffer_rsrc,
                                  double * __restrict__ metric,
                                  const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = de_dis_dispatch_token_stalls1_taken_brnch_buffer_rsrc[i];
            metric[i] = (c*1000.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_taken_brnch_buffer_rsrc+idx0);
            __m512d c1 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_taken_brnch_buffer_rsrc+idx8);
            __m512d c2 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_taken_brnch_buffer_rsrc+idx16);
            __m512d c3 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_taken_brnch_buffer_rsrc+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(c0,v1000),_mm512_add_pd(b0,a0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(c1,v1000),_mm512_add_pd(b1,a1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(c2,v1000),_mm512_add_pd(b2,a2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(c3,v1000),_mm512_add_pd(b3,a3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_taken_brnch_buffer_rsrc+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c,v1000),_mm512_add_pd(b,a));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_dis_dispatch_token_stalls1_taken_brnch_buffer_rsrc+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c_tail,v1000),_mm512_add_pd(b_tail,a_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"NonPrintingClksPtcopStallLdQ"
Name	"NonPrintingClksPtcopStallLdQ"
Expression	"(((de_dis_dispatch_token_stalls1.load_queue_rsrc_stall))*(1000.0))/((NonPrintingDsTokStall0IntFpUopsDispatched))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_cops_stalls_Ldq_avx512( const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                  const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                  const double * __restrict__ de_dis_dispatch_token_stalls1_load_queue_rsrc_stall,
                                  double * __restrict__ metric,
                                  const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = de_dis_dispatch_token_stalls1_load_queue_rsrc_stall[i];
            metric[i] = (c*1000.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_load_queue_rsrc_stall+idx0);
            __m512d c1 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_load_queue_rsrc_stall+idx8);
            __m512d c2 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_load_queue_rsrc_stall+idx16);
            __m512d c3 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_load_queue_rsrc_stall+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(c0,v1000),_mm512_add_pd(b0,a0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(c1,v1000),_mm512_add_pd(b1,a1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(c2,v1000),_mm512_add_pd(b2,a2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(c3,v1000),_mm512_add_pd(b3,a3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_load_queue_rsrc_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c,v1000),_mm512_add_pd(b,a));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_dis_dispatch_token_stalls1_load_queue_rsrc_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c_tail,v1000),_mm512_add_pd(b_tail,a_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"NonPrintingClksPtcopStallStQ"
Name	"NonPrintingClksPtcopStallStQ"
Expression	"(((de_dis_dispatch_token_stalls1.store_queue_rsrc_stall))*(1000.0))/((NonPrintingDsTokStall0IntFpUopsDispatched))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_cops_stalls_Stq_avx512( const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                  const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                  const double * __restrict__ de_dis_dispatch_token_stalls1_store_queue_rsrc_stall,
                                  double * __restrict__ metric,
                                  const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = de_dis_dispatch_token_stalls1_store_queue_rsrc_stall[i];
            metric[i] = (c*1000.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_store_queue_rsrc_stall+idx0);
            __m512d c1 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_store_queue_rsrc_stall+idx8);
            __m512d c2 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_store_queue_rsrc_stall+idx16);
            __m512d c3 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_store_queue_rsrc_stall+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(c0,v1000),_mm512_add_pd(b0,a0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(c1,v1000),_mm512_add_pd(b1,a1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(c2,v1000),_mm512_add_pd(b2,a2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(c3,v1000),_mm512_add_pd(b3,a3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_store_queue_rsrc_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c,v1000),_mm512_add_pd(b,a));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_dis_dispatch_token_stalls1_store_queue_rsrc_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c_tail,v1000),_mm512_add_pd(b_tail,a_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"NonPrintingClksPtcopStallIntPrf"
Name	"NonPrintingClksPtcopStallIntPrf"
Expression	"(((de_dis_dispatch_token_stalls1.int_phy_reg_file_rsrc_stall))*(1000.0))/((NonPrintingDsTokStall0IntFpUopsDispatched))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_cops_stalls_int_phy_reg_avx512( const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                      const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                      const double * __restrict__ de_dis_dispatch_token_stalls1_int_phy_reg_file_rsrc_stall,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = de_dis_dispatch_token_stalls1_int_phy_reg_file_rsrc_stall[i];
            metric[i] = (c*1000.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_int_phy_reg_file_rsrc_stall+idx0);
            __m512d c1 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_int_phy_reg_file_rsrc_stall+idx8);
            __m512d c2 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_int_phy_reg_file_rsrc_stall+idx16);
            __m512d c3 = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_int_phy_reg_file_rsrc_stall+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(c0,v1000),_mm512_add_pd(b0,a0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(c1,v1000),_mm512_add_pd(b1,a1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(c2,v1000),_mm512_add_pd(b2,a2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(c3,v1000),_mm512_add_pd(b3,a3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_dis_dispatch_token_stalls1_int_phy_reg_file_rsrc_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c,v1000),_mm512_add_pd(b,a));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_dis_dispatch_token_stalls1_int_phy_reg_file_rsrc_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c_tail,v1000),_mm512_add_pd(b_tail,a_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"NonPrintingClksPtcopStallIntSc0TokStall"
Name	"NonPrintingClksPtcopStallIntSc0TokStall"
Expression	"(((de_dis_dispatch_token_stalls2.int_sch0_token_stall))*(1000.0))/((NonPrintingDsTokStall1IntFpUopsDispatched))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_cops_stalls_int_sch0_avx512( const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                      const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                      const double * __restrict__ de_dis_dispatch_token_stalls2_int_sch0_token_stall,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = de_dis_dispatch_token_stalls2_int_sch0_token_stall[i];
            metric[i] = (c*1000.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch0_token_stall+idx0);
            __m512d c1 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch0_token_stall+idx8);
            __m512d c2 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch0_token_stall+idx16);
            __m512d c3 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch0_token_stall+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(c0,v1000),_mm512_add_pd(b0,a0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(c1,v1000),_mm512_add_pd(b1,a1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(c2,v1000),_mm512_add_pd(b2,a2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(c3,v1000),_mm512_add_pd(b3,a3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch0_token_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c,v1000),_mm512_add_pd(b,a));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_dis_dispatch_token_stalls2_int_sch0_token_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c_tail,v1000),_mm512_add_pd(b_tail,a_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"NonPrintingClksPtcopStallIntSc1TokStall"
Name	"NonPrintingClksPtcopStallIntSc1TokStall"
Expression	"(((de_dis_dispatch_token_stalls2.int_sch1_token_stall))*(1000.0))/((NonPrintingDsTokStall1IntFpUopsDispatched))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_cops_stalls_int_sch1_avx512( const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                      const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                      const double * __restrict__ de_dis_dispatch_token_stalls2_int_sch1_token_stall,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = de_dis_dispatch_token_stalls2_int_sch1_token_stall[i];
            metric[i] = (c*1000.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch1_token_stall+idx0);
            __m512d c1 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch1_token_stall+idx8);
            __m512d c2 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch1_token_stall+idx16);
            __m512d c3 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch1_token_stall+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(c0,v1000),_mm512_add_pd(b0,a0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(c1,v1000),_mm512_add_pd(b1,a1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(c2,v1000),_mm512_add_pd(b2,a2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(c3,v1000),_mm512_add_pd(b3,a3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch1_token_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c,v1000),_mm512_add_pd(b,a));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_dis_dispatch_token_stalls2_int_sch1_token_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c_tail,v1000),_mm512_add_pd(b_tail,a_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"NonPrintingClksPtcopStallIntSc2TokStall"
Name	"NonPrintingClksPtcopStallIntSc2TokStall"
Expression	"(((de_dis_dispatch_token_stalls2.int_sch2_token_stall))*(1000.0))/((NonPrintingDsTokStall1IntFpUopsDispatched))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_cops_stalls_int_sch2_avx512( const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                      const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                      const double * __restrict__ de_dis_dispatch_token_stalls2_int_sch2_token_stall,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = de_dis_dispatch_token_stalls2_int_sch2_token_stall[i];
            metric[i] = (c*1000.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch2_token_stall+idx0);
            __m512d c1 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch2_token_stall+idx8);
            __m512d c2 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch2_token_stall+idx16);
            __m512d c3 = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch2_token_stall+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(c0,v1000),_mm512_add_pd(b0,a0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(c1,v1000),_mm512_add_pd(b1,a1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(c2,v1000),_mm512_add_pd(b2,a2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(c3,v1000),_mm512_add_pd(b3,a3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_dis_dispatch_token_stalls2_int_sch2_token_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c,v1000),_mm512_add_pd(b,a));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_dis_dispatch_token_stalls2_int_sch2_token_stall+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c_tail,v1000),_mm512_add_pd(b_tail,a_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DsClksPti"
Name	"clks per 1000 instr"
Expression	"((aperf)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_per_1000_instr_avx512( const double * __restrict__ aperf,
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = aperf[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(aperf+idx0);
            __m512d a1 = _mm512_loadu_pd(aperf+idx8);
            __m512d a2 = _mm512_loadu_pd(aperf+idx16);
            __m512d a3 = _mm512_loadu_pd(aperf+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(aperf+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
bbreviation	"DsClksPtcop"
Name	"clks per 1000 cop"
Expression	"((aperf)*(1000.0))/((NonPrintingDsTokStall2IntFpCopsDispatched))"
Description	""
Child	"ClksPtcopNoDisUopQEmpty,ClksPtcopBbqStall,ClksPtcopStallLdQ,ClksPtcopStallStQ,ClksPtcopStallIntPrf,ClksPtcopStallIntSc0TokStall,ClksPtcopStallIntSc1TokStall,ClksPtcopStallIntSc2TokStall,ClksPtcopStallIntSc3TokStall,ClksPtcopStallRetTokStall,ClksPtcopFpScStall,ClksPtcopFpFlushTokStall"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_per_1000_cop_avx512(const double * __restrict__ aperf, 
                              const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                              const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                              double * __restrict__ metric,
                              const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = aperf[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double c = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            metric[i] = (a*1000.0)/(b+c);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(aperf+idx0);
            __m512d a1 = _mm512_loadu_pd(aperf+idx8);
            __m512d a2 = _mm512_loadu_pd(aperf+idx16);
            __m512d a3 = _mm512_loadu_pd(aperf+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d c1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d c2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d c3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),_mm512_add_pd(b0,c0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),_mm512_add_pd(b1,c1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),_mm512_add_pd(b2,c2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),_mm512_add_pd(b3,c3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(aperf+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),_mm512_add_pd(b,c));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),_mm512_add_pd(b_tail,c_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"ClksPtcopNoDisUopQEmpty"
Name	".. .. uop Q empty"
Expression	"((de_op_queue_empty)*(1000.0))/(NonPrintingDsTokStall2IntFpCopsDispatched)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void clks_cops_uop_Q_empty_avx512(  const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch,
                                    const double * __restrict__ de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch,
                                    const double * __restrict__ de_op_queue_empty,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch[i];
            const double b = de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch[i];
            const double c = de_op_queue_empty[i];
            metric[i] = (c*1000.0)/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(de_op_queue_empty+idx0);
            __m512d c1 = _mm512_loadu_pd(de_op_queue_empty+idx8);
            __m512d c2 = _mm512_loadu_pd(de_op_queue_empty+idx16);
            __m512d c3 = _mm512_loadu_pd(de_op_queue_empty+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(c0,v1000),_mm512_add_pd(b0,a0));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(c1,v1000),_mm512_add_pd(b1,a1));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(c2,v1000),_mm512_add_pd(b2,a2));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(c3,v1000),_mm512_add_pd(b3,a3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b = _mm512_loadu_pd(de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c = _mm512_loadu_pd(de_op_queue_empty+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c,v1000),_mm512_add_pd(b,a));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_integer_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,de_dis_ops_from_decoder_disp_op_type_any_fp_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,de_op_queue_empty+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(c_tail,v1000),_mm512_add_pd(b_tail,a_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"FpInstrSseAvx"
Name	"... avx/sse"
Expression	"((ex_ret_mmx_fp_instr.sse_instr)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void fp_instr_sse_avx_avx512(   const double * __restrict__ ex_ret_mmx_fp_instr_sse_instr ,
                                const double * __restrict__ os_user_inst,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ex_ret_mmx_fp_instr_sse_instr[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ex_ret_mmx_fp_instr_sse_instr+idx0);
            __m512d a1 = _mm512_loadu_pd(ex_ret_mmx_fp_instr_sse_instr+idx8);
            __m512d a2 = _mm512_loadu_pd(ex_ret_mmx_fp_instr_sse_instr+idx16);
            __m512d a3 = _mm512_loadu_pd(ex_ret_mmx_fp_instr_sse_instr+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ex_ret_mmx_fp_instr_sse_instr+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ex_ret_mmx_fp_instr_sse_instr+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsUopDisp"
Name	"LS uop disp"
Expression	"(((ls_dispatch.ld_dispatch)+(ls_dispatch.store_dispatch)+(ls_dispatch.ld_st_dispatch))*(1000.0))/(OsUserInst)"
Description	""
Child	"LsDispLd,LsDispSt,LsDispLdOpSt"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void load_store_uop_dispatched_avx512( const double * __restrict__ ls_dispatch_ld_dispatch,
                                       const double * __restrict__ ls_dispatch_store_dispatch,
                                       const double * __restrict__ ls_dispatch_ld_st_dispatch,
                                       const double * __restrict__ os_user_inst,
                                       double * __restrict__ metric,
                                       const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dispatch_ld_dispatch[i];
            const double b = ls_dispatch_store_dispatch[i];
            const double c = ls_dispatch_ld_st_dispatch[i];
            const double d = os_user_inst[i];
            metric[i] = ((a+b+c)*1000.0)/d;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dispatch_ld_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dispatch_ld_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dispatch_ld_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dispatch_ld_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_dispatch_store_dispatch+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_dispatch_store_dispatch+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_dispatch_store_dispatch+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_dispatch_store_dispatch+idx24);
            __m512d c0 = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+idx0);
            __m512d c1 = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+idx8);
            __m512d c2 = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+idx16);
            __m512d c3 = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+idx24);
            __m512d d0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d d1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d d2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d d3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a0,_mm512_add_pd(b0,c0)),v1000),d0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a1,_mm512_add_pd(b1,c1)),v1000),d1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a2,_mm512_add_pd(b2,c2)),v1000),d2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a3,_mm512_add_pd(b3,c3)),v1000),d3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dispatch_ld_dispatch+i);
        __m512d b = _mm512_loadu_pd(ls_dispatch_store_dispatch+i);
        __m512d c = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+i);
        __m512d d = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a,_mm512_add_pd(b,c)),v1000),d);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dispatch_ld_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_dispatch_store_dispatch+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ls_dispatch_ld_st_dispatch+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a_tail,_mm512_add_pd(b_tail,c_tail)),v1000),d_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsDispLd"
Name	"... Ld"
Expression	"((ls_dispatch.ld_dispatch)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void load_store_dispatch_load_avx512( const double * __restrict__ ls_dispatch_ld_dispatch,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dispatch_ld_dispatch[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dispatch_ld_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dispatch_ld_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dispatch_ld_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dispatch_ld_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dispatch_ld_dispatch+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dispatch_ld_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsDispSt"
Name	"... St"
Expression	"((ls_dispatch.store_dispatch)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void load_store_dispatch_store_avx512( const double * __restrict__ ls_dispatch_store_dispatch,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dispatch_store_dispatch[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dispatch_store_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dispatch_store_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dispatch_store_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dispatch_store_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dispatch_store_dispatch+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dispatch_store_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsDispLdOpSt"
Name	"... Ld-Op-St"
Expression	"((ls_dispatch.ld_st_dispatch)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void load_store_dispatch_ld_st_avx512( const double * __restrict__ ls_dispatch_ld_st_dispatch,
                                       const double * __restrict__ os_user_inst,
                                       double * __restrict__ metric,
                                       const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dispatch_ld_st_dispatch[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dispatch_ld_st_dispatch+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dispatch_ld_st_dispatch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1DtlbMissL2Hit4K"
Name	"...  ... .. .... ...  4K"
Expression	"((ls_l1_d_tlb_miss.tlb_reload4k_l2_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1D_TLB_miss_L2_hit_4k_avx512( const double * __restrict__ ls_l1_d_tlb_miss_tlb_reload4k_l2_hit,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_l1_d_tlb_miss_tlb_reload4k_l2_hit[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_l1_d_tlb_miss_tlb_reload4k_l2_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1DtlbMissL2Hit16K"
Name	"...  ... .. .... ...  4K+"
Expression	"((ls_l1_d_tlb_miss.tlb_reload_coalesced_page_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1D_TLB_miss_L2_hit_16k_avx512( const double * __restrict__ ls_l1_d_tlb_miss_tlb_reload_coalesced_page_hit,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_l1_d_tlb_miss_tlb_reload_coalesced_page_hit[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_l1_d_tlb_miss_tlb_reload_coalesced_page_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1DtlbMissL2Hit2M"
Name	"...  ... .. .... ...  2M"
Expression	"((ls_l1_d_tlb_miss.tlb_reload2m_l2_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1D_TLB_miss_L2_hit_2M_avx512( const double * __restrict__ ls_l1_d_tlb_miss_tlb_reload2m_l2_hit,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_l1_d_tlb_miss_tlb_reload2m_l2_hit[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_l1_d_tlb_miss_tlb_reload2m_l2_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1DtlbMissL2Hit1G"
Name	"...  ... .. .... ...  1G"
Expression	"((ls_l1_d_tlb_miss.tlb_reload1g_l2_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1D_TLB_miss_L2_hit_1G_avx512( const double * __restrict__ ls_l1_d_tlb_miss_tlb_reload1g_l2_hit,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_l1_d_tlb_miss_tlb_reload1g_l2_hit[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_l1_d_tlb_miss_tlb_reload1g_l2_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1DtlbMissL2Miss4K"
Name	"...  ... .. .... .... 4K"
Expression	"((ls_l1_d_tlb_miss.tlb_reload4k_l2_miss)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1D_TLB_miss_L2_miss_4k_avx512( const double * __restrict__ ls_l1_d_tlb_miss_tlb_reload4k_l2_miss,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_l1_d_tlb_miss_tlb_reload4k_l2_miss[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_miss+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_miss+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_miss+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_miss+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload4k_l2_miss+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_l1_d_tlb_miss_tlb_reload4k_l2_miss+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1DtlbMissL2Miss16K"
Name	"...  ... .. .... ...  4K+"
Expression	"((ls_l1_d_tlb_miss.tlb_reload_coalesced_page_miss)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1D_TLB_miss_L2_miss_16k_avx512( const double * __restrict__ ls_l1_d_tlb_miss_tlb_reload_coalesced_page_miss,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_l1_d_tlb_miss_tlb_reload_coalesced_page_miss[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_miss+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_miss+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_miss+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_miss+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload_coalesced_page_miss+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_l1_d_tlb_miss_tlb_reload_coalesced_page_miss+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1DtlbMissL2Miss2M"
Name	"...  ... .. .... .... 2M"
Expression	"((ls_l1_d_tlb_miss.tlb_reload2m_l2_miss)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1D_TLB_miss_L2_miss_2M_avx512( const double * __restrict__ ls_l1_d_tlb_miss_tlb_reload2m_l2_miss,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_l1_d_tlb_miss_tlb_reload2m_l2_miss[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_miss+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_miss+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_miss+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_miss+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload2m_l2_miss+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_l1_d_tlb_miss_tlb_reload2m_l2_miss+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L1DtlbMissL2Miss1G"
Name	"...  ... .. .... .... 1G"
Expression	"((ls_l1_d_tlb_miss.tlb_reload1g_l2_miss)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L1D_TLB_miss_L2_miss_1G_avx512( const double * __restrict__ ls_l1_d_tlb_miss_tlb_reload1g_l2_miss,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_l1_d_tlb_miss_tlb_reload1g_l2_miss[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_miss+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_miss+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_miss+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_miss+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_l1_d_tlb_miss_tlb_reload1g_l2_miss+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_l1_d_tlb_miss_tlb_reload1g_l2_miss+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsBadStatus2StliOther"
Name	"STLI Other"
Expression	"((ls_bad_status2.stli_other)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void store_load_interlock_avx512( const double * __restrict__ ls_bad_status2_stli_other,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_bad_status2_stli_other[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_bad_status2_stli_other+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_bad_status2_stli_other+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_bad_status2_stli_other+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_bad_status2_stli_other+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_bad_status2_stli_other+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_bad_status2_stli_other+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"StCommitCnclWcbFull"
Name	".. wcb full"
Expression	"((ls_st_commit_cancel2.st_commit_cancel_wcb_full)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void store_commit_cancel_wcb_full_avx512( const double * __restrict__ ls_st_commit_cancel2_st_commit_cancel_wcb_full,
                                          const double * __restrict__ os_user_inst,
                                          double * __restrict__ metric,
                                          const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_st_commit_cancel2_st_commit_cancel_wcb_full[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_st_commit_cancel2_st_commit_cancel_wcb_full+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_st_commit_cancel2_st_commit_cancel_wcb_full+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_st_commit_cancel2_st_commit_cancel_wcb_full+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_st_commit_cancel2_st_commit_cancel_wcb_full+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_st_commit_cancel2_st_commit_cancel_wcb_full+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_st_commit_cancel2_st_commit_cancel_wcb_full+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsPickLdMisalign"
Name	"... .. misalign"
Expression	"((ls_ld_misalign)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void load_misalign_avx512(  const double * __restrict__ ls_ld_misalign,
                            const double * __restrict__ os_user_inst,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_ld_misalign[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_ld_misalign+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_ld_misalign+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_ld_misalign+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_ld_misalign+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_ld_misalign+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_ld_misalign+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*

Component Breakdown

• ls_inef_sw_pref: The Load-Store (LS) unit event group tracking ineffective software prefetches—prefetch instructions (PREFETCH*) 
  that did not successfully bring useful data into the cache in time or were redundant.
• data_pipe_sw_pf_dc_hit: Sub-event counting software prefetches that already hit in the L1 Data Cache (DC). 
  Because the data was already present in L1, the prefetch instruction was unnecessary overhead.
• mab_mch_cnt: Sub-event counting software prefetches that matched an existing Miss Address Buffer (MAB) entry. 
  This means a demand load or another prefetch had already missed 
  and was currently fetching that exact cache line, making the software prefetch redundant.
• * 1000.0: Scales the raw event count to a "per kilo-instruction" (PKI) rate for easier reading and comparison across workloads.
• OsUserInst: The total number of retired instructions executed in user space (excluding OS kernel instructions).
*/

/*
Abbreviation	"SwPrefLdT0T1T2W"
Name	".. .. ..... T0/T1/T2/W"
Expression	"((ls_pref_instr_disp.prefetch)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void soft_prefetch_all_levels_avx512( const double * __restrict__ ls_pref_instr_disp_prefetch,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_pref_instr_disp_prefetch[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_pref_instr_disp_prefetch+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_pref_instr_disp_prefetch+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_pref_instr_disp_prefetch+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_pref_instr_disp_prefetch+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_pref_instr_disp_prefetch+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_pref_instr_disp_prefetch+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"SwPrefDcHit"
Name	".. .. ..... Dc Hit"
Expression	"((ls_inef_sw_pref.data_pipe_sw_pf_dc_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void soft_prefetch_dc_hit_avx512(   const double * __restrict__ ls_inef_sw_pref_data_pipe_sw_pf_dc_hit,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_inef_sw_pref_data_pipe_sw_pf_dc_hit[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_inef_sw_pref_data_pipe_sw_pf_dc_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_inef_sw_pref_data_pipe_sw_pf_dc_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_inef_sw_pref_data_pipe_sw_pf_dc_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_inef_sw_pref_data_pipe_sw_pf_dc_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_inef_sw_pref_data_pipe_sw_pf_dc_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_inef_sw_pref_data_pipe_sw_pf_dc_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"SwPrefMabMatch"
Name	".. .. ..... Mab Hit"
Expression	"((ls_inef_sw_pref.mab_mch_cnt)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void soft_prefetch_mab_match_avx512(const double * __restrict__ ls_inef_sw_pref_mab_mch_cnt,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_inef_sw_pref_mab_mch_cnt[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_inef_sw_pref_mab_mch_cnt+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_inef_sw_pref_mab_mch_cnt+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_inef_sw_pref_mab_mch_cnt+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_inef_sw_pref_mab_mch_cnt+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_inef_sw_pref_mab_mch_cnt+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_inef_sw_pref_mab_mch_cnt+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"SwPfDcFills"
Name	".... incomplete overlap"
Expression	"((ls_bad_status2.stli_other)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
/* Store-to-Load Interlock due to soft-prefetches*/
__ATTR_ALWAYS_INLINE__
static inline 
void soft_prefetch_stli_other_avx512(const double * __restrict__ ls_bad_status2_stli_other,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_bad_status2_stli_other[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_bad_status2_stli_other+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_bad_status2_stli_other+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_bad_status2_stli_other+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_bad_status2_stli_other+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_bad_status2_stli_other+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_bad_status2_stli_other+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"MabAlloc"
Name	"MAB Alloc"
Expression	"(((ls_mab_alloc.ls_mab_allocation.hardware_prefetcher_allocations)+(ls_mab_alloc.ls_mab_allocation.load_store_allocations))*(1000.0))/(OsUserInst)"
Description	""
Child	"MabAllocDemand,MabAllocHwPf"
Unit	""
Type	"core"
*/

/*

Core Functions

• Tracks In-Flight Requests. When a load, store, or prefetch instruction misses the L1 data cache, 
  the processor allocates an MAB entry containing the target memory address and request metadata so it can match incoming data back to the waiting instruction.
• Enables Non-Blocking Caches. By storing multiple pending misses simultaneously, the CPU can continue executing independent instructions 
  out-of-order rather than stalling completely on a single memory fetch.
• Merges Duplicate Misses. If subsequent instructions request data within the same cache line already registered in an active MAB entry, 
  the hardware merges them into the existing entry instead of issuing redundant memory bus requests.
• Temporarily Holds Fetched Data. Once the requested cache line arrives from L2, L3, or RAM, the MAB buffers the line until it can be written into 
  the L1 cache and forwarded to the execution units
*/

__ATTR_ALWAYS_INLINE__
static inline 
void MAB_allocations_avx512(const double * __restrict__ ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations,
                            const double * __restrict__ ls_mab_alloc_ls_mab_allocation_load_store_allocations,
                            const double * __restrict__ os_user_inst,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations[i];
            const double b = ls_mab_alloc_ls_mab_allocation_load_store_allocations[i];
            const double c = os_user_inst[i];
            metric[i] = (a+b)*1000.0/c;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx24);
            __m512d c0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d c1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d c2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d c3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a0,b0),v1000),c0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a1,b1),v1000),c1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a2,b2),v1000),c2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a3,b3),v1000),c3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+i);
        __m512d b = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+i);
        __m512d c = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a,b),v1000),c);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_mab_alloc_ls_mab_allocation_load_store_allocations+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a_tail,b_tail),v1000),c_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"MabAllocDemand"
Name	"... demand"
Expression	"((ls_mab_alloc.ls_mab_allocation.load_store_allocations)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void MAB_allocations_demand_avx512(const double * __restrict__ ls_mab_alloc_ls_mab_allocation_load_store_allocations,
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_mab_alloc_ls_mab_allocation_load_store_allocations[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_mab_alloc_ls_mab_allocation_load_store_allocations+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"MabAllocHwPf"
Name	"... hw pf"
Expression	"((ls_mab_alloc.ls_mab_allocation.hardware_prefetcher_allocations)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void MAB_alloc_hw_prefetcher_avx512(const double * __restrict__ ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"AveMabLatCCLKs"
Name	"Ave MAB lat (CCLKS)"
Expression	"(ls_alloc_mab_count)/((ls_mab_alloc.ls_mab_allocation.hardware_prefetcher_allocations)+(ls_mab_alloc.ls_mab_allocation.load_store_allocations))"
Description	""
Child	"AveMabLatNs"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_MAB_latency_avx512(const double * __restrict__ ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations,
                            const double * __restrict__ ls_mab_alloc_ls_mab_allocation_load_store_allocations,
                            const double * __restrict__ ls_alloc_mab_count,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations[i];
            const double b = ls_mab_alloc_ls_mab_allocation_load_store_allocations[i];
            const double c = ls_alloc_mab_count[i];
            metric[i] = c/(a+b);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx24);
            __m512d c0 = _mm512_loadu_pd(ls_alloc_mab_count+idx0);
            __m512d c1 = _mm512_loadu_pd(ls_alloc_mab_count+idx8);
            __m512d c2 = _mm512_loadu_pd(ls_alloc_mab_count+idx16);
            __m512d c3 = _mm512_loadu_pd(ls_alloc_mab_count+idx24);
            __m512d ratio0 = _mm512_div_pd(c0,_mm512_add_pd(a0,b0));
            __m512d ratio1 = _mm512_div_pd(c1,_mm512_add_pd(a1,b1));
            __m512d ratio2 = _mm512_div_pd(c2,_mm512_add_pd(a2,b2));
            __m512d ratio3 = _mm512_div_pd(c3,_mm512_add_pd(a3,b3));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+i);
        __m512d b = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+i);
        __m512d c = _mm512_loadu_pd(ls_alloc_mab_count+i);
        __m512d ratio = _mm512_div_pd(c,_mm512_add_pd(a,b));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_mab_alloc_ls_mab_allocation_load_store_allocations+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ls_alloc_mab_count+i);
        __m512d ratio = _mm512_div_pd(c_tail,_mm512_add_pd(a_tail,b_tail));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"AveMabLatNs"
Name	"... ... ... (  ns )"
Expression	"(ls_alloc_mab_count)/((ls_mab_alloc.ls_mab_allocation.hardware_prefetcher_allocations)+(ls_mab_alloc.ls_mab_allocation.load_store_allocations))*(1000.0)/(((aperf)/(mperf))*(CpuMhz))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_MAB_latency_ns_avx512(const double * __restrict__ ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations,
                               const double * __restrict__ ls_mab_alloc_ls_mab_allocation_load_store_allocations,
                               const double * __restrict__ ls_alloc_mab_count,
                               const double * __restrict__ aperf,
                               const double * __restrict__ mperf,
                               const double * __restrict__ cpu_mhz,
                               double * __restrict__ metric,
                               const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations[i];
            const double b = ls_mab_alloc_ls_mab_allocation_load_store_allocations[i];
            const double c = ls_alloc_mab_count[i];
            const double d = aperf[i];
            const double e = mperf[i];
            const double f = cpu_mhz[i];
            const double den = (d/e)*f;
            metric[i] = c/(a+b)*1000.0/den;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 2ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            __m512d a0 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+idx8);
            __m512d b0 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+idx8);
            __m512d c0 = _mm512_loadu_pd(ls_alloc_mab_count+idx0);
            __m512d c1 = _mm512_loadu_pd(ls_alloc_mab_count+idx8);
            __m512d d0 = _mm512_loadu_pd(aperf+idx0);
            __m512d d1 = _mm512_loadu_pd(aperf+idx8);
            __m512d e0 = _mm512_loadu_pd(mperf+idx0);
            __m512d e1 = _mm512_loadu_pd(mperf+idx8);
            __m512d f0 = _mm512_loadu_pd(cpu_mhz+idx0);
            __m512d f1 = _mm512_loadu_pd(cpu_mhz+idx8);
            __m512d den0   = _mm512_mul_pd(_mm512_div_pd(d0,e0),f0);
            __m512d den1   = _mm512_mul_pd(_mm512_div_pd(d1,e1),f1);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_div_pd(c0,_mm512_add_pd(a0,b0)),v1000),den0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_div_pd(c1,_mm512_add_pd(a1,b1)),v1000),den1);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+i);
        __m512d b = _mm512_loadu_pd(ls_mab_alloc_ls_mab_allocation_load_store_allocations+i);
        __m512d c = _mm512_loadu_pd(ls_alloc_mab_count+i);
        __m512d d = _mm512_loadu_pd(aperf+i);
        __m512d e = _mm512_loadu_pd(mperf+i);
        __m512d f = _mm512_loadu_pd(cpu_mhz+i);
        __m512d den   = _mm512_mul_pd(_mm512_div_pd(d,e),f);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_div_pd(c,_mm512_add_pd(a,b)),v1000),den);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_mab_alloc_ls_mab_allocation_hardware_prefetcher_allocations+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_mab_alloc_ls_mab_allocation_load_store_allocations+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ls_alloc_mab_count+i);
        __m512d d_tail = _mm512_loadu_pd(aperf+i);
        __m512d e_tail = _mm512_loadu_pd(mperf+i);
        __m512d f_tail = _mm512_loadu_pd(cpu_mhz+i);
        __m512d den   = _mm512_mul_pd(_mm512_div_pd(d_tail,e_tail),f_tail);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_div_pd(c_tail,_mm512_add_pd(a_tail,b_tail)),v1000),den);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"MabBusyTime"
Name	"Ave MAB busy time %"
Expression	"((ls_alloc_mab_count)*(100.0)/(aperf))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void avg_MAB_busy_time_avx512(const double * __restrict__ aperf,
                              const double * __restrict__ ls_alloc_mab_count,
                              double * __restrict__ metric,
                              const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = aperf[i];
            const double b = ls_alloc_mab_count[i];
            metric[i] = b*100.0/a;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(aperf+idx0);
            __m512d a1 = _mm512_loadu_pd(aperf+idx8);
            __m512d a2 = _mm512_loadu_pd(aperf+idx16);
            __m512d a3 = _mm512_loadu_pd(aperf+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_alloc_mab_count+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_alloc_mab_count+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_alloc_mab_count+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_alloc_mab_count+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(b0,v100),a0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(b1,v100),a1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(b2,v100),a2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(b3,v100),a3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(aperf+i);
        __m512d b = _mm512_loadu_pd(ls_alloc_mab_count+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(b,v100),a);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_alloc_mab_count+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(b_tail,v100),a_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
This expression is an AMD performance counter formula that calculates total L1 data cache (L1D) misses satisfied from local node memory sources on AMD Zen processors.
When a CPU core does not find the data it needs in its private L1 data cache, it triggers a cache fill request. Summing these four hardware performance monitoring unit (PMU) events counts every fill resolved within the local NUMA node (avoiding cross-socket or remote Infinity Fabric hops):

Component Breakdown

• ls_any_fills_from_sys.local_l2: Fills satisfied by the core's own private L2 cache (an L1D miss that hits in L2).
• ls_any_fills_from_sys.local_ccx: Fills satisfied by the shared L3 cache (or another core's cache) located inside the same Core Complex (CCX).
• ls_any_fills_from_sys.near_far_cache_near: Fills satisfied by a cache in a different CCX on the same local socket/node (often referred to as "near" far-cache).
• ls_any_fills_from_sys.dram_io_near: Fills satisfied directly from local DRAM (main system RAM) or memory-mapped I/O attached to the same local socket.
*/

/*
Abbreviation	"DcFillNewLoc"
Name	"DC Fill New (local)"
Expression	"(((ls_any_fills_from_sys.local_l2)+(ls_any_fills_from_sys.local_ccx)+(ls_any_fills_from_sys.near_far_cache_near)+(ls_any_fills_from_sys.dram_io_near))*(1000))/(OsUserInst)"
Description	""
Child	"DcFillNewLocL2,DcFillNewLocOtherCache,DcFillNewLocExtCache,DcFillNewLocMem"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_new_local_avx512(const double * __restrict__ ls_any_fills_from_sys_local_l2,
                            const double * __restrict__ ls_any_fills_from_sys_local_ccx,
                            const double * __restrict__ ls_any_fills_from_sys_near_far_cache_near,
                            const double * __restrict__ ls_any_fills_from_sys_dram_io_near,
                            const double * __restrict__ os_user_inst,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_local_l2[i];
            const double b = ls_any_fills_from_sys_local_ccx[i];
            const double c = ls_any_fills_from_sys_near_far_cache_near[i];
            const double d = ls_any_fills_from_sys_dram_io_near[i];
            const double e = os_user_inst[i];
            metric[i] = ((a+b+c+d)*1000.0)/e;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx24);
            __m512d c0 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx0);
            __m512d c1 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx8);
            __m512d c2 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx16);
            __m512d c3 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx24);
            __m512d d0 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx0);
            __m512d d1 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx8);
            __m512d d2 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx16);
            __m512d d3 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx24);
            __m512d trm0 = _mm512_add_pd(_mm512_add_pd(a0,b0),_mm512_add_pd(c0,d0));
            __m512d e0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d trm1 = _mm512_add_pd(_mm512_add_pd(a1,b1),_mm512_add_pd(c1,d1));
            __m512d e1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d trm2 = _mm512_add_pd(_mm512_add_pd(a2,b2),_mm512_add_pd(c2,d2));
            __m512d e2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d trm3 = _mm512_add_pd(_mm512_add_pd(a3,b3),_mm512_add_pd(c3,d3));
            __m512d e3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(trm0,v1000),e0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(trm1,v1000),e1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(trm2,v1000),e2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(trm3,v1000),e3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+i);
        __m512d b = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+i);
        __m512d c = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+i);
        __m512d d = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+i);
        __m512d e = _mm512_loadu_pd(os_user_inst+i);
        __m512d trm = _mm512_add_pd(_mm512_add_pd(a,b),_mm512_add_pd(c,d));
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(trm,v1000),e);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_local_l2+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_local_ccx+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_near_far_cache_near+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_dram_io_near+i);
        __m512d e_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d trm = _mm512_add_pd(_mm512_add_pd(a_tail,b_tail),_mm512_add_pd(c_tail,d_tail));
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(trm,v1000),e_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillNewLocL2"
Name	".. .... ...... L2"
Expression	"((ls_any_fills_from_sys.local_l2)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_new_loc_L2_avx512(const double * __restrict__ ls_any_fills_from_sys_local_l2,
                               const double * __restrict__ os_user_inst,
                               double * __restrict__ metric,
                               const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_local_l2[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_local_l2+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillNewLocOtherCache"
Name	".. .... ...... other cache"
Expression	"((ls_any_fills_from_sys.local_ccx)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_new_loc_local_ccx_avx512(const double * __restrict__ ls_any_fills_from_sys_local_ccx,
                               const double * __restrict__ os_user_inst,
                               double * __restrict__ metric,
                               const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_local_ccx[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_local_ccx+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillNewLocExtCache"
Name	".. .... ...... ext cache"
Expression	"((ls_any_fills_from_sys.near_far_cache_near)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_new_loc_cache_near_avx512(const double * __restrict__ ls_any_fills_from_sys_near_far_cache_near,
                               const double * __restrict__ os_user_inst,
                               double * __restrict__ metric,
                               const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_near_far_cache_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_near_far_cache_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillNewLocMem"
Name	".. .... ...... mem"
Expression	"((ls_any_fills_from_sys.dram_io_near)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_new_loc_dram_io_near_avx512(const double * __restrict__ ls_any_fills_from_sys_dram_io_near,
                               const double * __restrict__ os_user_inst,
                               double * __restrict__ metric,
                               const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_dram_io_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_dram_io_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsNewRemote"
Name	"DC Fill New (remote)"
Expression	"(((ls_any_fills_from_sys.near_far_cache_far)+(ls_any_fills_from_sys.dram_io_far))*(1000.0))/(OsUserInst)"
Description	""
Child	"DcFillsNewRemoteOtherCache,DcFillsNewRemMem"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_new_loc_remote_avx512(const double * __restrict__ ls_any_fills_from_sys_near_far_cache_far,
                                      const double * __restrict__ ls_any_fills_from_sys_dram_io_near,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_near_far_cache_far[i];
            const double b = ls_any_fills_from_sys_dram_io_near[i];
            const double c = os_user_inst[i];
            metric[i] = ((a+b)*1000.0)/c;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx24);
            __m512d c0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d c1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d c2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d c3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a0,b0),v1000),c0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a1,b1),v1000),c1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a2,b2),v1000),c2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a3,b3),v1000),c3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+i);
        __m512d b = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+i);
        __m512d c = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a,b),v1000),c);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_near_far_cache_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_dram_io_near+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(_mm512_add_pd(a_tail,b_tail),v1000),c_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsNewRemoteOtherCache"
Name	".. .... ...... cache"
Expression	"((ls_any_fills_from_sys.near_far_cache_far)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_new_loc_cache_far_avx512(const double * __restrict__ ls_any_fills_from_sys_near_far_cache_far,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_near_far_cache_far[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_near_far_cache_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}


/*
n AMD's Load-Store (ls) unit, ls_dmnd_fills_from_sys counts L1 data cache misses that were satisfied by a demand fill from various parts of the system:
• local_l2: Fills satisfied by the core's local L2 cache.
• local_ccx: Fills satisfied by the L3 cache (or another core's L2) within the same Core Complex (CCX).
• near_far_cache_near: Fills from another CCX's cache on the same NUMA node / socket (near cache).
• dram_io_near: Fills from local DRAM or IO attached to the same socket/node.
• near_far_cache_far: Fills from a cache on a remote socket / NUMA node (far cache).
• dram_io_far: Fills from remote DRAM or IO on another socket/node.
• alt_mem: Fills from alternative memory types (such as CXL or persistent memory, if present
*/
/*
Abbreviation	"DcFillsLocalDem"
Name	".. .... demand"
Expression	"((NonPrintingDcFillsLocal1Dem)*(1000.0))/(OsUserInst)"
Description	""
Child	"DcFillsLocalDemL2,DcFillsLocalDemOtherCache,DcFillsLocalDemExtCache,DcFillsLocalDemMem"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_local_L1D_demand_avx512(const double * __restrict__ ls_dmnd_fills_from_sys_local_l2,
                            const double * __restrict__ ls_dmnd_fills_from_sys_local_ccx,
                            const double * __restrict__ ls_dmnd_fills_from_sys_near_far_cache_near,
                            const double * __restrict__ ls_dmnd_fills_from_sys_dram_io_near,
                            const double * __restrict__ os_user_inst,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dmnd_fills_from_sys_local_l2[i];
            const double b = ls_dmnd_fills_from_sys_local_ccx[i];
            const double c = ls_dmnd_fills_from_sys_near_far_cache_near[i];
            const double d = ls_dmnd_fills_from_sys_dram_io_near[i];
            const double e = os_user_inst[i];
            metric[i] = ((a+b+c+d)*1000.0)/e;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+idx24);
            __m512d b0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+idx0);
            __m512d b1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+idx8);
            __m512d b2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+idx16);
            __m512d b3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+idx24);
            __m512d c0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+idx0);
            __m512d c1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+idx8);
            __m512d c2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+idx16);
            __m512d c3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+idx24);
            __m512d d0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+idx0);
            __m512d d1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+idx8);
            __m512d d2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+idx16);
            __m512d d3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+idx24);
            __m512d trm0 = _mm512_add_pd(_mm512_add_pd(a0,b0),_mm512_add_pd(c0,d0));
            __m512d e0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d trm1 = _mm512_add_pd(_mm512_add_pd(a1,b1),_mm512_add_pd(c1,d1));
            __m512d e1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d trm2 = _mm512_add_pd(_mm512_add_pd(a2,b2),_mm512_add_pd(c2,d2));
            __m512d e2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d trm3 = _mm512_add_pd(_mm512_add_pd(a3,b3),_mm512_add_pd(c3,d3));
            __m512d e3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(trm0,v1000),e0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(trm1,v1000),e1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(trm2,v1000),e2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(trm3,v1000),e3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+i);
        __m512d b = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+i);
        __m512d c = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+i);
        __m512d d = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+i);
        __m512d e = _mm512_loadu_pd(os_user_inst+i);
        __m512d trm = _mm512_add_pd(_mm512_add_pd(a,b),_mm512_add_pd(c,d));
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(trm,v1000),e);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_local_l2+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_local_ccx+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_near_far_cache_near+i);
        __m512d d_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_dram_io_near+i);
        __m512d e_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d trm = _mm512_add_pd(_mm512_add_pd(a_tail,b_tail),_mm512_add_pd(c_tail,d_tail));
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(trm,v1000),e_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*

Abbreviation	"DcFillsLocalDemL2"
Name	".. .... ...... L2"
Expression	"((ls_dmnd_fills_from_sys.local_l2)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"

*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_demand_loc_L2_avx512(const double * __restrict__ ls_dmnd_fills_from_sys_local_l2,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dmnd_fills_from_sys_local_l2[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_l2+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_local_l2+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalDemOtherCache"
Name	".. .... ...... other cache"
Expression	"((ls_dmnd_fills_from_sys.local_ccx)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_demand_loc_ccx_avx512(const double * __restrict__ ls_dmnd_fills_from_sys_local_ccx,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dmnd_fills_from_sys_local_ccx[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dmnd_fills_from_sys_local_ccx+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_local_ccx+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalDemExtCache"
Name	".. .... ...... ext cache"
Expression	"((ls_dmnd_fills_from_sys.near_far_cache_near)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_demand_loc_cache_near_avx512(const double * __restrict__ ls_dmnd_fills_from_sys_near_far_cache_near,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dmnd_fills_from_sys_near_far_cache_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_near_far_cache_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalDemMem"
Name	".. .... ...... mem"
Expression	"((ls_dmnd_fills_from_sys.dram_io_near)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fill_demand_loc_dram_io_near_avx512(const double * __restrict__ ls_dmnd_fills_from_sys_dram_io_near,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dmnd_fills_from_sys_dram_io_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_dram_io_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
• ls_hw_pf_dc_fills.local_l2. Load-Store Hardware Prefetch Data Cache Fills (Local L2)—a hardware Performance Monitoring Counter (PMC) 
   that counts how many cache lines were fetched into the L1 Data Cache from the core's local L2 cache due to a hardware prefetcher request.
• 1000.0. A scaling factor used to normalize the raw event count into a per-kilo-instruction (PKI) rate, making it easier to read and compare across different workloads.
• OsUserInst. OS User Instructions—the total number of instructions retired while the CPU was executing in user mode (Ring 3), excluding operating system kernel execution
*/

/*
Abbreviation	"DcFillsLocalHwPfL2"
Name	".. .... ...... L2"
Expression	"((ls_hw_pf_dc_fills.local_l2)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_hw_pf_local_L2_avx512(const double * __restrict__ ls_hw_pf_dc_fills_local_l2,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_hw_pf_dc_fills_local_l2[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_l2+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_l2+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_l2+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_l2+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_l2+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_hw_pf_dc_fills_local_l2+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalHwPfOtherCache"
Name	".. .... ...... other cache"
Expression	"((ls_hw_pf_dc_fills.local_ccx)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_hw_pf_local_ccx_avx512(const double * __restrict__ ls_hw_pf_dc_fills_local_ccx,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_hw_pf_dc_fills_local_ccx[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_ccx+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_ccx+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_ccx+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_ccx+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_hw_pf_dc_fills_local_ccx+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_hw_pf_dc_fills_local_ccx+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalHwPfExtCache"
Name	".. .... ...... ext cache"
Expression	"((ls_hw_pf_dc_fills.near_far_cache_near)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_hw_pf_cache_near_avx512(const double * __restrict__ ls_hw_pf_dc_fills_near_far_cache_near,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_hw_pf_dc_fills_near_far_cache_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_hw_pf_dc_fills_near_far_cache_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalHwPfMem"
Name	".. .... ...... mem"
Expression	"((ls_hw_pf_dc_fills.dram_io_near)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_hw_pf_dram_io_near_avx512(const double * __restrict__ ls_hw_pf_dc_fills_dram_io_near,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_hw_pf_dc_fills_dram_io_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_hw_pf_dc_fills_dram_io_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalSwPfL2"
Name	".. .... ...... L2"
Expression	"((ls_sw_pf_dc_fills.local_l2)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sw_pf_local_L2_avx512(const double * __restrict__ ls_sw_pf_dc_fills_local_l2,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_sw_pf_dc_fills_local_l2[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_l2+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_l2+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_l2+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_l2+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_l2+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_sw_pf_dc_fills_local_l2+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalSwPfOtherCache"
Name	".. .... ...... other cache"
Expression	"((ls_sw_pf_dc_fills.local_ccx)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sw_pf_local_ccx_avx512(const double * __restrict__ ls_sw_pf_dc_fills_local_ccx,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_sw_pf_dc_fills_local_ccx[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_ccx+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_ccx+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_ccx+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_ccx+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_sw_pf_dc_fills_local_ccx+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_sw_pf_dc_fills_local_ccx+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalSwPfExtCache"
Name	".. .... ...... ext cache"
Expression	"((ls_sw_pf_dc_fills.near_far_cache_near)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sw_pf_cache_near_avx512(const double * __restrict__ ls_sw_pf_dc_fills_near_far_cache_near,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_sw_pf_dc_fills_near_far_cache_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_sw_pf_dc_fills_near_far_cache_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_sw_pf_dc_fills_near_far_cache_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_sw_pf_dc_fills_near_far_cache_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_sw_pf_dc_fills_near_far_cache_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_sw_pf_dc_fills_near_far_cache_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_sw_pf_dc_fills_near_far_cache_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsLocalSwPfMem"
Name	".. .... ...... mem"
Expression	"((ls_sw_pf_dc_fills.dram_io_near)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sw_pf_dram_io_near_avx512(const double * __restrict__ ls_sw_pf_dc_fills_dram_io_near,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_sw_pf_dc_fills_dram_io_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_sw_pf_dc_fills_dram_io_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_sw_pf_dc_fills_dram_io_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_sw_pf_dc_fills_dram_io_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_sw_pf_dc_fills_dram_io_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_sw_pf_dc_fills_dram_io_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_sw_pf_dc_fills_dram_io_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
• ls_dmnd_fills_from_sys.near_far_cache_far: A Load-Store (LS) hardware performance counter that tracks demand data cache fills satisfied by a 
  far cache (such as an L3 cache on a different Core Complex [CCX] or a remote NUMA node/socket, depending on the specific Zen generation).
• * 1000.0: Scales the raw event count to a rate per 1,000 instructions (a standard normalization factor in CPU profiling, similar to MPKI—Misses Per Kilo-Instruction).
• OsUserInst: A metric or counter alias representing the total number of retired instructions executed in user space (OS Ring 3), excluding kernel/OS-mode execution.

• Cross-CCX / Cross-Socket Cache Traffic: High values indicate that user-space threads are frequently pulling data from remote caches rather than local L1/L2/L3 caches.
• NUMA & Thread Affinity Bottlenecks: Elevated rates often point to suboptimal thread scheduling, 
  false sharing across cores/CCXs, or poor memory locality, leading to higher memory access latency.
*/

/*
Abbreviation	"DcFillsRemoteDemOtherCache"
Name	".. .... ...... cache"
Expression	"((ls_dmnd_fills_from_sys.near_far_cache_far)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_demand_fills_rem_cache_far_avx512( const double * __restrict__ ls_dmnd_fills_from_sys_near_far_cache_far,
                                           const double * __restrict__ os_user_inst,
                                           double * __restrict__ metric,
                                           const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dmnd_fills_from_sys_near_far_cache_far[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_far+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dmnd_fills_from_sys_near_far_cache_far+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_near_far_cache_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsRemoteDemMem"
Name	".. .... ...... mem"
Expression	"((ls_dmnd_fills_from_sys.dram_io_far)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_demand_fills_rem_dram_io_far_avx512( const double * __restrict__ ls_dmnd_fills_from_sys_dram_io_far,
                                           const double * __restrict__ os_user_inst,
                                           double * __restrict__ metric,
                                           const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_dmnd_fills_from_sys_dram_io_far[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_far+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_dmnd_fills_from_sys_dram_io_far+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_dmnd_fills_from_sys_dram_io_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsRemoteHwPfOtherCache"
Name	".. .... ...... cache"
Expression	"((ls_hw_pf_dc_fills.near_far_cache_far)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_hw_pf_rem_cache_far_avx512( const double * __restrict__ ls_hw_pf_dc_fills_near_far_cache_far,
                                           const double * __restrict__ os_user_inst,
                                           double * __restrict__ metric,
                                           const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_hw_pf_dc_fills_near_far_cache_far[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_far+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_hw_pf_dc_fills_near_far_cache_far+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_hw_pf_dc_fills_near_far_cache_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"DcFillsRemoteSwPfMem"
Name	".. .... ...... mem"
Expression	"((ls_sw_pf_dc_fills.dram_io_far)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_hw_pf_rem_dram_io_far_avx512( const double * __restrict__ ls_hw_pf_dc_fills_dram_io_far,
                                           const double * __restrict__ os_user_inst,
                                           double * __restrict__ metric,
                                           const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_hw_pf_dc_fills_dram_io_far[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_far+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_hw_pf_dc_fills_dram_io_far+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_hw_pf_dc_fills_dram_io_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
• ls_wcb_close_flush.full_line64b: A Load-Store (LS) unit performance event counting how many times a Write Combining Buffer entry 
   is closed and flushed to memory/cache because a full 64-byte cache line has been written.
• OsUserInst: The total number of retired instructions executed across both OS (kernel) and User space (ExRetInstr / retired instructions).
• * 1000.0: Scales the ratio to Events Per Thousand Instructions (PKI), normalizing the count so you can compare memory write behavior across workloads of different lengths.

• High values: Indicate heavy streaming or sequential write activity (e.g., memset, memcpy, large array initialization, 
  or non-temporal stores like MOVNTDQ) where the CPU is efficiently coalescing writes into full 64-byte cache lines before flushing them.
• Low values: Suggest either few memory writes overall, or scattered/random writes that cause the Write Combining Buffer 
to flush prematurely (due to timeouts, buffer capacity limits, or memory fences) before reaching a full 64 bytes.

Abbreviation	"WcbCloseAllByteWr"
Name	".. .... all bytes written"
Expression	"((ls_wcb_close_flush.full_line64b)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void WCB_flush_written_64b_avx512(  const double * __restrict__ ls_wcb_close_flush_full_line64b,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_wcb_close_flush_full_line64b[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_wcb_close_flush_full_line64b+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_wcb_close_flush_full_line64b+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_wcb_close_flush_full_line64b+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_wcb_close_flush_full_line64b+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_wcb_close_flush_full_line64b+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_wcb_close_flush_full_line64b+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
• ls_fills_and_smi_ls_any_from_sys: An AMD Load-Store (LS) hardware performance counter that tracks cache fills originating 
  from system memory (DRAM) or system-level caches (L3/interconnect) rather than local L1/L2 caches. The from_sys suffix 
   indicates requests fulfilled outside the core's local cache hierarchy, while smi accounts for System Management Interrupts.
• * 1000: Scales the event count to a rate per 1,000 instructions (the standard "kilo-instruction" baseline).
• OsUserInst: A performance counter measuring the total number of retired instructions executed across both OS (kernel/ring 0) and User (application/ring 3) modes.

• Memory Latency Impact. High values indicate that the CPU frequently stalls waiting for data from main memory or remote CCX/CCD caches instead of hitting fast local caches.
• Workload Characterization. Unlike raw miss counts, normalizing against OsUserInst allows you to compare cache efficiency fairly across workloads of different durations or thread counts.
• Optimization Targets. A spike in this metric typically points to poor spatial/temporal data locality, cache thrashing, or NUMA (Non-Uniform Memory Access) contention.

Abbreviation	"LsFillsAndSmiLsAnyFromSys"
Name	"LS Fills"
Expression	"((ls_fills_and_smi_ls_any_from_sys)*(1000))/(OsUserInst)"
Description	""
Child	"LsFillsAndSmiLclL2,LsFillsAndSmiLclCache,LsFillsAndSmiRmtCacheNearCs,LsFillsAndSmiLclDram,LsFillsAndSmiRmtCacheFarCs,LsFillsAndSmiRmtDram"
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sys_mem_any_avx512(   const double * __restrict__ ls_fills_and_smi_ls_any_from_sys,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_fills_and_smi_ls_any_from_sys[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_fills_and_smi_ls_any_from_sys+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_fills_and_smi_ls_any_from_sys+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_fills_and_smi_ls_any_from_sys+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_fills_and_smi_ls_any_from_sys+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_fills_and_smi_ls_any_from_sys+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_fills_and_smi_ls_any_from_sys+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsFillsAndSmiLclL2"
Name	".. .... Local L2"
Expression	"((ls_any_fills_from_sys.local_l2)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sys_mem_loc_L2_avx512(   const double * __restrict__ ls_any_fills_from_sys_local_l2,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_local_l2[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_local_l2+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_local_l2+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsFillsAndSmiLclCache"
Name	".. .... Local Cache"
Expression	"((ls_any_fills_from_sys.local_ccx)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sys_mem_loc_ccx_avx512(   const double * __restrict__ ls_any_fills_from_sys_local_ccx,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_local_ccx[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_local_ccx+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_local_ccx+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsFillsAndSmiRmtCacheNearCs"
Name	".. .... Remote Cache Near Cs"
Expression	"((ls_any_fills_from_sys.near_far_cache_near)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sys_mem_cache_near_avx512(   const double * __restrict__ ls_any_fills_from_sys_near_far_cache_near,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_near_far_cache_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_near_far_cache_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsFillsAndSmiLclDram"
Name	".. .... Local DRAM"
Expression	"((ls_any_fills_from_sys.dram_io_near)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sys_mem_dram_io_near_avx512(   const double * __restrict__ ls_any_fills_from_sys_dram_io_near,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_dram_io_near[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_near+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_dram_io_near+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsFillsAndSmiRmtCacheFarCs"
Name	".. .... Remote Cache Far Cs"
Expression	"((ls_any_fills_from_sys.near_far_cache_far)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sys_mem_cache_far_avx512(   const double * __restrict__ ls_any_fills_from_sys_near_far_cache_far,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_near_far_cache_far[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_near_far_cache_far+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_near_far_cache_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"LsFillsAndSmiRmtDram"
Name	".. .... Remote DRAM"
Expression	"((ls_any_fills_from_sys.dram_io_far)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void DC_fills_sys_mem_dram_io_far_avx512(   const double * __restrict__ ls_any_fills_from_sys_dram_io_far,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_any_fills_from_sys_dram_io_far[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_far+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_far+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_far+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_far+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_any_fills_from_sys_dram_io_far+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_any_fills_from_sys_dram_io_far+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"OsLsBusLock"
Name	"..... bus lock"
Expression	"((ls_locks.bus_lock:k)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"

• ls_locks.bus_lock: The AMD Load-Store (LS) unit hardware performance counter that tracks the number of bus locks triggered. 
   A bus lock occurs when the CPU executes an atomic memory operation that cannot be handled within the local cache—typically 
   because the memory address crosses a cache line boundary (a split lock) or targets uncacheable (UC) memory.
• :k: A counter modifier specifying that the event is counted only while the CPU is executing in kernel mode (Ring 0) rather than user mode.
• * 1000.0: Scales the raw ratio into a standard "Per 1,000 Instructions" (PKI) metric, making small fractional rates easier to read and compare.
• OsUserInst: A derived or standard metric representing the total number of retired instructions executed in user space (
  or across the OS/user workload, depending on the specific uProf profile configuration)

  In practice, this metric measures how frequently user-space activity induces expensive system-wide bus locks inside the kernel 
   (for example, via system calls, drivers, or kernel traps handling split locks).
• Performance Impact: Bus locks force the processor to serialize memory transactions across all cores, 
  stalling memory access across the entire system. Even a small rate (such as > 0.01 to 0.1 per 1,000 instructions) can cause noticeable latency spikes and multi-core scaling bottlenecks.
• Common Causes: Unaligned atomic variables in C/C++/Rust structs, lock-free algorithms 
  operating across 64-byte cache line boundaries, or atomic operations performed on memory-mapped I/O (MMIO) regions
*/
__ATTR_ALWAYS_INLINE__
static inline 
void OS_ls_bus_locks_avx512(const double * __restrict__ ls_locks_bus_lock_k,
                            const double * __restrict__ os_user_inst,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_locks_bus_lock_k[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_locks_bus_lock_k+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_locks_bus_lock_k+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_locks_bus_lock_k+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_locks_bus_lock_k+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_locks_bus_lock_k+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_locks_bus_lock_k+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*

• ls_tlb_flush_event_virt_cr1: A hardware Performance Monitoring Counter (PMC) event from the Load-Store (ls) unit. It counts TLB flush events triggered in a virtualized context (virt) related to control register operations (cr1 or CR-related invalidations, such as context switches or guest-to-host transitions).
• * 1000: Scales the raw event count to a per-thousand-instructions (PKI) rate, making the number easier to read and compare across workloads of different durations.
• OsUserInst: A counter representing the total number of retired instructions executed in user mode (OS user space).



• High values: Indicate frequent TLB invalidations relative to the actual work being done in user space. 
  This often points to heavy context-switching overhead, frequent page table updates, or excessive VM exits/entries in virtualized environments.
• Low values: Indicate efficient TLB caching with minimal translation overhead disrupting user-space execution.

Abbreviation	"LsTlbFlushEventVirtCr1"
Name	"TLB Flush: MOV CR1/CR0"
Expression	"(ls_tlb_flush_event_virt_cr1)*(1000)/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void TLB_flush_virt_cr1_avx512(const double * __restrict__ ls_tlb_flush_event_virt_cr1,
                            const double * __restrict__ os_user_inst,
                            double * __restrict__ metric,
                            const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_tlb_flush_event_virt_cr1[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_tlb_flush_event_virt_cr1+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_tlb_flush_event_virt_cr1+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_tlb_flush_event_virt_cr1+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_tlb_flush_event_virt_cr1+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_tlb_flush_event_virt_cr1+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_tlb_flush_event_virt_cr1+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
• ls_tlb_flush_event_tlbi: A hardware performance counter (commonly found in AMD Load-Store (ls) units or ARM PMUs) 
  that counts the number of TLB flush events triggered by a TLB Invalidate (tlbi) instruction or broadcast.
• 1000: A scaling factor used to normalize the ratio into a readable "per kilo-instruction" (PKI) rate, similar to MPKI (Misses Per Kilo-Instruction).
• OsUserInst: A performance counter tracking the total number of retired instructions executed in user space (OS user mode), excluding kernel/privileged instructions.

• Memory Management Overhead: High values indicate that the system is frequently invalidating virtual-to-physical 
  memory address mappings (often caused by heavy mmap/munmap calls, page table updates, context switches, or inter-processor interrupts in multi-threaded workloads).
• Performance Impact: Because flushing the TLB forces the CPU to perform expensive page table walks on subsequent 
  memory accesses, an elevated rate here typically correlates with higher memory latency and degraded application throughput

  Abbreviation	"LsTlbFlushEventTlbi"
Name	"TLB Flush: TLBI"
Expression	"(ls_tlb_flush_event_tlbi)*(1000)/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void TLB_flush_event_tlbi_avx512(const double * __restrict__ ls_tlb_flush_event_tlbi,
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ls_tlb_flush_event_tlbi[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(ls_tlb_flush_event_tlbi+idx0);
            __m512d a1 = _mm512_loadu_pd(ls_tlb_flush_event_tlbi+idx8);
            __m512d a2 = _mm512_loadu_pd(ls_tlb_flush_event_tlbi+idx16);
            __m512d a3 = _mm512_loadu_pd(ls_tlb_flush_event_tlbi+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(ls_tlb_flush_event_tlbi+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,ls_tlb_flush_event_tlbi+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L2hit1LSDemandReq"
Name	"LS Demand Accesses"
Expression	"((l2hit1_ls_demand_req)*(1000))/(OsUserInst)"
Description	""
Child	"L2hit1LSDemandHit"
Unit	""
Type	"core"

• l2hit1_ls_demand_req (Numerator): The hardware Performance Monitoring Counter (PMC) 
   for Load/Store (LS) demand requests (cache misses from L1 data cache) that resulted in a hit in the L2 cache.
• * 1000 (Scaling Factor): Scales the ratio to "per 1,000 instructions" (PKI) to produce readable numbers rather than tiny decimals.
• OsUserInst (Denominator): The total number of retired instructions executed in user mode (Ring 3), excluding OS kernel overhead.
 
• Context matters: Because this measures hits (unlike MPKI, which measures misses), a higher number is not automatically "good" or "bad" on its own—it depends on your L1 cache behavior.
• High value: Your application has frequent L1 data cache misses (high memory traffic), but the working set fits comfortably inside the L2 cache, saving you from much slower L3 or RAM accesses.
• Low value: Either your data fits almost entirely inside the L1 cache (ideal), or your data misses both L1 and L2 caches and is going out to L3/RAM (check your L2 miss metrics to confirm).
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_hit_demand_reqs_avx512(const double * __restrict__ l2hit1_ls_demand_req,
                              const double * __restrict__ os_user_inst,
                              double * __restrict__ metric,
                              const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2hit1_ls_demand_req[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2hit1_ls_demand_req+idx0);
            __m512d a1 = _mm512_loadu_pd(l2hit1_ls_demand_req+idx8);
            __m512d a2 = _mm512_loadu_pd(l2hit1_ls_demand_req+idx16);
            __m512d a3 = _mm512_loadu_pd(l2hit1_ls_demand_req+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2hit1_ls_demand_req+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2hit1_ls_demand_req+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L2hit1LSDemandHit"
Name	"... LS Demand Hits"
Expression	"((l2hit1_ls_demand_hit)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_hit_demand_hit_avx512(const double * __restrict__ l2hit1_ls_demand_hit,
                              const double * __restrict__ os_user_inst,
                              double * __restrict__ metric,
                              const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2hit1_ls_demand_hit[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2hit1_ls_demand_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(l2hit1_ls_demand_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(l2hit1_ls_demand_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(l2hit1_ls_demand_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2hit1_ls_demand_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2hit1_ls_demand_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*

• l2_request_g1.cacheable_ic_read: A hardware performance counter (PMCx060, unit mask CacheableIcRead) that counts the number of 
   cacheable instruction fetch requests sent from the L1 Instruction Cache to the L2 Cache. Because L1 only queries L2 when an instruction isn't found in L1, this represents L1 instruction cache misses.
• * 1000: Scales the ratio so the output is expressed per 1,000 instructions rather than as a tiny decimal.
• OsUserInst: The total number of retired instructions executed across both OS (kernel) and User space during the profiling window.

• Low values (close to 0): Your code fits comfortably inside the L1 Instruction Cache, meaning the CPU front-end is fetching instructions efficiently.
• High values: Your workload has a large instruction footprint (e.g., deep call stacks, heavy template/inlining bloat, or large loops) 
  that causes frequent instruction cache misses, forcing the CPU to stall while fetching code from L2 or main memory.


Abbreviation	"L2hit2IFDemandReq"
Name	"IF Accesses"
Expression	"((l2_request_g1.cacheable_ic_read)*(1000))/(OsUserInst)"
Description	""
Child	"L2hit2IFDemandHit"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_reqs_cacheable_ic_read_avx512(const double * __restrict__ l2_request_g1_cacheable_ic_read,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_request_g1_cacheable_ic_read[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_request_g1_cacheable_ic_read+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_request_g1_cacheable_ic_read+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_request_g1_cacheable_ic_read+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_request_g1_cacheable_ic_read+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_request_g1_cacheable_ic_read+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_request_g1_cacheable_ic_read+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L2hit2IFDemandHit"
Name	"... IF Hits"
Expression	"((l2hit2_if_demand_hit)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_demand_if_hit_avx512(const double * __restrict__ l2hit2_if_demand_hit,
                             const double * __restrict__ os_user_inst,
                             double * __restrict__ metric,
                             const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2hit2_if_demand_hit[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2hit2_if_demand_hit+idx0);
            __m512d a1 = _mm512_loadu_pd(l2hit2_if_demand_hit+idx8);
            __m512d a2 = _mm512_loadu_pd(l2hit2_if_demand_hit+idx16);
            __m512d a3 = _mm512_loadu_pd(l2hit2_if_demand_hit+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2hit2_if_demand_hit+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2hit2_if_demand_hit+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
• l2_cache_req_stat.ls_rd_blk_c. Counts Load-Store (LS) read block requests that missed in the L2 cache (and therefore had to be fetched from L3 cache or main memory).
• * 1000.0. Scales the raw event count to a rate per 1,000 instructions, making it easy to compare across workloads of different lengths.
• OsUserInst. Represents the total number of retired instructions across both OS (kernel) and user space.

• Low values (close to 0). Your workload's data fits well within the L1 and L2 caches, resulting in minimal memory latency stalls.
• High values. Your code is experiencing frequent L2 cache misses during data reads, which typically indicates poor spatial/temporal locality, 
  large working sets exceeding L2 size, or pointer-chasing/random memory access patterns.

  Abbreviation	"L2MissDc"
Name	"... DC"
Expression	"((l2_cache_req_stat.ls_rd_blk_c)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_cache_miss_req_L3Mem_avx512(const double * __restrict__ l2_cache_req_stat_ls_rd_blk_c,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_cache_req_stat_ls_rd_blk_c[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_cache_req_stat_ls_rd_blk_c+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_cache_req_stat_ls_rd_blk_c+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_cache_req_stat_ls_rd_blk_c+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_cache_req_stat_ls_rd_blk_c+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_cache_req_stat_ls_rd_blk_c+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_cache_req_stat_ls_rd_blk_c+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L2MissIc"
Name	"... IC"
Expression	"((l2_cache_req_stat.ic_fill_miss)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_cache_miss_req_ic_fill_avx512(const double * __restrict__ l2_cache_req_stat_ic_fill_miss,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_cache_req_stat_ic_fill_miss[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_cache_req_stat_ic_fill_miss+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*

Component Breakdown

• l2_request_g1.rd_blk_l: The hardware Performance Monitor Counter (PMC) event (PMCx060, Bit 7: RdBlkL) tracking Data Cache Reads sent to the L2 cache. 
  This includes demand reads from L1 as well as hardware and software prefetches.
• * 1000: Scales the ratio to a "per kilo-instruction" (PKI) rate, which makes small fractional cache event rates easier to read and compare across workloads.
• OsUserInst: The total number of retired user-mode (Ring 3) instructions executed by the OS process/thread. (Note: On Linux or in certain uProf configurations, 
  depending on whether kernel-space events are excluded or combined, this represents the retired instruction count denominator).

• High Values: Indicate a memory- or data-read-intensive workload with frequent L1 data cache misses (or aggressive prefetching) pushing read traffic down to the L2 cache.
• Low Values: Indicate high L1 data cache locality or a compute-bound workload that rarely needs to fetch data from L2.

Abbreviation	"L29RdBlkL"
Name	"LS RdBlkL"
Expression	"((l2_request_g1.rd_blk_l)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_reqs_read_avx512(const double * __restrict__ l2_request_g1_rd_blk_l,
                         const double * __restrict__ os_user_inst,
                         double * __restrict__ metric,
                         const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_request_g1_rd_blk_l[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_request_g1_rd_blk_l+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_request_g1_rd_blk_l+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_request_g1_rd_blk_l+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_request_g1_rd_blk_l+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_request_g1_rd_blk_l+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_request_g1_rd_blk_l+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*

• l2_request_g1.rd_blk_x (L2 Read Block Exclusive): Maps to AMD Performance Monitor Counter PMCx060 (Requests to L2 Group 1). 
  The rd_blk_x unit mask counts Read-For-Ownership (RFO) requests from the L1 data cache to the L2 cache—typically triggered when 
   a core intends to modify/write to a cache line and needs exclusive ownership of it (changing its MESI/MOESI state to Modified/Exclusive).
• * 1000: Scales the raw ratio into a standard Per Kilo-Instruction (PKI) rate so small fractional numbers are easier to read and compare across workloads.
• OsUserInst (OS + User Retired Instructions): Represents the total number of retired instructions across both kernel (OS) 
  and user space (commonly corresponding to the ex_ret_instr counter).

In performance profiling, this metric represents L1 data cache write-miss / store-allocation pressure on the L2 cache per 1,000 instructions.
• High values generally indicate heavy data-modification workloads (such as large array writes, memory copies, or buffer initialization) 
  or false sharing between cores, where cache lines are repeatedly invalidated and re-fetched with exclusive (X) permissions.
• Low values indicate mostly read-only workloads or high L1 data cache hit rates for stores.


Abbreviation	"L29RdBlkX"
Name	"LS RdBlkX"
Expression	"((l2_request_g1.rd_blk_x)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_reqs_read_rfo_avx512(const double * __restrict__ l2_request_g1_rd_blk_x,
                         const double * __restrict__ os_user_inst,
                         double * __restrict__ metric,
                         const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_request_g1_rd_blk_x[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_request_g1_rd_blk_x+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_request_g1_rd_blk_x+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_request_g1_rd_blk_x+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_request_g1_rd_blk_x+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_request_g1_rd_blk_x+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_request_g1_rd_blk_x+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*

• l2_request_g1.ls_rd_blk_c_s. A hardware performance counter (PMCx060, unit mask LsRdBlkCS) that counts L1 data cache shared-read requests sent to the L2 cache. 
  These occur when a load instruction misses the L1 data cache and requests a cache line in a shared/read-only state (such as Shared or Owned in the MOESI coherency protocol).
• * 1000. Scales the raw event count to express the metric per 1,000 instructions (often abbreviated as PKI or MPKI when tracking misses), 
   making it easier to compare across workloads of different lengths.
• OsUserInst. The total number of retired instructions executed across both OS (kernel) and user space.

What It Tells You

• High values indicate frequent L1 data cache misses on shared or read-only data 
  (for example, threads reading shared lookup tables, constants, or synchronized data structures), forcing the core to fetch lines from the L2 cache.
• Low values indicate good L1 data cache locality for read-shared data.

Abbreviation	"L29RdBlkCS"
Name	"LS RdBlkC or S"
Expression	"((l2_request_g1.ls_rd_blk_c_s)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_reqs_read_c_s_avx512(const double * __restrict__ l2_request_g1_rd_blk_c_s,
                             const double * __restrict__ os_user_inst,
                             double * __restrict__ metric,
                             const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_request_g1_rd_blk_c_s[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_request_g1_rd_blk_c_s+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_request_g1_rd_blk_c_s+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_request_g1_rd_blk_c_s+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_request_g1_rd_blk_c_s+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_request_g1_rd_blk_c_s+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_request_g1_rd_blk_c_s+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L211ICMiss"
Name	"IC fill miss"
Expression	"((l2_cache_req_stat.ic_fill_miss)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_req_IC_fill_miss_avx512(   const double * __restrict__ l2_cache_req_stat_ic_fill_miss,
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_cache_req_stat_ic_fill_miss[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_miss+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_cache_req_stat_ic_fill_miss+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L211ICHitX"
Name	"IC fill hit X"
Expression	"((l2_cache_req_stat.ic_fill_hit_x)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_req_IC_fill_hit_x_avx512(   const double * __restrict__ l2_cache_req_stat_ic_fill_hit_x,
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_cache_req_stat_ic_fill_hit_x[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_x+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_x+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_x+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_x+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_x+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_cache_req_stat_ic_fill_hit_x+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L211ICHitS"
Name	"IC fill hit S"
Expression	"((l2_cache_req_stat.ic_fill_hit_s)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L2_req_IC_fill_hit_s_avx512(   const double * __restrict__ l2_cache_req_stat_ic_fill_hit_s,
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_cache_req_stat_ic_fill_hit_s[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_s+idx0);
            __m512d a1 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_s+idx8);
            __m512d a2 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_s+idx16);
            __m512d a3 = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_s+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l2_cache_req_stat_ic_fill_hit_s+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l2_cache_req_stat_ic_fill_hit_s+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"MemCh-ARdBwGbs"
Name	"Mem Ch-A RdBw (GB/s)"
Expression	"((64)*(df_cs0_umc0_req_read))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
----------------------------------------------------------------------------
Abbreviation	"MemCh-BRdBwGbs"
Name	"Mem Ch-B RdBw (GB/s)"
Expression	"((64)*(df_cs1_umc1_req_read))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
---------------------------------------------------------------------------
Abbreviation	"MemCh-CRdBwGbs"
Name	"Mem Ch-C RdBw (GB/s)"
Expression	"((64)*(df_cs3_umc3_req_read))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
----------------------------------------------------------------------------
bbreviation	"MemCh-DRdBwGbs"
Name	"Mem Ch-D RdBw (GB/s)"
Expression	"((64)*(df_cs2_umc2_req_read))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
----------------------------------------------------------------------------
Abbreviation	"MemCh-ERdBwGbs"
Name	"Mem Ch-E RdBw (GB/s)"
Expression	"((64)*(df_cs6_umc6_req_read))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
-----------------------------------------------------------------------------
Abbreviation	"MemCh-FRdBwGbs"
Name	"Mem Ch-F RdBw (GB/s)"
Expression	"((64)*(df_cs7_umc7_req_read))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
------------------------------------------------------------------------------
Abbreviation	"MemCh-GRdBwGbs"
Name	"Mem Ch-G RdBw (GB/s)"
Expression	"((64)*(df_cs5_umc5_req_read))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
-------------------------------------------------------------------------------
Abbreviation	"MemCh-HRdBwGbs"
Name	"Mem Ch-H RdBw (GB/s)"
Expression	"((64)*(df_cs4_umc4_req_read))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
*/

/*
    Generic function for calculation the single memory channel read bandwidth (GB/s)
    Instead of X-placeholder pass the result of concrete memory-channel, i.e. for channel 0
    df_cs0_umc0_req_read, ...etc
*/
__ATTR_ALWAYS_INLINE__
static inline 
void Mem_chan_X_Rd_Bw_avx512(   const double * __restrict__ df_csX_umcX_req_read, /* X -- stands for the Memory channel [0,1,2,3,4,5,6,7]*/
                                const double * __restrict__ tsc,
                                const double * __restrict__ cpu_mhz,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = df_csX_umcX_req_read[i];
            const double b = tsc[i];
            const double c = cpu_mhz[i];
            const double elapsed_time = b/c;
            metric[i] = (64.0*a)/(elapsed_time*1000.0);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    const __m512d v64   = _mm512_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(df_csX_umcX_req_read+idx0);
            __m512d a1 = _mm512_loadu_pd(df_csX_umcX_req_read+idx8);
            __m512d a2 = _mm512_loadu_pd(df_csX_umcX_req_read+idx16);
            __m512d a3 = _mm512_loadu_pd(df_csX_umcX_req_read+idx24);
            __m512d b0 = _mm512_loadu_pd(tsc+idx0);
            __m512d b1 = _mm512_loadu_pd(tsc+idx8);
            __m512d b2 = _mm512_loadu_pd(tsc+idx16);
            __m512d b3 = _mm512_loadu_pd(tsc+idx24);
            __m512d c0 = _mm512_loadu_pd(cpu_mhz+idx0);
            __m512d et0= _mm512_div_pd(b0,c0);
            __m512d c1 = _mm512_loadu_pd(cpu_mhz+idx8);
            __m512d et1= _mm512_div_pd(b1,c1);
            __m512d c2 = _mm512_loadu_pd(cpu_mhz+idx16);
            __m512d et2= _mm512_div_pd(b2,c2);
            __m512d c3 = _mm512_loadu_pd(cpu_mhz+idx24);
            __m512d et3= _mm512_div_pd(b3,c3);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v64),_mm512_mul_pd(et0,v1000));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v64),_mm512_mul_pd(et1,v1000));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v64),_mm512_mul_pd(et2,v1000));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v64),_mm512_mul_pd(et3,v1000));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(df_csX_umcX_req_read+i);
        __m512d b = _mm512_loadu_pd(tsc+i);
        __m512d c = _mm512_loadu_pd(cpu_mhz+i);
        __m512d et= _mm512_div_pd(b,c);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v64),_mm512_mul_pd(et,v1000));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,df_csX_umcX_req_read+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,cpu_mhz+i);
        __m512d et     = _mm512_div_pd(b_tail,c_tail);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v64),_mm512_mul_pd(et,v1000));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"MemCh-AWrBwGbs"
Name	"Mem Ch-A WrBw (GB/s)"
Expression	"((64)*(df_cs0_umc0_req_write))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
-----------------------------------------------------------------------------
Abbreviation	"MemCh-BWrBwGbs"
Name	"Mem Ch-B WrBw (GB/s)"
Expression	"((64)*(df_cs1_umc1_req_write))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
-----------------------------------------------------------------------------
Abbreviation	"MemCh-CWrBwGbs"
Name	"Mem Ch-C WrBw (GB/s)"
Expression	"((64)*(df_cs3_umc3_req_write))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
-----------------------------------------------------------------------------
Abbreviation	"MemCh-DWrBwGbs"
Name	"Mem Ch-D WrBw (GB/s)"
Expression	"((64)*(df_cs2_umc2_req_write))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
-----------------------------------------------------------------------------
Abbreviation	"MemCh-EWrBwGbs"
Name	"Mem Ch-E WrBw (GB/s)"
Expression	"((64)*(df_cs6_umc6_req_write))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
-----------------------------------------------------------------------------
Abbreviation	"MemCh-FWrBwGbs"
Name	"Mem Ch-F WrBw (GB/s)"
Expression	"((64)*(df_cs7_umc7_req_write))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
------------------------------------------------------------------------------
Abbreviation	"MemCh-GWrBwGbs"
Name	"Mem Ch-G WrBw (GB/s)"
Expression	"((64)*(df_cs5_umc5_req_write))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
------------------------------------------------------------------------------
Abbreviation	"MemCh-HWrBwGbs"
Name	"Mem Ch-H WrBw (GB/s)"
Expression	"((64)*(df_cs4_umc4_req_write))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
-------------------------------------------------------------------------------
*/

/*
    Generic function for calculation the single memory channel write bandwidth (GB/s)
    Instead of X-placeholder pass the result of concrete memory-channel, i.e. for channel 0
    df_cs0_umc0_req_write, ...etc
*/
__ATTR_ALWAYS_INLINE__
static inline 
void Mem_chan_X_Wr_Bw_avx512(   const double * __restrict__ df_csX_umcX_req_write,
                                const double * __restrict__ tsc,
                                const double * __restrict__ cpu_mhz,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = df_csX_umcX_req_write[i];
            const double b = tsc[i];
            const double c = cpu_mhz[i];
            const double elapsed_time = b/c;
            metric[i] = (64.0*a)/(elapsed_time*1000.0);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    const __m512d v64   = _mm512_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(df_csX_umcX_req_write+idx0);
            __m512d a1 = _mm512_loadu_pd(df_csX_umcX_req_write+idx8);
            __m512d a2 = _mm512_loadu_pd(df_csX_umcX_req_write+idx16);
            __m512d a3 = _mm512_loadu_pd(df_csX_umcX_req_write+idx24);
            __m512d b0 = _mm512_loadu_pd(tsc+idx0);
            __m512d b1 = _mm512_loadu_pd(tsc+idx8);
            __m512d b2 = _mm512_loadu_pd(tsc+idx16);
            __m512d b3 = _mm512_loadu_pd(tsc+idx24);
            __m512d c0 = _mm512_loadu_pd(cpu_mhz+idx0);
            __m512d et0= _mm512_div_pd(b0,c0);
            __m512d c1 = _mm512_loadu_pd(cpu_mhz+idx8);
            __m512d et1= _mm512_div_pd(b1,c1);
            __m512d c2 = _mm512_loadu_pd(cpu_mhz+idx16);
            __m512d et2= _mm512_div_pd(b2,c2);
            __m512d c3 = _mm512_loadu_pd(cpu_mhz+idx24);
            __m512d et3= _mm512_div_pd(b3,c3);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v64),_mm512_mul_pd(et0,v1000));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v64),_mm512_mul_pd(et1,v1000));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v64),_mm512_mul_pd(et2,v1000));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v64),_mm512_mul_pd(et3,v1000));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(df_csX_umcX_req_write+i);
        __m512d b = _mm512_loadu_pd(tsc+i);
        __m512d c = _mm512_loadu_pd(cpu_mhz+i);
        __m512d et= _mm512_div_pd(b,c);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v64),_mm512_mul_pd(et,v1000));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,df_csX_umcX_req_write+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,cpu_mhz+i);
        __m512d et     = _mm512_div_pd(b_tail,c_tail);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v64),_mm512_mul_pd(et,v1000));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
It is the hardware interface inside AMD's Data Fabric (Infinity Fabric) responsible for handling inter-socket (CPU-to-CPU) or die-to-die cache-coherent communication.

Key Details

• CAKE (Coherent AMD Processor Interconnect): The sub-block within the Data Fabric that manages cache coherency and serializes/deserializes packets sent 
   over external xGMI (External Global Memory Interconnect) links.
• 0 (Instance Index): Multi-socket EPYC systems use multiple xGMI links (typically 3 or 4 per socket) to connect processors. 
  cake0 refers specifically to the first CAKE controller/link (0, 1, 2, 3).
• cake_tx_dat_cake0: Counts the number of 32-byte data beats transmitted (tx_dat) outbound across xGMI Link 0 to another socket.

This metric measures outbound cross-socket bandwidth (in GB/s) across xGMI Link 0, which is primarily used to diagnose NUMA bottlenecks, memory-locality issues, and inter-socket saturation on dual-socket AMD EPYC systems.

Primary Use Cases

• Detecting NUMA Imbalance (Remote Memory Access): When a thread running on Socket 0 reads or writes data stored in RAM attached to Socket 1, 
  that traffic must cross the xGMI interconnect. High values on this metric indicate poor memory locality—meaning your workload is frequently accessing remote memory instead of local DRAM.
• Identifying xGMI Link Saturation: On Zen 3 EPYC (Milan), each xGMI-2 link runs up to 18 GT/s (16 bits wide), 
  giving a theoretical max of 36 GB/s per link (and ~21–27 GB/s sustained after protocol overhead). Comparing your measured cake0 throughput against that ceiling tells you if cross-socket communication is bottlenecking application scaling.
• Checking Interconnect Load Balancing: Dual-socket EPYC systems typically use 3 or 4 xGMI links (cake0 through cake3) in parallel. 
  Comparing cake0 against cake1, cake2, and cake3 helps verify that traffic is balanced evenly across all physical links or if a specific link is degraded/misconfigured in BIOS.
• Optimizing Thread & Memory Pinning: Systems engineers monitor this metric while tuning numactl, taskset, or OpenMP/MPI process placement. 
  A successful NUMA optimization will cause cake_tx_dat_cake* traffic to drop sharply as data stays local to each socket.
• Profiling Cache Coherency Traffic (False Sharing): Even if memory is allocated locally, 
   heavy cross-socket cache-line invalidations or shared-data reads between cores on different sockets generate data beats over CAKE/xGMI

Abbreviation	"xGMI0BWGBs"
Name	"xGMI0 BW (GB/s)"
Expression	"((cake_tx_dat_cake0)*(32))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
------------------------------------------------------------------------
Abbreviation	"xGMI1BWGBs"
Name	"xGMI1 BW (GB/s)"
Expression	"((cake_tx_dat_cake1)*(32))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
------------------------------------------------------------------------
Abbreviation	"xGMI2BWGBs"
Name	"xGMI2 BW (GB/s)"
Expression	"((cake_tx_dat_cake2)*(32))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
------------------------------------------------------------------------
Abbreviation	"xGMI3BWGBs"
Name	"xGMI3 BW (GB/s)"
Expression	"((cake_tx_dat_cake3)*(32))/((ElapsedTimeinUsMem)*(1000))"
Description	""
Child	""
Unit	""
*/

/*
    Single kernel for calculating the four CAKE Interfaces BW.
    Where cake_tx_dat_cakeX -- is a placeholder for the following links(interfaces): [0,1,2,3]
*/
__ATTR_ALWAYS_INLINE__
static inline 
void xGMI_cakeX_tx_dat_BW_avx512(  const double * __restrict__ cake_tx_dat_cakeX,
                                const double * __restrict__ tsc,
                                const double * __restrict__ cpu_mhz,
                                double * __restrict__ metric,
                                const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = cake_tx_dat_cakeX[i];
            const double b = tsc[i];
            const double c = cpu_mhz[i];
            const double elapsed_time = b/c;
            metric[i] = (32.0*a)/(elapsed_time*1000.0);
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    const __m512d v32   = _mm512_set1_pd(32.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(cake_tx_dat_cakeX+idx0);
            __m512d a1 = _mm512_loadu_pd(cake_tx_dat_cakeX+idx8);
            __m512d a2 = _mm512_loadu_pd(cake_tx_dat_cakeX+idx16);
            __m512d a3 = _mm512_loadu_pd(cake_tx_dat_cakeX+idx24);
            __m512d b0 = _mm512_loadu_pd(tsc+idx0);
            __m512d b1 = _mm512_loadu_pd(tsc+idx8);
            __m512d b2 = _mm512_loadu_pd(tsc+idx16);
            __m512d b3 = _mm512_loadu_pd(tsc+idx24);
            __m512d c0 = _mm512_loadu_pd(cpu_mhz+idx0);
            __m512d et0= _mm512_div_pd(b0,c0);
            __m512d c1 = _mm512_loadu_pd(cpu_mhz+idx8);
            __m512d et1= _mm512_div_pd(b1,c1);
            __m512d c2 = _mm512_loadu_pd(cpu_mhz+idx16);
            __m512d et2= _mm512_div_pd(b2,c2);
            __m512d c3 = _mm512_loadu_pd(cpu_mhz+idx24);
            __m512d et3= _mm512_div_pd(b3,c3);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v32),_mm512_mul_pd(et0,v1000));
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v32),_mm512_mul_pd(et1,v1000));
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v32),_mm512_mul_pd(et2,v1000));
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v32),_mm512_mul_pd(et3,v1000));
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(cake_tx_dat_cakeX+i);
        __m512d b = _mm512_loadu_pd(tsc+i);
        __m512d c = _mm512_loadu_pd(cpu_mhz+i);
        __m512d et= _mm512_div_pd(b,c);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v32),_mm512_mul_pd(et,v1000));
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,cake_tx_dat_cakeX+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,tsc+i);
        __m512d c_tail = _mm512_maskz_loadu_pd(mask,cpu_mhz+i);
        __m512d et     = _mm512_div_pd(b_tail,c_tail);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v32),_mm512_mul_pd(et,v1000));
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L3T0L3Accesses"
Name	"L3 Cacheable accesses PTI"
Expression	"((l3_lookup_state.all_l3_req_typs_l3_t0_accessed_l3)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"l3"

• l3_lookup_state.all_l3_req_typs_l3_t0_accessed_l3. A hardware performance counter event (typical of AMD Zen / EPYC architectures via perf or AMD uProf). It counts every L3 cache lookup across all request types (reads, writes, prefetches, etc.) that access the local L3 cache (l3_t0).
• * 1000. Scales the count to a "per kilo-instruction" (PKI) rate, which is the standard unit for normalizing cache activity across workloads of different lengths.
• OsUserInst. The total number of retired instructions executed across both OS (kernel) and User space (Instructions Retired).

• High values indicate a memory-intensive workload that frequently misses the L1 and L2 caches, relying heavily on the L3 cache (or main memory).
• Low values indicate good data locality, meaning most memory requests are satisfied quickly within the private L1/L2 core caches.
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L3_cacheable_accesses_PKI_avx512(  const double * __restrict__ l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3,
                                        const double * __restrict__ os_user_inst,
                                        double * __restrict__ metric,
                                        const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+idx0);
            __m512d a1 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+idx8);
            __m512d a2 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+idx16);
            __m512d a3 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L3T0L3AccessesPTC"
Name	"L3 Cacheable accesses PTC"
Expression	"((l3_lookup_state.all_l3_req_typs_l3_t0_accessed_l3)*(1000))/(aperf)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L3_cacheable_accesses_PKC_avx512(  const double * __restrict__ l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3,
                                        const double * __restrict__ aperf,
                                        double * __restrict__ metric,
                                        const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3[i];
            const double b = aperf[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+idx0);
            __m512d a1 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+idx8);
            __m512d a2 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+idx16);
            __m512d a3 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+idx24);
            __m512d b0 = _mm512_loadu_pd(aperf+idx0);
            __m512d b1 = _mm512_loadu_pd(aperf+idx8);
            __m512d b2 = _mm512_loadu_pd(aperf+idx16);
            __m512d b3 = _mm512_loadu_pd(aperf+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+i);
        __m512d b = _mm512_loadu_pd(aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l3_lookup_state_all_l3_req_typs_l3_t0_accessed_l3+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,aperf+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L3OaL3AccessesPT0I"
Name	"L3 Cacheable accesses PTI T0"
Expression	"((l3_lookup_state.all_l3_req_typs_l3_oa_accessed_l3)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L3_cacheable_accesses_PKI_oa_avx512(  const double * __restrict__ l3_lookup_state_all_l3_req_typs_l3_oa_accessed_l3,
                                           const double * __restrict__ os_user_inst,
                                           double * __restrict__ metric,
                                           const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_lookup_state_all_l3_req_typs_l3_oa_accessed_l3[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v1000 = _mm512_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_oa_accessed_l3+idx0);
            __m512d a1 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_oa_accessed_l3+idx8);
            __m512d a2 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_oa_accessed_l3+idx16);
            __m512d a3 = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_oa_accessed_l3+idx24);
            __m512d b0 = _mm512_loadu_pd(os_user_inst+idx0);
            __m512d b1 = _mm512_loadu_pd(os_user_inst+idx8);
            __m512d b2 = _mm512_loadu_pd(os_user_inst+idx16);
            __m512d b3 = _mm512_loadu_pd(os_user_inst+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v1000),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v1000),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v1000),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v1000),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(l3_lookup_state_all_l3_req_typs_l3_oa_accessed_l3+i);
        __m512d b = _mm512_loadu_pd(os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v1000),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,l3_lookup_state_all_l3_req_typs_l3_oa_accessed_l3+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,os_user_inst+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v1000),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L3ObMissCode"
Name	".... .... Code %"
Expression	"(xi_ccx_sdp_req1_l3_ob_miss_code)*(100.0)/(xi_ccx_sdp_req1_l3_ob_miss_all)"
Description	""
Child	""
Unit	""
Type	"l3"

• xi_ccx_sdp_req1: Refers to requests made from the Core Complex (CCX) to the Scalable Data Port (SDP)—AMD's interface to the 
  Infinity Fabric/memory subsystem—which occurs when a request misses the L3 cache.
• l3_ob_miss_code: Counts L3 cache misses caused specifically by instruction (code) fetches (outbound from the L3).
• l3_ob_miss_all: Counts all L3 cache misses (including code fetches, data reads, and hardware prefetches).
• * (100.0): Converts the resulting ratio into a percentage.

What It Tells You

• High percentage: A large share of your L3 cache misses are caused by the CPU waiting to fetch program instructions from main memory (RAM) rather than data. 
  This typically points to instruction footprint bloat—such as overly aggressive function inlining, large unrolled loops, 
  or sprawling binary/library code jumping across memory pages—causing frequent instruction cache (L1i/L2) and L3 evictions.
• Low percentage: Most of your L3 misses are data-bound (e.g., pointer chasing, large array traversals, or poor data locality) rather than instruction-bound
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L3_cache_misses_code_avx512(   const double * __restrict__ xi_ccx_sdp_req1_l3_ob_miss_code,
                                    const double * __restrict__ xi_ccx_sdp_req1_l3_ob_miss_all,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = xi_ccx_sdp_req1_l3_ob_miss_code[i];
            const double b = xi_ccx_sdp_req1_l3_ob_miss_all[i];
            metric[i] = (a*100.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_code+idx0);
            __m512d a1 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_code+idx8);
            __m512d a2 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_code+idx16);
            __m512d a3 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_code+idx24);
            __m512d b0 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+idx0);
            __m512d b1 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+idx8);
            __m512d b2 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+idx16);
            __m512d b3 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v100),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v100),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v100),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v100),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_code+i);
        __m512d b = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v100),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,xi_ccx_sdp_req1_l3_ob_miss_code+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,xi_ccx_sdp_req1_l3_ob_miss_all+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v100),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*
Abbreviation	"L3ObMissData"
Name	".... .... Data %"
Expression	"(xi_ccx_sdp_req1_l3_ob_miss_data)*(100.0)/(xi_ccx_sdp_req1_l3_ob_miss_all)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
void L3_cache_misses_data_avx512(   const double * __restrict__ xi_ccx_sdp_req1_l3_ob_miss_data,
                                    const double * __restrict__ xi_ccx_sdp_req1_l3_ob_miss_all,
                                    double * __restrict__ metric,
                                    const std::size_t size)             
{   
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%64ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (64ull - (metric_addr%64ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = xi_ccx_sdp_req1_l3_ob_miss_data[i];
            const double b = xi_ccx_sdp_req1_l3_ob_miss_all[i];
            metric[i] = (a*100.0)/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 8ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m512d v100 = _mm512_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx16 = i+16ull;
            std::size_t idx24 = i+24ull;
            __m512d a0 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_data+idx0);
            __m512d a1 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_data+idx8);
            __m512d a2 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_data+idx16);
            __m512d a3 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_data+idx24);
            __m512d b0 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+idx0);
            __m512d b1 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+idx8);
            __m512d b2 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+idx16);
            __m512d b3 = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+idx24);
            __m512d ratio0 = _mm512_div_pd(_mm512_mul_pd(a0,v100),b0);
            __m512d ratio1 = _mm512_div_pd(_mm512_mul_pd(a1,v100),b1);
            __m512d ratio2 = _mm512_div_pd(_mm512_mul_pd(a2,v100),b2);
            __m512d ratio3 = _mm512_div_pd(_mm512_mul_pd(a3,v100),b3);
            _mm512_store_pd(metric+idx0,ratio0);
            _mm512_store_pd(metric+idx8,ratio1);
            _mm512_store_pd(metric+idx16,ratio2);
            _mm512_store_pd(metric+idx24,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m512d a = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_data+i);
        __m512d b = _mm512_loadu_pd(xi_ccx_sdp_req1_l3_ob_miss_all+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a,v100),b);
        _mm512_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m512d a_tail = _mm512_maskz_loadu_pd(mask,xi_ccx_sdp_req1_l3_ob_miss_data+i);
        __m512d b_tail = _mm512_maskz_loadu_pd(mask,xi_ccx_sdp_req1_l3_ob_miss_all+i);
        __m512d ratio = _mm512_div_pd(_mm512_mul_pd(a_tail,v100),b_tail);
        _mm512_mask_store_pd(metric+i,mask,ratio);
    }
}

/*

*/

}

}

#endif /*__GMS_ZEN_0x19_0x0_COMPUTE_METRICS_HPP__*/