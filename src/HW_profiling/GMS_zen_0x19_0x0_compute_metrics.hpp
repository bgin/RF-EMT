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

*/

}

}

#endif /*__GMS_ZEN_0x19_0x0_COMPUTE_METRICS_HPP__*/