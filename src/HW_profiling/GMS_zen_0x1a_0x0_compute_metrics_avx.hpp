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
#ifndef __GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_HPP__
#define __GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_HPP__ 170520260534


#include <cstdint>
#include <immintrin.h>
#include "GMS_config.h"

namespace file_info 
{

     static const unsigned int GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_MAJOR = 1;
     static const unsigned int GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_MINOR = 1;
     static const unsigned int GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_MICRO = 0;
     static const unsigned int GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_FULLVER =
       1000U*GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_MAJOR+100U*GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_MINOR+
       10U*GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_MICRO;
     static const char GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_CREATION_DATE[]  = "17-05-2026 06:38AM +00200 (SUN 17 MAY 2026 GMT+2)";
     static const char GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_BUILD_DATE[]    = __DATE__; 
     static const char GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_BUILD_TIME[]    = __TIME__;
     static const char GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_AUTHOR[]        = "Programmer: Bernard Gingold, beniekg@gmail.com";
     static const char GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_SYNOPSIS[]      = "Zen family: 0x1a model: 0x0 core metrics SIMD(AVX/AVX2)-computed.";
}

namespace gms
{

namespace hw_profiling
{

/*
Abbreviation	"NonPrintingPmcGrp02SmtGoodBadStall"
Name	"NonPrintingPmcGrp02SmtGoodBadStall"
Expression	"(no_dispatch_per_slot.stall_reason.smt_contention)/(cycles_not_in_halt)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool stall_smt_contention_avx(const double * __restrict__ no_dispatch_per_slot_stall_reason_smt_contention,
                                 const double * __restrict__ cycles_not_in_halt,
                                 double * __restrict__ metric,
                                 const std::size_t size)
{   
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = no_dispatch_per_slot_stall_reason_smt_contention[i];
            const double b = cycles_not_in_halt[i];
            metric[i] = a/b;
        }
    }
    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;

    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i<= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0 = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_smt_contention+idx0);
            __m256d a1 = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_smt_contention+idx4);
            __m256d a2 = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_smt_contention+idx8);
            __m256d a3 = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_smt_contention+idx12);
            __m256d b0 = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d b1 = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d b2 = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d b3 = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d ratio0 = _mm256_div_pd(a0,b0);
            __m256d ratio1 = _mm256_div_pd(a1,b1);
            __m256d ratio2 = _mm256_div_pd(a2,b2);
            __m256d ratio3 = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,ratio0);
            _mm256_store_pd(metric+idx4,ratio1);
            _mm256_store_pd(metric+idx8,ratio2);
            _mm256_store_pd(metric+idx12,ratio3);
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_smt_contention+i);
        __m256d b = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d ratio = _mm256_div_pd(a,b);
        _mm256_store_pd(metric+i,ratio);
    }

    if(i < size)
    {
        std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,no_dispatch_per_slot_stall_reason_smt_contention+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d ratio = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_store_pd(metric+i,mask,ratio);
    }
    ret_status= true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp03TopDownFrontendBound"
Name	"Frontend Bound (% slots)"
Expression	"(100)*((no_dispatch_per_slot.stall_reason.frontend_stalls)/(cycles_not_in_halt))/(8)"
Description	""
Child	"PmcGrp03TopDownFrontendBoundLatency,PmcGrp03TopDownFrontendBoundBw"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool frontend_bound_stalls_avx(const double * __restrict__ no_dispatch_per_slot_stall_reason_frontend_stalls,
                                  const double * __restrict__ cycles_not_in_halt,
                                  double * __restrict__ metric,
                                  const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        constexpr double inv8 = 0.125;
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = no_dispatch_per_slot_stall_reason_frontend_stalls[i];
            const double b = cycles_not_in_halt[i];
            metric[i] = 100.0*((a/b)*inv8);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    const __m256d vinv8= _mm256_set1_pd(0.125);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+idx0);
            __m256d a1        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+idx4);
            __m256d a2        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+idx8);
            __m256d a3        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_mul_pd(v100,_mm256_mul_pd(_mm256_div_pd(a0,b0),vinv8));
            __m256d rat1      = _mm256_mul_pd(v100,_mm256_mul_pd(_mm256_div_pd(a1,b1),vinv8));
            __m256d rat2      = _mm256_mul_pd(v100,_mm256_mul_pd(_mm256_div_pd(a2,b2),vinv8));
            __m256d rat3      = _mm256_mul_pd(v100,_mm256_mul_pd(_mm256_div_pd(a3,b3),vinv8));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d rat = _mm256_mul_pd(v100,_mm256_mul_pd(_mm256_div_pd(a,b),vinv8));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,no_dispatch_per_slot_stall_reason_frontend_stalls+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d rat    = _mm256_mul_pd(v100,_mm256_mul_pd(_mm256_div_pd(a_tail,b_tail),vinv8));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp03TopDownFrontendBoundLatency"
Name	"... latency (% slots)"
Expression	"(100)*(8)*(no_dispatch_per_slot.stall_reason.frontend_stalls.cmask0x8)/((8)*(cycles_not_in_halt))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool latency_slots_avx(const double * __restrict__ no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8,
                          const double * __restrict__ cycles_not_in_halt,
                          double * __restrict__ metric,
                          const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8[i];
            const double b = cycles_not_in_halt[i];
            metric[i] = 800.0*a/(8.0*b);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v800 = _mm256_set1_pd(800.0);
    const __m256d v8   = _mm256_set1_pd(8.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8  = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+idx0);
            __m256d a1        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+idx4);
            __m256d a2        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+idx8);
            __m256d a3        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(v800,a0),_mm256_mul_pd(v8,b0));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(v800,a1),_mm256_mul_pd(v8,b1));
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(v800,a2),_mm256_mul_pd(v8,b2));
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(v800,a3),_mm256_mul_pd(v8,b3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(v800,a),_mm256_mul_pd(v8,b));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(v800,a_tail),_mm256_mul_pd(v8,b_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp03TopDownFrontendBoundBw"
Name	"... BW (% slots)"
Expression	"(100)*((no_dispatch_per_slot.stall_reason.frontend_stalls)-(8)*(no_dispatch_per_slot.stall_reason.frontend_stalls.cmask0x8))/((8)*(cycles_not_in_halt))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool frontend_bound_bw_slots_avx(const double * __restrict__ no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8,
                                    const double * __restrict__ no_dispatch_per_slot_stall_reason_frontend_stalls,
                                    const double * __restrict__ cycles_not_in_halt,
                                    double * __restrict__ metric,
                          const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8[i];
            const double b = no_dispatch_per_slot_stall_reason_frontend_stalls[i];
            const double c = cycles_not_in_halt[i];
            metric[i] = 100.0*(b-8.0*a)/(8.0*c);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    const __m256d v8   = _mm256_set1_pd(8.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+idx0);
            __m256d a1        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+idx4);
            __m256d a2        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+idx8);
            __m256d a3        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+idx12);
            __m256d b0        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+idx0);
            __m256d b1        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+idx4);
            __m256d b2        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+idx8);
            __m256d b3        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+idx12);
            __m256d c0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d c1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d c2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d c3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d trm0      = _mm256_sub_pd(b0,_mm256_mul_pd(v8,a0));
            __m256d rat0      = _mm256_mul_pd(v100,_mm256_div_pd(trm0,_mm256_mul_pd(v8,c0)));
            __m256d trm1      = _mm256_sub_pd(b1,_mm256_mul_pd(v8,a1));
            __m256d rat1      = _mm256_mul_pd(v100,_mm256_div_pd(trm1,_mm256_mul_pd(v8,c1)));
            __m256d trm2      = _mm256_sub_pd(b2,_mm256_mul_pd(v8,a2));
            __m256d rat2      = _mm256_mul_pd(v100,_mm256_div_pd(trm2,_mm256_mul_pd(v8,c2)));
            __m256d trm3      = _mm256_sub_pd(b3,_mm256_mul_pd(v8,a3));
            __m256d rat3      = _mm256_mul_pd(v100,_mm256_div_pd(trm3,_mm256_mul_pd(v8,c3)));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+i);
        __m256d b   = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_frontend_stalls+i);
        __m256d c   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d trm = _mm256_sub_pd(b,_mm256_mul_pd(v8,a));
        __m256d rat = _mm256_mul_pd(v100,_mm256_div_pd(trm,_mm256_mul_pd(v8,c)));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,no_dispatch_per_slot_stall_reason_frontend_stalls_cmask0x8+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,no_dispatch_per_slot_stall_reason_frontend_stalls+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d trm    = _mm256_sub_pd(b_tail,_mm256_mul_pd(v8,a_tail));
        __m256d rat    = _mm256_mul_pd(v100,_mm256_div_pd(trm,_mm256_mul_pd(v8,c_tail)));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp01TopDownBadSpeculation"
Name	"Bad Speculation (% slots)"
Expression	"(100)*((source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops)-(retired_macro_ops))/((cycles_not_in_halt)*(8))"
Description	""
Child	"PmcGrp01BadSpeculationMispred,PmcGrp01BadSpeculationResync"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool bad_speculation_slots_avx(const double * __restrict__ source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops,
                                  const double * __restrict__ retired_macro_ops,
                                  const double * __restrict__ cycles_not_in_halt,
                                  double * __restrict__ metric,
                                  const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops[i];
            const double b = retired_macro_ops[i];
            const double c = cycles_not_in_halt[i];
            metric[i] = 100.0*(a-b)/(c*8.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    const __m256d v8   = _mm256_set1_pd(8.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops+idx0);
            __m256d a1        = _mm256_loadu_pd(source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops+idx4);
            __m256d a2        = _mm256_loadu_pd(source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops+idx8);
            __m256d a3        = _mm256_loadu_pd(source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_macro_ops+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_macro_ops+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_macro_ops+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_macro_ops+idx12);
            __m256d c0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d c1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d c2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d c3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d trm0      = _mm256_sub_pd(a0,b0);
            __m256d rat0      = _mm256_mul_pd(v100,_mm256_div_pd(trm0,_mm256_mul_pd(v8,c0)));
            __m256d trm1      = _mm256_sub_pd(a1,b1);
            __m256d rat1      = _mm256_mul_pd(v100,_mm256_div_pd(trm1,_mm256_mul_pd(v8,c1)));
            __m256d trm2      = _mm256_sub_pd(a2,b2);
            __m256d rat2      = _mm256_mul_pd(v100,_mm256_div_pd(trm2,_mm256_mul_pd(v8,c2)));
            __m256d trm3      = _mm256_sub_pd(a3,b3);
            __m256d rat3      = _mm256_mul_pd(v100,_mm256_div_pd(trm3,_mm256_mul_pd(v8,c3)));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops+i);
        __m256d b   = _mm256_loadu_pd(retired_macro_ops+i);
        __m256d c   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d trm = _mm256_sub_pd(a,b);
        __m256d rat = _mm256_mul_pd(v100,_mm256_div_pd(trm,_mm256_mul_pd(v8,c)));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d trm    = _mm256_sub_pd(a_tail,b_tail);
        __m256d rat    = _mm256_mul_pd(v100,_mm256_div_pd(trm,_mm256_mul_pd(v8,c_tail)));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp01BadSpeculationMispred"
Name	"... Mispredicts (% slots)"
Expression	"(PmcGrp01TopDownBadSpeculation)*((retired_branch_instructions_mispredicted))/(((retired_branch_instructions_mispredicted))+(bp_redirects.resync))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool mispredicted_slots_avx(const double * __restrict__ bad_speculation_slots, /* a mresult metric of kernel: bad_speculation_slots_avx */
                              const double * __restrict__ retired_branch_instructions_mispredicted,
                              const double * __restrict__ bp_redirects_resync,
                              double * __restrict__ metric,
                              const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = bad_speculation_slots[i];
            const double b = retired_branch_instructions_mispredicted[i];
            const double c = bp_redirects_resync[i];
            metric[i] = a*b/(b+c);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(bad_speculation_slots+idx0);
            __m256d a1        = _mm256_loadu_pd(bad_speculation_slots+idx4);
            __m256d a2        = _mm256_loadu_pd(bad_speculation_slots+idx8);
            __m256d a3        = _mm256_loadu_pd(bad_speculation_slots+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx12);
            __m256d c0        = _mm256_loadu_pd(bp_redirects_resync+idx0);
            __m256d c1        = _mm256_loadu_pd(bp_redirects_resync+idx4);
            __m256d c2        = _mm256_loadu_pd(bp_redirects_resync+idx8);
            __m256d c3        = _mm256_loadu_pd(bp_redirects_resync+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,b0),_mm256_add_pd(b0,c0));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,b1),_mm256_add_pd(b1,c1));
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,b2),_mm256_add_pd(b2,c2));
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,b3),_mm256_add_pd(b3,c3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(bad_speculation_slots+i);
        __m256d b   = _mm256_loadu_pd(retired_branch_instructions_mispredicted+i);
        __m256d c   = _mm256_loadu_pd(bp_redirects_resync+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,b),_mm256_add_pd(b,c));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,bad_speculation_slots+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions_mispredicted+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,bp_redirects_resync+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,b_tail),_mm256_mul_pd(b_tail,c_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp01BadSpeculationResync"
Name	"... Pipeline Restarts (% slots)"
Expression	"(PmcGrp01TopDownBadSpeculation)*((bp_redirects.resync))/((retired_branch_instructions_mispredicted)+((bp_redirects.resync)))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool pipeline_restarts_avx(const double * __restrict__ bad_speculation_slots, /* a mresult metric of kernel: bad_speculation_slots_avx */
                              const double * __restrict__ retired_branch_instructions_mispredicted,
                              const double * __restrict__ bp_redirects_resync,
                              double * __restrict__ metric,
                              const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = bad_speculation_slots[i];
            const double b = retired_branch_instructions_mispredicted[i];
            const double c = bp_redirects_resync[i];
            metric[i] = a*c/(b+c);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(bad_speculation_slots+idx0);
            __m256d a1        = _mm256_loadu_pd(bad_speculation_slots+idx4);
            __m256d a2        = _mm256_loadu_pd(bad_speculation_slots+idx8);
            __m256d a3        = _mm256_loadu_pd(bad_speculation_slots+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx12);
            __m256d c0        = _mm256_loadu_pd(bp_redirects_resync+idx0);
            __m256d c1        = _mm256_loadu_pd(bp_redirects_resync+idx4);
            __m256d c2        = _mm256_loadu_pd(bp_redirects_resync+idx8);
            __m256d c3        = _mm256_loadu_pd(bp_redirects_resync+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,c0),_mm256_add_pd(b0,c0));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,c1),_mm256_add_pd(b1,c1));
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,c2),_mm256_add_pd(b2,c2));
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,c3),_mm256_add_pd(b3,c3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(bad_speculation_slots+i);
        __m256d b   = _mm256_loadu_pd(retired_branch_instructions_mispredicted+i);
        __m256d c   = _mm256_loadu_pd(bp_redirects_resync+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,c),_mm256_add_pd(b,c));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,bad_speculation_slots+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions_mispredicted+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,bp_redirects_resync+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,c_tail),_mm256_mul_pd(b_tail,c_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp02TopDownBackendBoundRaw"
Name	"Backend Bound (unadjusted) (% slots)"
Expression	"(100)*((no_dispatch_per_slot.stall_reason.backend_stalls)/(cycles_not_in_halt))/(8)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool backend_bound_unadj_avx(const double * __restrict__ no_dispatch_per_slot_stall_reason_backend_stalls,
                                const double * __restrict__ cycles_not_in_halt,
                                double * __restrict__ metric,
                                const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = no_dispatch_per_slot_stall_reason_backend_stalls[i];
            const double b = cycles_not_in_halt[i];
            metric[i] = 100.0*a/(b*0.125);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100  = _mm256_set1_pd(100.0);
    const __m256d vinv8 = _mm256_set1_pd(0.125);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_backend_stalls+idx0);
            __m256d a1        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_backend_stalls+idx4);
            __m256d a2        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_backend_stalls+idx8);
            __m256d a3        = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_backend_stalls+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(v100,a0),_mm256_mul_pd(vinv8,b0));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(v100,a1),_mm256_mul_pd(vinv8,b1));
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(v100,a2),_mm256_mul_pd(vinv8,b2));
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(v100,a3),_mm256_mul_pd(vinv8,b3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(no_dispatch_per_slot_stall_reason_backend_stalls+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(v100,a),_mm256_mul_pd(vinv8,b));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,no_dispatch_per_slot_stall_reason_backend_stalls+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(v100,a_tail),_mm256_mul_pd(vinv8,b_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp02TopDownBackendBound"
Name	"Backend Bound (adjusted) (% slots)"
Expression	"(PmcGrp02TopDownBackendBoundRaw)+((100)*(NonPrintingPmcGrp02SmtGoodBadStall)/(8))*((additional_resource_stalls.stall.sub_event30)/(cycles_not_in_halt))"
Description	""
Child	"PmcGrp02BackendBoundMemory,PmcGrp02BackendBoundCpu"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool backend_bound_adj_avx(const double * __restrict__ backend_bound_unadj,
                              const double * __restrict__ stall_smt_contention,
                              const double * __restrict__ additional_resource_stalls_stall_sub_event30,
                              const double * __restrict__ cycles_not_in_halt,
                              double * __restrict__ metric,
                              const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = backend_bound_unadj[i];
            const double b = stall_smt_contention[i];
            const double c = additional_resource_stalls_stall_sub_event30[i];
            const double d = cycles_not_in_halt[i];
            metric[i] = a+(100.0*b*0.125)*(c/d);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100  = _mm256_set1_pd(100.0);
    const __m256d vinv8 = _mm256_set1_pd(0.125);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(backend_bound_unadj+idx0);
            __m256d a1        = _mm256_loadu_pd(backend_bound_unadj+idx4);
            __m256d a2        = _mm256_loadu_pd(backend_bound_unadj+idx4);
            __m256d a3        = _mm256_loadu_pd(backend_bound_unadj+idx12);
            __m256d b0        = _mm256_loadu_pd(stall_smt_contention+idx0);
            __m256d b1        = _mm256_loadu_pd(stall_smt_contention+idx4);
            __m256d b2        = _mm256_loadu_pd(stall_smt_contention+idx4);
            __m256d b3        = _mm256_loadu_pd(stall_smt_contention+idx12);
            __m256d trm0      = _mm256_mul_pd(v100,_mm256_mul_pd(b0,vinv8));
            __m256d c0        = _mm256_loadu_pd(additional_resource_stalls_stall_sub_event30+idx0);
            __m256d trm1      = _mm256_mul_pd(v100,_mm256_mul_pd(b1,vinv8));
            __m256d c1        = _mm256_loadu_pd(additional_resource_stalls_stall_sub_event30+idx4);
            __m256d trm2      = _mm256_mul_pd(v100,_mm256_mul_pd(b2,vinv8));
            __m256d c2        = _mm256_loadu_pd(additional_resource_stalls_stall_sub_event30+idx8);
            __m256d trm3      = _mm256_mul_pd(v100,_mm256_mul_pd(b3,vinv8));
            __m256d c3        = _mm256_loadu_pd(additional_resource_stalls_stall_sub_event30+idx12);
            __m256d d0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d d1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d d2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d d3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_add_pd(a0,_mm256_mul_pd(trm0,_mm256_div_pd(c0,d0)));
            __m256d rat1      = _mm256_add_pd(a1,_mm256_mul_pd(trm1,_mm256_div_pd(c1,d1)));
            __m256d rat2      = _mm256_add_pd(a2,_mm256_mul_pd(trm2,_mm256_div_pd(c2,d2)));
            __m256d rat3      = _mm256_add_pd(a3,_mm256_mul_pd(trm3,_mm256_div_pd(c3,d3)));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(backend_bound_unadj+i);
        __m256d b   = _mm256_loadu_pd(stall_smt_contention+i);
        __m256d c   = _mm256_loadu_pd(additional_resource_stalls_stall_sub_event30+i);
        __m256d trm = _mm256_mul_pd(v100,_mm256_mul_pd(b,vinv8));
        __m256d d   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d rat = _mm256_add_pd(a,_mm256_mul_pd(trm,_mm256_div_pd(c,d)));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,backend_bound_unadj+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,stall_smt_contention+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,additional_resource_stalls_stall_sub_event30+i);
        __m256d trm = _mm256_mul_pd(v100,_mm256_mul_pd(b_tail,vinv8));
        __m256d d_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d rat    = _mm256_add_pd(a_tail,_mm256_mul_pd(trm,_mm256_div_pd(c_tail,d_tail)));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp02BackendBoundMemory"
Name	"... Memory (% slots)"
Expression	"(PmcGrp02TopDownBackendBound)*(no_retire_missing_ls_comp_self_older)/(cycles_with_no_retire.not_complete_self)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool backend_bound_memory_avx(const double * __restrict__ backend_bound_adj, /* result i.e. metric of backend_bound_adj_avx*/
                                 const double * __restrict__ no_retire_missing_ls_comp_self_older,
                                 const double * __restrict__ cycles_with_no_retire_not_complete_self,
                                 double * __restrict__ metric,
                                 const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = backend_bound_adj[i];
            const double b = no_retire_missing_ls_comp_self_older[i];
            const double c = cycles_with_no_retire_not_complete_self[i];
            metric[i] = a*b/c;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(backend_bound_adj+idx0);
            __m256d a1        = _mm256_loadu_pd(backend_bound_adj+idx4);
            __m256d a2        = _mm256_loadu_pd(backend_bound_adj+idx8);
            __m256d a3        = _mm256_loadu_pd(backend_bound_adj+idx12);
            __m256d b0        = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+idx0);
            __m256d b1        = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+idx4);
            __m256d b2        = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+idx8);
            __m256d b3        = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+idx12);
            __m256d c0        = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+idx0);
            __m256d c1        = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+idx4);
            __m256d c2        = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+idx8);
            __m256d c3        = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,b0),c0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,b1),c1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,b2),c2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,b3),c3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(backend_bound_adj+i);
        __m256d b   = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+i);
        __m256d c   = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,b),c);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,backend_bound_adj+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,no_retire_missing_ls_comp_self_older+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,cycles_with_no_retire_not_complete_self+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,b_tail),c_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp02BackendBoundCpu"
Name	"... CPU (% slots)"
Expression	"(PmcGrp02TopDownBackendBound)*(((cycles_with_no_retire.not_complete_self))-(no_retire_missing_ls_comp_self_older))/((cycles_with_no_retire.not_complete_self))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool backend_bound_cpu_avx(const double * __restrict__ backend_bound_adj, /* result i.e. the metric of backend_bound_adj_avx*/
                              const double * __restrict__ no_retire_missing_ls_comp_self_older,
                              const double * __restrict__ cycles_with_no_retire_not_complete_self,
                              double * __restrict__ metric,
                              const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = backend_bound_adj[i];
            const double b = no_retire_missing_ls_comp_self_older[i];
            const double c = cycles_with_no_retire_not_complete_self[i];
            metric[i] = a*(c-b)/c;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(backend_bound_adj+idx0);
            __m256d a1        = _mm256_loadu_pd(backend_bound_adj+idx4);
            __m256d a2        = _mm256_loadu_pd(backend_bound_adj+idx8);
            __m256d a3        = _mm256_loadu_pd(backend_bound_adj+idx12);
            __m256d b0        = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+idx0);
            __m256d b1        = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+idx4);
            __m256d b2        = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+idx8);
            __m256d b3        = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+idx12);
            __m256d c0        = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+idx0);
            __m256d c1        = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+idx4);
            __m256d c2        = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+idx8);
            __m256d c3        = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,_mm256_sub_pd(c0,b0)),c0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,_mm256_sub_pd(c1,b1)),c1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,_mm256_sub_pd(c2,b2)),c2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,_mm256_sub_pd(c3,b3)),c3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(backend_bound_adj+i);
        __m256d b   = _mm256_loadu_pd(no_retire_missing_ls_comp_self_older+i);
        __m256d c   = _mm256_loadu_pd(cycles_with_no_retire_not_complete_self+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,_mm256_sub_pd(c,b)),c);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,backend_bound_adj+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,no_retire_missing_ls_comp_self_older+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,cycles_with_no_retire_not_complete_self+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,_mm256_sub_pd(c_tail,b_tail)),c_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp01TopDownRetiring"
Name	"Retiring (% slots)"
Expression	"(100)*(retired_macro_ops)/((cycles_not_in_halt)*(8))"
Description	""
Child	"PmcGrp01RetireLight,PmcGrp01RetireHeavy"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retiring_all_ops_avx(const double * __restrict__ retired_macro_ops,
                             const double * __restrict__ cycles_not_in_halt,
                             double * __restrict__ metric,
                             const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops[i];
            const double b = cycles_not_in_halt[i];
            metric[i] = 100.0*a/(b*8.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    const __m256d v8   = _mm256_set1_pd(8.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(v100,a0),_mm256_mul_pd(b0,v8));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(v100,a1),_mm256_mul_pd(b1,v8));
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(v100,a2),_mm256_mul_pd(b2,v8));
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(v100,a3),_mm256_mul_pd(b3,v8));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(v100,a),_mm256_mul_pd(b,v8));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(v100,a_tail),_mm256_mul_pd(b_tail,v8));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp01RetireLight"
Name	"... Light ops (fastpath) (%slots)"
Expression	"(PmcGrp01TopDownRetiring)*(((retired_macro_ops))-(retired_microcode_ops))/((retired_macro_ops))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retiring_light_ops_avx(const double * __restrict__ retired_all_ops, /* result of the retiring_all_ops_avx metric*/
                               const double * __restrict__ retired_macro_ops,
                               const double * __restrict__ retired_microcode_ops,
                               double * __restrict__ metric,
                               const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_all_ops[i];
            const double b = retired_macro_ops[i];
            const double c = retired_microcode_ops[i];
            metric[i] = a*(b-c)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_all_ops+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_all_ops+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_all_ops+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_all_ops+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_macro_ops+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_macro_ops+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_macro_ops+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_macro_ops+idx12);
            __m256d c0        = _mm256_loadu_pd(retired_microcode_ops+idx0);
            __m256d c1        = _mm256_loadu_pd(retired_microcode_ops+idx4);
            __m256d c2        = _mm256_loadu_pd(retired_microcode_ops+idx8);
            __m256d c3        = _mm256_loadu_pd(retired_microcode_ops+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,_mm256_sub_pd(b0,c0)),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,_mm256_sub_pd(b1,c1)),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,_mm256_sub_pd(b2,c2)),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,_mm256_sub_pd(b3,c3)),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_all_ops+i);
        __m256d b   = _mm256_loadu_pd(retired_macro_ops+i);
        __m256d c   = _mm256_loadu_pd(retired_microcode_ops+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,_mm256_sub_pd(b,c)),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_all_ops+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,retired_microcode_ops+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,_mm256_sub_pd(b_tail,c_tail)),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"PmcGrp01RetireHeavy"
Name	"... Heavy ops (microcode) (%slots)"
Expression	"(PmcGrp01TopDownRetiring)*((retired_microcode_ops))/(retired_macro_ops)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retiring_heavy_ops_avx(const double * __restrict__ retired_all_ops, /* result of the retiring_all_ops_avx metric*/
                               const double * __restrict__ retired_macro_ops,
                               const double * __restrict__ retired_microcode_ops,
                               double * __restrict__ metric,
                               const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_all_ops[i];
            const double b = retired_macro_ops[i];
            const double c = retired_microcode_ops[i];
            metric[i] = a*(c/b);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_all_ops+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_all_ops+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_all_ops+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_all_ops+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_macro_ops+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_macro_ops+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_macro_ops+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_macro_ops+idx12);
            __m256d c0        = _mm256_loadu_pd(retired_microcode_ops+idx0);
            __m256d c1        = _mm256_loadu_pd(retired_microcode_ops+idx4);
            __m256d c2        = _mm256_loadu_pd(retired_microcode_ops+idx8);
            __m256d c3        = _mm256_loadu_pd(retired_microcode_ops+idx12);
            __m256d rat0      = _mm256_mul_pd(a0,_mm256_div_pd(c0,b0));
            __m256d rat1      = _mm256_mul_pd(a1,_mm256_div_pd(c1,b1));
            __m256d rat2      = _mm256_mul_pd(a2,_mm256_div_pd(c2,b2));
            __m256d rat3      = _mm256_mul_pd(a3,_mm256_div_pd(c3,b3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_all_ops+i);
        __m256d b   = _mm256_loadu_pd(retired_macro_ops+i);
        __m256d c   = _mm256_loadu_pd(retired_microcode_ops+i);
        __m256d rat = _mm256_mul_pd(a,_mm256_div_pd(c,b));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_all_ops+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,retired_microcode_ops+i);
        __m256d rat    = _mm256_mul_pd(a_tail,_mm256_div_pd(c_tail,b_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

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
bool avg_IPC_halted_avx( const double * __restrict__ os_user_inst, /* result of the metric: */
                            const double * __restrict__ tsc,
                            const double * __restrict__ aperf,
                            const double * __restrict__ mperf,
                            double * __restrict__ metric,
                            const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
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
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d a1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d a2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d a3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d b0        = _mm256_loadu_pd(tsc+idx0);
            __m256d b1        = _mm256_loadu_pd(tsc+idx4);
            __m256d b2        = _mm256_loadu_pd(tsc+idx8);
            __m256d b3        = _mm256_loadu_pd(tsc+idx12);
            __m256d c0        = _mm256_loadu_pd(aperf+idx0);
            __m256d c1        = _mm256_loadu_pd(aperf+idx4);
            __m256d c2        = _mm256_loadu_pd(aperf+idx8);
            __m256d c3        = _mm256_loadu_pd(aperf+idx12);
            __m256d d0        = _mm256_loadu_pd(mperf+idx0);
            __m256d d1        = _mm256_loadu_pd(mperf+idx4);
            __m256d d2        = _mm256_loadu_pd(mperf+idx8);
            __m256d d3        = _mm256_loadu_pd(mperf+idx12);
            __m256d rat0      = _mm256_div_pd(a0,_mm256_div_pd(_mm256_mul_pd(b0,c0),d0));
            __m256d rat1      = _mm256_div_pd(a1,_mm256_div_pd(_mm256_mul_pd(b1,c1),d1));
            __m256d rat2      = _mm256_div_pd(a2,_mm256_div_pd(_mm256_mul_pd(b2,c2),d2));
            __m256d rat3      = _mm256_div_pd(a3,_mm256_div_pd(_mm256_mul_pd(b3,c3),d3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(os_user_inst+i);
        __m256d b   = _mm256_loadu_pd(tsc+i);
        __m256d c   = _mm256_loadu_pd(aperf+i);
        __m256d d   = _mm256_loadu_pd(mperf+i);
        __m256d rat = _mm256_div_pd(a,_mm256_div_pd(_mm256_mul_pd(b,c),d));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d d_tail = _mm256_maskz_loadu_pd(mask,mperf+i);
        __m256d rat    = _mm256_div_pd(a_tail,_mm256_div_pd(_mm256_mul_pd(b_tail,c_tail),d_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"Upc1"
Name	"Avg UPC (w/ halt)"
Expression	"((retired_macro_ops:k)+(retired_macro_ops:u))/((tsc)*(aperf)/(mperf))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool avg_UPC_halted_avx( const double * __restrict__ retired_macro_ops_k,
                            const double * __restrict__ retired_macro_ops_u,
                            const double * __restrict__ tsc,
                            const double * __restrict__ aperf,
                            const double * __restrict__ mperf,
                            double * __restrict__ metric,
                            const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops_k[i];
            const double b = retired_macro_ops_u[i];
            const double c = tsc[i];
            const double d = aperf[i];
            const double e = mperf[i];
            metric[i] = (a+b)/(c*d/e);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops_k+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops_k+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops_k+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops_k+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_macro_ops_u+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_macro_ops_u+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_macro_ops_u+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_macro_ops_u+idx12);
            __m256d c0        = _mm256_loadu_pd(tsc+idx0);
            __m256d c1        = _mm256_loadu_pd(tsc+idx4);
            __m256d c2        = _mm256_loadu_pd(tsc+idx8);
            __m256d c3        = _mm256_loadu_pd(tsc+idx12);
            __m256d d0        = _mm256_loadu_pd(aperf+idx0);
            __m256d d1        = _mm256_loadu_pd(aperf+idx4);
            __m256d d2        = _mm256_loadu_pd(aperf+idx8);
            __m256d d3        = _mm256_loadu_pd(aperf+idx12);
            __m256d e0        = _mm256_loadu_pd(mperf+idx0);
            __m256d e1        = _mm256_loadu_pd(mperf+idx4);
            __m256d e2        = _mm256_loadu_pd(mperf+idx8);
            __m256d e3        = _mm256_loadu_pd(mperf+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_add_pd(a0,b0),_mm256_div_pd(_mm256_mul_pd(c0,d0),e0));
            __m256d rat1      = _mm256_div_pd(_mm256_add_pd(a1,b1),_mm256_div_pd(_mm256_mul_pd(c1,d1),e1));
            __m256d rat2      = _mm256_div_pd(_mm256_add_pd(a2,b2),_mm256_div_pd(_mm256_mul_pd(c2,d2),e2));
            __m256d rat3      = _mm256_div_pd(_mm256_add_pd(a3,b3),_mm256_div_pd(_mm256_mul_pd(c3,d3),e3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops_k+i);
        __m256d b   = _mm256_loadu_pd(retired_macro_ops_u+i);
        __m256d c   = _mm256_loadu_pd(tsc+i);
        __m256d d   = _mm256_loadu_pd(aperf+i);
        __m256d e   = _mm256_loadu_pd(mperf+i);
        __m256d rat = _mm256_div_pd(_mm256_add_pd(a,b),_mm256_div_pd(_mm256_mul_pd(c,d),e));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_k+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_u+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d d_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d e_tail = _mm256_maskz_loadu_pd(mask,mperf+i);
        __m256d rat    = _mm256_div_pd(_mm256_add_pd(a_tail,b_tail),_mm256_div_pd(_mm256_mul_pd(c_tail,d_tail),e_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool avg_CPI_halted_avx( const double * __restrict__ os_user_inst, /* result of the metric: */
                            const double * __restrict__ tsc,
                            const double * __restrict__ aperf,
                            const double * __restrict__ mperf,
                            double * __restrict__ metric,
                            const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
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
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d a1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d a2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d a3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d b0        = _mm256_loadu_pd(tsc+idx0);
            __m256d b1        = _mm256_loadu_pd(tsc+idx4);
            __m256d b2        = _mm256_loadu_pd(tsc+idx8);
            __m256d b3        = _mm256_loadu_pd(tsc+idx12);
            __m256d c0        = _mm256_loadu_pd(aperf+idx0);
            __m256d c1        = _mm256_loadu_pd(aperf+idx4);
            __m256d c2        = _mm256_loadu_pd(aperf+idx8);
            __m256d c3        = _mm256_loadu_pd(aperf+idx12);
            __m256d d0        = _mm256_loadu_pd(mperf+idx0);
            __m256d d1        = _mm256_loadu_pd(mperf+idx4);
            __m256d d2        = _mm256_loadu_pd(mperf+idx8);
            __m256d d3        = _mm256_loadu_pd(mperf+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(b0,c0),d0),a0);
            __m256d rat1      = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(b1,c1),d1),a1);
            __m256d rat2      = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(b2,c2),d2),a2);
            __m256d rat3      = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(b3,c3),d3),a3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(os_user_inst+i);
        __m256d b   = _mm256_loadu_pd(tsc+i);
        __m256d c   = _mm256_loadu_pd(aperf+i);
        __m256d d   = _mm256_loadu_pd(mperf+i);
        __m256d rat = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(b,c),d),a);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d d_tail = _mm256_maskz_loadu_pd(mask,mperf+i);
        __m256d rat    = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(b_tail,c_tail),d_tail),a_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
  Abbreviation	"Cpu1"
Name	"Avg CPU (w/ halt)"
Expression	"((tsc)*(aperf)/(mperf))/((retired_macro_ops:k)+(retired_macro_ops:u))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool avg_CPU_halted_avx( const double * __restrict__ retired_macro_ops_k,
                            const double * __restrict__ retired_macro_ops_u,
                            const double * __restrict__ tsc,
                            const double * __restrict__ aperf,
                            const double * __restrict__ mperf,
                            double * __restrict__ metric,
                            const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops_k[i];
            const double b = retired_macro_ops_u[i];
            const double c = tsc[i];
            const double d = aperf[i];
            const double e = mperf[i];
            metric[i] = (c*d/e)/(a+b);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops_k+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops_k+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops_k+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops_k+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_macro_ops_u+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_macro_ops_u+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_macro_ops_u+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_macro_ops_u+idx12);
            __m256d c0        = _mm256_loadu_pd(tsc+idx0);
            __m256d c1        = _mm256_loadu_pd(tsc+idx4);
            __m256d c2        = _mm256_loadu_pd(tsc+idx8);
            __m256d c3        = _mm256_loadu_pd(tsc+idx12);
            __m256d d0        = _mm256_loadu_pd(aperf+idx0);
            __m256d d1        = _mm256_loadu_pd(aperf+idx4);
            __m256d d2        = _mm256_loadu_pd(aperf+idx8);
            __m256d d3        = _mm256_loadu_pd(aperf+idx12);
            __m256d e0        = _mm256_loadu_pd(mperf+idx0);
            __m256d e1        = _mm256_loadu_pd(mperf+idx4);
            __m256d e2        = _mm256_loadu_pd(mperf+idx8);
            __m256d e3        = _mm256_loadu_pd(mperf+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(c0,d0),e0),_mm256_add_pd(a0,b0));
            __m256d rat1      = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(c1,d1),e1),_mm256_add_pd(a1,b1));
            __m256d rat2      = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(c2,d2),e2),_mm256_add_pd(a2,b2));
            __m256d rat3      = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(c3,d3),e3),_mm256_add_pd(a3,b3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops_k+i);
        __m256d b   = _mm256_loadu_pd(retired_macro_ops_u+i);
        __m256d c   = _mm256_loadu_pd(tsc+i);
        __m256d d   = _mm256_loadu_pd(aperf+i);
        __m256d e   = _mm256_loadu_pd(mperf+i);
        __m256d rat = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(c,d),e),_mm256_add_pd(a,b));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_k+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_u+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d d_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d e_tail = _mm256_maskz_loadu_pd(mask,mperf+i);
        __m256d rat    = _mm256_div_pd(_mm256_div_pd(_mm256_mul_pd(c_tail,d_tail),e_tail),_mm256_add_pd(a_tail,b_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool avg_IPC_unhalted_avx(const double * __restrict__ os_user_inst,
                             const double * __restrict__ aperf,
                             double * __restrict__ metric,
                             const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = os_user_inst[i];
            const double b = aperf[i];
            metric[i] = a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d a1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d a2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d a3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d b0        = _mm256_loadu_pd(aperf+idx0);
            __m256d b1        = _mm256_loadu_pd(aperf+idx4);
            __m256d b2        = _mm256_loadu_pd(aperf+idx8);
            __m256d b3        = _mm256_loadu_pd(aperf+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(os_user_inst+i);
        __m256d b   = _mm256_loadu_pd(aperf+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"Upc2"
Name	"Avg UPC (w/o halt)"
Expression	"((retired_macro_ops:k)+(retired_macro_ops:u))/(aperf)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool avg_UPC_unhalted_avx( const double * __restrict__ retired_macro_ops_k,
                              const double * __restrict__ retired_macro_ops_u,
                              const double * __restrict__ aperf,
                              double * __restrict__ metric,
                              const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops_k[i];
            const double b = retired_macro_ops_u[i];
            const double c = aperf[i];
            metric[i] = (a+b)/c;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops_k+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops_k+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops_k+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops_k+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_macro_ops_u+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_macro_ops_u+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_macro_ops_u+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_macro_ops_u+idx12);
            __m256d c0        = _mm256_loadu_pd(aperf+idx0);
            __m256d c1        = _mm256_loadu_pd(aperf+idx4);
            __m256d c2        = _mm256_loadu_pd(aperf+idx8);
            __m256d c3        = _mm256_loadu_pd(aperf+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_add_pd(a0,b0),c0);
            __m256d rat1      = _mm256_div_pd(_mm256_add_pd(a1,b1),c1);
            __m256d rat2      = _mm256_div_pd(_mm256_add_pd(a2,b2),c2);
            __m256d rat3      = _mm256_div_pd(_mm256_add_pd(a3,b3),c3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx4,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops_k+i);
        __m256d b   = _mm256_loadu_pd(retired_macro_ops_u+i);
        __m256d c   = _mm256_loadu_pd(aperf+i);
        __m256d rat = _mm256_div_pd(_mm256_add_pd(a,b),c);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_k+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_u+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d rat    = _mm256_div_pd(_mm256_add_pd(a_tail,b_tail),c_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool avg_CPI_unhalted_avx(const double * __restrict__ os_user_inst,
                             const double * __restrict__ aperf,
                             double * __restrict__ metric,
                             const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = os_user_inst[i];
            const double b = aperf[i];
            metric[i] = b/a;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d a1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d a2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d a3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d b0        = _mm256_loadu_pd(aperf+idx0);
            __m256d b1        = _mm256_loadu_pd(aperf+idx4);
            __m256d b2        = _mm256_loadu_pd(aperf+idx8);
            __m256d b3        = _mm256_loadu_pd(aperf+idx12);
            __m256d rat0      = _mm256_div_pd(b0,a0);
            __m256d rat1      = _mm256_div_pd(b1,a1);
            __m256d rat2      = _mm256_div_pd(b2,a2);
            __m256d rat3      = _mm256_div_pd(b3,a3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(os_user_inst+i);
        __m256d b   = _mm256_loadu_pd(aperf+i);
        __m256d rat = _mm256_div_pd(b,a);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d rat    = _mm256_div_pd(b_tail,a_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"Cpu2"
Name	"Avg CPU (w/o halt)"
Expression	"(aperf)/((retired_macro_ops:k)+(retired_macro_ops:u))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool avg_CPU_unhalted_avx( const double * __restrict__ retired_macro_ops_k,
                              const double * __restrict__ retired_macro_ops_u,
                              const double * __restrict__ aperf,
                              double * __restrict__ metric,
                              const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops_k[i];
            const double b = retired_macro_ops_u[i];
            const double c = aperf[i];
            metric[i] = c/(a+b);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops_k+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops_k+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops_k+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops_k+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_macro_ops_u+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_macro_ops_u+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_macro_ops_u+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_macro_ops_u+idx12);
            __m256d c0        = _mm256_loadu_pd(aperf+idx0);
            __m256d c1        = _mm256_loadu_pd(aperf+idx4);
            __m256d c2        = _mm256_loadu_pd(aperf+idx8);
            __m256d c3        = _mm256_loadu_pd(aperf+idx12);
            __m256d rat0      = _mm256_div_pd(c0,_mm256_add_pd(a0,b0));
            __m256d rat1      = _mm256_div_pd(c1,_mm256_add_pd(a1,b1));
            __m256d rat2      = _mm256_div_pd(c2,_mm256_add_pd(a2,b2));
            __m256d rat3      = _mm256_div_pd(c3,_mm256_add_pd(a3,b3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops_k+i);
        __m256d b   = _mm256_loadu_pd(retired_macro_ops_u+i);
        __m256d c   = _mm256_loadu_pd(aperf+i);
        __m256d rat = _mm256_div_pd(c,_mm256_add_pd(a,b));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_k+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_u+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d rat    = _mm256_div_pd(c_tail,_mm256_add_pd(a_tail,b_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"UserIpc"
Name	"User IPC"
Expression	"(retired_instructions:u)/(cycles_not_in_halt:u)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool user_IPC_avx( const double * __restrict__ retired_instructions_u,
                      const double * __restrict__ cycles_not_in_halt_u,
                      double * __restrict__ metric,
                      const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_u[i];
            const double b = cycles_not_in_halt_u[i];
            metric[i] = a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_u+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_u+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_u+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_u+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_u+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_u+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_u+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_u+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_u+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_u+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_u+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_u+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
 Abbreviation	"UserUpc"
Name	"User UPC"
Expression	"(retired_macro_ops:u)/(cycles_not_in_halt:u)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool user_UPC_avx( const double * __restrict__ retired_macro_ops_u,
                      const double * __restrict__ cycles_not_in_halt_u,
                      double * __restrict__ metric,
                      const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops_u[i];
            const double b = cycles_not_in_halt_u[i];
            metric[i] = a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops_u+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops_u+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops_u+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops_u+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_u+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_u+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_u+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_u+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops_u+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_u+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_u+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_u+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"OsIpc"
Name	"System IPC"
Expression	"(retired_instructions:k)/(cycles_not_in_halt:k)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool os_IPC_avx( const double * __restrict__ retired_instructions_k,
                      const double * __restrict__ cycles_not_in_halt_k,
                      double * __restrict__ metric,
                      const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_k[i];
            const double b = cycles_not_in_halt_k[i];
            metric[i] = a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_k+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_k+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_k+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_k+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_k+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_k+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_k+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_k+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_k+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_k+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_k+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_k+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"OsUpc"
Name	"System UPC"
Expression	"(retired_macro_ops:k)/(cycles_not_in_halt:k)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool os_UPC_avx(   const double * __restrict__ retired_macro_ops_k,
                      const double * __restrict__ cycles_not_in_halt_k,
                      double * __restrict__ metric,
                      const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops_k[i];
            const double b = cycles_not_in_halt_k[i];
            metric[i] = a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops_k+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops_k+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops_k+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops_k+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_k+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_k+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_k+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_k+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops_k+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_k+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_k+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_k+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"UserCpi"
Name	"User CPI"
Expression	"(cycles_not_in_halt:u)/(retired_instructions:u)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool user_CPI_avx( const double * __restrict__ retired_instructions_u,
                      const double * __restrict__ cycles_not_in_halt_u,
                      double * __restrict__ metric,
                      const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_u[i];
            const double b = cycles_not_in_halt_u[i];
            metric[i] = b/a;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_u+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_u+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_u+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_u+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_u+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_u+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_u+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_u+idx12);
            __m256d rat0      = _mm256_div_pd(b0,a0);
            __m256d rat1      = _mm256_div_pd(b1,a1);
            __m256d rat2      = _mm256_div_pd(b2,a2);
            __m256d rat3      = _mm256_div_pd(b3,a3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_u+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_u+i);
        __m256d rat = _mm256_div_pd(b,a);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_u+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_u+i);
        __m256d rat    = _mm256_div_pd(b_tail,a_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"UserCpu"
Name	"User CPU"
Expression	"(cycles_not_in_halt:u)/(retired_macro_ops:u)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool user_CPU_avx( const double * __restrict__ retired_macro_ops_u,
                      const double * __restrict__ cycles_not_in_halt_u,
                      double * __restrict__ metric,
                      const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops_u[i];
            const double b = cycles_not_in_halt_u[i];
            metric[i] = b/a;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops_u+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops_u+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops_u+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops_u+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_u+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_u+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_u+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_u+idx12);
            __m256d rat0      = _mm256_div_pd(b0,a0);
            __m256d rat1      = _mm256_div_pd(b1,a1);
            __m256d rat2      = _mm256_div_pd(b2,a2);
            __m256d rat3      = _mm256_div_pd(b3,a3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops_u+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_u+i);
        __m256d rat = _mm256_div_pd(b,a);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_u+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_u+i);
        __m256d rat    = _mm256_div_pd(b_tail,a_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"OsCpi"
Name	"System CPI"
Expression	"(cycles_not_in_halt:k)/(retired_instructions:k)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool system_CPI_avx( const double * __restrict__ retired_instructions_k,
                        const double * __restrict__ cycles_not_in_halt_k,
                        double * __restrict__ metric,
                        const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_k[i];
            const double b = cycles_not_in_halt_k[i];
            metric[i] = b/a;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_k+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_k+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_k+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_k+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_k+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_k+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_k+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_k+idx12);
            __m256d rat0      = _mm256_div_pd(b0,a0);
            __m256d rat1      = _mm256_div_pd(b1,a1);
            __m256d rat2      = _mm256_div_pd(b2,a2);
            __m256d rat3      = _mm256_div_pd(b3,a3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_k+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_k+i);
        __m256d rat = _mm256_div_pd(b,a);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_k+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_k+i);
        __m256d rat    = _mm256_div_pd(b_tail,a_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
  Abbreviation	"InstTotal"
Name	"Total inst (M)"
Expression	"(EventSets)*((retired_instructions:k)+(retired_instructions:u))/(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool total_mega_instr_avx( const double * __restrict__ event_sets,
                              const double * __restrict__ retired_instructions_k,
                              const double * __restrict__ retired_instructions_u,
                              double * __restrict__ metric,
                              const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = retired_instructions_k[i];
            const double c = retired_instructions_u[i];
            metric[i] = a*(b+c)*0.000001;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d C000001 = _mm256_set1_pd(0.000001);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(event_sets+idx0);
            __m256d a1        = _mm256_loadu_pd(event_sets+idx4);
            __m256d a2        = _mm256_loadu_pd(event_sets+idx8);
            __m256d a3        = _mm256_loadu_pd(event_sets+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_instructions_k+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_instructions_k+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_instructions_k+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_instructions_k+idx12);
            __m256d c0        = _mm256_loadu_pd(retired_instructions_u+idx0);
            __m256d c1        = _mm256_loadu_pd(retired_instructions_u+idx4);
            __m256d c2        = _mm256_loadu_pd(retired_instructions_u+idx8);
            __m256d c3        = _mm256_loadu_pd(retired_instructions_u+idx12);
            __m256d rat0      = _mm256_mul_pd(_mm256_mul_pd(a0,_mm256_add_pd(b0,c0)),C000001);
            __m256d rat1      = _mm256_mul_pd(_mm256_mul_pd(a1,_mm256_add_pd(b1,c1)),C000001);
            __m256d rat2      = _mm256_mul_pd(_mm256_mul_pd(a2,_mm256_add_pd(b2,c2)),C000001);
            __m256d rat3      = _mm256_mul_pd(_mm256_mul_pd(a3,_mm256_add_pd(b3,c3)),C000001);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(event_sets+i);
        __m256d b   = _mm256_loadu_pd(retired_instructions_k+i);
        __m256d c   = _mm256_loadu_pd(retired_instructions_u+i);
        __m256d rat = _mm256_mul_pd(_mm256_mul_pd(a,_mm256_add_pd(b,c)),C000001);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,event_sets+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_k+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_u+i);
        __m256d rat    = _mm256_mul_pd(_mm256_mul_pd(a_tail,_mm256_add_pd(b_tail,c_tail)),C000001);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"UopTotal"
Name	"Total uops (M)"
Expression	"(EventSets)*((retired_macro_ops:k)+(retired_macro_ops:u))/(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool total_mega_uops_avx(  const double * __restrict__ event_sets,
                              const double * __restrict__ retired_macro_ops_k,
                              const double * __restrict__ retired_macro_ops_u,
                              double * __restrict__ metric,
                              const std::size_t size)
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = retired_macro_ops_k[i];
            const double c = retired_macro_ops_u[i];
            metric[i] = a*(b+c)*0.000001;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d C000001 = _mm256_set1_pd(0.000001);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 =  i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(event_sets+idx0);
            __m256d a1        = _mm256_loadu_pd(event_sets+idx4);
            __m256d a2        = _mm256_loadu_pd(event_sets+idx8);
            __m256d a3        = _mm256_loadu_pd(event_sets+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_macro_ops_k+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_macro_ops_k+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_macro_ops_k+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_macro_ops_k+idx12);
            __m256d c0        = _mm256_loadu_pd(retired_macro_ops_u+idx0);
            __m256d c1        = _mm256_loadu_pd(retired_macro_ops_u+idx4);
            __m256d c2        = _mm256_loadu_pd(retired_macro_ops_u+idx8);
            __m256d c3        = _mm256_loadu_pd(retired_macro_ops_u+idx12);
            __m256d rat0      = _mm256_mul_pd(_mm256_mul_pd(a0,_mm256_add_pd(b0,c0)),C000001);
            __m256d rat1      = _mm256_mul_pd(_mm256_mul_pd(a1,_mm256_add_pd(b1,c1)),C000001);
            __m256d rat2      = _mm256_mul_pd(_mm256_mul_pd(a2,_mm256_add_pd(b2,c2)),C000001);
            __m256d rat3      = _mm256_mul_pd(_mm256_mul_pd(a3,_mm256_add_pd(b3,c3)),C000001);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(event_sets+i);
        __m256d b   = _mm256_loadu_pd(retired_macro_ops_k+i);
        __m256d c   = _mm256_loadu_pd(retired_macro_ops_u+i);
        __m256d rat = _mm256_mul_pd(_mm256_mul_pd(a,_mm256_add_pd(b,c)),C000001);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,event_sets+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_k+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_u+i);
        __m256d rat    = _mm256_mul_pd(_mm256_mul_pd(a_tail,_mm256_add_pd(b_tail,c_tail)),C000001);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"UserInstPct"
Name	"User inst (%)"
Expression	"((retired_instructions:u))*(100.0)/(((retired_instructions:u))+(retired_instructions:k))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool user_inst_avx(const double * __restrict__ retired_instructions_u,
                      const double * __restrict__ retired_instructions_k,
                      double * __restrict__ metric,
                      const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_u[i];
            const double b = retired_instructions_k[i];
            metric[i] = a*100.0/(a+b);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_u+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_u+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_u+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_u+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_instructions_k+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_instructions_k+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_instructions_k+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_instructions_k+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),_mm256_add_pd(a0,b0));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),_mm256_add_pd(a1,b1));
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),_mm256_add_pd(a2,b2));
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),_mm256_add_pd(a3,b3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_u+i);
        __m256d b   = _mm256_loadu_pd(retired_instructions_k+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),_mm256_add_pd(a,b));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_u+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_k+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),_mm256_add_pd(a_tail,b_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"OsInstPct"
Name	"System inst (%)"
Expression	"((retired_instructions:k))*(100.0)/((retired_instructions:u)+((retired_instructions:k)))"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool system_inst_avx(const double * __restrict__ retired_instructions_u,
                        const double * __restrict__ retired_instructions_k,
                        double * __restrict__ metric,
                        const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_u[i];
            const double b = retired_instructions_k[i];
            metric[i] = b*100.0/(a+b);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_u+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_u+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_u+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_u+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_instructions_k+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_instructions_k+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_instructions_k+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_instructions_k+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(b0,v100),_mm256_add_pd(a0,b0));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(b1,v100),_mm256_add_pd(a1,b1));
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(b2,v100),_mm256_add_pd(a2,b2));
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(b3,v100),_mm256_add_pd(a3,b3));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_u+i);
        __m256d b   = _mm256_loadu_pd(retired_instructions_k+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(b,v100),_mm256_add_pd(a,b));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_u+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_k+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(b_tail,v100),_mm256_add_pd(a_tail,b_tail));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
 Abbreviation	"UserTimePct"
Name	"User time (%)"
Expression	"(cycles_not_in_halt:u)*(100.00)/(aperf)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool user_time_avx(const double * __restrict__ cycles_not_in_halt_u,
                      const double * __restrict__ aperf,
                      double * __restrict__ metric,
                      const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = cycles_not_in_halt_u[i];
            const double b = aperf[i];
            metric[i] = a*100.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(cycles_not_in_halt_u+idx0);
            __m256d a1        = _mm256_loadu_pd(cycles_not_in_halt_u+idx4);
            __m256d a2        = _mm256_loadu_pd(cycles_not_in_halt_u+idx8);
            __m256d a3        = _mm256_loadu_pd(cycles_not_in_halt_u+idx12);
            __m256d b0        = _mm256_loadu_pd(aperf+idx0);
            __m256d b1        = _mm256_loadu_pd(aperf+idx4);
            __m256d b2        = _mm256_loadu_pd(aperf+idx8);
            __m256d b3        = _mm256_loadu_pd(aperf+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(cycles_not_in_halt_u+i);
        __m256d b   = _mm256_loadu_pd(aperf+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_u+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"OsTimePct"
Name	"System time (%)"
Expression	"(cycles_not_in_halt:k)*(100.00)/(aperf)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool system_time_avx(const double * __restrict__ cycles_not_in_halt_k,
                        const double * __restrict__ aperf,
                        double * __restrict__ metric,
                        const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = cycles_not_in_halt_k[i];
            const double b = aperf[i];
            metric[i] = a*100.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(cycles_not_in_halt_k+idx0);
            __m256d a1        = _mm256_loadu_pd(cycles_not_in_halt_k+idx4);
            __m256d a2        = _mm256_loadu_pd(cycles_not_in_halt_k+idx8);
            __m256d a3        = _mm256_loadu_pd(cycles_not_in_halt_k+idx12);
            __m256d b0        = _mm256_loadu_pd(aperf+idx0);
            __m256d b1        = _mm256_loadu_pd(aperf+idx4);
            __m256d b2        = _mm256_loadu_pd(aperf+idx8);
            __m256d b3        = _mm256_loadu_pd(aperf+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(cycles_not_in_halt_k+i);
        __m256d b   = _mm256_loadu_pd(aperf+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_k+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool overall_utilization_avx(const double * __restrict__ mperf,
                                const double * __restrict__ tsc,
                                double * __restrict__ metric,
                                const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = mperf[i];
            const double b = tsc[i];
            metric[i] = a*100.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(mperf+idx0);
            __m256d a1        = _mm256_loadu_pd(mperf+idx4);
            __m256d a2        = _mm256_loadu_pd(mperf+idx8);
            __m256d a3        = _mm256_loadu_pd(mperf+idx12);
            __m256d b0        = _mm256_loadu_pd(tsc+idx0);
            __m256d b1        = _mm256_loadu_pd(tsc+idx4);
            __m256d b2        = _mm256_loadu_pd(tsc+idx8);
            __m256d b3        = _mm256_loadu_pd(tsc+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(mperf+i);
        __m256d b   = _mm256_loadu_pd(tsc+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,mperf+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool effective_frequency_avx(const double * __restrict__ mperf,
                                const double * __restrict__ aperf,
                                const double * __restrict__ cpu_mhz,
                                double * __restrict__ metric,
                                const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = mperf[i];
            const double b = aperf[i];
            const double c = cpu_mhz[i];
            metric[i] = (b/a)*c;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(mperf+idx0);
            __m256d a1        = _mm256_loadu_pd(mperf+idx4);
            __m256d a2        = _mm256_loadu_pd(mperf+idx8);
            __m256d a3        = _mm256_loadu_pd(mperf+idx12);
            __m256d b0        = _mm256_loadu_pd(aperf+idx0);
            __m256d b1        = _mm256_loadu_pd(aperf+idx4);
            __m256d b2        = _mm256_loadu_pd(aperf+idx8);
            __m256d b3        = _mm256_loadu_pd(aperf+idx12);
            __m256d c0        = _mm256_loadu_pd(cpu_mhz+idx0);
            __m256d c1        = _mm256_loadu_pd(cpu_mhz+idx4);
            __m256d c2        = _mm256_loadu_pd(cpu_mhz+idx8);
            __m256d c3        = _mm256_loadu_pd(cpu_mhz+idx12);
            __m256d rat0      = _mm256_mul_pd(_mm256_div_pd(b0,a0),c0);
            __m256d rat1      = _mm256_mul_pd(_mm256_div_pd(b1,a1),c1);
            __m256d rat2      = _mm256_mul_pd(_mm256_div_pd(b2,a2),c2);
            __m256d rat3      = _mm256_mul_pd(_mm256_div_pd(b3,a3),c3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(mperf+i);
        __m256d b   = _mm256_loadu_pd(aperf+i);
        __m256d c   = _mm256_loadu_pd(cpu_mhz+i);
        __m256d rat = _mm256_mul_pd(_mm256_div_pd(b,a),c);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,mperf+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,cpu_mhz+i);
        __m256d rat    = _mm256_mul_pd(_mm256_div_pd(b_tail,a_tail),c_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"ClkTotal"
Name	"Total clocks (M)"
Expression	"(EventSets)*(tsc)/(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool total_mega_clocks_avx(  const double * __restrict__ event_sets,
                                const double * __restrict__ tsc,
                                double * __restrict__ metric,
                                const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = tsc[i];
            metric[i] =  a*b/1000000.0;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000000 = _mm256_set1_pd(1000000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(event_sets+idx0);
            __m256d a1        = _mm256_loadu_pd(event_sets+idx4);
            __m256d a2        = _mm256_loadu_pd(event_sets+idx8);
            __m256d a3        = _mm256_loadu_pd(event_sets+idx12);
            __m256d b0        = _mm256_loadu_pd(tsc+idx0);
            __m256d b1        = _mm256_loadu_pd(tsc+idx4);
            __m256d b2        = _mm256_loadu_pd(tsc+idx8);
            __m256d b3        = _mm256_loadu_pd(tsc+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,b0),v1000000);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,b1),v1000000);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,b2),v1000000);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,b3),v1000000);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(event_sets+i);
        __m256d b   = _mm256_loadu_pd(tsc+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,b),v1000000);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,event_sets+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,b_tail),v1000000);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"ClkFreq"
Name	"Unhalted P0 freq clocks (M)"
Expression	"(EventSets)*(p0_frequency_cycles_not_in_halt.p0_frequency_cycles_not_in_halt)/(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool unhalted_P0_freq_clocks_avx(const double * __restrict__ event_sets,
                                    const double * __restrict__ p0_frequency_cycles_not_in_halt,
                                    double * __restrict__ metric,
                                    const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = p0_frequency_cycles_not_in_halt[i];
            metric[i] =  a*b/1000000.0;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000000 = _mm256_set1_pd(1000000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(event_sets+idx0);
            __m256d a1        = _mm256_loadu_pd(event_sets+idx4);
            __m256d a2        = _mm256_loadu_pd(event_sets+idx8);
            __m256d a3        = _mm256_loadu_pd(event_sets+idx12);
            __m256d b0        = _mm256_loadu_pd(p0_frequency_cycles_not_in_halt+idx0);
            __m256d b1        = _mm256_loadu_pd(p0_frequency_cycles_not_in_halt+idx4);
            __m256d b2        = _mm256_loadu_pd(p0_frequency_cycles_not_in_halt+idx8);
            __m256d b3        = _mm256_loadu_pd(p0_frequency_cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,b0),v1000000);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,b1),v1000000);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,b2),v1000000);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,b3),v1000000);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(event_sets+i);
        __m256d b   = _mm256_loadu_pd(p0_frequency_cycles_not_in_halt+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,b),v1000000);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,event_sets+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,p0_frequency_cycles_not_in_halt+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,b_tail),v1000000);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"McInstrTotal"
Name	"Total microcode inst (M)"
Expression	"(EventSets)*((retired_microcoded_instructions))/(1000000.0)"
Description	""
Child	"McInstrPct"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool total_microcode_inst_avx(const double * __restrict__ event_sets, /*Any kind of hardware event(s)*/
                                 const double * __restrict__ retired_microcoded_instructions,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = event_sets[i];
            const double b = retired_microcoded_instructions[i];
            metric[i] =  a*b/1000000.0;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000000 = _mm256_set1_pd(1000000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(event_sets+idx0);
            __m256d a1        = _mm256_loadu_pd(event_sets+idx4);
            __m256d a2        = _mm256_loadu_pd(event_sets+idx8);
            __m256d a3        = _mm256_loadu_pd(event_sets+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_microcoded_instructions+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_microcoded_instructions+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_microcoded_instructions+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_microcoded_instructions+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,b0),v1000000);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,b1),v1000000);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,b2),v1000000);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,b3),v1000000);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(event_sets+i);
        __m256d b   = _mm256_loadu_pd(retired_microcoded_instructions+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,b),v1000000);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,event_sets+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_microcoded_instructions+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,b_tail),v1000000);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"McInstrPct"
Name	"... % of all inst"
Expression	"(100.0)*(McInstrTotal)/(InstTotal)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool microcode_inst_ratio_avx(const double * __restrict__ total_microcode_inst /*the metric computed by the function: total_microcode_inst_avx*/,
                                 const double * __restrict__ inst_total,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = total_microcode_inst[i];
            const double b = inst_total[i];
            metric[i] =  100.0*a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(total_microcode_inst+idx0);
            __m256d a1        = _mm256_loadu_pd(total_microcode_inst+idx4);
            __m256d a2        = _mm256_loadu_pd(total_microcode_inst+idx8);
            __m256d a3        = _mm256_loadu_pd(total_microcode_inst+idx12);
            __m256d b0        = _mm256_loadu_pd(inst_total+idx0);
            __m256d b1        = _mm256_loadu_pd(inst_total+idx4);
            __m256d b2        = _mm256_loadu_pd(inst_total+idx8);
            __m256d b3        = _mm256_loadu_pd(inst_total+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(v100,a0),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(v100,a1),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(v100,a2),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(v100,a3),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(total_microcode_inst+i);
        __m256d b   = _mm256_loadu_pd(inst_total+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(v100,a),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,total_microcode_inst+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,inst_total+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(v100,a_tail),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
 Abbreviation	"GuestUserIpc"
Name	"Guest user IPC"
Expression	"(retired_instructions:uG)/(cycles_not_in_halt:uG)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool guest_user_IPC_avx(const double * __restrict__ retired_instructions_uG,
                                 const double * __restrict__ cycles_not_in_halt_uG,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_uG[i];
            const double b = cycles_not_in_halt_uG[i];
            metric[i] =  a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_uG+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_uG+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_uG+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_uG+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_uG+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_uG+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_uG+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_uG+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_uG+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_uG+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_uG+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_uG+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"GuestOsIpc"
Name	"Guest system IPC"
Expression	"(retired_instructions:kG)/(cycles_not_in_halt:kG)"
Description	""
Child	""
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool guest_system_IPC_avx(const double * __restrict__ retired_instructions_kG,
                             const double * __restrict__ cycles_not_in_halt_kG,
                             double * __restrict__ metric,
                             const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_kG[i];
            const double b = cycles_not_in_halt_kG[i];
            metric[i] =  a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_kG+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_kG+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_kG+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_kG+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_kG+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_kG+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_kG+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_kG+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_kG+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_kG+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_kG+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_kG+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"HostUserIpc"
Name	"Host user IPC"
Expression	"(retired_instructions:uH)/(cycles_not_in_halt:uH)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool host_user_IPC_avx(const double * __restrict__ retired_instructions_uH,
                          const double * __restrict__ cycles_not_in_halt_uH,
                             double * __restrict__ metric,
                             const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_uH[i];
            const double b = cycles_not_in_halt_uH[i];
            metric[i] =  a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_uH+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_uH+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_uH+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_uH+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_uH+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_uH+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_uH+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_uH+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_uH+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_uH+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_uH+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_uH+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"HostOsIpc"
Name	"Host system IPC"
Expression	"(retired_instructions:kH)/(cycles_not_in_halt:kH)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool host_system_IPC_avx(const double * __restrict__ retired_instructions_kH,
                            const double * __restrict__ cycles_not_in_halt_kH,
                            double * __restrict__ metric,
                            const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_instructions_kH[i];
            const double b = cycles_not_in_halt_kH[i];
            metric[i] =  a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_instructions_kH+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_instructions_kH+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_instructions_kH+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_instructions_kH+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt_kH+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt_kH+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt_kH+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt_kH+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_instructions_kH+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt_kH+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_instructions_kH+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt_kH+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool clks_per_1K_inst_avx(const double * __restrict__ aperf,
                             const double * __restrict__ os_user_inst, /* an metric output*/
                             double * __restrict__ metric,
                             const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = aperf[i];
            const double b = os_user_inst[i];
            metric[i] = (a*100.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(aperf+idx0);
            __m256d a1        = _mm256_loadu_pd(aperf+idx4);
            __m256d a2        = _mm256_loadu_pd(aperf+idx8);
            __m256d a3        = _mm256_loadu_pd(aperf+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(aperf+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintingDsTokStall2IntFpCopsDispatched"
Name	"NonPrintingDsTokStall2IntFpCopsDispatched"
Expression	"(types_of_ops_dispatched_from_decoder.disp_op_type.any_integer_dispatch)+(types_of_ops_dispatched_from_decoder.disp_op_type.any_fp_dispatch)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool decoder_tot_uops_dispatched_avx(const double * __restrict__ disp_op_type_any_integer_dispatch,
                                        const double * __restrict__ disp_op_type_any_fp_dispatch,
                                        double * __restrict__ metric,
                                        const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = disp_op_type_any_integer_dispatch[i];
            const double b = disp_op_type_any_fp_dispatch[i];
            metric[i] = a+b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+idx0);
            __m256d a1        = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+idx4);
            __m256d a2        = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+idx8);
            __m256d a3        = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+idx12);
            __m256d b0        = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+idx0);
            __m256d b1        = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+idx4);
            __m256d b2        = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+idx8);
            __m256d b3        = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+idx12);
            __m256d rat0      = _mm256_add_pd(a0,b0);
            __m256d rat1      = _mm256_add_pd(a1,b1);
            __m256d rat2      = _mm256_add_pd(a2,b2);
            __m256d rat3      = _mm256_add_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+i);
        __m256d b   = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+i);
        __m256d rat = _mm256_add_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,disp_op_type_any_integer_dispatch+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,disp_op_type_any_fp_dispatch+i);
        __m256d rat    = _mm256_add_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"DsIntegerOps"
Name	"... integer ops"
Expression	"((types_of_ops_dispatched_from_decoder.disp_op_type.any_integer_dispatch)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool dispatched_integer_uops_avx(const double * __restrict__ disp_op_type_any_integer_dispatch,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = disp_op_type_any_integer_dispatch[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+idx0);
            __m256d a1        = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+idx4);
            __m256d a2        = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+idx8);
            __m256d a3        = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(disp_op_type_any_integer_dispatch+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,disp_op_type_any_integer_dispatch+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"DsFpSIMDOps"
Name	"... Fp SIMD ops"
Expression	"((types_of_ops_dispatched_from_decoder.disp_op_type.any_fp_dispatch)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool dispatched_fp_uops_avx(const double * __restrict__ disp_op_type_any_fp_dispatch,
                               const double * __restrict__ os_user_inst,
                               double * __restrict__ metric,
                               const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = disp_op_type_any_fp_dispatch[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+idx0);
            __m256d a1        = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+idx4);
            __m256d a2        = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+idx8);
            __m256d a3        = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(disp_op_type_any_fp_dispatch+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,disp_op_type_any_fp_dispatch+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintingBp0RetBrNotMispd"
Name	"NonPrintingBp0RetBrNotMispd"
Expression	"(retired_branch_instructions)-(retired_branch_instructions_mispredicted)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool ret_branch_predicted_avx(const double * __restrict__ retired_branch_instructions,
                                 const double * __restrict__ retired_branch_instructions_mispredicted,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_branch_instructions[i];
            const double b = retired_branch_instructions_mispredicted[i];
            metric[i] = a-b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_branch_instructions+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_branch_instructions+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_branch_instructions+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_branch_instructions+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx12);
            __m256d rat0      = _mm256_sub_pd(a0,b0);
            __m256d rat1      = _mm256_sub_pd(a1,b1);
            __m256d rat2      = _mm256_sub_pd(a2,b2);
            __m256d rat3      = _mm256_sub_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_branch_instructions+i);
        __m256d b   = _mm256_loadu_pd(retired_branch_instructions_mispredicted+i);
        __m256d rat = _mm256_sub_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions_mispredicted+i);
        __m256d rat    = _mm256_sub_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintingBp0RetBrNotTak"
Name	"NonPrintingBp0RetBrNotTak"
Expression	"(retired_branch_instructions)-(retired_taken_branch_instructions)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_branches_not_taken_avx(const double * __restrict__ retired_branch_instructions,
                                 const double * __restrict__ retired_taken_branch_instructions,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_branch_instructions[i];
            const double b = retired_taken_branch_instructions[i];
            metric[i] = a-b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_branch_instructions+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_branch_instructions+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_branch_instructions+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_branch_instructions+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_taken_branch_instructions+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_taken_branch_instructions+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_taken_branch_instructions+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_taken_branch_instructions+idx12);
            __m256d rat0      = _mm256_sub_pd(a0,b0);
            __m256d rat1      = _mm256_sub_pd(a1,b1);
            __m256d rat2      = _mm256_sub_pd(a2,b2);
            __m256d rat3      = _mm256_sub_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_branch_instructions+i);
        __m256d b   = _mm256_loadu_pd(retired_taken_branch_instructions+i);
        __m256d rat = _mm256_sub_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_taken_branch_instructions+i);
        __m256d rat    = _mm256_sub_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintingBp0RetBrNotTakMispd"
Name	"NonPrintingBp0RetBrNotTakMispd"
Expression	"(retired_branch_instructions_mispredicted)-(retired_taken_branch_instructions_mispredicted)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_branches_not_taken_mispred_avx(const double * __restrict__ retired_branch_instructions_mispredicted,
                                         const double * __restrict__ retired_taken_branch_instructions_mispredicted,
                                         double * __restrict__ metric,
                                         const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_branch_instructions_mispredicted[i];
            const double b = retired_taken_branch_instructions_mispredicted[i];
            metric[i] = a-b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+idx12);
            __m256d rat0      = _mm256_sub_pd(a0,b0);
            __m256d rat1      = _mm256_sub_pd(a1,b1);
            __m256d rat2      = _mm256_sub_pd(a2,b2);
            __m256d rat3      = _mm256_sub_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_branch_instructions_mispredicted+i);
        __m256d b   = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+i);
        __m256d rat = _mm256_sub_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions_mispredicted+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_taken_branch_instructions_mispredicted+i);
        __m256d rat    = _mm256_sub_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrEx"
Name	"Branches Retired"
Expression	"((retired_branch_instructions)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExMispred,BrExTakn,BrExNotTakn,BrExJcc,BrExFarCntlTrnsfr,BrExUncond,BrExIndirJmp,BrExNearRet,Bp1RetBrUncondMisp"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_avx(const double * __restrict__ retired_branch_instructions,
                             const double * __restrict__ os_user_inst,
                             double * __restrict__ metric,
                             const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_branch_instructions[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_branch_instructions+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_branch_instructions+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_branch_instructions+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_branch_instructions+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_branch_instructions+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExMispred"
Name	"... mispred"
Expression	"((retired_branch_instructions_mispredicted)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExMispredPct"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_mispredicted_avx(const double * __restrict__ retired_branch_instructions_mispredicted,
                                          const double * __restrict__ os_user_inst,
                                          double * __restrict__ metric,
                                          const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_branch_instructions_mispredicted[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_branch_instructions_mispredicted+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions_mispredicted+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExMispredPct"
Name	"... ... %"
Expression	"(100.0)*(retired_branch_instructions_mispredicted)/(retired_branch_instructions)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_mispred_pct_avx(const double * __restrict__ retired_branch_instructions_mispredicted,
                                         const double * __restrict__ retired_branch_instructions,
                                         double * __restrict__ metric,
                                         const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_branch_instructions_mispredicted[i];
            const double b = retired_branch_instructions[i];
            metric[i] = 100.0*a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_branch_instructions_mispredicted+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_branch_instructions+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_branch_instructions+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_branch_instructions+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_branch_instructions+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_branch_instructions_mispredicted+i);
        __m256d b   = _mm256_loadu_pd(retired_branch_instructions+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions_mispredicted+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_branch_instructions+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExTakn"
Name	"... taken"
Expression	"((retired_taken_branch_instructions)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExTaknMispred"
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_taken_avx(const double * __restrict__ retired_taken_branch_instructions,
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_taken_branch_instructions[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_taken_branch_instructions+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_taken_branch_instructions+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_taken_branch_instructions+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_taken_branch_instructions+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_taken_branch_instructions+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_taken_branch_instructions+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExTaknMispred"
Name	"... ... mispred"
Expression	"((retired_taken_branch_instructions_mispredicted)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_taken_mispred_avx(const double * __restrict__ retired_taken_branch_instructions_mispredicted,
                                           const double * __restrict__ os_user_inst,
                                           double * __restrict__ metric,
                                           const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_taken_branch_instructions_mispredicted[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_taken_branch_instructions_mispredicted+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_taken_branch_instructions_mispredicted+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool branches_retired_not_taken_ratio_avx(const double * __restrict__ retired_branches_not_taken, /*result of the function: retired_branches_not_taken_avx*/
                                             const double * __restrict__ os_user_inst,
                                             double * __restrict__ metric,
                                             const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_branches_not_taken[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_branches_not_taken+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_branches_not_taken+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_branches_not_taken+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_branches_not_taken+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_branches_not_taken+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_branches_not_taken+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool branches_retired_not_taken_mispred_avx(const double * __restrict__ retired_branches_not_taken_mispred, /*result of the function: retired_branches_not_taken_mispred_avx*/
                                               const double * __restrict__ os_user_inst,
                                               double * __restrict__ metric,
                                               const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_branches_not_taken_mispred[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_branches_not_taken_mispred+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_branches_not_taken_mispred+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_branches_not_taken_mispred+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_branches_not_taken_mispred+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_branches_not_taken_mispred+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_branches_not_taken_mispred+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExJcc"
Name	"... conditional"
Expression	"((retired_conditional_branch_instructions)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExJccMispred"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_conditional_avx(const double * __restrict__ retired_conditional_branch_instructions,
                                         const double * __restrict__ os_user_inst,
                                         double * __restrict__ metric,
                                         const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_conditional_branch_instructions[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_conditional_branch_instructions+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_conditional_branch_instructions+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_conditional_branch_instructions+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_conditional_branch_instructions+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_conditional_branch_instructions+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_conditional_branch_instructions+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExJccMispred"
Name	"... ... mispred"
Expression	"((retired_conditional_branch_instructions_mispredicted)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_conditional_mispred_avx(const double * __restrict__ retired_conditional_branch_instructions_mispredicted,
                                                 const double * __restrict__ os_user_inst,
                                                 double * __restrict__ metric,
                                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_conditional_branch_instructions_mispredicted[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_conditional_branch_instructions_mispredicted+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_conditional_branch_instructions_mispredicted+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_conditional_branch_instructions_mispredicted+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_conditional_branch_instructions_mispredicted+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_conditional_branch_instructions_mispredicted+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_conditional_branch_instructions_mispredicted+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExFarCntlTrnsfr"
Name	"... far-ctrl-trnsfr"
Expression	"((retired_far_control_transfers)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_far_control_avx(const double * __restrict__ retired_far_control_transfers,
                                         const double * __restrict__ os_user_inst,
                                         double * __restrict__ metric,
                                         const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_far_control_transfers[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_far_control_transfers+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_far_control_transfers+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_far_control_transfers+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_far_control_transfers+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_far_control_transfers+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_far_control_transfers+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExUncond"
Name	"... dir jmp/call"
Expression	"(((retired_unconditional_branch_instructions)-(retired_near_return_branch_instructions))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_uncond_avx(const double * __restrict__ retired_unconditional_branch_instructions,
                                    const double * __restrict__ retired_near_return_branch_instructions,
                                    const double * __restrict__ os_user_inst,
                                    double * __restrict__ metric,
                                    const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_unconditional_branch_instructions[i];
            const double b = retired_near_return_branch_instructions[i];
            const double c = os_user_inst[i];
            metric[i] = (a-b)*1000.0/c;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_unconditional_branch_instructions+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_unconditional_branch_instructions+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_unconditional_branch_instructions+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_unconditional_branch_instructions+idx12);
            __m256d b0        = _mm256_loadu_pd(retired_near_return_branch_instructions+idx0);
            __m256d b1        = _mm256_loadu_pd(retired_near_return_branch_instructions+idx4);
            __m256d b2        = _mm256_loadu_pd(retired_near_return_branch_instructions+idx8);
            __m256d b3        = _mm256_loadu_pd(retired_near_return_branch_instructions+idx12);
            __m256d c0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d c1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d c2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d c3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(_mm256_sub_pd(a0,b0),v1000),c0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(_mm256_sub_pd(a1,b1),v1000),c1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(_mm256_sub_pd(a2,b2),v1000),c2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(_mm256_sub_pd(a3,b3),v1000),c3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_unconditional_branch_instructions+i);
        __m256d b   = _mm256_loadu_pd(retired_unconditional_branch_instructions+i);
        __m256d c   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(_mm256_sub_pd(a,b),v1000),c);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_unconditional_branch_instructions+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,retired_near_return_branch_instructions+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(_mm256_sub_pd(a_tail,b_tail),v1000),c_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExIndirJmp"
Name	"... indirect jump"
Expression	"((retired_indirect_branch_instructions)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExMispredIndirJmp"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_indirect_avx(const double * __restrict__ retired_indirect_branch_instructions,
                                      const double * __restrict__ os_user_inst,
                                       double * __restrict__ metric,
                                       const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_indirect_branch_instructions[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_indirect_branch_instructions+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_indirect_branch_instructions+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_indirect_branch_instructions+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_indirect_branch_instructions+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_indirect_branch_instructions+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_indirect_branch_instructions+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExMispredIndirJmp"
Name	"... ... mispred"
Expression	"((retired_indirect_branch_instructions_mispredicted)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_indirect_mispred_avx(const double * __restrict__ retired_indirect_branch_instructions_mispred,
                                              const double * __restrict__ os_user_inst,
                                              double * __restrict__ metric,
                                              const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_indirect_branch_instructions_mispred[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_indirect_branch_instructions_mispred+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_indirect_branch_instructions_mispred+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_indirect_branch_instructions_mispred+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_indirect_branch_instructions_mispred+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_indirect_branch_instructions_mispred+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_indirect_branch_instructions_mispred+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExNearRet"
Name	"... near return"
Expression	"((retired_near_return_branch_instructions)*(1000.0))/(OsUserInst)"
Description	""
Child	"BrExMispredNearRet"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_near_return_avx(const double * __restrict__ retired_near_return_branch_instructions,
                                      const double * __restrict__ os_user_inst,
                                      double * __restrict__ metric,
                                      const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_near_return_branch_instructions[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_near_return_branch_instructions+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_near_return_branch_instructions+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_near_return_branch_instructions+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_near_return_branch_instructions+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_near_return_branch_instructions+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_near_return_branch_instructions+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"BrExMispredNearRet"
Name	"... ... mispred"
Expression	"((retired_near_return_branch_instructions_mispredicted)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_near_ret_mispred_avx(const double * __restrict__ retired_near_return_branch_instructions_mispred,
                                              const double * __restrict__ os_user_inst,
                                              double * __restrict__ metric,
                                              const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_near_return_branch_instructions_mispred[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_near_return_branch_instructions_mispred+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_near_return_branch_instructions_mispred+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_near_return_branch_instructions_mispred+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_near_return_branch_instructions_mispred+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_near_return_branch_instructions_mispred+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_near_return_branch_instructions_mispred+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"Bp1RetBrUncondMisp"
Name	"... uncond indirect br mispred"
Expression	"((retired_unconditional_branch_instructions_mispredicted)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
bool branches_retired_unconditional_mispred_avx(const double * __restrict__ retired_unconditional_branch_instructions_mispred,
                                                   const double * __restrict__ os_user_inst,
                                                   double * __restrict__ metric,
                                                   const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_unconditional_branch_instructions_mispred[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_unconditional_branch_instructions_mispred+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_unconditional_branch_instructions_mispred+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_unconditional_branch_instructions_mispred+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_unconditional_branch_instructions_mispred+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_unconditional_branch_instructions_mispred+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_unconditional_branch_instructions_mispred+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IcMissL2Fill"
Name	"IC MAB req L2 fill"
Expression	"((instruction_cache_refills_from_l2)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool instr_cache_miss_L2_refills_avx(const double * __restrict__ instruction_cache_refills_from_l2,
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = instruction_cache_refills_from_l2[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(instruction_cache_refills_from_l2+idx0);
            __m256d a1        = _mm256_loadu_pd(instruction_cache_refills_from_l2+idx4);
            __m256d a2        = _mm256_loadu_pd(instruction_cache_refills_from_l2+idx8);
            __m256d a3        = _mm256_loadu_pd(instruction_cache_refills_from_l2+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(instruction_cache_refills_from_l2+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,instruction_cache_refills_from_l2+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IcMissL3MemFill"
Name	"IC MAB req L3/Mem fill"
Expression	"((instruction_cache_refills_from_system)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool instr_cache_miss_L3_mem_fill_avx(const double * __restrict__ instruction_cache_refills_from_system,
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = instruction_cache_refills_from_system[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(instruction_cache_refills_from_system+idx0);
            __m256d a1        = _mm256_loadu_pd(instruction_cache_refills_from_system+idx4);
            __m256d a2        = _mm256_loadu_pd(instruction_cache_refills_from_system+idx8);
            __m256d a3        = _mm256_loadu_pd(instruction_cache_refills_from_system+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(instruction_cache_refills_from_system+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,instruction_cache_refills_from_system+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IcReq32B"
Name	"L1I fetch req (32B)"
Expression	"((NonPrintingIcInstrFetch)*(1000.0))/(OsUserInst)"
Description	""
Child	"IcHit32B,IcMiss64B"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L1I_fetch_req_32B_avx(const double * __restrict__ ic_instr_fetch, /* NonPrintingIcInstrFetch -- pseudo-metric*/
                                   const double * __restrict__ os_user_inst,
                                   double * __restrict__ metric,
                                   const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_instr_fetch[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(ic_instr_fetch+idx0);
            __m256d a1        = _mm256_loadu_pd(ic_instr_fetch+idx4);
            __m256d a2        = _mm256_loadu_pd(ic_instr_fetch+idx8);
            __m256d a3        = _mm256_loadu_pd(ic_instr_fetch+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(ic_instr_fetch+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,ic_instr_fetch+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool Ic_hit_32B_avx(const double * __restrict__ ic_hit_32b, /* NonPrintingIcHit32B -- pseudo-metric*/
                       const double * __restrict__ os_user_inst,
                       double * __restrict__ metric,
                       const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_hit_32b[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(ic_hit_32b+idx0);
            __m256d a1        = _mm256_loadu_pd(ic_hit_32b+idx4);
            __m256d a2        = _mm256_loadu_pd(ic_hit_32b+idx8);
            __m256d a3        = _mm256_loadu_pd(ic_hit_32b+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(ic_hit_32b+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,ic_hit_32b+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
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
bool Ic_miss_64B_avx(const double * __restrict__ ic_fill,
                       const double * __restrict__ os_user_inst,
                       double * __restrict__ metric,
                       const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_fill[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(ic_fill+idx0);
            __m256d a1        = _mm256_loadu_pd(ic_fill+idx4);
            __m256d a2        = _mm256_loadu_pd(ic_fill+idx8);
            __m256d a3        = _mm256_loadu_pd(ic_fill+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(ic_fill+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,ic_fill+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L1ItlbHit"
Name	"...Hit"
Expression	"((ic_instr_fetch_itlb_hit)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L1_ITLB_hit_avx(const double * __restrict__ ic_instr_fetch_itlb_hit,
                       const double * __restrict__ os_user_inst,
                       double * __restrict__ metric,
                       const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = ic_instr_fetch_itlb_hit[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(ic_instr_fetch_itlb_hit+idx0);
            __m256d a1        = _mm256_loadu_pd(ic_instr_fetch_itlb_hit+idx4);
            __m256d a2        = _mm256_loadu_pd(ic_instr_fetch_itlb_hit+idx8);
            __m256d a3        = _mm256_loadu_pd(ic_instr_fetch_itlb_hit+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(ic_instr_fetch_itlb_hit+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,ic_instr_fetch_itlb_hit+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L1ItlbMiss"
Name	"...Miss"
Expression	"((NonPrintingItlbMiss64B)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L1_ITLB_miss_avx(const double * __restrict__ itlb_miss_64b, /* NonPrintingItlbMiss64B -- pseudo-metric*/
                       const double * __restrict__ os_user_inst,
                       double * __restrict__ metric,
                       const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = itlb_miss_64b[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(itlb_miss_64b+idx0);
            __m256d a1        = _mm256_loadu_pd(itlb_miss_64b+idx4);
            __m256d a2        = _mm256_loadu_pd(itlb_miss_64b+idx8);
            __m256d a3        = _mm256_loadu_pd(itlb_miss_64b+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(itlb_miss_64b+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,itlb_miss_64b+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L2AccessICMiss"
Name	"L2 Access from L1 IC Miss"
Expression	"((l2_access_ic_miss))*(1000)/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L2_access_L1I_miss_avx(const double * __restrict__ l2_access_ic_miss, 
                       const double * __restrict__ os_user_inst,
                       double * __restrict__ metric,
                       const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_access_ic_miss[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l2_access_ic_miss+idx0);
            __m256d a1        = _mm256_loadu_pd(l2_access_ic_miss+idx4);
            __m256d a2        = _mm256_loadu_pd(l2_access_ic_miss+idx8);
            __m256d a3        = _mm256_loadu_pd(l2_access_ic_miss+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l2_access_ic_miss+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l2_access_ic_miss+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"FpInstrSseAvx"
Name	"... avx/sse"
Expression	"((retired_mmx_fp_instructions.sse)*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool inst_retired_sse_avx_avx(const double * __restrict__ retired_mmx_fp_instructions_sse, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_mmx_fp_instructions_sse[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_mmx_fp_instructions_sse+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_mmx_fp_instructions_sse+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_mmx_fp_instructions_sse+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_mmx_fp_instructions_sse+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_mmx_fp_instructions_sse+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_mmx_fp_instructions_sse+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"CycleRetUops"
Name	"Retired Ops(% cycle)"
Expression	"((retired_macro_ops.cmask0x1)*(100.0))/(cycles_not_in_halt)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool cycles_retired_macro_ops_avx(const double * __restrict__ retired_macro_ops_cmask0x1, 
                                 const double * __restrict__ cycles_not_in_halt,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = retired_macro_ops_cmask0x1[i];
            const double b = cycles_not_in_halt[i];
            metric[i] = a*100.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(retired_macro_ops_cmask0x1+idx0);
            __m256d a1        = _mm256_loadu_pd(retired_macro_ops_cmask0x1+idx4);
            __m256d a2        = _mm256_loadu_pd(retired_macro_ops_cmask0x1+idx8);
            __m256d a3        = _mm256_loadu_pd(retired_macro_ops_cmask0x1+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(retired_macro_ops_cmask0x1+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,retired_macro_ops_cmask0x1+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"RetEmpty"
Name	"Cycles with no instructions retired(% cycle) Retire empty/nothing to retire(% cycle)"
Expression	"(cycles_with_no_retire.empty)/(cycles_not_in_halt)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool cycles_retired_no_inst_avx(const double * __restrict__ cycles_with_no_retire_empty, 
                                 const double * __restrict__ cycles_not_in_halt,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = cycles_with_no_retire_empty[i];
            const double b = cycles_not_in_halt[i];
            metric[i] = a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(cycles_with_no_retire_empty+idx0);
            __m256d a1        = _mm256_loadu_pd(cycles_with_no_retire_empty+idx4);
            __m256d a2        = _mm256_loadu_pd(cycles_with_no_retire_empty+idx8);
            __m256d a3        = _mm256_loadu_pd(cycles_with_no_retire_empty+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(cycles_with_no_retire_empty+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,cycles_with_no_retire_empty+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
"CyclesNoRetireOther"
Name	"Cycles with no instructions retired(% cycle) Other Retire Stall (breaks/traps/faults/etc)(% cycle)"
Expression	"(cycles_with_no_retire.other)/(cycles_not_in_halt)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool cycles_retired_other_stall_avx(const double * __restrict__ cycles_with_no_retire_other, 
                                 const double * __restrict__ cycles_not_in_halt,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = cycles_with_no_retire_other[i];
            const double b = cycles_not_in_halt[i];
            metric[i] = a/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(cycles_with_no_retire_other+idx0);
            __m256d a1        = _mm256_loadu_pd(cycles_with_no_retire_other+idx4);
            __m256d a2        = _mm256_loadu_pd(cycles_with_no_retire_other+idx8);
            __m256d a3        = _mm256_loadu_pd(cycles_with_no_retire_other+idx12);
            __m256d b0        = _mm256_loadu_pd(cycles_not_in_halt+idx0);
            __m256d b1        = _mm256_loadu_pd(cycles_not_in_halt+idx4);
            __m256d b2        = _mm256_loadu_pd(cycles_not_in_halt+idx8);
            __m256d b3        = _mm256_loadu_pd(cycles_not_in_halt+idx12);
            __m256d rat0      = _mm256_div_pd(a0,b0);
            __m256d rat1      = _mm256_div_pd(a1,b1);
            __m256d rat2      = _mm256_div_pd(a2,b2);
            __m256d rat3      = _mm256_div_pd(a3,b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(cycles_with_no_retire_other+i);
        __m256d b   = _mm256_loadu_pd(cycles_not_in_halt+i);
        __m256d rat = _mm256_div_pd(a,b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,cycles_with_no_retire_other+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,cycles_not_in_halt+i);
        __m256d rat    = _mm256_div_pd(a_tail,b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntAdd128"
Name	"ADD i-simd uop 128"
Expression	"(((packed_int_ops_retired.int128_op_type.add))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_sse_add_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int128_op_type_add, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int128_op_type_add[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_add+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_add+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_add+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_add+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_add+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int128_op_type_add+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntAdd256"
Name	"ADD i-simd uop 256"
Expression	"(((packed_int_ops_retired.int256_op_type.add))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_avx_add_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int256_op_type_add, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int256_op_type_add[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_add+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_add+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_add+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_add+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_add+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int256_op_type_add+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntSub128"
Name	"SUB i-simd uop 128"
Expression	"(((packed_int_ops_retired.int128_op_type.subtract))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_sse_sub_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int128_op_type_subtract, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int128_op_type_subtract[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_subtract+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_subtract+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_subtract+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_subtract+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_subtract+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int128_op_type_subtract+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntSub256"
Name	"SUB i-simd uop 256"
Expression	"(((packed_int_ops_retired.int256_op_type.subtract))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_avx_sub_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int256_op_type_subtract, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int256_op_type_subtract[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_subtract+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_subtract+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_subtract+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_subtract+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_subtract+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int256_op_type_subtract+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntMul128"
Name	"MUL i-simd uop 128"
Expression	"(((packed_int_ops_retired.int128_op_type.multiply))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
bool retired_sse_mul_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int128_op_type_multiply, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int128_op_type_multiply[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_multiply+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_multiply+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_multiply+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_multiply+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_multiply+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int128_op_type_multiply+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
"IntMul256"
Name	"MUL i-simd uop 256"
Expression	"(((packed_int_ops_retired.int256_op_type.multiply))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_avx_mul_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int256_op_type_multiply, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int256_op_type_multiply[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_multiply+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_multiply+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_multiply+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_multiply+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_multiply+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int256_op_type_multiply+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntLogical128"
Name	"LOG i-simd uop 128"
Expression	"(((packed_int_ops_retired.int128_op_type.logical))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
bool retired_sse_logical_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int128_op_type_logical, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int128_op_type_logical[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_logical+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_logical+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_logical+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_logical+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_logical+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int128_op_type_logical+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntLogical256"
Name	"LOG i-simd uop 256"
Expression	"(((packed_int_ops_retired.int256_op_type.logical))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_avx_logical_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int256_op_type_logical, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int256_op_type_logical[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_logical+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_logical+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_logical+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_logical+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_logical+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int256_op_type_logical+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntAes"
Name	"AES simd uop"
Expression	"(((packed_int_ops_retired.int128_op_type.aes)+(packed_int_ops_retired.int256_op_type.aes))*(1000.0))/(OsUserInst)"
Description	""
Child	"IntAes128,IntAes256"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_aes_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int128_op_type_aes,
                                 const double * __restrict__ packed_int_ops_retired_int256_op_type_aes, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int128_op_type_aes[i];
            const double b = packed_int_ops_retired_int256_op_type_aes[i];
            const double c = os_user_inst[i];
            metric[i] = (a+b)*1000.0/c;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+idx12);
            __m256d b0        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+idx0);
            __m256d b1        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+idx4);
            __m256d b2        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+idx8);
            __m256d b3        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+idx12);
            __m256d c0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d c1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d c2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d c3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a0,b0),v1000),c0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a1,b1),v1000),c1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a2,b2),v1000),c2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a3,b3),v1000),c3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+i);
        __m256d b   = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+i);
        __m256d c   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a,b),v1000),c);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int128_op_type_aes+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int256_op_type_aes+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a_tail,b_tail),v1000),c_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntAes128"
Name	"... 128"
Expression	"(((packed_int_ops_retired.int128_op_type.aes))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_sse_aes_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int128_op_type_aes, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int128_op_type_aes[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_aes+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int128_op_type_aes+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntAes256"
Name	"... 256"
Expression	"(((packed_int_ops_retired.int256_op_type.aes))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_avx_aes_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int256_op_type_aes, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int256_op_type_aes[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_aes+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int256_op_type_aes+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntMov128"
Name	"MOV simd uop 128"
Expression	"(((packed_int_ops_retired.int128_op_type.sub_eventa))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_sse_mov_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int128_op_type_sub_eventa, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int128_op_type_sub_eventa[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sub_eventa+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sub_eventa+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sub_eventa+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sub_eventa+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sub_eventa+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int128_op_type_sub_eventa+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntMov256"
Name	"MOV simd uop 256"
Expression	"(((packed_int_ops_retired.int256_op_type.sub_eventa))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_avx_mov_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int256_op_type_sub_eventa, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int256_op_type_sub_eventa[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sub_eventa+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sub_eventa+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sub_eventa+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sub_eventa+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sub_eventa+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int256_op_type_sub_eventa+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntSha128"
Name	"SHA i-simd uop 128"
Expression	"(((packed_int_ops_retired.int128_op_type.sha))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_sse_sha_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int128_op_type_sha, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int128_op_type_sha[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sha+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sha+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sha+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sha+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int128_op_type_sha+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int128_op_type_sha+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"IntSha256"
Name	"SHA i-simd uop 256"
Expression	"(((packed_int_ops_retired.int256_op_type.sha))*(1000.0))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
bool retired_avx_sha_int_ops_avx( const double * __restrict__ packed_int_ops_retired_int256_op_type_sha, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = packed_int_ops_retired_int256_op_type_sha[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sha+idx0);
            __m256d a1        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sha+idx4);
            __m256d a2        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sha+idx8);
            __m256d a3        = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sha+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(packed_int_ops_retired_int256_op_type_sha+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,packed_int_ops_retired_int256_op_type_sha+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
bbreviation	"LsInterruptsPti"
Name	"Interrupts (pti)"
Expression	"((interrupts_taken.num_interrupts)*(1000.0))/(OsUserInst)"
Description	""
Child	"LsInstrPerInterrupt,LsInterruptsPerSecWithHalt"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_interrupts_taken_avx( const double * __restrict__ interrupts_taken_num_interrupts, 
                                 const double * __restrict__ os_user_inst,
                                 double * __restrict__ metric,
                                 const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = interrupts_taken_num_interrupts[i];
            const double b = os_user_inst[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(interrupts_taken_num_interrupts+idx0);
            __m256d a1        = _mm256_loadu_pd(interrupts_taken_num_interrupts+idx4);
            __m256d a2        = _mm256_loadu_pd(interrupts_taken_num_interrupts+idx8);
            __m256d a3        = _mm256_loadu_pd(interrupts_taken_num_interrupts+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(interrupts_taken_num_interrupts+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,interrupts_taken_num_interrupts+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"LsInterruptsPerSecWithHalt"
Name	"... (per sec w/halt)"
Expression	"((interrupts_taken.num_interrupts)/(tsc))*(CpuMhz)*(1000000.0)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool retired_interrupts_taken_avx( const double * __restrict__ interrupts_taken_num_interrupts, 
                                      const double * __restrict__ tsc,
                                      const double * __restrict__ cpu_mhz,
                                      double * __restrict__ metric,
                                      const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = interrupts_taken_num_interrupts[i];
            const double b = tsc[i];
            const double c = cpu_mhz[i];
            metric[i] = (a/b)*c*1000000.0;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000000 = _mm256_set1_pd(1000000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(interrupts_taken_num_interrupts+idx0);
            __m256d a1        = _mm256_loadu_pd(interrupts_taken_num_interrupts+idx4);
            __m256d a2        = _mm256_loadu_pd(interrupts_taken_num_interrupts+idx8);
            __m256d a3        = _mm256_loadu_pd(interrupts_taken_num_interrupts+idx12);
            __m256d b0        = _mm256_loadu_pd(tsc+idx0);
            __m256d b1        = _mm256_loadu_pd(tsc+idx4);
            __m256d b2        = _mm256_loadu_pd(tsc+idx8);
            __m256d b3        = _mm256_loadu_pd(tsc+idx12);
            __m256d c0        = _mm256_loadu_pd(cpu_mhz+idx0);
            __m256d c1        = _mm256_loadu_pd(cpu_mhz+idx4);
            __m256d c2        = _mm256_loadu_pd(cpu_mhz+idx8);
            __m256d c3        = _mm256_loadu_pd(cpu_mhz+idx12);
            __m256d rat0      = _mm256_mul_pd(_mm256_mul_pd(_mm256_div_pd(a0,b0),c0),v1000000);
            __m256d rat1      = _mm256_mul_pd(_mm256_mul_pd(_mm256_div_pd(a1,b1),c1),v1000000);
            __m256d rat2      = _mm256_mul_pd(_mm256_mul_pd(_mm256_div_pd(a2,b2),c2),v1000000);
            __m256d rat3      = _mm256_mul_pd(_mm256_mul_pd(_mm256_div_pd(a3,b3),c3),v1000000);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(interrupts_taken_num_interrupts+i);
        __m256d b   = _mm256_loadu_pd(tsc+i);
        __m256d c   = _mm256_loadu_pd(cpu_mhz+i);
        __m256d rat = _mm256_mul_pd(_mm256_mul_pd(_mm256_div_pd(a,b),c),v1000000);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,interrupts_taken_num_interrupts+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,cpu_mhz+i);
        __m256d rat    = _mm256_mul_pd(_mm256_mul_pd(_mm256_div_pd(a_tail,b_tail),c_tail),v1000000);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L2All"
Name	"All L2 accesses"
Expression	"((l2_req_group1)+(l2_pf_l2_hit)+(l2_pf_l3_hit)+(l2_pf_l3_miss))*(1000)/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool all_L2_accesses_avx( const double * __restrict__ l2_req_group1, 
                             const double * __restrict__ l2_pf_l2_hit,
                             const double * __restrict__ l2_pf_l3_hit,
                             const double * __restrict__ l2_pf_l3_miss,
                             const double * __restrict__ os_user_inst,
                             double * __restrict__ metric,
                             const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_req_group1[i];
            const double b = l2_pf_l2_hit[i];
            const double c = l2_pf_l3_hit[i];
            const double d = l2_pf_l3_miss[i];
            const double e = os_user_inst[i];
            metric[i] = (a+b+c+d)*1000.0/e;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l2_req_group1+idx0);
            __m256d a1        = _mm256_loadu_pd(l2_req_group1+idx4);
            __m256d a2        = _mm256_loadu_pd(l2_req_group1+idx8);
            __m256d a3        = _mm256_loadu_pd(l2_req_group1+idx12);
            __m256d b0        = _mm256_loadu_pd(l2_pf_l2_hit+idx0);
            __m256d b1        = _mm256_loadu_pd(l2_pf_l2_hit+idx4);
            __m256d b2        = _mm256_loadu_pd(l2_pf_l2_hit+idx8);
            __m256d b3        = _mm256_loadu_pd(l2_pf_l2_hit+idx12);
            __m256d c0        = _mm256_loadu_pd(l2_pf_l3_hit+idx0);
            __m256d c1        = _mm256_loadu_pd(l2_pf_l3_hit+idx4);
            __m256d c2        = _mm256_loadu_pd(l2_pf_l3_hit+idx8);
            __m256d c3        = _mm256_loadu_pd(l2_pf_l3_hit+idx12);
            __m256d d0        = _mm256_loadu_pd(l2_pf_l3_miss+idx0);
            __m256d d1        = _mm256_loadu_pd(l2_pf_l3_miss+idx4);
            __m256d d2        = _mm256_loadu_pd(l2_pf_l3_miss+idx8);
            __m256d d3        = _mm256_loadu_pd(l2_pf_l3_miss+idx12);
            __m256d e0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d e1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d e2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d e3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d tmp0      = _mm256_add_pd(_mm256_add_pd(a0,b0),_mm256_add_pd(c0,d0));
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(tmp0,v1000),e0);
            __m256d tmp1      = _mm256_add_pd(_mm256_add_pd(a1,b1),_mm256_add_pd(c1,d1));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(tmp1,v1000),e1);
            __m256d tmp2      = _mm256_add_pd(_mm256_add_pd(a2,b2),_mm256_add_pd(c2,d2));
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(tmp2,v1000),e2);
            __m256d tmp3      = _mm256_add_pd(_mm256_add_pd(a3,b3),_mm256_add_pd(c3,d3));
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(tmp3,v1000),e3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l2_req_group1+i);
        __m256d b   = _mm256_loadu_pd(l2_pf_l2_hit+i);
        __m256d c   = _mm256_loadu_pd(l2_pf_l3_hit+i);
        __m256d d   = _mm256_loadu_pd(l2_pf_l3_miss+i);
        __m256d e   = _mm256_loadu_pd(os_user_inst+i);
        __m256d tmp = _mm256_add_pd(_mm256_add_pd(a,b),_mm256_add_pd(c,d));
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(tmp,v1000),e);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l2_req_group1+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,l2_pf_l2_hit+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,l2_pf_l3_hit+i);
        __m256d d_tail = _mm256_maskz_loadu_pd(mask,l2_pf_l3_miss+i);
        __m256d e_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d tmp    = _mm256_add_pd(_mm256_add_pd(a_tail,b_tail),_mm256_add_pd(c_tail,d_tail));
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(tmp,v1000),e_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L2HitAll"
Name	"All L2 hits"
Expression	"((l2_hit_iplus_d)+(l2_pf_l2_hit))*(1000)/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool all_L2_hits_avx( const double * __restrict__ l2_hit_iplus_d, 
                         const double * __restrict__ l2_pf_l2_hit,
                         const double * __restrict__ os_user_inst,
                         double * __restrict__ metric,
                         const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_hit_iplus_d[i];
            const double b = l2_pf_l2_hit[i];
            const double c = os_user_inst[i];
            metric[i] = (a+b)*1000.0/c;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l2_hit_iplus_d+idx0);
            __m256d a1        = _mm256_loadu_pd(l2_hit_iplus_d+idx4);
            __m256d a2        = _mm256_loadu_pd(l2_hit_iplus_d+idx8);
            __m256d a3        = _mm256_loadu_pd(l2_hit_iplus_d+idx12);
            __m256d b0        = _mm256_loadu_pd(l2_pf_l2_hit+idx0);
            __m256d b1        = _mm256_loadu_pd(l2_pf_l2_hit+idx4);
            __m256d b2        = _mm256_loadu_pd(l2_pf_l2_hit+idx8);
            __m256d b3        = _mm256_loadu_pd(l2_pf_l2_hit+idx12);
            __m256d c0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d c1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d c2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d c3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a0,b0),v1000),c0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a1,b1),v1000),c1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a2,b2),v1000),c2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a3,b3),v1000),c3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l2_hit_iplus_d+i);
        __m256d b   = _mm256_loadu_pd(l2_pf_l2_hit+i);
        __m256d c   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a,b),v1000),c);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l2_hit_iplus_d+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,l2_pf_l2_hit+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(a_tail,b_tail),v1000),c_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L2MissAll"
Name	"All L2 misses"
Expression	"((l2_miss_iplus_d)+(l2_pf_l3_hit)+(l2_pf_l3_miss))*(1000)/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool all_L2_misses_avx( const double * __restrict__ l2_hit_iplus_d, 
                           const double * __restrict__ l2_pf_l3_hit,
                           const double * __restrict__ l2_pf_l3_miss,
                           const double * __restrict__ os_user_inst,
                           double * __restrict__ metric,
                           const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_hit_iplus_d[i];
            const double b = l2_pf_l3_hit[i];
            const double c = l2_pf_l3_miss[i];
            const double d = os_user_inst[i];
            metric[i] = (a+b+c)*1000.0/d;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l2_hit_iplus_d+idx0);
            __m256d a1        = _mm256_loadu_pd(l2_hit_iplus_d+idx4);
            __m256d a2        = _mm256_loadu_pd(l2_hit_iplus_d+idx8);
            __m256d a3        = _mm256_loadu_pd(l2_hit_iplus_d+idx12);
            __m256d b0        = _mm256_loadu_pd(l2_pf_l3_hit+idx0);
            __m256d b1        = _mm256_loadu_pd(l2_pf_l3_hit+idx4);
            __m256d b2        = _mm256_loadu_pd(l2_pf_l3_hit+idx8);
            __m256d b3        = _mm256_loadu_pd(l2_pf_l3_hit+idx12);
            __m256d c0        = _mm256_loadu_pd(l2_pf_l3_miss+idx0);
            __m256d c1        = _mm256_loadu_pd(l2_pf_l3_miss+idx4);
            __m256d c2        = _mm256_loadu_pd(l2_pf_l3_miss+idx8);
            __m256d c3        = _mm256_loadu_pd(l2_pf_l3_miss+idx12);
            __m256d d0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d d1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d d2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d d3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(_mm256_add_pd(a0,b0),c0),v1000),d0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(_mm256_add_pd(a1,b1),c1),v1000),d1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(_mm256_add_pd(a2,b2),c2),v1000),d2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(_mm256_add_pd(a3,b3),c3),v1000),d3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l2_hit_iplus_d+i);
        __m256d b   = _mm256_loadu_pd(l2_pf_l3_hit+i);
        __m256d c   = _mm256_loadu_pd(l2_pf_l3_miss+i);
        __m256d d   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(_mm256_add_pd(a,b),c),v1000),d);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l2_hit_iplus_d+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,l2_pf_l3_hit+i);
        __m256d c_tail = _mm256_maskz_loadu_pd(mask,l2_pf_l3_miss+i);
        __m256d d_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(_mm256_add_pd(_mm256_add_pd(a_tail,b_tail),c_tail),v1000),d_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L2ReqL1DCMiss"
Name	"DC Accesses (demand+PF)"
Expression	"(l2hit1_ls_demand_req)*(1000)/(OsUserInst)"
Description	""
Child	"L2HitL1DCMiss"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L2_requests_L1D_misses_avx( const double * __restrict__ l2hit1_ls_demand_req, 
                           const double * __restrict__ os_user_inst,
                           double * __restrict__ metric,
                           const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2hit1_ls_demand_req[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l2hit1_ls_demand_req+idx0);
            __m256d a1        = _mm256_loadu_pd(l2hit1_ls_demand_req+idx4);
            __m256d a2        = _mm256_loadu_pd(l2hit1_ls_demand_req+idx8);
            __m256d a3        = _mm256_loadu_pd(l2hit1_ls_demand_req+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l2hit1_ls_demand_req+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l2hit1_ls_demand_req+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L2HitL1DCMiss"
Name	"... L2 Hits"
Expression	"(l2hit1_ls_demand_hit)*(1000)/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
bool L2_hits_L1D_miss_avx( const double * __restrict__ l2hit1_ls_demand_hit, 
                           const double * __restrict__ os_user_inst,
                           double * __restrict__ metric,
                           const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2hit1_ls_demand_hit[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l2hit1_ls_demand_hit+idx0);
            __m256d a1        = _mm256_loadu_pd(l2hit1_ls_demand_hit+idx4);
            __m256d a2        = _mm256_loadu_pd(l2hit1_ls_demand_hit+idx8);
            __m256d a3        = _mm256_loadu_pd(l2hit1_ls_demand_hit+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l2hit1_ls_demand_hit+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l2hit1_ls_demand_hit+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L2hit1IFDemandReq"
Name	"IF Accesses (demand+PF)"
Expression	"((l2_access_ic_miss)*(1000))/(OsUserInst)"
Description	""
Child	"L2hit1IFDemandHit"
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L2_hit1_IF_demand_req_avx( const double * __restrict__ l2_access_ic_miss, 
                           const double * __restrict__ os_user_inst,
                           double * __restrict__ metric,
                           const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2_access_ic_miss[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l2_access_ic_miss+idx0);
            __m256d a1        = _mm256_loadu_pd(l2_access_ic_miss+idx4);
            __m256d a2        = _mm256_loadu_pd(l2_access_ic_miss+idx8);
            __m256d a3        = _mm256_loadu_pd(l2_access_ic_miss+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l2_access_ic_miss+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l2_access_ic_miss+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L2hit1IFDemandHit"
Name	"... L2 Hits"
Expression	"((l2hit1_if_demand_hit)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L2_hit1_IF_demand_hit_avx( const double * __restrict__ l2hit1_if_demand_hit, 
                           const double * __restrict__ os_user_inst,
                           double * __restrict__ metric,
                           const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l2hit1_if_demand_hit[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l2hit1_if_demand_hit+idx0);
            __m256d a1        = _mm256_loadu_pd(l2hit1_if_demand_hit+idx4);
            __m256d a2        = _mm256_loadu_pd(l2hit1_if_demand_hit+idx8);
            __m256d a3        = _mm256_loadu_pd(l2hit1_if_demand_hit+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l2hit1_if_demand_hit+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l2hit1_if_demand_hit+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L211ICMiss"
Name	"IC fill miss"
Expression	"((l211_ic_miss)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"core"
*/

__ATTR_ALWAYS_INLINE__
static inline 
bool IC_fill_miss_avx( const double * __restrict__ l211_ic_miss, 
                           const double * __restrict__ os_user_inst,
                           double * __restrict__ metric,
                           const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l211_ic_miss[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l211_ic_miss+idx0);
            __m256d a1        = _mm256_loadu_pd(l211_ic_miss+idx4);
            __m256d a2        = _mm256_loadu_pd(l211_ic_miss+idx8);
            __m256d a3        = _mm256_loadu_pd(l211_ic_miss+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l211_ic_miss+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l211_ic_miss+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrinting_dram_read"
Name	"NonPrinting_dram_read"
Expression	"((_dram_read0)+(_dram_read1)+(_dram_read2)+(_dram_read3)+(_dram_read4)+(_dram_read5)+(_dram_read6)+(_dram_read7)+(_dram_read8)+(_dram_read9)+(_dram_read10)+(_dram_read11))*(64)/((NonPrintingElapsedUs_dram_read)*(1000))"
Description	""
Child	""
Unit	""
Type	"df"
*/

__ATTR_ALWAYS_INLINE__
static inline 
bool dram_read_bw_avx(  const double * __restrict__ dram_read0, 
                           const double * __restrict__ dram_read1,
                           const double * __restrict__ dram_read2,
                           const double * __restrict__ dram_read3,
                           const double * __restrict__ dram_read4,
                           const double * __restrict__ dram_read5,
                           const double * __restrict__ dram_read6,
                           const double * __restrict__ dram_read7,
                           const double * __restrict__ dram_read8,
                           const double * __restrict__ dram_read9,
                           const double * __restrict__ dram_read10,
                           const double * __restrict__ dram_read11,
                           const double * __restrict__ tsc_cpu_mhz_ratio, /* metric: tsc/cpu_mhz*/
                           double * __restrict__ metric,
                           const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = dram_read0[i];
            const double b = dram_read1[i];
            const double c = dram_read2[i];
            const double d = dram_read3[i];
            const double e = dram_read4[i];
            const double f = dram_read5[i];
            const double g = dram_read6[i];
            const double h = dram_read7[i];
            const double k = dram_read8[i];
            const double l = dram_read9[i];
            const double m = dram_read10[i];
            const double n = dram_read11[i];
            const double o = tsc_cpu_mhz_ratio[i];
            const double tmp0 = a+b+c+d+e+f+g;
            const double tmp1 = h+k+l+m+n;
            metric[i] = (tmp0+tmp1)*64.0/(o*1000.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 2ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    const __m256d v64   = _mm256_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            __m256d a0        = _mm256_loadu_pd(dram_read0+idx0);
            __m256d a1        = _mm256_loadu_pd(dram_read0+idx4);
            __m256d b0        = _mm256_loadu_pd(dram_read1+idx0);
            __m256d b1        = _mm256_loadu_pd(dram_read1+idx4);
            __m256d c0        = _mm256_loadu_pd(dram_read2+idx0);
            __m256d c1        = _mm256_loadu_pd(dram_read2+idx4);
            __m256d d0        = _mm256_loadu_pd(dram_read3+idx0);
            __m256d d1        = _mm256_loadu_pd(dram_read3+idx4);
            __m256d e0        = _mm256_loadu_pd(dram_read4+idx0);
            __m256d e1        = _mm256_loadu_pd(dram_read4+idx4);
            __m256d f0        = _mm256_loadu_pd(dram_read5+idx0);
            __m256d f1        = _mm256_loadu_pd(dram_read5+idx4);
            __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx0);
            __m256d x1        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx4);
            const __m256d a_f0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,_mm256_add_pd(d0,_mm256_add_pd(e0,f0)))));
            const __m256d a_f1= _mm256_add_pd(a1,_mm256_add_pd(b1,_mm256_add_pd(c1,_mm256_add_pd(d1,_mm256_add_pd(e1,f1)))));
            __m256d g0        = _mm256_loadu_pd(dram_read6+idx0);
            __m256d g1        = _mm256_loadu_pd(dram_read6+idx4);
            __m256d h0        = _mm256_loadu_pd(dram_read7+idx0);
            __m256d h1        = _mm256_loadu_pd(dram_read7+idx4);
            __m256d i0        = _mm256_loadu_pd(dram_read8+idx0);
            __m256d i1        = _mm256_loadu_pd(dram_read8+idx4);
            __m256d j0        = _mm256_loadu_pd(dram_read9+idx0);
            __m256d j1        = _mm256_loadu_pd(dram_read9+idx4);
            __m256d k0        = _mm256_loadu_pd(dram_read10+idx0);
            __m256d k1        = _mm256_loadu_pd(dram_read10+idx4);
            __m256d l0        = _mm256_loadu_pd(dram_read11+idx0);
            __m256d l1        = _mm256_loadu_pd(dram_read11+idx4);
            const __m256d g_l0= _mm256_add_pd(g0,_mm256_add_pd(h0,_mm256_add_pd(i0,_mm256_add_pd(j0,_mm256_add_pd(k0,l0)))));
            const __m256d g_l1= _mm256_add_pd(g1,_mm256_add_pd(h1,_mm256_add_pd(i1,_mm256_add_pd(j1,_mm256_add_pd(k1,l1)))));
            const __m256d tmp0= _mm256_add_pd(a_f0,g_l0);
            const __m256d tmp1= _mm256_add_pd(a_f1,g_l1);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(tmp1,v64),_mm256_mul_pd(x1,v1000));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
               
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a0        = _mm256_loadu_pd(dram_read0+i);
        __m256d b0        = _mm256_loadu_pd(dram_read1+i);
        __m256d c0        = _mm256_loadu_pd(dram_read2+i);
        __m256d d0        = _mm256_loadu_pd(dram_read3+i);
        __m256d e0        = _mm256_loadu_pd(dram_read4+i);
        __m256d f0        = _mm256_loadu_pd(dram_read5+i);
        __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+i);
        const __m256d a_f0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,_mm256_add_pd(d0,_mm256_add_pd(e0,f0)))));
        __m256d g0        = _mm256_loadu_pd(dram_read6+i);
        __m256d h0        = _mm256_loadu_pd(dram_read7+i);
        __m256d i0        = _mm256_loadu_pd(dram_read8+i);
        __m256d j0        = _mm256_loadu_pd(dram_read9+i);
        __m256d k0        = _mm256_loadu_pd(dram_read10+i);
        __m256d l0        = _mm256_loadu_pd(dram_read11+i);
        const __m256d g_l0= _mm256_add_pd(g0,_mm256_add_pd(h0,_mm256_add_pd(i0,_mm256_add_pd(j0,_mm256_add_pd(k0,l0)))));
        const __m256d tmp0= _mm256_add_pd(a_f0,g_l0);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a0_tail        = _mm256_maskz_loadu_pd(mask,dram_read0+i);
        __m256d b0_tail        = _mm256_maskz_loadu_pd(mask,dram_read1+i);
        __m256d c0_tail        = _mm256_maskz_loadu_pd(mask,dram_read2+i);
        __m256d d0_tail        = _mm256_maskz_loadu_pd(mask,dram_read3+i);
        __m256d e0_tail        = _mm256_maskz_loadu_pd(mask,dram_read4+i);
        __m256d f0_tail        = _mm256_maskz_loadu_pd(mask,dram_read5+i);
        __m256d x0_tail        = _mm256_maskz_loadu_pd(mask,tsc_cpu_mhz_ratio+i);
        const __m256d a_f0_tail= _mm256_add_pd(a0_tail,_mm256_add_pd(b0_tail,_mm256_add_pd(c0_tail,_mm256_add_pd(d0_tail,_mm256_add_pd(e0_tail,f0_tail)))));
        __m256d g0_tail        = _mm256_maskz_loadu_pd(mask,dram_read6+i);
        __m256d h0_tail        = _mm256_maskz_loadu_pd(mask,dram_read7+i);
        __m256d i0_tail        = _mm256_maskz_loadu_pd(mask,dram_read8+i);
        __m256d j0_tail        = _mm256_maskz_loadu_pd(mask,dram_read9+i);
        __m256d k0_tail        = _mm256_maskz_loadu_pd(mask,dram_read10+i);
        __m256d l0_tail        = _mm256_maskz_loadu_pd(mask,dram_read11+i);
        const __m256d g_l0_tail= _mm256_add_pd(g0_tail,_mm256_add_pd(h0_tail,_mm256_add_pd(i0_tail,_mm256_add_pd(j0_tail,_mm256_add_pd(k0_tail,l0_tail)))));
        const __m256d tmp0     = _mm256_add_pd(a_f0_tail,g_l0_tail);
        __m256d rat            = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0_tail,v1000));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintinglocal_dram_write"
Name	"NonPrintinglocal_dram_write"
Expression	"((_local_dram_write0)+(_local_dram_write1)+(_local_dram_write2)+(_local_dram_write3)+(_local_dram_write4)+(_local_dram_write5)+(_local_dram_write6)+(_local_dram_write7)+(_local_dram_write8)+(_local_dram_write9)+(_local_dram_write10)+(_local_dram_write11))*(64)/((NonPrintingElapsedUs_local_dram_write)*(1000))"
Description	""
Child	""
Unit	""
Type	"df"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool local_dram_write_bw_avx(const double * __restrict__ dram_loc_write0, 
                                const double * __restrict__ dram_loc_write1,
                                const double * __restrict__ dram_loc_write2,
                                const double * __restrict__ dram_loc_write3,
                                const double * __restrict__ dram_loc_write4,
                                const double * __restrict__ dram_loc_write5,
                                const double * __restrict__ dram_loc_write6,
                                const double * __restrict__ dram_loc_write7,
                                const double * __restrict__ dram_loc_write8,
                                const double * __restrict__ dram_loc_write9,
                                const double * __restrict__ dram_loc_write10,
                                const double * __restrict__ dram_loc_write11,
                                const double * __restrict__ tsc_cpu_mhz_ratio, /* metric: tsc/cpu_mhz*/
                                double * __restrict__ metric,
                                const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = dram_loc_write0[i];
            const double b = dram_loc_write1[i];
            const double c = dram_loc_write2[i];
            const double d = dram_loc_write3[i];
            const double e = dram_loc_write4[i];
            const double f = dram_loc_write5[i];
            const double g = dram_loc_write6[i];
            const double h = dram_loc_write7[i];
            const double k = dram_loc_write8[i];
            const double l = dram_loc_write9[i];
            const double m = dram_loc_write10[i];
            const double n = dram_loc_write11[i];
            const double o = tsc_cpu_mhz_ratio[i];
            const double tmp0 = a+b+c+d+e+f+g;
            const double tmp1 = h+k+l+m+n;
            metric[i] = (tmp0+tmp1)*64.0/(o*1000.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 2ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    const __m256d v64   = _mm256_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            __m256d a0        = _mm256_loadu_pd(dram_loc_write0+idx0);
            __m256d a1        = _mm256_loadu_pd(dram_loc_write0+idx4);
            __m256d b0        = _mm256_loadu_pd(dram_loc_write1+idx0);
            __m256d b1        = _mm256_loadu_pd(dram_loc_write1+idx4);
            __m256d c0        = _mm256_loadu_pd(dram_loc_write2+idx0);
            __m256d c1        = _mm256_loadu_pd(dram_loc_write2+idx4);
            __m256d d0        = _mm256_loadu_pd(dram_loc_write3+idx0);
            __m256d d1        = _mm256_loadu_pd(dram_loc_write3+idx4);
            __m256d e0        = _mm256_loadu_pd(dram_loc_write4+idx0);
            __m256d e1        = _mm256_loadu_pd(dram_loc_write4+idx4);
            __m256d f0        = _mm256_loadu_pd(dram_loc_write5+idx0);
            __m256d f1        = _mm256_loadu_pd(dram_loc_write5+idx4);
            __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx0);
            __m256d x1        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx4);
            const __m256d a_f0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,_mm256_add_pd(d0,_mm256_add_pd(e0,f0)))));
            const __m256d a_f1= _mm256_add_pd(a1,_mm256_add_pd(b1,_mm256_add_pd(c1,_mm256_add_pd(d1,_mm256_add_pd(e1,f1)))));
            __m256d g0        = _mm256_loadu_pd(dram_loc_write6+idx0);
            __m256d g1        = _mm256_loadu_pd(dram_loc_write6+idx4);
            __m256d h0        = _mm256_loadu_pd(dram_loc_write7+idx0);
            __m256d h1        = _mm256_loadu_pd(dram_loc_write7+idx4);
            __m256d i0        = _mm256_loadu_pd(dram_loc_write8+idx0);
            __m256d i1        = _mm256_loadu_pd(dram_loc_write8+idx4);
            __m256d j0        = _mm256_loadu_pd(dram_loc_write9+idx0);
            __m256d j1        = _mm256_loadu_pd(dram_loc_write9+idx4);
            __m256d k0        = _mm256_loadu_pd(dram_loc_write10+idx0);
            __m256d k1        = _mm256_loadu_pd(dram_loc_write10+idx4);
            __m256d l0        = _mm256_loadu_pd(dram_loc_write11+idx0);
            __m256d l1        = _mm256_loadu_pd(dram_loc_write11+idx4);
            const __m256d g_l0= _mm256_add_pd(g0,_mm256_add_pd(h0,_mm256_add_pd(i0,_mm256_add_pd(j0,_mm256_add_pd(k0,l0)))));
            const __m256d g_l1= _mm256_add_pd(g1,_mm256_add_pd(h1,_mm256_add_pd(i1,_mm256_add_pd(j1,_mm256_add_pd(k1,l1)))));
            const __m256d tmp0= _mm256_add_pd(a_f0,g_l0);
            const __m256d tmp1= _mm256_add_pd(a_f1,g_l1);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(tmp1,v64),_mm256_mul_pd(x1,v1000));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
               
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a0        = _mm256_loadu_pd(dram_loc_write0+i);
        __m256d b0        = _mm256_loadu_pd(dram_loc_write1+i);
        __m256d c0        = _mm256_loadu_pd(dram_loc_write2+i);
        __m256d d0        = _mm256_loadu_pd(dram_loc_write3+i);
        __m256d e0        = _mm256_loadu_pd(dram_loc_write4+i);
        __m256d f0        = _mm256_loadu_pd(dram_loc_write5+i);
        __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+i);
        const __m256d a_f0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,_mm256_add_pd(d0,_mm256_add_pd(e0,f0)))));
        __m256d g0        = _mm256_loadu_pd(dram_loc_write6+i);
        __m256d h0        = _mm256_loadu_pd(dram_loc_write7+i);
        __m256d i0        = _mm256_loadu_pd(dram_loc_write8+i);
        __m256d j0        = _mm256_loadu_pd(dram_loc_write9+i);
        __m256d k0        = _mm256_loadu_pd(dram_loc_write10+i);
        __m256d l0        = _mm256_loadu_pd(dram_loc_write11+i);
        const __m256d g_l0= _mm256_add_pd(g0,_mm256_add_pd(h0,_mm256_add_pd(i0,_mm256_add_pd(j0,_mm256_add_pd(k0,l0)))));
        const __m256d tmp0= _mm256_add_pd(a_f0,g_l0);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write0+i);
        __m256d b0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write1+i);
        __m256d c0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write2+i);
        __m256d d0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write3+i);
        __m256d e0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write4+i);
        __m256d f0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write5+i);
        __m256d x0_tail        = _mm256_maskz_loadu_pd(mask,tsc_cpu_mhz_ratio+i);
        const __m256d a_f0_tail= _mm256_add_pd(a0_tail,_mm256_add_pd(b0_tail,_mm256_add_pd(c0_tail,_mm256_add_pd(d0_tail,_mm256_add_pd(e0_tail,f0_tail)))));
        __m256d g0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write6+i);
        __m256d h0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write7+i);
        __m256d i0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write8+i);
        __m256d j0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write9+i);
        __m256d k0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write10+i);
        __m256d l0_tail        = _mm256_maskz_loadu_pd(mask,dram_loc_write11+i);
        const __m256d g_l0_tail= _mm256_add_pd(g0_tail,_mm256_add_pd(h0_tail,_mm256_add_pd(i0_tail,_mm256_add_pd(j0_tail,_mm256_add_pd(k0_tail,l0_tail)))));
        const __m256d tmp0     = _mm256_add_pd(a_f0_tail,g_l0_tail);
        __m256d rat            = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0_tail,v1000));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintingremote_dram_write"
Name	"NonPrintingremote_dram_write"
Expression	"((_remote_dram_write0)+(_remote_dram_write1)+(_remote_dram_write2)+(_remote_dram_write3)+(_remote_dram_write4)+(_remote_dram_write5)+(_remote_dram_write6)+(_remote_dram_write7)+(_remote_dram_write8)+(_remote_dram_write9)+(_remote_dram_write10)+(_remote_dram_write11))*(64)/((NonPrintingElapsedUs_remote_dram_write)*(1000))"
Description	""
Child	""
Unit	""
Type	"df
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool remote_dram_write_bw_avx(const double * __restrict__ dram_rem_write0, 
                                const double * __restrict__ dram_rem_write1,
                                const double * __restrict__ dram_rem_write2,
                                const double * __restrict__ dram_rem_write3,
                                const double * __restrict__ dram_rem_write4,
                                const double * __restrict__ dram_rem_write5,
                                const double * __restrict__ dram_rem_write6,
                                const double * __restrict__ dram_rem_write7,
                                const double * __restrict__ dram_rem_write8,
                                const double * __restrict__ dram_rem_write9,
                                const double * __restrict__ dram_rem_write10,
                                const double * __restrict__ dram_rem_write11,
                                const double * __restrict__ tsc_cpu_mhz_ratio, /* metric: tsc/cpu_mhz*/
                                double * __restrict__ metric,
                                const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = dram_rem_write0[i];
            const double b = dram_rem_write1[i];
            const double c = dram_rem_write2[i];
            const double d = dram_rem_write3[i];
            const double e = dram_rem_write4[i];
            const double f = dram_rem_write5[i];
            const double g = dram_rem_write6[i];
            const double h = dram_rem_write7[i];
            const double k = dram_rem_write8[i];
            const double l = dram_rem_write9[i];
            const double m = dram_rem_write10[i];
            const double n = dram_rem_write11[i];
            const double o = tsc_cpu_mhz_ratio[i];
            const double tmp0 = a+b+c+d+e+f+g;
            const double tmp1 = h+k+l+m+n;
            metric[i] = (tmp0+tmp1)*64.0/(o*1000.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 2ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    const __m256d v64   = _mm256_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            __m256d a0        = _mm256_loadu_pd(dram_rem_write0+idx0);
            __m256d a1        = _mm256_loadu_pd(dram_rem_write0+idx4);
            __m256d b0        = _mm256_loadu_pd(dram_rem_write1+idx0);
            __m256d b1        = _mm256_loadu_pd(dram_rem_write1+idx4);
            __m256d c0        = _mm256_loadu_pd(dram_rem_write2+idx0);
            __m256d c1        = _mm256_loadu_pd(dram_rem_write2+idx4);
            __m256d d0        = _mm256_loadu_pd(dram_rem_write3+idx0);
            __m256d d1        = _mm256_loadu_pd(dram_rem_write3+idx4);
            __m256d e0        = _mm256_loadu_pd(dram_rem_write4+idx0);
            __m256d e1        = _mm256_loadu_pd(dram_rem_write4+idx4);
            __m256d f0        = _mm256_loadu_pd(dram_rem_write5+idx0);
            __m256d f1        = _mm256_loadu_pd(dram_rem_write5+idx4);
            __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx0);
            __m256d x1        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx4);
            const __m256d a_f0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,_mm256_add_pd(d0,_mm256_add_pd(e0,f0)))));
            const __m256d a_f1= _mm256_add_pd(a1,_mm256_add_pd(b1,_mm256_add_pd(c1,_mm256_add_pd(d1,_mm256_add_pd(e1,f1)))));
            __m256d g0        = _mm256_loadu_pd(dram_rem_write6+idx0);
            __m256d g1        = _mm256_loadu_pd(dram_rem_write6+idx4);
            __m256d h0        = _mm256_loadu_pd(dram_rem_write7+idx0);
            __m256d h1        = _mm256_loadu_pd(dram_rem_write7+idx4);
            __m256d i0        = _mm256_loadu_pd(dram_rem_write8+idx0);
            __m256d i1        = _mm256_loadu_pd(dram_rem_write8+idx4);
            __m256d j0        = _mm256_loadu_pd(dram_rem_write9+idx0);
            __m256d j1        = _mm256_loadu_pd(dram_rem_write9+idx4);
            __m256d k0        = _mm256_loadu_pd(dram_rem_write10+idx0);
            __m256d k1        = _mm256_loadu_pd(dram_rem_write10+idx4);
            __m256d l0        = _mm256_loadu_pd(dram_rem_write11+idx0);
            __m256d l1        = _mm256_loadu_pd(dram_rem_write11+idx4);
            const __m256d g_l0= _mm256_add_pd(g0,_mm256_add_pd(h0,_mm256_add_pd(i0,_mm256_add_pd(j0,_mm256_add_pd(k0,l0)))));
            const __m256d g_l1= _mm256_add_pd(g1,_mm256_add_pd(h1,_mm256_add_pd(i1,_mm256_add_pd(j1,_mm256_add_pd(k1,l1)))));
            const __m256d tmp0= _mm256_add_pd(a_f0,g_l0);
            const __m256d tmp1= _mm256_add_pd(a_f1,g_l1);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(tmp1,v64),_mm256_mul_pd(x1,v1000));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
               
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a0        = _mm256_loadu_pd(dram_rem_write0+i);
        __m256d b0        = _mm256_loadu_pd(dram_rem_write1+i);
        __m256d c0        = _mm256_loadu_pd(dram_rem_write2+i);
        __m256d d0        = _mm256_loadu_pd(dram_rem_write3+i);
        __m256d e0        = _mm256_loadu_pd(dram_rem_write4+i);
        __m256d f0        = _mm256_loadu_pd(dram_rem_write5+i);
        __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+i);
        const __m256d a_f0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,_mm256_add_pd(d0,_mm256_add_pd(e0,f0)))));
        __m256d g0        = _mm256_loadu_pd(dram_rem_write6+i);
        __m256d h0        = _mm256_loadu_pd(dram_rem_write7+i);
        __m256d i0        = _mm256_loadu_pd(dram_rem_write8+i);
        __m256d j0        = _mm256_loadu_pd(dram_rem_write9+i);
        __m256d k0        = _mm256_loadu_pd(dram_rem_write10+i);
        __m256d l0        = _mm256_loadu_pd(dram_rem_write11+i);
        const __m256d g_l0= _mm256_add_pd(g0,_mm256_add_pd(h0,_mm256_add_pd(i0,_mm256_add_pd(j0,_mm256_add_pd(k0,l0)))));
        const __m256d tmp0= _mm256_add_pd(a_f0,g_l0);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write0+i);
        __m256d b0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write1+i);
        __m256d c0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write2+i);
        __m256d d0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write3+i);
        __m256d e0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write4+i);
        __m256d f0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write5+i);
        __m256d x0_tail        = _mm256_maskz_loadu_pd(mask,tsc_cpu_mhz_ratio+i);
        const __m256d a_f0_tail= _mm256_add_pd(a0_tail,_mm256_add_pd(b0_tail,_mm256_add_pd(c0_tail,_mm256_add_pd(d0_tail,_mm256_add_pd(e0_tail,f0_tail)))));
        __m256d g0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write6+i);
        __m256d h0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write7+i);
        __m256d i0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write8+i);
        __m256d j0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write9+i);
        __m256d k0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write10+i);
        __m256d l0_tail        = _mm256_maskz_loadu_pd(mask,dram_rem_write11+i);
        const __m256d g_l0_tail= _mm256_add_pd(g0_tail,_mm256_add_pd(h0_tail,_mm256_add_pd(i0_tail,_mm256_add_pd(j0_tail,_mm256_add_pd(k0_tail,l0_tail)))));
        const __m256d tmp0     = _mm256_add_pd(a_f0_tail,g_l0_tail);
        __m256d rat            = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0_tail,v1000));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintinglocal_io_read"
Name	"NonPrintinglocal_io_read"
Expression	"((_io_bw_local_read0)+(_io_bw_local_read1)+(_io_bw_local_read2)+(_io_bw_local_read3)+(_io_bw_local_read4)+(_io_bw_local_read5)+(_io_bw_local_read6)+(_io_bw_local_read7))*(64)/((NonPrintingElapsedUs_io_bw_local)*(1000))"
Description	""
Child	""
Unit	""
Type	"df"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool io_local_read_bw_avx(const double * __restrict__ io_local_read0, 
                             const double * __restrict__ io_local_read1,
                             const double * __restrict__ io_local_read2,
                             const double * __restrict__ io_local_read3,
                             const double * __restrict__ io_local_read4,
                             const double * __restrict__ io_local_read5,
                             const double * __restrict__ io_local_read6,
                             const double * __restrict__ io_local_read7,
                             const double * __restrict__ tsc_cpu_mhz_ratio, /* metric: tsc/cpu_mhz*/
                             double * __restrict__ metric,
                             const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = io_local_read0[i];
            const double b = io_local_read1[i];
            const double c = io_local_read2[i];
            const double d = io_local_read3[i];
            const double e = io_local_read4[i];
            const double f = io_local_read5[i];
            const double g = io_local_read6[i];
            const double h = io_local_read7[i];
            const double x = tsc_cpu_mhz_ratio[i];
            const double tmp = a+b+c+d+e+f+g+h;
            metric[i] = (tmp*64.0)/(x*1000.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 2ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    const __m256d v64   = _mm256_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            __m256d a0        = _mm256_loadu_pd(io_local_read0+idx0);
            __m256d a1        = _mm256_loadu_pd(io_local_read0+idx4);
            __m256d b0        = _mm256_loadu_pd(io_local_read1+idx0);
            __m256d b1        = _mm256_loadu_pd(io_local_read1+idx4);
            __m256d c0        = _mm256_loadu_pd(io_local_read2+idx0);
            __m256d c1        = _mm256_loadu_pd(io_local_read2+idx4);
            __m256d d0        = _mm256_loadu_pd(io_local_read3+idx0);
            __m256d d1        = _mm256_loadu_pd(io_local_read3+idx4);
            const __m256d a_d0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,d0)));
            const __m256d a_d1= _mm256_add_pd(a1,_mm256_add_pd(b1,_mm256_add_pd(c1,d1)));
            __m256d e0        = _mm256_loadu_pd(io_local_read4+idx0);
            __m256d e1        = _mm256_loadu_pd(io_local_read4+idx4);
            __m256d f0        = _mm256_loadu_pd(io_local_read5+idx0);
            __m256d f1        = _mm256_loadu_pd(io_local_read5+idx4);
            __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx0);
            __m256d x1        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx4);
            __m256d g0        = _mm256_loadu_pd(io_local_read6+idx0);
            __m256d g1        = _mm256_loadu_pd(io_local_read6+idx4);
            __m256d h0        = _mm256_loadu_pd(io_local_read7+idx0);
            __m256d h1        = _mm256_loadu_pd(io_local_read7+idx4);
            const __m256d e_h0= _mm256_add_pd(e0,_mm256_add_pd(f0,_mm256_add_pd(g0,h0)));
            const __m256d e_h1= _mm256_add_pd(e1,_mm256_add_pd(f1,_mm256_add_pd(g1,h1)));
            const __m256d tmp0= _mm256_add_pd(a_d0,e_h0);
            const __m256d tmp1= _mm256_add_pd(a_d1,e_h1);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(tmp1,v64),_mm256_mul_pd(x1,v1000));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
               
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a0        = _mm256_loadu_pd(io_local_read0+i);
        __m256d b0        = _mm256_loadu_pd(io_local_read1+i);
        __m256d c0        = _mm256_loadu_pd(io_local_read2+i);
        __m256d d0        = _mm256_loadu_pd(io_local_read3+i);
        const __m256d a_d0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,d0)));
        __m256d e0        = _mm256_loadu_pd(io_local_read4+i);
        __m256d f0        = _mm256_loadu_pd(io_local_read5+i);
        __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+i);
        __m256d g0        = _mm256_loadu_pd(io_local_read6+i);
        __m256d h0        = _mm256_loadu_pd(io_local_read7+i);
        const __m256d e_h0= _mm256_add_pd(e0,_mm256_add_pd(f0,_mm256_add_pd(g0,h0)));
        const __m256d tmp0= _mm256_add_pd(a_d0,e_h0);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a0_tail        = _mm256_maskz_loadu_pd(mask,io_local_read0+i);
        __m256d b0_tail        = _mm256_maskz_loadu_pd(mask,io_local_read1+i);
        __m256d c0_tail        = _mm256_maskz_loadu_pd(mask,io_local_read2+i);
        __m256d d0_tail        = _mm256_maskz_loadu_pd(mask,io_local_read3+i);
        const __m256d a_d0_tail= _mm256_add_pd(a0_tail,_mm256_add_pd(b0_tail,_mm256_add_pd(c0_tail,d0_tail)));
        __m256d e0_tail        = _mm256_maskz_loadu_pd(mask,io_local_read4+i);
        __m256d f0_tail        = _mm256_maskz_loadu_pd(mask,io_local_read5+i);
        __m256d x0_tail        = _mm256_maskz_loadu_pd(mask,tsc_cpu_mhz_ratio+i);
        __m256d g0_tail        = _mm256_maskz_loadu_pd(mask,io_local_read6+i);
        __m256d h0_tail        = _mm256_maskz_loadu_pd(mask,io_local_read7+i);
        const __m256d e_h0_tail= _mm256_add_pd(e0_tail,_mm256_add_pd(f0_tail,_mm256_add_pd(g0_tail,h0_tail)));
        const __m256d tmp0     = _mm256_add_pd(a_d0_tail,e_h0_tail);
        __m256d rat            = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0_tail,v1000));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintinglocal_io_write"
Name	"NonPrintinglocal_io_write"
Expression	"((_io_bw_local_write0)+(_io_bw_local_write1)+(_io_bw_local_write2)+(_io_bw_local_write3)+(_io_bw_local_write4)+(_io_bw_local_write5)+(_io_bw_local_write6)+(_io_bw_local_write7))*(64)/((NonPrintingElapsedUs_io_bw_local)*(1000))"
Description	""
Child	""
Unit	""
Type	"df"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool io_local_write_bw_avx(const double * __restrict__ io_local_write0, 
                              const double * __restrict__ io_local_write1,
                              const double * __restrict__ io_local_write2,
                              const double * __restrict__ io_local_write3,
                              const double * __restrict__ io_local_write4,
                              const double * __restrict__ io_local_write5,
                              const double * __restrict__ io_local_write6,
                              const double * __restrict__ io_local_write7,
                              const double * __restrict__ tsc_cpu_mhz_ratio, /* metric: tsc/cpu_mhz*/
                              double * __restrict__ metric,
                              const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = io_local_write0[i];
            const double b = io_local_write1[i];
            const double c = io_local_write2[i];
            const double d = io_local_write3[i];
            const double e = io_local_write4[i];
            const double f = io_local_write5[i];
            const double g = io_local_write6[i];
            const double h = io_local_write7[i];
            const double x = tsc_cpu_mhz_ratio[i];
            const double tmp = a+b+c+d+e+f+g+h;
            metric[i] = (tmp*64.0)/(x*1000.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 2ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    const __m256d v64   = _mm256_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            __m256d a0        = _mm256_loadu_pd(io_local_write0+idx0);
            __m256d a1        = _mm256_loadu_pd(io_local_write0+idx4);
            __m256d b0        = _mm256_loadu_pd(io_local_write1+idx0);
            __m256d b1        = _mm256_loadu_pd(io_local_write1+idx4);
            __m256d c0        = _mm256_loadu_pd(io_local_write2+idx0);
            __m256d c1        = _mm256_loadu_pd(io_local_write2+idx4);
            __m256d d0        = _mm256_loadu_pd(io_local_write3+idx0);
            __m256d d1        = _mm256_loadu_pd(io_local_write3+idx4);
            const __m256d a_d0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,d0)));
            const __m256d a_d1= _mm256_add_pd(a1,_mm256_add_pd(b1,_mm256_add_pd(c1,d1)));
            __m256d e0        = _mm256_loadu_pd(io_local_write4+idx0);
            __m256d e1        = _mm256_loadu_pd(io_local_write4+idx4);
            __m256d f0        = _mm256_loadu_pd(io_local_write5+idx0);
            __m256d f1        = _mm256_loadu_pd(io_local_write5+idx4);
            __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx0);
            __m256d x1        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx4);
            __m256d g0        = _mm256_loadu_pd(io_local_write6+idx0);
            __m256d g1        = _mm256_loadu_pd(io_local_write6+idx4);
            __m256d h0        = _mm256_loadu_pd(io_local_write7+idx0);
            __m256d h1        = _mm256_loadu_pd(io_local_write7+idx4);
            const __m256d e_h0= _mm256_add_pd(e0,_mm256_add_pd(f0,_mm256_add_pd(g0,h0)));
            const __m256d e_h1= _mm256_add_pd(e1,_mm256_add_pd(f1,_mm256_add_pd(g1,h1)));
            const __m256d tmp0= _mm256_add_pd(a_d0,e_h0);
            const __m256d tmp1= _mm256_add_pd(a_d1,e_h1);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(tmp1,v64),_mm256_mul_pd(x1,v1000));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
               
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a0        = _mm256_loadu_pd(io_local_write0+i);
        __m256d b0        = _mm256_loadu_pd(io_local_write1+i);
        __m256d c0        = _mm256_loadu_pd(io_local_write2+i);
        __m256d d0        = _mm256_loadu_pd(io_local_write3+i);
        const __m256d a_d0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,d0)));
        __m256d e0        = _mm256_loadu_pd(io_local_write4+i);
        __m256d f0        = _mm256_loadu_pd(io_local_write5+i);
        __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+i);
        __m256d g0        = _mm256_loadu_pd(io_local_write6+i);
        __m256d h0        = _mm256_loadu_pd(io_local_write7+i);
        const __m256d e_h0= _mm256_add_pd(e0,_mm256_add_pd(f0,_mm256_add_pd(g0,h0)));
        const __m256d tmp0= _mm256_add_pd(a_d0,e_h0);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a0_tail        = _mm256_maskz_loadu_pd(mask,io_local_write0+i);
        __m256d b0_tail        = _mm256_maskz_loadu_pd(mask,io_local_write1+i);
        __m256d c0_tail        = _mm256_maskz_loadu_pd(mask,io_local_write2+i);
        __m256d d0_tail        = _mm256_maskz_loadu_pd(mask,io_local_write3+i);
        const __m256d a_d0_tail= _mm256_add_pd(a0_tail,_mm256_add_pd(b0_tail,_mm256_add_pd(c0_tail,d0_tail)));
        __m256d e0_tail        = _mm256_maskz_loadu_pd(mask,io_local_write4+i);
        __m256d f0_tail        = _mm256_maskz_loadu_pd(mask,io_local_write5+i);
        __m256d x0_tail        = _mm256_maskz_loadu_pd(mask,tsc_cpu_mhz_ratio+i);
        __m256d g0_tail        = _mm256_maskz_loadu_pd(mask,io_local_write6+i);
        __m256d h0_tail        = _mm256_maskz_loadu_pd(mask,io_local_write7+i);
        const __m256d e_h0_tail= _mm256_add_pd(e0_tail,_mm256_add_pd(f0_tail,_mm256_add_pd(g0_tail,h0_tail)));
        const __m256d tmp0     = _mm256_add_pd(a_d0_tail,e_h0_tail);
        __m256d rat            = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0_tail,v1000));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintingremote_io_read"
Name	"NonPrintingremote_io_read"
Expression	"((_io_bw_remote_read0)+(_io_bw_remote_read1)+(_io_bw_remote_read2)+(_io_bw_remote_read3)+(_io_bw_remote_read4)+(_io_bw_remote_read5)+(_io_bw_remote_read6)+(_io_bw_remote_read7))*(64)/((NonPrintingElapsedUs_io_bw_remote)*(1000))"
Description	""
Child	""
Unit	""
Type	"df"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool io_remote_read_bw_avx(const double * __restrict__ io_remote_read0, 
                              const double * __restrict__ io_remote_read1,
                              const double * __restrict__ io_remote_read2,
                              const double * __restrict__ io_remote_read3,
                              const double * __restrict__ io_remote_read4,
                              const double * __restrict__ io_remote_read5,
                              const double * __restrict__ io_remote_read6,
                              const double * __restrict__ io_remote_read7,
                              const double * __restrict__ tsc_cpu_mhz_ratio, /* metric: tsc/cpu_mhz*/
                              double * __restrict__ metric,
                              const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = io_remote_read0[i];
            const double b = io_remote_read1[i];
            const double c = io_remote_read2[i];
            const double d = io_remote_read3[i];
            const double e = io_remote_read4[i];
            const double f = io_remote_read5[i];
            const double g = io_remote_read6[i];
            const double h = io_remote_read7[i];
            const double x = tsc_cpu_mhz_ratio[i];
            const double tmp = a+b+c+d+e+f+g+h;
            metric[i] = (tmp*64.0)/(x*1000.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 2ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    const __m256d v64   = _mm256_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            __m256d a0        = _mm256_loadu_pd(io_remote_read0+idx0);
            __m256d a1        = _mm256_loadu_pd(io_remote_read0+idx4);
            __m256d b0        = _mm256_loadu_pd(io_remote_read1+idx0);
            __m256d b1        = _mm256_loadu_pd(io_remote_read1+idx4);
            __m256d c0        = _mm256_loadu_pd(io_remote_read2+idx0);
            __m256d c1        = _mm256_loadu_pd(io_remote_read2+idx4);
            __m256d d0        = _mm256_loadu_pd(io_remote_read3+idx0);
            __m256d d1        = _mm256_loadu_pd(io_remote_read3+idx4);
            const __m256d a_d0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,d0)));
            const __m256d a_d1= _mm256_add_pd(a1,_mm256_add_pd(b1,_mm256_add_pd(c1,d1)));
            __m256d e0        = _mm256_loadu_pd(io_remote_read4+idx0);
            __m256d e1        = _mm256_loadu_pd(io_remote_read4+idx4);
            __m256d f0        = _mm256_loadu_pd(io_remote_read5+idx0);
            __m256d f1        = _mm256_loadu_pd(io_remote_read5+idx4);
            __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx0);
            __m256d x1        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx4);
            __m256d g0        = _mm256_loadu_pd(io_remote_read6+idx0);
            __m256d g1        = _mm256_loadu_pd(io_remote_read6+idx4);
            __m256d h0        = _mm256_loadu_pd(io_remote_read7+idx0);
            __m256d h1        = _mm256_loadu_pd(io_remote_read7+idx4);
            const __m256d e_h0= _mm256_add_pd(e0,_mm256_add_pd(f0,_mm256_add_pd(g0,h0)));
            const __m256d e_h1= _mm256_add_pd(e1,_mm256_add_pd(f1,_mm256_add_pd(g1,h1)));
            const __m256d tmp0= _mm256_add_pd(a_d0,e_h0);
            const __m256d tmp1= _mm256_add_pd(a_d1,e_h1);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(tmp1,v64),_mm256_mul_pd(x1,v1000));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
               
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a0        = _mm256_loadu_pd(io_remote_read0+i);
        __m256d b0        = _mm256_loadu_pd(io_remote_read1+i);
        __m256d c0        = _mm256_loadu_pd(io_remote_read2+i);
        __m256d d0        = _mm256_loadu_pd(io_remote_read3+i);
        const __m256d a_d0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,d0)));
        __m256d e0        = _mm256_loadu_pd(io_remote_read4+i);
        __m256d f0        = _mm256_loadu_pd(io_remote_read5+i);
        __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+i);
        __m256d g0        = _mm256_loadu_pd(io_remote_read6+i);
        __m256d h0        = _mm256_loadu_pd(io_remote_read7+i);
        const __m256d e_h0= _mm256_add_pd(e0,_mm256_add_pd(f0,_mm256_add_pd(g0,h0)));
        const __m256d tmp0= _mm256_add_pd(a_d0,e_h0);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_read0+i);
        __m256d b0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_read1+i);
        __m256d c0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_read2+i);
        __m256d d0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_read3+i);
        const __m256d a_d0_tail= _mm256_add_pd(a0_tail,_mm256_add_pd(b0_tail,_mm256_add_pd(c0_tail,d0_tail)));
        __m256d e0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_read4+i);
        __m256d f0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_read5+i);
        __m256d x0_tail        = _mm256_maskz_loadu_pd(mask,tsc_cpu_mhz_ratio+i);
        __m256d g0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_read6+i);
        __m256d h0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_read7+i);
        const __m256d e_h0_tail= _mm256_add_pd(e0_tail,_mm256_add_pd(f0_tail,_mm256_add_pd(g0_tail,h0_tail)));
        const __m256d tmp0     = _mm256_add_pd(a_d0_tail,e_h0_tail);
        __m256d rat            = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0_tail,v1000));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"NonPrintingremote_io_write"
Name	"NonPrintingremote_io_write"
Expression	"((_io_bw_remote_write0)+(_io_bw_remote_write1)+(_io_bw_remote_write2)+(_io_bw_remote_write3)+(_io_bw_remote_write4)+(_io_bw_remote_write5)+(_io_bw_remote_write6)+(_io_bw_remote_write7))*(64)/((NonPrintingElapsedUs_io_bw_remote)*(1000))"
Description	""
Child	""
Unit	""
Type	"df"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool io_remote_write_bw_avx(const double * __restrict__ io_remote_write0, 
                              const double * __restrict__ io_remote_write1,
                              const double * __restrict__ io_remote_write2,
                              const double * __restrict__ io_remote_write3,
                              const double * __restrict__ io_remote_write4,
                              const double * __restrict__ io_remote_write5,
                              const double * __restrict__ io_remote_write6,
                              const double * __restrict__ io_remote_write7,
                              const double * __restrict__ tsc_cpu_mhz_ratio, /* metric: tsc/cpu_mhz*/
                              double * __restrict__ metric,
                              const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = io_remote_write0[i];
            const double b = io_remote_write1[i];
            const double c = io_remote_write2[i];
            const double d = io_remote_write3[i];
            const double e = io_remote_write4[i];
            const double f = io_remote_write5[i];
            const double g = io_remote_write6[i];
            const double h = io_remote_write7[i];
            const double x = tsc_cpu_mhz_ratio[i];
            const double tmp = a+b+c+d+e+f+g+h;
            metric[i] = (tmp*64.0)/(x*1000.0);
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 2ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    const __m256d v64   = _mm256_set1_pd(64.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            __m256d a0        = _mm256_loadu_pd(io_remote_write0+idx0);
            __m256d a1        = _mm256_loadu_pd(io_remote_write0+idx4);
            __m256d b0        = _mm256_loadu_pd(io_remote_write1+idx0);
            __m256d b1        = _mm256_loadu_pd(io_remote_write1+idx4);
            __m256d c0        = _mm256_loadu_pd(io_remote_write2+idx0);
            __m256d c1        = _mm256_loadu_pd(io_remote_write2+idx4);
            __m256d d0        = _mm256_loadu_pd(io_remote_write3+idx0);
            __m256d d1        = _mm256_loadu_pd(io_remote_write3+idx4);
            const __m256d a_d0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,d0)));
            const __m256d a_d1= _mm256_add_pd(a1,_mm256_add_pd(b1,_mm256_add_pd(c1,d1)));
            __m256d e0        = _mm256_loadu_pd(io_remote_write4+idx0);
            __m256d e1        = _mm256_loadu_pd(io_remote_write4+idx4);
            __m256d f0        = _mm256_loadu_pd(io_remote_write5+idx0);
            __m256d f1        = _mm256_loadu_pd(io_remote_write5+idx4);
            __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx0);
            __m256d x1        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+idx4);
            __m256d g0        = _mm256_loadu_pd(io_remote_write6+idx0);
            __m256d g1        = _mm256_loadu_pd(io_remote_write6+idx4);
            __m256d h0        = _mm256_loadu_pd(io_remote_write7+idx0);
            __m256d h1        = _mm256_loadu_pd(io_remote_write7+idx4);
            const __m256d e_h0= _mm256_add_pd(e0,_mm256_add_pd(f0,_mm256_add_pd(g0,h0)));
            const __m256d e_h1= _mm256_add_pd(e1,_mm256_add_pd(f1,_mm256_add_pd(g1,h1)));
            const __m256d tmp0= _mm256_add_pd(a_d0,e_h0);
            const __m256d tmp1= _mm256_add_pd(a_d1,e_h1);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(tmp1,v64),_mm256_mul_pd(x1,v1000));
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
               
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a0        = _mm256_loadu_pd(io_remote_write0+i);
        __m256d b0        = _mm256_loadu_pd(io_remote_write1+i);
        __m256d c0        = _mm256_loadu_pd(io_remote_write2+i);
        __m256d d0        = _mm256_loadu_pd(io_remote_write3+i);
        const __m256d a_d0= _mm256_add_pd(a0,_mm256_add_pd(b0,_mm256_add_pd(c0,d0)));
        __m256d e0        = _mm256_loadu_pd(io_remote_write4+i);
        __m256d f0        = _mm256_loadu_pd(io_remote_write5+i);
        __m256d x0        = _mm256_loadu_pd(tsc_cpu_mhz_ratio+i);
        __m256d g0        = _mm256_loadu_pd(io_remote_write6+i);
        __m256d h0        = _mm256_loadu_pd(io_remote_write7+i);
        const __m256d e_h0= _mm256_add_pd(e0,_mm256_add_pd(f0,_mm256_add_pd(g0,h0)));
        const __m256d tmp0= _mm256_add_pd(a_d0,e_h0);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0,v1000));
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_write0+i);
        __m256d b0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_write1+i);
        __m256d c0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_write2+i);
        __m256d d0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_write3+i);
        const __m256d a_d0_tail= _mm256_add_pd(a0_tail,_mm256_add_pd(b0_tail,_mm256_add_pd(c0_tail,d0_tail)));
        __m256d e0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_write4+i);
        __m256d f0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_write5+i);
        __m256d x0_tail        = _mm256_maskz_loadu_pd(mask,tsc_cpu_mhz_ratio+i);
        __m256d g0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_write6+i);
        __m256d h0_tail        = _mm256_maskz_loadu_pd(mask,io_remote_write7+i);
        const __m256d e_h0_tail= _mm256_add_pd(e0_tail,_mm256_add_pd(f0_tail,_mm256_add_pd(g0_tail,h0_tail)));
        const __m256d tmp0     = _mm256_add_pd(a_d0_tail,e_h0_tail);
        __m256d rat            = _mm256_div_pd(_mm256_mul_pd(tmp0,v64),_mm256_mul_pd(x0_tail,v1000));
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L3OaL3AccessesPT0I"
Name	"L3 Cacheable accesses PTI T0"
Expression	"((l3_lookup_state.l3_lookup_mask.all_coherent_accesses_to_l3_l3_oa_accessed_l3)*(1000))/(OsUserInst)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L3_cacheble_accesses_avx( const double * __restrict__ all_coherent_accesses_to_l3_l3_oa_accessed_l3, 
                                  const double * __restrict__ os_user_inst,
                                  double * __restrict__ metric,
                                  const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = all_coherent_accesses_to_l3_l3_oa_accessed_l3[i];
            const double b = os_user_inst[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx0);
            __m256d a1        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx4);
            __m256d a2        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx8);
            __m256d a3        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx12);
            __m256d b0        = _mm256_loadu_pd(os_user_inst+idx0);
            __m256d b1        = _mm256_loadu_pd(os_user_inst+idx4);
            __m256d b2        = _mm256_loadu_pd(os_user_inst+idx8);
            __m256d b3        = _mm256_loadu_pd(os_user_inst+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+i);
        __m256d b   = _mm256_loadu_pd(os_user_inst+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,all_coherent_accesses_to_l3_l3_oa_accessed_l3+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,os_user_inst+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L3OaL3Hits"
Name	".... L3 hits"
Expression	"((l3_lookup_state.l3_lookup_mask.l3_hit_l3_oa_hit_l3)*(1000))/(aperf)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L3_hits_avx( const double * __restrict__ l3_hit_l3_oa_hit_l3, 
                     const double * __restrict__ aperf,
                     double * __restrict__ metric,
                     const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_hit_l3_oa_hit_l3[i];
            const double b = aperf[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+idx0);
            __m256d a1        = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+idx4);
            __m256d a2        = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+idx8);
            __m256d a3        = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+idx12);
            __m256d b0        = _mm256_loadu_pd(aperf+idx0);
            __m256d b1        = _mm256_loadu_pd(aperf+idx4);
            __m256d b2        = _mm256_loadu_pd(aperf+idx8);
            __m256d b3        = _mm256_loadu_pd(aperf+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+i);
        __m256d b   = _mm256_loadu_pd(aperf+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l3_hit_l3_oa_hit_l3+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L3OaMissedL3"
Name	".... L3 miss"
Expression	"((l3_lookup_state.l3_lookup_mask.l3_miss_l3_oa_missed_l3)*(1000))/(aperf)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L3_misses_avx( const double * __restrict__ l3_miss_l3_oa_missed_l3, 
                     const double * __restrict__ aperf,
                     double * __restrict__ metric,
                     const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_miss_l3_oa_missed_l3[i];
            const double b = aperf[i];
            metric[i] = a*1000.0/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+idx0);
            __m256d a1        = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+idx4);
            __m256d a2        = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+idx8);
            __m256d a3        = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+idx12);
            __m256d b0        = _mm256_loadu_pd(aperf+idx0);
            __m256d b1        = _mm256_loadu_pd(aperf+idx4);
            __m256d b2        = _mm256_loadu_pd(aperf+idx8);
            __m256d b3        = _mm256_loadu_pd(aperf+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+i);
        __m256d b   = _mm256_loadu_pd(aperf+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l3_miss_l3_oa_missed_l3+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,aperf+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L3OaL3HitsPct"
Name	".... L3 hits %"
Expression	"((l3_lookup_state.l3_lookup_mask.l3_hit_l3_oa_hit_l3)*(100))/(l3_lookup_state.l3_lookup_mask.all_coherent_accesses_to_l3_l3_oa_accessed_l3)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L3_hits_percent_avx( const double * __restrict__ l3_hit_l3_oa_hit_l3, 
                     const double * __restrict__ all_coherent_accesses_to_l3_l3_oa_accessed_l3,
                     double * __restrict__ metric,
                     const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_hit_l3_oa_hit_l3[i];
            const double b = all_coherent_accesses_to_l3_l3_oa_accessed_l3[i];
            metric[i] = (a*100.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+idx0);
            __m256d a1        = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+idx4);
            __m256d a2        = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+idx8);
            __m256d a3        = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+idx12);
            __m256d b0        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx0);
            __m256d b1        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx4);
            __m256d b2        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx8);
            __m256d b3        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l3_hit_l3_oa_hit_l3+i);
        __m256d b   = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l3_hit_l3_oa_hit_l3+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,all_coherent_accesses_to_l3_l3_oa_accessed_l3+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"L3OaMissedL3Pct"
Name	".... L3 miss %"
Expression	"((l3_lookup_state.l3_lookup_mask.l3_miss_l3_oa_missed_l3)*(100))/(l3_lookup_state.l3_lookup_mask.all_coherent_accesses_to_l3_l3_oa_accessed_l3)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L3_miss_percent_avx( const double * __restrict__ l3_miss_l3_oa_missed_l3, 
                     const double * __restrict__ all_coherent_accesses_to_l3_l3_oa_accessed_l3,
                     double * __restrict__ metric,
                     const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_miss_l3_oa_missed_l3[i];
            const double b = all_coherent_accesses_to_l3_l3_oa_accessed_l3[i];
            metric[i] = (a*100.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v100 = _mm256_set1_pd(100.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+idx0);
            __m256d a1        = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+idx4);
            __m256d a2        = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+idx8);
            __m256d a3        = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+idx12);
            __m256d b0        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx0);
            __m256d b1        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx4);
            __m256d b2        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx8);
            __m256d b3        = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v100),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v100),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v100),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v100),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l3_miss_l3_oa_missed_l3+i);
        __m256d b   = _mm256_loadu_pd(all_coherent_accesses_to_l3_l3_oa_accessed_l3+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v100),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l3_miss_l3_oa_missed_l3+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,all_coherent_accesses_to_l3_l3_oa_accessed_l3+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v100),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"XIFillLatSrc5_Req_AllNoOther"
Name	"Average L3 miss requests PTC (all sources except for Other)"
Expression	"((l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other)*(1000))/(tsc)"
Description	""
Child	"XIFillLatSrc4_Req_Dram_Near,XIFillLatSrc4_Req_Dram_Far,XIFillLatSrc4_Req_Cache_Near,XIFillLatSrc3_Req_Cache_Far"
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool avg_L3_miss_requests_pct_avx( const double * __restrict__ l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other, 
                                      const double * __restrict__ tsc,
                                      double * __restrict__ metric,
                                      const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other[i];
            const double b = tsc[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other+idx0);
            __m256d a1        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other+idx4);
            __m256d a2        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other+idx8);
            __m256d a3        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other+idx12);
            __m256d b0        = _mm256_loadu_pd(tsc+idx0);
            __m256d b1        = _mm256_loadu_pd(tsc+idx4);
            __m256d b2        = _mm256_loadu_pd(tsc+idx8);
            __m256d b3        = _mm256_loadu_pd(tsc+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other+i);
        __m256d b   = _mm256_loadu_pd(tsc+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l3_xi_sampled_latency_requests_xi_fill_lat_src5_req_all_no_other+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
This AMD uProf / Perf metric counts the rate (per 1,000 TSC cycles) of sampled L3 cache misses serviced by local (same-socket) DRAM, 
where "Near CS" stands for Near Coherent Slave.

Abbreviation	"XIFillLatSrc4_Req_Dram_Near"
Name	"... DRAM from Near CS"
Expression	"((l3_xi_sampled_latency_requests.dram_near_xi_fill_lat_src4_req_dram_near)*(1000))/(tsc)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L3_misses_req_near_avx( const double * __restrict__ l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_near, 
                                const double * __restrict__ tsc,
                                double * __restrict__ metric,
                                const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_near[i];
            const double b = tsc[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_near+idx0);
            __m256d a1        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_near+idx4);
            __m256d a2        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_near+idx8);
            __m256d a3        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_near+idx12);
            __m256d b0        = _mm256_loadu_pd(tsc+idx0);
            __m256d b1        = _mm256_loadu_pd(tsc+idx4);
            __m256d b2        = _mm256_loadu_pd(tsc+idx8);
            __m256d b3        = _mm256_loadu_pd(tsc+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_near+i);
        __m256d b   = _mm256_loadu_pd(tsc+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_near+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}

/*
Abbreviation	"XIFillLatSrc4_Req_Dram_Far"
Name	"... DRAM from Far CS"
Expression	"((l3_xi_sampled_latency_requests.dram_far_xi_fill_lat_src4_req_dram_far)*(1000))/(tsc)"
Description	""
Child	""
Unit	""
Type	"l3"
*/
__ATTR_ALWAYS_INLINE__
static inline 
bool L3_misses_req_far_avx( const double * __restrict__ l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_far, 
                                const double * __restrict__ tsc,
                                double * __restrict__ metric,
                                const std::size_t size)                     
{
    bool ret_status = false;
    std::size_t i = 0ull;
    std::size_t metric_addr = reinterpret_cast<std::size_t>(metric);
    if(metric_addr%32ull != 0ull && size > 0ull)
    {
        std::size_t alignment_offset = (32ull - (metric_addr%32ull))/sizeof(double);
        std::size_t peel_limit = (alignment_offset < size) ? alignment_offset : size;
        for(; i < peel_limit; ++i)
        {   
            const double a = l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_far[i];
            const double b = tsc[i];
            metric[i] = (a*1000.0)/b;
        }
    }

    constexpr std::size_t UNROLL_FACTOR = 4ull;
    constexpr std::size_t ELEMENTS_PER_REG = 4ull;
    constexpr std::size_t LOOP_STRIDE = UNROLL_FACTOR * ELEMENTS_PER_REG;
    const __m256d v1000 = _mm256_set1_pd(1000.0);
    if(size >= i + LOOP_STRIDE)
    {
        std::size_t main_limit = size - LOOP_STRIDE;
        for(; i <= main_limit; i += LOOP_STRIDE)
        {
            std::size_t idx0  = i+0ull;
            std::size_t idx4  = i+4ull;
            std::size_t idx8 = i+8ull;
            std::size_t idx12 = i+12ull;
            __m256d a0        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_far+idx0);
            __m256d a1        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_far+idx4);
            __m256d a2        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_far+idx8);
            __m256d a3        = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_far+idx12);
            __m256d b0        = _mm256_loadu_pd(tsc+idx0);
            __m256d b1        = _mm256_loadu_pd(tsc+idx4);
            __m256d b2        = _mm256_loadu_pd(tsc+idx8);
            __m256d b3        = _mm256_loadu_pd(tsc+idx12);
            __m256d rat0      = _mm256_div_pd(_mm256_mul_pd(a0,v1000),b0);
            __m256d rat1      = _mm256_div_pd(_mm256_mul_pd(a1,v1000),b1);
            __m256d rat2      = _mm256_div_pd(_mm256_mul_pd(a2,v1000),b2);
            __m256d rat3      = _mm256_div_pd(_mm256_mul_pd(a3,v1000),b3);
            _mm256_store_pd(metric+idx0,rat0);
            _mm256_store_pd(metric+idx4,rat1);
            _mm256_store_pd(metric+idx8,rat2);
            _mm256_store_pd(metric+idx12,rat3);    
        }
    }

    for(; i + ELEMENTS_PER_REG <= size; i += ELEMENTS_PER_REG)
    {
        __m256d a   = _mm256_loadu_pd(l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_far+i);
        __m256d b   = _mm256_loadu_pd(tsc+i);
        __m256d rat = _mm256_div_pd(_mm256_mul_pd(a,v1000),b);
        _mm256_storeu_pd(metric+i,rat);
    }

    if(i < size)
    {
         std::size_t remaining = size - i;
        __mmask8 mask = (__mmask8)((1U << remaining) - 1U);
        __m256d a_tail = _mm256_maskz_loadu_pd(mask,l3_xi_sampled_latency_requests_dram_near_xi_fill_lat_src4_req_dram_far+i);
        __m256d b_tail = _mm256_maskz_loadu_pd(mask,tsc+i);
        __m256d rat    = _mm256_div_pd(_mm256_mul_pd(a_tail,v1000),b_tail);
        _mm256_mask_storeu_pd(metric+i,mask,rat);
    }
    ret_status = true;
    return (ret_status);
}


}

}

#endif /*__GMS_ZEN_0x1A_0x0_COMPUTE_METRICS_AVX_HPP__*/