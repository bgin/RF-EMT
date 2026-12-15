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

#ifndef __GMS_ZEN_EBS_MEASUREMENTS_H__
#define __GMS_ZEN_EBS_MEASUREMENTS_H__ 221020260552

#include <cstdint>
#include <string>
#include <valarray> // used instead of vector for non-runtime relocatable guarantee
#include <array>
#include "GMS_config.h"

namespace file_info 
{

     static const unsigned int GMS_ZEN_EBS_MEASUREMENTS_MAJOR = 1;
     static const unsigned int GMS_ZEN_EBS_MEASUREMENTS_MINOR = 1;
     static const unsigned int GMS_ZEN_EBS_MEASUREMENTS_MICRO = 0;
     static const unsigned int GMS_ZEN_EBS_MEASUREMENTS_FULLVER =
       1000U*GMS_ZEN_EBS_MEASUREMENTS_MAJOR+100U*GMS_ZEN_EBS_MEASUREMENTS_MINOR+
       10U*GMS_ZEN_EBS_MEASUREMENTS_MICRO;
     static const char GMS_ZEN_EBS_MEASUREMENTS_CREATION_DATE[]  = "22-10-2026 05:54AM +00200 (THR 22 OCT 2026 GMT+2)";
     static const char GMS_ZEN_EBS_MEASUREMENTS_BUILD_DATE[]    = __DATE__; 
     static const char GMS_ZEN_EBS_MEASUREMENTS_BUILD_TIME[]    = __TIME__;
     static const char GMS_ZEN_EBS_MEASUREMENTS_AUTHOR[]        = "Programmer: Bernard Gingold, beniekg@gmail.com";
     static const char GMS_ZEN_EBS_MEASUREMENTS_SYNOPSIS[]      = "Zen family EBS (perf counters) measurements collector data type.";
}

namespace gms 
{

namespace hw_profiling
{

struct alignas(64) zen_ebs_measurements_t 
{
    std::size_t m_ctr0_nsamples;
    std::size_t m_ctr1_nsamples;
    std::size_t m_ctr2_nsamples;
    std::size_t m_ctr3_nsamples;
    std::size_t m_ctr4_nsamples;
    std::size_t m_ctr5_nsamples;

    std::valarray<std::uint64_t> m_ctr0_ui64data;
    std::valarray<std::uint64_t> m_ctr1_ui64data;
    std::valarray<std::uint64_t> m_ctr2_ui64data;
    std::valarray<std::uint64_t> m_ctr3_ui64data;
    std::valarray<std::uint64_t> m_ctr4_ui64data;
    std::valarray<std::uint64_t> m_ctr5_ui64data;

    std::valarray<double>        m_ctr0_fp64data;
    std::valarray<double>        m_ctr1_fp64data;
    std::valarray<double>        m_ctr2_fp64data;
    std::valarray<double>        m_ctr3_fp64data;
    std::valarray<double>        m_ctr4_fp64data;
    std::valarray<double>        m_ctr5_fp64data;

    std::valarray<std::uint64_t> m_ctr0_meas_tsc;
    std::valarray<std::uint64_t> m_ctr1_meas_tsc;
    std::valarray<std::uint64_t> m_ctr2_meas_tsc;
    std::valarray<std::uint64_t> m_ctr3_meas_tsc;
    std::valarray<std::uint64_t> m_ctr4_meas_tsc;
    std::valarray<std::uint64_t> m_ctr5_meas_tsc;
    
    std::string                  m_cpu_arch;
    std::string                  m_date;
    std::string                  m_time;
    std::int32_t                 m_ordinal; //ordinal number in the list of measurements in the data collection of type: AoSoA (hybrid SoA)
    std::int32_t                 m_pid;
    std::int32_t                 m_tid;
    bool                         m_ht0; // hyper-thread 0
    bool                         m_ht1; // hyper-thread 1
    
    struct alignas(64)   hw_events_names_t 
    {
      std::string              m_ctr0_event_name;
      std::string              m_ctr1_event_name;
      std::string              m_ctr2_event_name;
      std::string              m_ctr3_event_name;
      std::string              m_ctr4_event_name;
      std::string              m_ctr5_event_name;
    } m_events_names;

    __ATTR_HOT__
    __ATTR_ALIGN__(32)
    zen_ebs_measurements_t() noexcept(true) = default;

    __ATTR_HOT__
    __ATTR_ALIGN__(32)
    zen_ebs_measurements_t(const std::size_t,
                           const std::size_t,
                           const std::size_t,
                           const std::size_t,
                           const std::size_t,
                           const std::size_t,
                           const std::string,
                           const std::string,
                           const std::string,
                           const std::int32_t,
                           const std::int32_t,
                           const std::int32_t,
                           const bool,
                           const bool,
                           const std::array<std::string,6ull>) noexcept(false);

    __ATTR_HOT__
    __ATTR_ALIGN__(32)
    zen_ebs_measurements_t(const zen_ebs_measurements_t &) = default;

    __ATTR_HOT__
    __ATTR_ALIGN__(32)
    zen_ebs_measurements_t(zen_ebs_measurements_t &&) = default;

    __ATTR_HOT__
    __ATTR_ALIGN__(32)
    ~zen_ebs_measurements_t() noexcept(true);

    __ATTR_HOT__
    __ATTR_ALIGN__(32)
    zen_ebs_measurements_t & 
                 operator=(const zen_ebs_measurements_t &) = default;

    __ATTR_HOT__
    __ATTR_ALIGN__(32)
    zen_ebs_measurements_t &
                 operator=(zen_ebs_measurements_t &&) = default;

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr0_ui64_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr0_ui64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr1_ui64_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr1_ui64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr2_ui64_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr2_ui64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr3_ui64_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr3_ui64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr4_ui64_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr4_ui64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr5_ui64_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr5_ui64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const double * __restrict__ get_ctr0_fp64_ptr() const 
    {
      return reinterpret_cast<const double * __restrict__>(&this->m_ctr0_fp64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const double * __restrict__ get_ctr1_fp64_ptr() const 
    {
      return reinterpret_cast<const double * __restrict__>(&this->m_ctr1_fp64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const double * __restrict__ get_ctr2_fp64_ptr() const 
    {
      return reinterpret_cast<const double * __restrict__>(&this->m_ctr2_fp64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const double * __restrict__ get_ctr3_fp64_ptr() const 
    {
      return reinterpret_cast<const double * __restrict__>(&this->m_ctr3_fp64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const double * __restrict__ get_ctr4_fp64_ptr() const 
    {
      return reinterpret_cast<const double * __restrict__>(&this->m_ctr4_fp64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const double * __restrict__ get_ctr5_fp64_ptr() const 
    {
      return reinterpret_cast<const double * __restrict__>(&this->m_ctr5_fp64data.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr0_tsc_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr0_meas_tsc.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr1_tsc_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr1_meas_tsc.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr2_tsc_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr2_meas_tsc.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr3_tsc_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr3_meas_tsc.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr4_tsc_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr4_meas_tsc.operator[](0ull));
    }

    __ATTR_ALWAYS_INLINE__
    inline const std::uint64_t * __restrict__ get_ctr5_tsc_ptr() const 
    {
      return reinterpret_cast<const std::uint64_t * __restrict__>(&this->m_ctr5_meas_tsc.operator[](0ull));
    }

    template<std::int32_t equality_type>
    inline std::valarray<bool> 
    ctr0_ui64data_equality(const std::valarray<std::uint64_t> &other) noexcept(false)
    {
      if(__builtin_expect(this->m_ctr0_ui64data.size()!=other.size(),0))
      {
        return (std::valarray<bool>());
      }
      if constexpr(equality_type == 1)
      {
         std::valarray<bool> vequal = (this->m_ctr0_ui64data == other);
         return (vequal);
      }
      else if constexpr(equality_type == 2)
      {
         std::valarray<bool> vnequal = (this->m_ctr0_ui64data != other);
         return (vnequal);
      }
    }

    template<typename Container,
             std::int32_t equality_type>
    static inline 
    std::valarray<bool> 
    ctrx_ui64data_equality(const Container &lhs,
                           const Container &rhs) noexcept(false )
    {
        if(__builtin_expect(lhs.size()!=rhs.size(),0))
        {
           return (std::valarray<bool>());
        }
        if constexpr(equality_type == 1)
        {
           std::valarray<bool> vequal = (lhs == rhs);
           return (vequal);
        }
        else if constexpr(equality_type == 2)
        {
         std::valarray<bool> vnequal = (lhs != rhs);
         return (vnequal);
        }
    }

};

}

}

#endif /*__GMS_ZEN_EBS_MEASUREMENTS_H__*/