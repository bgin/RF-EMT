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
#include "GMS_zen_ebs_measurements.h"

gms::hw_profiling
::zen_ebs_measurements_t
::zen_ebs_measurements_t(const std::size_t ctr0_samples,
                         const std::size_t ctr1_samples,
                         const std::size_t ctr2_samples,
                         const std::size_t ctr3_samples,
                         const std::size_t ctr4_samples,
                         const std::size_t ctr5_samples,
                         const std::string cpu_arch,
                         const std::string date,
                         const std::string time,
                         const std::int32_t ordinal,
                         const std::int32_t pid,
                         const std::int32_t tid,
                         const bool        ht0,
                         const bool        ht1,
                         const std::array<std::string,6ull> hw_events) noexcept(false)
    :
m_ctr0_nsamples(ctr0_samples),m_ctr1_nsamples(ctr1_samples),m_ctr2_nsamples(ctr2_samples),
m_ctr3_nsamples(ctr3_samples),m_ctr4_nsamples(ctr4_samples),m_ctr5_nsamples(ctr5_samples),
m_ctr0_ui64data(m_ctr0_nsamples),m_ctr1_ui64data(m_ctr1_nsamples),m_ctr2_ui64data(m_ctr2_nsamples),
m_ctr3_ui64data(m_ctr3_nsamples),m_ctr4_ui64data(m_ctr4_nsamples),m_ctr5_ui64data(m_ctr5_nsamples),
m_ctr0_fp64data(m_ctr0_nsamples),m_ctr1_fp64data(m_ctr1_nsamples),m_ctr2_fp64data(m_ctr2_nsamples),
m_ctr3_fp64data(m_ctr3_nsamples),m_ctr4_fp64data(m_ctr4_nsamples),m_ctr5_fp64data(m_ctr5_nsamples),
m_ctr0_meas_tsc(m_ctr0_nsamples),m_ctr1_meas_tsc(m_ctr1_nsamples),m_ctr2_meas_tsc(m_ctr2_nsamples),
m_ctr3_meas_tsc(m_ctr3_nsamples),m_ctr4_meas_tsc(m_ctr4_nsamples),m_ctr5_meas_tsc(m_ctr5_nsamples),
m_cpu_arch(cpu_arch),m_date(date),m_time(time),m_ordinal(ordinal),m_pid(pid),m_tid(tid),
m_ht0(ht0),m_ht1(ht1)
{
    m_events_names.m_ctr0_event_name = hw_events[0];
    m_events_names.m_ctr1_event_name = hw_events[1];
    m_events_names.m_ctr2_event_name = hw_events[2];
    m_events_names.m_ctr3_event_name = hw_events[3];
    m_events_names.m_ctr4_event_name = hw_events[4];
    m_events_names.m_ctr5_event_name = hw_events[5];
}

gms::hw_profiling
::zen_ebs_measurements_t
::~zen_ebs_measurements_t() noexcept(true)
{}