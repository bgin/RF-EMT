/* Copyright (C) Bernard Gingold, 2020-2026
 *
 * Read-only C++17 configuration representation of AMD Family 0x17 Model 0x30..0x3f (Zen 2)
 * core_config.yaml performance counter event groups and reports.
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301, USA.
 */

#ifndef __GMS_ZEN_FAM17_M3_CORE_CONFIG_H__
#define __GMS_ZEN_FAM17_M3_CORE_CONFIG_H__

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace gms
{

namespace hw_profiling
{

struct alignas(64) zen_fam17_m3_cpu_id_t
{
    std::uint32_t family;
    std::uint32_t model_low;
    std::uint32_t model_high;
};

struct alignas(64) zen_fam17_m3_event_group_t
{
    static constexpr std::size_t max_events_per_group = 6ull;

    std::string_view                                 group_name;
    std::size_t                                      num_events;
    std::array<std::string_view, max_events_per_group> events;

    constexpr std::string_view operator[](const std::size_t idx) const noexcept
    {
        return (idx < num_events) ? events[idx] : std::string_view{};
    }
};

struct alignas(64) zen_fam17_m3_core_config_t
{
    static constexpr std::size_t num_event_groups = 18ull;
    static constexpr std::size_t num_reports      = 6ull;

    static constexpr zen_fam17_m3_cpu_id_t cpu = {
        0x17U, // family
        0x30U, // modelLow
        0x3fU  // modelHigh
    };

    static constexpr std::array<zen_fam17_m3_event_group_t, num_event_groups> event_groups = {{
        {
            std::string_view("group0"),
            4ull,
            {{
                std::string_view("aperf"),
                std::string_view("mperf"),
                std::string_view("irperf"),
                std::string_view("tsc"),
                std::string_view(""),
                std::string_view("")
            }}
        },
        {
            std::string_view("group1"),
            6ull,
            {{
                std::string_view("ex_ret_cops:k"),
                std::string_view("ex_ret_cops:u"),
                std::string_view("retired_instructions:u"),
                std::string_view("ls_not_halted_cyc:u"),
                std::string_view("retired_instructions:k"),
                std::string_view("ls_not_halted_cyc:k")
            }}
        },
        {
            std::string_view("group2"),
            6ull,
            {{
                std::string_view("ls_dispatch.ld_dispatch"),
                std::string_view("ls_dispatch.store_dispatch"),
                std::string_view("ls_dispatch.ld_st_dispatch"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload4k_l2_hit"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload_coalesced_page_hit"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload2m_l2_hit")
            }}
        },
        {
            std::string_view("group3"),
            6ull,
            {{
                std::string_view("ls_l1_d_tlb_miss.tlb_reload1g_l2_hit"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload4k_l2_miss"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload_coalesced_page_miss"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload2m_l2_miss"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload1g_l2_miss"),
                std::string_view("ls_st_commit_cancel2.st_commit_cancel_wcb_full")
            }}
        },
        {
            std::string_view("group4"),
            6ull,
            {{
                std::string_view("ls_misal_loads"),
                std::string_view("ls_pref_instr_disp.prefetch"),
                std::string_view("ls_pref_instr_disp.prefetch_nta"),
                std::string_view("ls_inef_sw_pref.data_pipe_sw_pf_dc_hit"),
                std::string_view("ls_inef_sw_pref.mab_mch_cnt"),
                std::string_view("ls_bad_status2.stli_other")
            }}
        },
        {
            std::string_view("group5"),
            6ull,
            {{
                std::string_view("ls_mab_alloc.dc_prefetcher"),
                std::string_view("ls_alloc_mab_count"),
                std::string_view("ls_refills_from_sys.mabresp_lcl_l2"),
                std::string_view("ls_refills_from_sys.ls_mabresp_lcl_cache"),
                std::string_view("ls_refills_from_sys.ls_mabresp_lcl_dram"),
                std::string_view("ls_hw_pf_dc_fills.mabresp_lcl_l2")
            }}
        },
        {
            std::string_view("group6"),
            6ull,
            {{
                std::string_view("ls_hw_pf_dc_fills.ls_mabresp_lcl_cache"),
                std::string_view("ls_hw_pf_dc_fills.ls_mabresp_lcl_dram"),
                std::string_view("dc_fill_loc_sw_pf"),
                std::string_view("ls_refills_from_sys.ls_mabresp_rmt_cache"),
                std::string_view("ls_refills_from_sys.ls_mabresp_rmt_dram"),
                std::string_view("ls_hw_pf_dc_fills.ls_mabresp_rmt_cache")
            }}
        },
        {
            std::string_view("group7"),
            6ull,
            {{
                std::string_view("ls_hw_pf_dc_fills.ls_mabresp_rmt_dram"),
                std::string_view("dc_fill_rem_sw_pf"),
                std::string_view("ls_locks.bus_lock:k"),
                std::string_view("ls_locks.bus_lock:u"),
                std::string_view("ls_stlf"),
                std::string_view("ls_tlb_flush.all")
            }}
        },
        {
            std::string_view("group8"),
            6ull,
            {{
                std::string_view("ls_ret_cpuid"),
                std::string_view("ls_ret_cl_clush"),
                std::string_view("bp_l1_tlb_miss_l2_tlb_hit"),
                std::string_view("l1_itlb_miss_l2_itlb_miss"),
                std::string_view("ic_instr_fetch_itlb_hit"),
                std::string_view("ic_fill")
            }}
        },
        {
            std::string_view("group9"),
            6ull,
            {{
                std::string_view("ic_cache_fill_l2"),
                std::string_view("ic_cache_fill_sys"),
                std::string_view("bp_l1b_tb_correct"),
                std::string_view("bp_l2b_tb_correct"),
                std::string_view("bp_de_re_direct"),
                std::string_view("ex_ret_near_ret")
            }}
        },
        {
            std::string_view("group10"),
            6ull,
            {{
                std::string_view("de_dis_uops_from_decoder.op_cache_dispatched"),
                std::string_view("de_dis_uops_from_decoder.decoder_dispatched"),
                std::string_view("ex_ret_brn"),
                std::string_view("ex_ret_brn_misp"),
                std::string_view("ex_ret_brn_tkn"),
                std::string_view("ex_ret_brn_tkn_misp")
            }}
        },
        {
            std::string_view("group11"),
            6ull,
            {{
                std::string_view("ex_ret_cond"),
                std::string_view("ex_ret_msprd_brnch_instr_dir_msmtch"),
                std::string_view("bp_dyn_ind_pred"),
                std::string_view("ex_ret_brn_ind_misp"),
                std::string_view("ex_ret_near_ret_mispred"),
                std::string_view("ex_ret_brn_far")
            }}
        },
        {
            std::string_view("group12"),
            6ull,
            {{
                std::string_view("ex_ret_fus_brnch_inst"),
                std::string_view("ex_div_count"),
                std::string_view("ex_div_busy"),
                std::string_view("ex_ret_mmx_fp_instr.sse_instr"),
                std::string_view("ex_ret_mmx_fp_instr.mmx_instr"),
                std::string_view("ex_ret_mmx_fp_instr.x87_instr")
            }}
        },
        {
            std::string_view("group13"),
            6ull,
            {{
                std::string_view("fp_dsp_fill_spill_faults"),
                std::string_view("fp_serializing_ops_retired"),
                std::string_view("fp_ret_sse_avx_ops.mac_flo_ps"),
                std::string_view("fp_ret_sse_avx_ops.add_sub_flo_ps"),
                std::string_view("fp_ret_sse_avx_ops.mult_flo_ps"),
                std::string_view("fp_ret_sse_avx_ops.div_flo_ps")
            }}
        },
        {
            std::string_view("group14"),
            6ull,
            {{
                std::string_view("l2_request_g1.rd_blk_l"),
                std::string_view("l2_request_g1.rd_blk_x"),
                std::string_view("l2_request_g1.ls_rd_blk_c_s"),
                std::string_view("l2_request_g1.cacheable_ic_read"),
                std::string_view("l2_request_g1.change_to_x"),
                std::string_view("l2_request_g1.group2")
            }}
        },
        {
            std::string_view("group15"),
            6ull,
            {{
                std::string_view("l2_cache_req_stat.ic_fill_hit_s"),
                std::string_view("l2_cache_req_stat.ic_fill_hit_x"),
                std::string_view("l2_cache_req_stat.ls_rd_blk_x"),
                std::string_view("l2_cache_req_stat.ls_rd_blk_l_hit_s"),
                std::string_view("l2_cache_req_stat.ls_rd_blk_l_hit_x"),
                std::string_view("l2_cache_req_stat.ls_rd_blk_cs")
            }}
        },
        {
            std::string_view("group16"),
            6ull,
            {{
                std::string_view("l2_cache_req_stat.ls_rd_blk_c"),
                std::string_view("l2_cache_req_stat.ic_fill_miss"),
                std::string_view("l2_request_g2.ic_rd_sized"),
                std::string_view("l2_request_g2.ic_rd_sized_nc"),
                std::string_view("l2_request_g2.ls_rd_sized"),
                std::string_view("l2_request_g2.ls_rd_sized_nc")
            }}
        },
        {
            std::string_view("group17"),
            4ull,
            {{
                std::string_view("l2_request_g2.smc_inval"),
                std::string_view("l2_request_g2.bus_locks_originator"),
                std::string_view("l2_request_g2.bus_locks_responses"),
                std::string_view("ls_not_halted_p0_cyc.p0_freq_cyc"),
                std::string_view(""),
                std::string_view("")
            }}
        }
    }};

    static constexpr std::array<std::string_view, num_reports> reports = {{
        std::string_view("Section:C1IPCANDPROCESSORUTILIZATION_core"),
        std::string_view("Section:C2LS_core"),
        std::string_view("Section:C3ICandTLB_core"),
        std::string_view("Section:C4DISPATCH_core"),
        std::string_view("Section:C5BP-EXandFP_core"),
        std::string_view("Section:C6L2_core")
    }};

    static constexpr const zen_fam17_m3_event_group_t * find_group(const std::string_view name) noexcept
    {
        for (std::size_t i = 0ull; i < num_event_groups; ++i)
        {
            if (event_groups[i].group_name == name)
            {
                return &event_groups[i];
            }
        }
        return nullptr;
    }

    static constexpr const zen_fam17_m3_event_group_t & get_group(const std::size_t index) noexcept
    {
        return event_groups[index];
    }

    static constexpr std::size_t total_configured_events() noexcept
    {
        std::size_t total = 0ull;
        for (std::size_t i = 0ull; i < num_event_groups; ++i)
        {
            total += event_groups[i].num_events;
        }
        return total;
    }
};

} // namespace hw_profiling

} // namespace gms

#endif /* __GMS_ZEN_FAM17_M3_CORE_CONFIG_H__ */
