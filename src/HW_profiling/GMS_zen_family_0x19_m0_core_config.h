/* Copyright (C) Bernard Gingold, 2020-2026
 *
 * Read-only C++17 configuration representation of AMD Family 0x19 Model 0x0..0xf (Zen 3)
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

#ifndef __GMS_ZEN_FAM19_M0_CORE_CONFIG_H__
#define __GMS_ZEN_FAM19_M0_CORE_CONFIG_H__

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace gms
{

namespace hw_profiling
{

struct alignas(64) zen_fam19_m0_cpu_id_t
{
    std::uint32_t family;
    std::uint32_t model_low;
    std::uint32_t model_high;
};

struct alignas(64) zen_fam19_m0_event_group_t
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

struct alignas(64) zen_fam19_m0_core_config_t
{
    static constexpr std::size_t num_event_groups = 26ull;
    static constexpr std::size_t num_reports      = 14ull;

    static constexpr zen_fam19_m0_cpu_id_t cpu = {
        0x19U, // family
        0x0U,  // modelLow
        0xfU   // modelHigh
    };

    static constexpr std::array<zen_fam19_m0_event_group_t, num_event_groups> event_groups = {{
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
                std::string_view("ex_ret_ops:k"),
                std::string_view("ex_ret_ops:u"),
                std::string_view("ex_ret_instr:u"),
                std::string_view("ls_not_halted_cyc:u"),
                std::string_view("ex_ret_instr:k"),
                std::string_view("ls_not_halted_cyc:k")
            }}
        },
        {
            std::string_view("group2"),
            6ull,
            {{
                std::string_view("ex_ret_ucode_instr"),
                std::string_view("ex_ret_ucode_ops"),
                std::string_view("ex_ret_brn"),
                std::string_view("ex_ret_brn_misp"),
                std::string_view("ex_ret_brn_tkn"),
                std::string_view("ex_ret_brn_tkn_misp")
            }}
        },
        {
            std::string_view("group3"),
            6ull,
            {{
                std::string_view("ex_ret_cond"),
                std::string_view("ex_ret_msprd_brnch_instr_dir_msmtch"),
                std::string_view("ex_ret_ind_brch_instr"),
                std::string_view("ex_ret_brn_ind_misp"),
                std::string_view("ex_ret_near_ret"),
                std::string_view("ex_ret_near_ret_mispred")
            }}
        },
        {
            std::string_view("group4"),
            6ull,
            {{
                std::string_view("ex_ret_brn_far"),
                std::string_view("ex_ret_fused_instr"),
                std::string_view("bp_l2b_tb_correct"),
                std::string_view("bp_de_re_direct"),
                std::string_view("bp_dyn_ind_pred"),
                std::string_view("de_src_op_disp.op_cache")
            }}
        },
        {
            std::string_view("group5"),
            6ull,
            {{
                std::string_view("de_src_op_disp.decoder"),
                std::string_view("ic_cache_fill_l2"),
                std::string_view("ic_cache_fill_sys"),
                std::string_view("bp_l1_tlb_miss_l2_tlb_hit"),
                std::string_view("l1_itlb_miss_l2_itlb_miss"),
                std::string_view("ic_instr_fetch_itlb_hit")
            }}
        },
        {
            std::string_view("group6"),
            6ull,
            {{
                std::string_view("ic_fill"),
                std::string_view("oc_partial_hit"),
                std::string_view("op_cache_hit_miss.op_cache_accesses.op_cache_miss"),
                std::string_view("ic_tag_multi_hit"),
                std::string_view("ic_micro_tag_multi_hit"),
                std::string_view("de_dis_ops_from_decoder.disp_op_type.any_integer_dispatch")
            }}
        },
        {
            std::string_view("group7"),
            6ull,
            {{
                std::string_view("de_dis_ops_from_decoder.disp_op_type.any_fp_dispatch"),
                std::string_view("de_dis_dispatch_token_stalls1.taken_brnch_buffer_rsrc"),
                std::string_view("de_dis_dispatch_token_stalls1.load_queue_rsrc_stall"),
                std::string_view("de_dis_dispatch_token_stalls1.store_queue_rsrc_stall"),
                std::string_view("de_dis_dispatch_token_stalls1.int_phy_reg_file_rsrc_stall"),
                std::string_view("de_dis_dispatch_token_stalls2.int_sch0_token_stall")
            }}
        },
        {
            std::string_view("group8"),
            6ull,
            {{
                std::string_view("de_dis_dispatch_token_stalls2.int_sch1_token_stall"),
                std::string_view("de_dis_dispatch_token_stalls2.int_sch2_token_stall"),
                std::string_view("de_dis_dispatch_token_stalls2.int_sch3_token_stall"),
                std::string_view("ret_tok_stall"),
                std::string_view("de_dis_dispatch_token_stalls1.fp_sch_rsrc_stall"),
                std::string_view("de_dis_dispatch_token_stalls1.fp_flush_recovery_stall")
            }}
        },
        {
            std::string_view("group9"),
            6ull,
            {{
                std::string_view("de_op_queue_empty"),
                std::string_view("ex_div_count"),
                std::string_view("ex_div_busy"),
                std::string_view("ex_ret_mmx_fp_instr.sse_instr"),
                std::string_view("ex_ret_mmx_fp_instr.mmx_instr"),
                std::string_view("ex_ret_mmx_fp_instr.x87_instr")
            }}
        },
        {
            std::string_view("group10"),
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
            std::string_view("group11"),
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
            std::string_view("group12"),
            6ull,
            {{
                std::string_view("ls_l1_d_tlb_miss.tlb_reload1g_l2_hit"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload4k_l2_miss"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload_coalesced_page_miss"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload2m_l2_miss"),
                std::string_view("ls_l1_d_tlb_miss.tlb_reload1g_l2_miss"),
                std::string_view("ls_bad_status2.stli_other")
            }}
        },
        {
            std::string_view("group13"),
            6ull,
            {{
                std::string_view("ls_st_commit_cancel2.st_commit_cancel_wcb_full"),
                std::string_view("ls_ld_misalign"),
                std::string_view("ls_pref_instr_disp.prefetch"),
                std::string_view("ls_inef_sw_pref.data_pipe_sw_pf_dc_hit"),
                std::string_view("ls_inef_sw_pref.mab_mch_cnt"),
                std::string_view("ls_mab_alloc.ls_mab_allocation.hardware_prefetcher_allocations")
            }}
        },
        {
            std::string_view("group14"),
            6ull,
            {{
                std::string_view("ls_mab_alloc.ls_mab_allocation.load_store_allocations"),
                std::string_view("ls_alloc_mab_count"),
                std::string_view("ls_any_fills_from_sys.local_l2"),
                std::string_view("ls_any_fills_from_sys.local_ccx"),
                std::string_view("ls_any_fills_from_sys.near_far_cache_near"),
                std::string_view("ls_any_fills_from_sys.dram_io_near")
            }}
        },
        {
            std::string_view("group15"),
            6ull,
            {{
                std::string_view("ls_any_fills_from_sys.near_far_cache_far"),
                std::string_view("ls_any_fills_from_sys.dram_io_far"),
                std::string_view("ls_dmnd_fills_from_sys.local_l2"),
                std::string_view("ls_dmnd_fills_from_sys.local_ccx"),
                std::string_view("ls_dmnd_fills_from_sys.near_far_cache_near"),
                std::string_view("ls_dmnd_fills_from_sys.dram_io_near")
            }}
        },
        {
            std::string_view("group16"),
            6ull,
            {{
                std::string_view("ls_hw_pf_dc_fills.local_l2"),
                std::string_view("ls_hw_pf_dc_fills.local_ccx"),
                std::string_view("ls_hw_pf_dc_fills.near_far_cache_near"),
                std::string_view("ls_hw_pf_dc_fills.dram_io_near"),
                std::string_view("ls_sw_pf_dc_fills.local_l2"),
                std::string_view("ls_sw_pf_dc_fills.local_ccx")
            }}
        },
        {
            std::string_view("group17"),
            6ull,
            {{
                std::string_view("ls_sw_pf_dc_fills.near_far_cache_near"),
                std::string_view("ls_sw_pf_dc_fills.dram_io_near"),
                std::string_view("ls_dmnd_fills_from_sys.near_far_cache_far"),
                std::string_view("ls_dmnd_fills_from_sys.dram_io_far"),
                std::string_view("ls_hw_pf_dc_fills.near_far_cache_far"),
                std::string_view("ls_hw_pf_dc_fills.dram_io_far")
            }}
        },
        {
            std::string_view("group18"),
            6ull,
            {{
                std::string_view("ls_sw_pf_dc_fills.near_far_cache_far"),
                std::string_view("ls_sw_pf_dc_fills.dram_io_far"),
                std::string_view("ls_wcb_close_flush.full_line64b"),
                std::string_view("ls_fills_and_smi_ls_any_from_sys"),
                std::string_view("ls_smi_rx"),
                std::string_view("ls_locks.bus_lock:k")
            }}
        },
        {
            std::string_view("group19"),
            6ull,
            {{
                std::string_view("ls_locks.bus_lock:u"),
                std::string_view("ls_stlf"),
                std::string_view("ls_tlb_flush_event_virt_cr1"),
                std::string_view("ls_tlb_flush_event_virt_cr2"),
                std::string_view("ls_tlb_flush_event_virt_cr3"),
                std::string_view("ls_tlb_flush_event_vm_asid")
            }}
        },
        {
            std::string_view("group20"),
            6ull,
            {{
                std::string_view("ls_tlb_flush_event_vm_pcid"),
                std::string_view("ls_tlb_flush_event_tlbi"),
                std::string_view("ls_tlb_flush_event_inv"),
                std::string_view("ls_ret_cpuid"),
                std::string_view("ls_ret_cl_clush"),
                std::string_view("l2hit1_ls_demand_req")
            }}
        },
        {
            std::string_view("group21"),
            6ull,
            {{
                std::string_view("l2hit1_ls_demand_hit"),
                std::string_view("l2_pf_hit_l2.prefetches.sub_eventff"),
                std::string_view("l2_pf_miss_l2_hit_l3.prefetches_miss_l2_hit_l3.sub_eventff"),
                std::string_view("l2_pf_miss_l2_l3.prefetches_miss_l2_l3.sub_eventff"),
                std::string_view("l2_request_g1.cacheable_ic_read"),
                std::string_view("l2hit2_if_demand_hit")
            }}
        },
        {
            std::string_view("group22"),
            6ull,
            {{
                std::string_view("l2miss1_core_to_l2_misses"),
                std::string_view("l2_cache_req_stat.ls_rd_blk_c"),
                std::string_view("l2_cache_req_stat.ic_fill_miss"),
                std::string_view("l2_pf_miss_l2_hit_l3.prefetches_miss_l2_hit_l3.counts_requests_generated_from_l2_hardware_prefetchers"),
                std::string_view("l2_pf_miss_l2_l3.prefetches_miss_l2_l3.counts_requests_generated_from_l2_hardware_prefetchers"),
                std::string_view("l2_request_g1.rd_blk_l")
            }}
        },
        {
            std::string_view("group23"),
            6ull,
            {{
                std::string_view("l2_request_g1.rd_blk_x"),
                std::string_view("l2_request_g1.ls_rd_blk_c_s"),
                std::string_view("l2_request_g1.change_to_x"),
                std::string_view("l2_request_g1.prefetch_l2_cmd"),
                std::string_view("l2_request_g1.l2_hw_pf"),
                std::string_view("l29_total")
            }}
        },
        {
            std::string_view("group24"),
            6ull,
            {{
                std::string_view("l2_cache_req_stat.ls_rd_blk_cs"),
                std::string_view("l2_cache_req_stat.ls_rd_blk_l_hit_x"),
                std::string_view("l2_cache_req_stat.ls_rd_blk_l_hit_s"),
                std::string_view("l2_cache_req_stat.ls_rd_blk_x"),
                std::string_view("l2_cache_req_stat.ic_fill_hit_x"),
                std::string_view("l2_cache_req_stat.ic_fill_hit_s")
            }}
        },
        {
            std::string_view("group25"),
            6ull,
            {{
                std::string_view("l26_l2_stride_hit_l2"),
                std::string_view("l26_l2_stride_hit_l3"),
                std::string_view("l26_l2_stride_miss_l3"),
                std::string_view("l27_l2_next_line_hit_l2"),
                std::string_view("l27_l2_next_line_hit_l3"),
                std::string_view("l27_l2_next_line_miss_l3")
            }}
        }
    }};

    static constexpr std::array<std::string_view, num_reports> reports = {{
        std::string_view("INIVersion_cb_core_all_core"),
        std::string_view("Section:C1IPCANDPROCESSORUTILIZATION_core"),
        std::string_view("Section:C2BP_core"),
        std::string_view("Section:C3ICandTLB_core"),
        std::string_view("Section:C4DE_core"),
        std::string_view("Section:C5EX_core"),
        std::string_view("Section:C6-FP_core"),
        std::string_view("Section:C7LS_1_core"),
        std::string_view("Section:C10OverallL2Hitstatistics2020_07_22_core"),
        std::string_view("Section:C10aOverallL2Missstatistics_core"),
        std::string_view("Section:C10cRequeststoL2andL2HWPF_core"),
        std::string_view("Section:C10eL2AccessStates-Demandonly(noprefetch)_core"),
        std::string_view("Section:C10hHardwarePrefetchDetails_core"),
        std::string_view("Section:C10h3L2throttlelevelforprefetchandMIBthrottle_core")
    }};

    static constexpr const zen_fam19_m0_event_group_t * find_group(const std::string_view name) noexcept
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

    static constexpr const zen_fam19_m0_event_group_t & get_group(const std::size_t index) noexcept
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

#endif /* __GMS_ZEN_FAM19_M0_CORE_CONFIG_H__ */
