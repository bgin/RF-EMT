/* Copyright (C) Bernard Gingold, 2020-2026
 *
 * Read-only C++17 configuration representation of AMD Family 0x1a (Zen 5)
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

#ifndef __GMS_ZEN_FAM1A_CORE_CONFIG_H__
#define __GMS_ZEN_FAM1A_CORE_CONFIG_H__

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace gms
{

namespace hw_profiling
{

struct alignas(64) zen_fam1a_cpu_id_t
{
    std::uint32_t family;
    std::uint32_t model_low;
    std::uint32_t model_high;
};

struct alignas(64) zen_fam1a_event_group_t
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

struct alignas(64) zen_fam1a_core_config_t
{
    static constexpr std::size_t num_event_groups = 44ull;
    static constexpr std::size_t num_reports      = 11ull;

    static constexpr zen_fam1a_cpu_id_t cpu = {
        0x1aU, // family
        0x0U,  // modelLow
        0xfU   // modelHigh
    };

    static constexpr std::array<zen_fam1a_event_group_t, num_event_groups> event_groups = {{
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
                std::string_view("no_dispatch_per_slot.stall_reason.smt_contention"),
                std::string_view("cycles_not_in_halt"),
                std::string_view("no_dispatch_per_slot.stall_reason.frontend_stalls"),
                std::string_view("no_dispatch_per_slot.stall_reason.frontend_stalls.cmask0x8"),
                std::string_view("source_of_op_dispatched_from_decoder_pmc_grp01_dispatched_ops"),
                std::string_view("retired_macro_ops")
            }}
        },
        {
            std::string_view("group2"),
            6ull,
            {{
                std::string_view("retired_branch_instructions_mispredicted"),
                std::string_view("bp_redirects.resync"),
                std::string_view("no_dispatch_per_slot.stall_reason.backend_stalls"),
                std::string_view("additional_resource_stalls.stall.sub_event30"),
                std::string_view("no_retire_missing_ls_comp_self_older"),
                std::string_view("cycles_with_no_retire.not_complete_self")
            }}
        },
        {
            std::string_view("group3"),
            6ull,
            {{
                std::string_view("retired_microcode_ops"),
                std::string_view("retired_macro_ops:k"),
                std::string_view("retired_macro_ops:u"),
                std::string_view("retired_instructions:u"),
                std::string_view("cycles_not_in_halt:u"),
                std::string_view("retired_instructions:k")
            }}
        },
        {
            std::string_view("group4"),
            6ull,
            {{
                std::string_view("cycles_not_in_halt:k"),
                std::string_view("p0_frequency_cycles_not_in_halt.p0_frequency_cycles_not_in_halt"),
                std::string_view("retired_microcoded_instructions"),
                std::string_view("retired_instructions:uG"),
                std::string_view("cycles_not_in_halt:uG"),
                std::string_view("retired_instructions:kG")
            }}
        },
        {
            std::string_view("group5"),
            6ull,
            {{
                std::string_view("cycles_not_in_halt:kG"),
                std::string_view("retired_instructions:uH"),
                std::string_view("cycles_not_in_halt:uH"),
                std::string_view("retired_instructions:kH"),
                std::string_view("cycles_not_in_halt:kH"),
                std::string_view("types_of_ops_dispatched_from_decoder.disp_op_type.any_integer_dispatch")
            }}
        },
        {
            std::string_view("group6"),
            6ull,
            {{
                std::string_view("types_of_ops_dispatched_from_decoder.disp_op_type.any_fp_dispatch"),
                std::string_view("dispatch_stall_cycles_dynamic_tokens_part_1.taken_brnch_buffer_rsrc"),
                std::string_view("dispatch_stall_cycles_dynamic_tokens_part_1.load_queue_rsrc_stall"),
                std::string_view("dispatch_stall_cycles_dynamic_tokens_part_1.store_queue_rsrc_stall"),
                std::string_view("dispatch_stall_cycles_dynamic_tokens_part_1.int_phy_reg_file_rsrc_stall"),
                std::string_view("dispatch_stall_cycles_dynamic_tokens_part_2.al_tokens")
            }}
        },
        {
            std::string_view("group7"),
            6ull,
            {{
                std::string_view("dispatch_stall_cycles_dynamic_tokens_part_2.ag_tokens"),
                std::string_view("dispatch_stall_cycles_dynamic_tokens_part_2.ex_flush_recovery"),
                std::string_view("dispatch_stall_cycles_dynamic_tokens_part_1.fp_sch_rsrc_stall"),
                std::string_view("source_of_op_dispatched_from_decoder.x86_decoder"),
                std::string_view("source_of_op_dispatched_from_decoder.op_cache"),
                std::string_view("dispatch_source")
            }}
        },
        {
            std::string_view("group8"),
            6ull,
            {{
                std::string_view("retired_branch_instructions"),
                std::string_view("retired_taken_branch_instructions"),
                std::string_view("retired_taken_branch_instructions_mispredicted"),
                std::string_view("retired_conditional_branch_instructions"),
                std::string_view("retired_conditional_branch_instructions_mispredicted"),
                std::string_view("retired_far_control_transfers")
            }}
        },
        {
            std::string_view("group9"),
            6ull,
            {{
                std::string_view("retired_unconditional_branch_instructions"),
                std::string_view("retired_near_return_branch_instructions"),
                std::string_view("retired_indirect_branch_instructions"),
                std::string_view("retired_indirect_branch_instructions_mispredicted"),
                std::string_view("retired_near_return_branch_instructions_mispredicted"),
                std::string_view("retired_unconditional_branch_instructions_mispredicted")
            }}
        },
        {
            std::string_view("group10"),
            6ull,
            {{
                std::string_view("retired_fused_instructions"),
                std::string_view("variable_target_predictions"),
                std::string_view("bp_redirects.ex_redir"),
                std::string_view("retired_instructions"),
                std::string_view("instruction_cache_refills_from_l2"),
                std::string_view("instruction_cache_refills_from_system")
            }}
        },
        {
            std::string_view("group11"),
            6ull,
            {{
                std::string_view("l1_itlb_miss_l2_itlb_hit"),
                std::string_view("l1_itlb_miss_l2_itlb_miss"),
                std::string_view("ic_instr_fetch_itlb_hit"),
                std::string_view("ic_fill"),
                std::string_view("itlb_reload_from_page_table_walk.walk_4k"),
                std::string_view("itlb_reload_from_page_table_walk.coalesced_4k")
            }}
        },
        {
            std::string_view("group12"),
            6ull,
            {{
                std::string_view("itlb_reload_from_page_table_walk.walk_2m"),
                std::string_view("itlb_reload_from_page_table_walk.walk_1g"),
                std::string_view("op_cache_hit_miss.op_cache_accesses.op_cache_miss"),
                std::string_view("op_cache_hit_miss.op_cache_accesses.all_op_cache_accesses"),
                std::string_view("l2_access_ic_miss"),
                std::string_view("fetch_ibs_events.fetch_tagged")
            }}
        },
        {
            std::string_view("group13"),
            6ull,
            {{
                std::string_view("fetch_ibs_events.sample_discarded"),
                std::string_view("fetch_ibs_events.sample_filtered"),
                std::string_view("fetch_ibs_events.sample_val"),
                std::string_view("div_op_count"),
                std::string_view("div_cycles_busy_count"),
                std::string_view("retired_mmx_fp_instructions.sse")
            }}
        },
        {
            std::string_view("group14"),
            6ull,
            {{
                std::string_view("retired_mmx_fp_instructions.mmx"),
                std::string_view("retired_mmx_fp_instructions.x87"),
                std::string_view("retired_macro_ops.cmask0x1"),
                std::string_view("cycles_with_no_retire.empty"),
                std::string_view("cycles_with_no_retire.other"),
                std::string_view("cycles_with_no_retire.thread_not_selected")
            }}
        },
        {
            std::string_view("group15"),
            6ull,
            {{
                std::string_view("tagged_ibs_ops.ibs_tagged_ops"),
                std::string_view("tagged_ibs_ops.ibs_tagged_ops_ret"),
                std::string_view("tagged_ibs_ops.ibs_count_rollover"),
                std::string_view("fp_dsp_mix_sse_avx_stalls"),
                std::string_view("fp_dsp_fill_spill_faults"),
                std::string_view("merge")
            }}
        },
        {
            std::string_view("group16"),
            6ull,
            {{
                std::string_view("retired_sse_avx_flo_ps.add_sub_flo_ps"),
                std::string_view("retired_sse_avx_flo_ps.mult_flo_ps"),
                std::string_view("retired_sse_avx_flo_ps.div_flo_ps"),
                std::string_view("retired_sse_avx_flo_ps.mac_flo_ps"),
                std::string_view("fp_ops_retired.scalar_fp_op_type.select_all_fp_type_uops"),
                std::string_view("fp_ops_retired.vector_fp_op_type.select_all_fp_type_uops")
            }}
        },
        {
            std::string_view("group17"),
            6ull,
            {{
                std::string_view("int_ops_retired.mmx_op_type.select_all_int_type_uops"),
                std::string_view("int_ops_retired.sse_avx_op_type.select_all_int_type_uops"),
                std::string_view("fp_ops_retired.scalar_fp_op_type.add"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.add"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.add"),
                std::string_view("fp_ops_retired.scalar_fp_op_type.subtract")
            }}
        },
        {
            std::string_view("group18"),
            6ull,
            {{
                std::string_view("packed_fp_ops_retired.fp128_op_type.subtract"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.subtract"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.blend"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.blend"),
                std::string_view("fp_ops_retired.scalar_fp_op_type.multiply"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.multiply")
            }}
        },
        {
            std::string_view("group19"),
            6ull,
            {{
                std::string_view("packed_fp_ops_retired.fp256_op_type.multiply"),
                std::string_view("fp_ops_retired.scalar_fp_op_type.multiply_accumulate"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.multiply_accumulate"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.multiply_accumulate"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.sub_eventb"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.sub_eventb")
            }}
        },
        {
            std::string_view("group20"),
            6ull,
            {{
                std::string_view("fp_ops_retired.scalar_fp_op_type.divide"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.divide"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.divide"),
                std::string_view("fp_ops_retired.scalar_fp_op_type.square_root"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.square_root"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.square_root")
            }}
        },
        {
            std::string_view("group21"),
            6ull,
            {{
                std::string_view("packed_fp_ops_retired.fp128_op_type.b_float"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.b_float"),
                std::string_view("fp_ops_retired.scalar_fp_op_type.compare"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.compare"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.compare"),
                std::string_view("fp_ops_retired.scalar_fp_op_type.convert")
            }}
        },
        {
            std::string_view("group22"),
            6ull,
            {{
                std::string_view("packed_fp_ops_retired.fp128_op_type.convert"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.convert"),
                std::string_view("packed_fp_ops_retired.fp128_op_type.logical"),
                std::string_view("packed_fp_ops_retired.fp256_op_type.logical"),
                std::string_view("retired_fp_u_ops.pack512u_ops_retired"),
                std::string_view("packed_int_ops_retired.int128_op_type.add")
            }}
        },
        {
            std::string_view("group23"),
            6ull,
            {{
                std::string_view("packed_int_ops_retired.int256_op_type.add"),
                std::string_view("packed_int_ops_retired.int128_op_type.subtract"),
                std::string_view("packed_int_ops_retired.int256_op_type.subtract"),
                std::string_view("packed_int_ops_retired.int128_op_type.multiply"),
                std::string_view("packed_int_ops_retired.int256_op_type.multiply"),
                std::string_view("packed_int_ops_retired.int128_op_type.multiply_accumulate")
            }}
        },
        {
            std::string_view("group24"),
            6ull,
            {{
                std::string_view("packed_int_ops_retired.int256_op_type.multiply_accumulate"),
                std::string_view("packed_int_ops_retired.int128_op_type.compare"),
                std::string_view("packed_int_ops_retired.int256_op_type.compare"),
                std::string_view("packed_int_ops_retired.int128_op_type.sub_eventb"),
                std::string_view("packed_int_ops_retired.int256_op_type.sub_eventb"),
                std::string_view("packed_int_ops_retired.int128_op_type.vnni")
            }}
        },
        {
            std::string_view("group25"),
            6ull,
            {{
                std::string_view("packed_int_ops_retired.int256_op_type.vnni"),
                std::string_view("packed_int_ops_retired.int128_op_type.logical"),
                std::string_view("packed_int_ops_retired.int256_op_type.logical"),
                std::string_view("packed_int_ops_retired.int128_op_type.aes"),
                std::string_view("packed_int_ops_retired.int256_op_type.aes"),
                std::string_view("packed_int_ops_retired.int128_op_type.convert_or_pack")
            }}
        },
        {
            std::string_view("group26"),
            6ull,
            {{
                std::string_view("packed_int_ops_retired.int256_op_type.convert_or_pack"),
                std::string_view("packed_int_ops_retired.int128_op_type.other_uops_not_included_in_previous_groups"),
                std::string_view("packed_int_ops_retired.int256_op_type.other_uops_not_included_in_previous_groups"),
                std::string_view("packed_int_ops_retired.int128_op_type.sub_eventa"),
                std::string_view("packed_int_ops_retired.int256_op_type.sub_eventa"),
                std::string_view("packed_int_ops_retired.int128_op_type.shift_or_rotate")
            }}
        },
        {
            std::string_view("group27"),
            6ull,
            {{
                std::string_view("packed_int_ops_retired.int256_op_type.shift_or_rotate"),
                std::string_view("packed_int_ops_retired.int128_op_type.sha"),
                std::string_view("packed_int_ops_retired.int256_op_type.sha"),
                std::string_view("fp_retx87_fp_ops"),
                std::string_view("retired_x87_fp_ops.add_sub_ops"),
                std::string_view("retired_x87_fp_ops.mul_ops")
            }}
        },
        {
            std::string_view("group28"),
            6ull,
            {{
                std::string_view("retired_x87_fp_ops.div_sqr_r_ops"),
                std::string_view("ls_dispatch.pure_ld"),
                std::string_view("ls_dispatch.pure_st"),
                std::string_view("ls_dispatch.ld_op_st"),
                std::string_view("cpuid"),
                std::string_view("clflush")
            }}
        },
        {
            std::string_view("group29"),
            6ull,
            {{
                std::string_view("l1_dtlb_reloads.tlb_reload4k_l2_hit"),
                std::string_view("l1_dtlb_reloads.tlb_reload_coalesced_page_hit"),
                std::string_view("l1_dtlb_reloads.tlb_reload2m_l2_hit"),
                std::string_view("l1_dtlb_reloads.tlb_reload1g_l2_hit"),
                std::string_view("l1_dtlb_reloads.tlb_reload4k_l2_miss"),
                std::string_view("l1_dtlb_reloads.tlb_reload_coalesced_page_miss")
            }}
        },
        {
            std::string_view("group30"),
            6ull,
            {{
                std::string_view("l1_dtlb_reloads.tlb_reload2m_l2_miss"),
                std::string_view("l1_dtlb_reloads.tlb_reload1g_l2_miss"),
                std::string_view("interrupts_taken.num_interrupts"),
                std::string_view("store_globally_visible_cancels_external.older_st_visible_dep_cancel"),
                std::string_view("ls_ld_misalign"),
                std::string_view("software_prefetch_dispatched.prefetch")
            }}
        },
        {
            std::string_view("group31"),
            6ull,
            {{
                std::string_view("software_prefetch_dispatched.prefetchnta"),
                std::string_view("ineffective_software_prefetches.dc_hit"),
                std::string_view("ineffective_software_prefetches.mab_hit"),
                std::string_view("bad_status_stli.stli_other"),
                std::string_view("ls_mab_allocates_by_type.ls_mab_allocation.hardware_prefetcher_allocations"),
                std::string_view("ls_mab_allocates_by_type.ls_mab_allocation.load_store_allocations")
            }}
        },
        {
            std::string_view("group32"),
            6ull,
            {{
                std::string_view("allocated_dc_misses"),
                std::string_view("any_dc_fills_by_data_source.local_l2"),
                std::string_view("any_dc_fills_by_data_source.local_ccx"),
                std::string_view("any_dc_fills_by_data_source.near_far_cache_near"),
                std::string_view("any_dc_fills_by_data_source.dram_io_near"),
                std::string_view("any_dc_fills_by_data_source.near_far_cache_far")
            }}
        },
        {
            std::string_view("group33"),
            6ull,
            {{
                std::string_view("any_dc_fills_by_data_source.dram_io_far"),
                std::string_view("demand_dc_fills_by_data_source.local_l2"),
                std::string_view("demand_dc_fills_by_data_source.local_ccx"),
                std::string_view("demand_dc_fills_by_data_source.near_far_cache_near"),
                std::string_view("demand_dc_fills_by_data_source.dram_io_near"),
                std::string_view("demand_dc_fills_by_data_source.near_far_cache_far")
            }}
        },
        {
            std::string_view("group34"),
            6ull,
            {{
                std::string_view("demand_dc_fills_by_data_source.dram_io_far"),
                std::string_view("dc_fills_hw_pf_any"),
                std::string_view("hardware_prefetch_data_cache_fills.local_l2"),
                std::string_view("hardware_prefetch_data_cache_fills.local_ccx"),
                std::string_view("hardware_prefetch_data_cache_fills.dram_io_near"),
                std::string_view("hardware_prefetch_data_cache_fills.near_far_cache_near")
            }}
        },
        {
            std::string_view("group35"),
            6ull,
            {{
                std::string_view("hardware_prefetch_data_cache_fills.near_far_cache_far"),
                std::string_view("hardware_prefetch_data_cache_fills.dram_io_far"),
                std::string_view("dc_fills_sw_pf_any"),
                std::string_view("software_prefetch_data_cache_fills.local_l2"),
                std::string_view("software_prefetch_data_cache_fills.local_ccx"),
                std::string_view("software_prefetch_data_cache_fills.dram_io_near")
            }}
        },
        {
            std::string_view("group36"),
            6ull,
            {{
                std::string_view("software_prefetch_data_cache_fills.near_far_cache_near"),
                std::string_view("software_prefetch_data_cache_fills.near_far_cache_far"),
                std::string_view("software_prefetch_data_cache_fills.dram_io_far"),
                std::string_view("any_dc_fills_by_data_source.alternate_memories_near_far"),
                std::string_view("demand_dc_fills_by_data_source.alternate_memories_near_far"),
                std::string_view("hardware_prefetch_data_cache_fills.alternate_memories_near_far")
            }}
        },
        {
            std::string_view("group37"),
            6ull,
            {{
                std::string_view("software_prefetch_data_cache_fills.alternate_memories_near_far"),
                std::string_view("wcb_close.full_line64b"),
                std::string_view("wcb_close"),
                std::string_view("smi"),
                std::string_view("retired_lock_instructions.lock_instructions.any_lock:k"),
                std::string_view("retired_lock_instructions.lock_instructions.bus_lock:k")
            }}
        },
        {
            std::string_view("group38"),
            6ull,
            {{
                std::string_view("retired_lock_instructions.lock_instructions.any_lock:u"),
                std::string_view("retired_lock_instructions.lock_instructions.bus_lock:u"),
                std::string_view("store_to_load_forward"),
                std::string_view("l2_req_group1"),
                std::string_view("l2_pf_l2_hit"),
                std::string_view("l2_pf_l3_hit")
            }}
        },
        {
            std::string_view("group39"),
            6ull,
            {{
                std::string_view("l2_pf_l3_miss"),
                std::string_view("l2_hit_iplus_d"),
                std::string_view("l2_miss_iplus_d"),
                std::string_view("l2hit1_ls_demand_req"),
                std::string_view("l2hit1_ls_demand_hit"),
                std::string_view("l2hit1_if_demand_hit")
            }}
        },
        {
            std::string_view("group40"),
            6ull,
            {{
                std::string_view("l29_rd_blk_l"),
                std::string_view("l29_rd_blk_x"),
                std::string_view("l29_rd_blk_cs"),
                std::string_view("l29_pf_to_l2"),
                std::string_view("l29_hw_pf"),
                std::string_view("l211_rdblk_cs_hit")
            }}
        },
        {
            std::string_view("group41"),
            6ull,
            {{
                std::string_view("l211_rd_blk_l_hit_x"),
                std::string_view("l211_rd_blk_l_hit_s"),
                std::string_view("l211_rd_blk_ch_to_x_hit"),
                std::string_view("l211_ls_miss"),
                std::string_view("l211_ic_hit_x"),
                std::string_view("l211_ic_hit_s")
            }}
        },
        {
            std::string_view("group42"),
            6ull,
            {{
                std::string_view("l211_ic_miss"),
                std::string_view("l2_fill_rsp_src_1_lcl_cache"),
                std::string_view("l2_fill_rsp_src_1_rmt_cache_near_cs"),
                std::string_view("l2_fill_rsp_src_1_rmt_cache_far_cs"),
                std::string_view("l2_fill_rsp_src_1_lcl_dram"),
                std::string_view("l2_fill_rsp_src_1_rmt_dram")
            }}
        },
        {
            std::string_view("group43"),
            1ull,
            {{
                std::string_view("l2_fill_rsp_src_1_rmt_scm"),
                std::string_view(""),
                std::string_view(""),
                std::string_view(""),
                std::string_view(""),
                std::string_view("")
            }}
        }
    }};

    static constexpr std::array<std::string_view, num_reports> reports = {{
        std::string_view("INIVersion_nv_core_all_core"),
        std::string_view("Section:PipelineUtilizationAnalysis_core"),
        std::string_view("Section:C1IPCANDPROCESSORUTILIZATION_core"),
        std::string_view("Section:GUESTANDHOSTINSTRUCTIONSANDCYCLES_core"),
        std::string_view("Section:C4DE_core"),
        std::string_view("Section:C2BP_core"),
        std::string_view("Section:C3ICandTLB_core"),
        std::string_view("Section:C5EX_core"),
        std::string_view("Section:C6-FP_core"),
        std::string_view("Section:C7LS_1_core"),
        std::string_view("Section:C10L2-OverallL2Hitstatistics(PTI)_core")
    }};

    static constexpr const zen_fam1a_event_group_t * find_group(const std::string_view name) noexcept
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

    static constexpr const zen_fam1a_event_group_t & get_group(const std::size_t index) noexcept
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

#endif /* __GMS_ZEN_FAM1A_CORE_CONFIG_H__ */
