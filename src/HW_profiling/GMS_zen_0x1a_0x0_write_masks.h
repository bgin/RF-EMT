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

#ifndef __GMS_ZEN_0x1A_0x0_WRITE_MASKS_H__
#define __GMS_ZEN_0x1A_0x0_WRITE_MASKS_H__ 010120271232

/*
    CPU family: 0x10, model: 0x0, PMU write masks, i.e. the raw encoding of the performance 
    events directly writable MSR registers.
*/

#define CPU_CYCLES_USER              0x410076
#define RETIRED_INSTR_USER           0x4100C0
#define CPU_CYCLES_KERNEL            0x420076
#define RETIRED_INSTR_KERNEL         0x4200C0
#define RETIRED_BRANCH_INSTR         0x4300C2
#define RETIRED_BRANCH_INSTR_MISPRED 0x4300C3
#define RETIRED_LOCK_INSTR           0x430125
#define RETIRED_INSTR2               0x4300C0
#define RETIRED_SSE_AVX_FLOPS        0x430F03
#define RETIRED_SSE_AVX_FLOPS_MERGE  0xf004000ff
#define FP_DISPATCH_FAULTS           0x430F0E
#define IR_PERF_FP                   0x4300C0
#define RETIRED_OPS_AVX              0x4300C1
#define PACKED_512_UOPS_RETIRED      0x432008
#define PACKED_256_UOPS_RETIRED      0x431008
#define PACKED_128_UOPS_RETIRED      0x430808
#define SCALAR_MMX_X87_UOPS_RETIRED  0x430708
#define RETIRED_OPS_AVX1             0x4300C1
#define RETIRED_INSTR_AVX1           0x4300C0
#define SCALAR_UOPS_RETIRED          0x430408
#define MMX_UOPS_RETIRED             0x430208
#define X87_UOPS_RETIRED             0x430108
#define RETIRED_INSTR_AVX            0x4300C0
#define SSE_RETIRED_MMX_FP_INSTR     0x4304cb
#define MMX_RETIRED_MMX_FO_INSTR     0x4302cb
#define X87_RETIRED_MMX_FP_INSTR     0x4301cb
#define IR_PERF_L1                   0x4300C0
#define DC_ACCESS                    0x430129
#define DC_ACCESS2                             0x430229
#define DC_ACCESS3                             0x430429
#define IRP_PERF_L1_2                          0x4300C0
#define OP_CACHE_MISS                          0x20043048F
#define OP_CACHE_ACCESS                        0x20043078F
#define IC_HIT                                 0x10043078E
#define IC_MISS                                0x431060
#define DC_FILLS_FROM_SAME_CCX                 0x430244
#define DC_FILLS_FROM_EXT_CACHE_LOC            0x430444
#define DC_FILLS_FROM_LOCAL_MEMORY             0x430844
#define ALL_DC_FILLS1                          0x435F44
#define DC_FILLS_FROM_LOCAL_L2                 0x430144
#define DC_FILLS_FROM_EXT_CACHE_REM            0x431044
#define DC_FILLS_FROM_REMOTE_MEMORY            0x434044
#define ALL_DC_FILLS2                          0x435F44
#define DEMAND_DC_FILLS_FROM_SAME_CCX          0x430243
#define DEMAND_DC_FILLS_FROM_EXT_CACHE_LOCAL   0x430443
#define DEMAND_DC_FILLS_FROM_LOCAL_MEMORY      0x430843
#define ALL_DEMAND_FILLS1                      0x435F43
#define SWPF_DC_FILLS_FROM_DRAM_OR_IO_REM_NODE 0x434059
#define SWPF_DC_FILLS_FROM_CACHE_OTHER_CCX_REM_NODE 0x431059
#define SWPF_DC_FILLS_FROM_DRAM_OR_IO_LOC_NODE 0x430859
#define SWPF_DC_FILLS_FROM_CACHE_OTHER_CCX_LOC_NODE  0x430459
#define SWPF_DC_FILLS_FROM_L3_OR_OTHER_L2_SAME_CCX   0x430259
#define SWPF_DC_FILLS_FROM_LOCAL_L2            0x430159
#define HWPF_DC_FILLS_FROM_DRAM_OR_IO_REM_NODE 0x43405a
#define HWPF_DC_FILLS_FROM_CACHE_ANOTHER_CCX_REM_NODE 0x43105a
#define HWPF_DC_FILLS_FROM_DRAM_OR_IO_LOCAL_NODE  0x43085a
#define HWPF_DC_FILLS_FROM_CACHE_ANOTHER_CCX_LOC_NODE 0x43045a
#define HWPF_DC_FILLS_FROM_L3_OR_ANOTHER_L2_SAME_CCX  0x43025a
#define HWPF_DC_FILLS_FROM_LOCAL_L2                   0x43015a
#define L2_ACCESS_WITHOUT_PF                          0x43F160
#define L2_PF_HIT_IN_L2                               0x431F70
#define L2_PF_MISS_L2_HIT_IN_L3                       0x431F71
#define L2_PF_MISS_L2_L3                              0x431F72
#define L2_ACCESS_FROM_IC_MISS                        0x431060
#define L2_ACCESS_FROM_DC_MISS                        0x43E060
#define L2_MISS_IC                                    0x430164
#define L2_MISS_DC                                    0x430864
#define L2_HIT_IC                                     0x430664
#define L2_HIT_DC                                     0x43F064
#define L2_HIT_WITHOUT_PF                             0x43F664
#define L2_MISS_DC_CACHE                              0x430864
#define L2_PF_MISS_L2_HIT_IN_L3_CACHE                 0x431F71
#define L2_PF_MISS_L2_L3_CACHE                        0x431F72
#define IC_CACHE_MISS                                 0x431060
#define L2_ACCESS_FROM_DC_MISS_CACHE                  0x43E060
#define L2_MISS_IC_CACHE                              0x430164
#define L1_ITLB_MISS_L2_TLB_HIT                       0x430084
#define L1_ITLB_MISS_L2TLB_MISS                       0x430F85
#define L1_DTLB_MISS                                  0x43FF45
#define L2_DTLB_MISS                                  0x43F045 



#endif /*__GMS_ZEN_0x1A_0x0_WRITE_MASKS_H__*/