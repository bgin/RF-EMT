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
#define DC_ACCESS2                   0x430229
#define DC_ACCESS3                   0x430429
#define IRP_PERF_L1_2                0x4300C0
#define OP_CACHE_MISS                0x20043048F
#define OP_CACHE_ACCESS              0x20043078F
#define IC_HIT                       0x10043078E
#define IC_MISS                      0x431060











#endif /*__GMS_ZEN_0x1A_0x0_WRITE_MASKS_H__*/