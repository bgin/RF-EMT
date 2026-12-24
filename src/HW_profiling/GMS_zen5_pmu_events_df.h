/* Copyright (C) Bernard Gingold, 2020-2026
 *
 * Read-only C17 configuration representation of AMD Family 0x1a (Zen 5)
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

#ifndef __GMS_ZEN5_PMU_EVENTS_DF_H__
#define __GMS_ZEN5_PMU_EVENTS_DF_H__ 241220261158



#if 0

  {
    "EventName": "bp_l1_tlb_miss_l2_tlb_hit",
    "EventCode": "0x84",
    "BriefDescription": "Instruction fetches that miss in the L1 ITLB but hit in the L2 ITLB."
  },
  {
    "EventName": "bp_l1_tlb_miss_l2_tlb_miss.if4k",
    "EventCode": "0x85",
    "BriefDescription": "Instruction fetches that miss in both the L1 and L2 ITLBs (page-table walks are requested) for 4k pages.",
    "UMask": "0x01"
  },
  {
    "EventName": "bp_l1_tlb_miss_l2_tlb_miss.if2m",
    "EventCode": "0x85",
    "BriefDescription": "Instruction fetches that miss in both the L1 and L2 ITLBs (page-table walks are requested) for 2M pages.",
    "UMask": "0x02"
  },
  {
    "EventName": "bp_l1_tlb_miss_l2_tlb_miss.if1g",
    "EventCode": "0x85",
    "BriefDescription": "Instruction fetches that miss in both the L1 and L2 ITLBs (page-table walks are requested) for 1G pages.",
    "UMask": "0x04"
  },
  {
    "EventName": "bp_l1_tlb_miss_l2_tlb_miss.coalesced_4k",
    "EventCode": "0x85",
    "BriefDescription": "Instruction fetches that miss in both the L1 and L2 ITLBs (page-table walks are requested) for coalesced pages. A coalesced page is a 16k page created from four adjacent 4k pages.",
    "UMask": "0x08"
  },
  {
    "EventName": "bp_l1_tlb_miss_l2_tlb_miss.all",
    "EventCode": "0x85",
    "BriefDescription": "Instruction fetches that miss in both the L1 and L2 ITLBs (page-table walks are requested) for all page sizes.",
    "UMask": "0x0f"
  },
  {
    "EventName": "bp_l2_btb_correct",
    "EventCode": "0x8b",
    "BriefDescription": "L2 branch prediction overrides existing prediction (speculative)."
  },
  {
    "EventName": "bp_dyn_ind_pred",
    "EventCode": "0x8e",
    "BriefDescription": "Dynamic indirect predictions (branch used the indirect predictor to make a prediction)."
  },
  {
    "EventName": "bp_de_redirect",
    "EventCode": "0x91",
    "BriefDescription": "Number of times an early redirect is sent to branch predictor. This happens when either the decoder or dispatch logic is able to detect that the branch predictor needs to be redirected."
  },
  {
    "EventName": "bp_l1_tlb_fetch_hit.if4k",
    "EventCode": "0x94",
    "BriefDescription": "Instruction fetches that hit in the L1 ITLB for 4k or coalesced pages. A coalesced page is a 16k page created from four adjacent 4k pages.",
    "UMask": "0x01"
  },
  {
    "EventName": "bp_l1_tlb_fetch_hit.if2m",
    "EventCode": "0x94",
    "BriefDescription": "Instruction fetches that hit in the L1 ITLB for 2M pages.",
    "UMask": "0x02"
  },
  {
    "EventName": "bp_l1_tlb_fetch_hit.if1g",
    "EventCode": "0x94",
    "BriefDescription": "Instruction fetches that hit in the L1 ITLB for 1G pages.",
    "UMask": "0x04"
  },
  {
    "EventName": "bp_l1_tlb_fetch_hit.all",
    "EventCode": "0x94",
    "BriefDescription": "Instruction fetches that hit in the L1 ITLB for all page sizes.",
    "UMask": "0x07"
  },
  {
    "EventName": "bp_redirects.resync",
    "EventCode": "0x9f",
    "BriefDescription": "Redirects of the branch predictor caused by resyncs.",
    "UMask": "0x01"
  },
  {
    "EventName": "bp_redirects.ex_redir",
    "EventCode": "0x9f",
    "BriefDescription": "Redirects of the branch predictor caused by mispredicts.",
    "UMask": "0x02"
  },
  {
    "EventName": "bp_redirects.all",
    "EventCode": "0x9f",
    "BriefDescription": "Redirects of the branch predictor."
  }

  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_0",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 0.",
    "EventCode": "0x1f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_1",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 1.",
    "EventCode": "0x5f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_2",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 2.",
    "EventCode": "0x9f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_3",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 3.",
    "EventCode": "0xdf",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_4",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 4.",
    "EventCode": "0x11f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_5",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 5.",
    "EventCode": "0x15f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_6",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 6.",
    "EventCode": "0x19f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_7",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 7.",
    "EventCode": "0x1df",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_8",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 8.",
    "EventCode": "0x21f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_9",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 9.",
    "EventCode": "0x25f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_10",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 10.",
    "EventCode": "0x29f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_read_data_beats_dram_11",
    "PublicDescription": "Read data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 11.",
    "EventCode": "0x2df",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_0",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 0.",
    "EventCode": "0x1f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_1",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 1.",
    "EventCode": "0x5f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_2",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 2.",
    "EventCode": "0x9f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_3",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 3.",
    "EventCode": "0xdf",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_4",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 4.",
    "EventCode": "0x11f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_5",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 5.",
    "EventCode": "0x15f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_6",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 6.",
    "EventCode": "0x19f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_7",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 7.",
    "EventCode": "0x1df",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_8",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 8.",
    "EventCode": "0x21f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_9",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 9.",
    "EventCode": "0x25f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_10",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 10.",
    "EventCode": "0x29f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_write_data_beats_dram_11",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local socket and DRAM Channel 11.",
    "EventCode": "0x2df",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_0",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 0.",
    "EventCode": "0x1f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_1",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 1.",
    "EventCode": "0x5f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_2",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 2.",
    "EventCode": "0x9f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_3",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 3.",
    "EventCode": "0xdf",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_4",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 4.",
    "EventCode": "0x11f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_5",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 5.",
    "EventCode": "0x15f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_6",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 6.",
    "EventCode": "0x19f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_7",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 7.",
    "EventCode": "0x1df",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_8",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 8.",
    "EventCode": "0x21f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_9",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 9.",
    "EventCode": "0x25f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_10",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 10.",
    "EventCode": "0x29f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_write_data_beats_dram_11",
    "PublicDescription": "Write data beats (64 bytes) for transactions between remote socket and DRAM Channel 11.",
    "EventCode": "0x2df",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_0",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 0.",
    "EventCode": "0x1f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_1",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 1.",
    "EventCode": "0x5f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_2",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 2.",
    "EventCode": "0x9f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_3",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 3.",
    "EventCode": "0xdf",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_4",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 4.",
    "EventCode": "0x11f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_5",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 5.",
    "EventCode": "0x15f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_6",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 6.",
    "EventCode": "0x19f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_7",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 7.",
    "EventCode": "0x1df",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_8",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 8.",
    "EventCode": "0x21f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_9",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 9.",
    "EventCode": "0x25f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_10",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 10.",
    "EventCode": "0x29f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_write_data_beats_dram_11",
    "PublicDescription": "Write data beats (64 bytes) for transactions between local or remote socket and DRAM Channel 11.",
    "EventCode": "0x2df",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_read_data_beats_io_0",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local socket and IO Root Complex 0.",
    "EventCode": "0x81f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_read_data_beats_io_1",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local socket and IO Root Complex 1.",
    "EventCode": "0x85f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_read_data_beats_io_2",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local socket and IO Root Complex 2.",
    "EventCode": "0x89f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_read_data_beats_io_3",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local socket and IO Root Complex 3.",
    "EventCode": "0x8df",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_read_data_beats_io_4",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local socket and IO Root Complex 4.",
    "EventCode": "0x91f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_read_data_beats_io_5",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local socket and IO Root Complex 5.",
    "EventCode": "0x95f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_read_data_beats_io_6",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local socket and IO Root Complex 6.",
    "EventCode": "0x99f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_read_data_beats_io_7",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local socket and IO Root Complex 7.",
    "EventCode": "0x9df",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_write_data_beats_io_0",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local socket and IO Root Complex 0.",
    "EventCode": "0x81f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_write_data_beats_io_1",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local socket and IO Root Complex 1.",
    "EventCode": "0x85f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_write_data_beats_io_2",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local socket and IO Root Complex 2.",
    "EventCode": "0x89f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_write_data_beats_io_3",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local socket and IO Root Complex 3.",
    "EventCode": "0x8df",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_write_data_beats_io_4",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local socket and IO Root Complex 4.",
    "EventCode": "0x91f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_write_data_beats_io_5",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local socket and IO Root Complex 5.",
    "EventCode": "0x95f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_write_data_beats_io_6",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local socket and IO Root Complex 6.",
    "EventCode": "0x99f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_upstream_write_data_beats_io_7",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local socket and IO Root Complex 7.",
    "EventCode": "0x9df",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_read_data_beats_io_0",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between remote socket and IO Root Complex 0.",
    "EventCode": "0x81f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_read_data_beats_io_1",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between remote socket and IO Root Complex 1.",
    "EventCode": "0x85f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_read_data_beats_io_2",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between remote socket and IO Root Complex 2.",
    "EventCode": "0x89f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_read_data_beats_io_3",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between remote socket and IO Root Complex 3.",
    "EventCode": "0x8df",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_read_data_beats_io_4",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between remote socket and IO Root Complex 4.",
    "EventCode": "0x91f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_read_data_beats_io_5",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between remote socket and IO Root Complex 5.",
    "EventCode": "0x95f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_read_data_beats_io_6",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between remote socket and IO Root Complex 6.",
    "EventCode": "0x99f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_read_data_beats_io_7",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between remote socket and IO Root Complex 7.",
    "EventCode": "0x9df",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_write_data_beats_io_0",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between remote socket and IO Root Complex 0.",
    "EventCode": "0x81f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_write_data_beats_io_1",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between remote socket and IO Root Complex 1.",
    "EventCode": "0x85f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_write_data_beats_io_2",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between remote socket and IO Root Complex 2.",
    "EventCode": "0x89f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_write_data_beats_io_3",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between remote socket and IO Root Complex 3.",
    "EventCode": "0x8df",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_write_data_beats_io_4",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between remote socket and IO Root Complex 4.",
    "EventCode": "0x91f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_write_data_beats_io_5",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between remote socket and IO Root Complex 5.",
    "EventCode": "0x95f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_write_data_beats_io_6",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between remote socket and IO Root Complex 6.",
    "EventCode": "0x99f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_upstream_write_data_beats_io_7",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between remote socket and IO Root Complex 7.",
    "EventCode": "0x9df",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_read_data_beats_io_0",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 0.",
    "EventCode": "0x81f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_read_data_beats_io_1",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 1.",
    "EventCode": "0x85f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_read_data_beats_io_2",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 2.",
    "EventCode": "0x89f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_read_data_beats_io_3",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 3.",
    "EventCode": "0x8df",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_read_data_beats_io_4",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 4.",
    "EventCode": "0x91f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_read_data_beats_io_5",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 5.",
    "EventCode": "0x95f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_read_data_beats_io_6",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 6.",
    "EventCode": "0x99f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_read_data_beats_io_7",
    "PublicDescription": "Upstream DMA read data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 7.",
    "EventCode": "0x9df",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_write_data_beats_io_0",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 0.",
    "EventCode": "0x81f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_write_data_beats_io_1",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 1.",
    "EventCode": "0x85f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_write_data_beats_io_2",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 2.",
    "EventCode": "0x89f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_write_data_beats_io_3",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 3.",
    "EventCode": "0x8df",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_write_data_beats_io_4",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 4.",
    "EventCode": "0x91f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_write_data_beats_io_5",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 5.",
    "EventCode": "0x95f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_write_data_beats_io_6",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 6.",
    "EventCode": "0x99f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_upstream_write_data_beats_io_7",
    "PublicDescription": "Upstream DMA write data beats (64 bytes) for transactions between local or remote socket and IO Root Complex 7.",
    "EventCode": "0x9df",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_0",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 0.",
    "EventCode": "0x41e",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_1",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 1.",
    "EventCode": "0x45e",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_2",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 2.",
    "EventCode": "0x49e",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_3",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 3.",
    "EventCode": "0x4de",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_4",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 4.",
    "EventCode": "0x51e",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_5",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 5.",
    "EventCode": "0x55e",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_6",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 6.",
    "EventCode": "0x59e",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_7",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 7.",
    "EventCode": "0x5de",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_8",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 8.",
    "EventCode": "0x41f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_9",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 9.",
    "EventCode": "0x45f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_10",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 10.",
    "EventCode": "0x49f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_11",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 11.",
    "EventCode": "0x4df",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_12",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 12.",
    "EventCode": "0x51f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_13",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 13.",
    "EventCode": "0x55f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_14",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 14.",
    "EventCode": "0x59f",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_cfi_15",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local socket and Core-to-Fabric Interface 15.",
    "EventCode": "0x5df",
    "UMask": "0x7fe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_0",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 0.",
    "EventCode": "0x41e",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_1",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 1.",
    "EventCode": "0x45e",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_2",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 2.",
    "EventCode": "0x49e",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_3",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 3.",
    "EventCode": "0x4de",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_4",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 4.",
    "EventCode": "0x51e",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_5",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 5.",
    "EventCode": "0x55e",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_6",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 6.",
    "EventCode": "0x59e",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_7",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 7.",
    "EventCode": "0x5de",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_8",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 8.",
    "EventCode": "0x41f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_9",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 9.",
    "EventCode": "0x45f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_10",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 10.",
    "EventCode": "0x49f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_11",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 11.",
    "EventCode": "0x4df",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_12",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 12.",
    "EventCode": "0x51f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_13",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 13.",
    "EventCode": "0x55f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_14",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 14.",
    "EventCode": "0x59f",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_cfi_15",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and Core-to-Fabric Interface 15.",
    "EventCode": "0x5df",
    "UMask": "0x7ff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_0",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 0.",
    "EventCode": "0x41e",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_1",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 1.",
    "EventCode": "0x45e",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_2",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 2.",
    "EventCode": "0x49e",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_3",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 3.",
    "EventCode": "0x4de",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_4",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 4.",
    "EventCode": "0x51e",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_5",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 5.",
    "EventCode": "0x55e",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_6",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 6.",
    "EventCode": "0x59e",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_7",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 7.",
    "EventCode": "0x5de",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_8",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 8.",
    "EventCode": "0x41f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_9",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 9.",
    "EventCode": "0x45f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_10",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 10.",
    "EventCode": "0x49f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_11",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 11.",
    "EventCode": "0x4df",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_12",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 12.",
    "EventCode": "0x51f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_13",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 13.",
    "EventCode": "0x55f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_14",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 14.",
    "EventCode": "0x59f",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_inbound_data_beats_cfi_15",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between remote socket and Core-to-Fabric Interface 15.",
    "EventCode": "0x5df",
    "UMask": "0xbfe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_0",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 0.",
    "EventCode": "0x41e",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_1",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 1.",
    "EventCode": "0x45e",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_2",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 2.",
    "EventCode": "0x49e",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_3",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 3.",
    "EventCode": "0x4de",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_4",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 4.",
    "EventCode": "0x51e",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_5",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 5.",
    "EventCode": "0x55e",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_6",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 6.",
    "EventCode": "0x59e",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_7",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 7.",
    "EventCode": "0x5de",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_8",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 8.",
    "EventCode": "0x41f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_9",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 9.",
    "EventCode": "0x45f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_10",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 10.",
    "EventCode": "0x49f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_11",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 11.",
    "EventCode": "0x4df",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_12",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 12.",
    "EventCode": "0x51f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_13",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 13.",
    "EventCode": "0x55f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_14",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 14.",
    "EventCode": "0x59f",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "remote_socket_outbound_data_beats_cfi_15",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between remote socket and Core-to-Fabric Interface 15.",
    "EventCode": "0x5df",
    "UMask": "0xbff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_0",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 0.",
    "EventCode": "0x41e",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_1",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 1.",
    "EventCode": "0x45e",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_2",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 2.",
    "EventCode": "0x49e",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_3",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 3.",
    "EventCode": "0x4de",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_4",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 4.",
    "EventCode": "0x51e",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_5",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 5.",
    "EventCode": "0x55e",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_6",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 6.",
    "EventCode": "0x59e",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_7",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 7.",
    "EventCode": "0x5de",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_8",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 8.",
    "EventCode": "0x41f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_9",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 9.",
    "EventCode": "0x45f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_10",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 10.",
    "EventCode": "0x49f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_11",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 11.",
    "EventCode": "0x4df",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_12",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 12.",
    "EventCode": "0x51f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_13",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 13.",
    "EventCode": "0x55f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_14",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 14.",
    "EventCode": "0x59f",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_inbound_data_beats_cfi_15",
    "PublicDescription": "Inbound data beats (32 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 15.",
    "EventCode": "0x5df",
    "UMask": "0xffe",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_0",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 0.",
    "EventCode": "0x41e",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_1",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 1.",
    "EventCode": "0x45e",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_2",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 2.",
    "EventCode": "0x49e",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_3",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 3.",
    "EventCode": "0x4de",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_4",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 4.",
    "EventCode": "0x51e",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_5",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 5.",
    "EventCode": "0x55e",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_6",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 6.",
    "EventCode": "0x59e",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_7",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 7.",
    "EventCode": "0x5de",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_8",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 8.",
    "EventCode": "0x41f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_9",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 9.",
    "EventCode": "0x45f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_10",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 10.",
    "EventCode": "0x49f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_11",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 11.",
    "EventCode": "0x4df",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_12",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 12.",
    "EventCode": "0x51f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_13",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 13.",
    "EventCode": "0x55f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_14",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 14.",
    "EventCode": "0x59f",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_or_remote_socket_outbound_data_beats_cfi_15",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local or remote socket and Core-to-Fabric Interface 15.",
    "EventCode": "0x5df",
    "UMask": "0xfff",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_link_0",
    "PublicDescription": "Inbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 0.",
    "EventCode": "0xd5f",
    "UMask": "0xf3f",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_link_1",
    "PublicDescription": "Inbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 1.",
    "EventCode": "0xd9f",
    "UMask": "0xf3f",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_link_2",
    "PublicDescription": "Inbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 2.",
    "EventCode": "0xddf",
    "UMask": "0xf3f",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_link_3",
    "PublicDescription": "Inbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 3.",
    "EventCode": "0xe1f",
    "UMask": "0xf3f",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_link_4",
    "PublicDescription": "Inbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 4.",
    "EventCode": "0xe5f",
    "UMask": "0xf3f",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_inbound_data_beats_link_5",
    "PublicDescription": "Inbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 5.",
    "EventCode": "0xe9f",
    "UMask": "0xf3f",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_link_0",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 0.",
    "EventCode": "0xd5f",
    "UMask": "0xf3e",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_link_1",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 1.",
    "EventCode": "0xd9f",
    "UMask": "0xf3e",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_link_2",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 2.",
    "EventCode": "0xddf",
    "UMask": "0xf3e",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_link_3",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 3.",
    "EventCode": "0xe1f",
    "UMask": "0xf3e",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_link_4",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 4.",
    "EventCode": "0xe5f",
    "UMask": "0xf3e",
    "PerPkg": "1",
    "Unit": "DFPMC"
  },
  {
    "EventName": "local_socket_outbound_data_beats_link_5",
    "PublicDescription": "Outbound data beats (64 bytes) for transactions between local socket and remote socket over Cross-socket Link 5.",
    "EventCode": "0xe9f",
    "UMask": "0xf3e",
    "PerPkg": "1",
    "Unit": "DFPMC"
  }

  {
    "EventName": "de_op_queue_empty",
    "EventCode": "0xa9",
    "BriefDescription": "Cycles where the op queue is empty. Such cycles indicate that the front-end is not delivering instructions fast enough."
  },
  {
    "EventName": "de_src_op_disp.x86_decoder",
    "EventCode": "0xaa",
    "BriefDescription": "Ops dispatched from x86 decoder.",
    "UMask": "0x01"
  },
  {
    "EventName": "de_src_op_disp.op_cache",
    "EventCode": "0xaa",
    "BriefDescription": "Ops dispatched from op cache.",
    "UMask": "0x02"
  },
  {
    "EventName": "de_src_op_disp.all",
    "EventCode": "0xaa",
    "BriefDescription": "Ops dispatched from any source.",
    "UMask": "0x07"
  },
  {
    "EventName": "de_dis_ops_from_decoder.any_fp_dispatch",
    "EventCode": "0xab",
    "BriefDescription": "Number of ops dispatched to the floating-point unit.",
    "UMask": "0x04"
  },
  {
    "EventName": "de_dis_ops_from_decoder.any_integer_dispatch",
    "EventCode": "0xab",
    "BriefDescription": "Number of ops dispatched to the integer execution unit.",
    "UMask": "0x08"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part1.int_phy_reg_file_rsrc_stall",
    "EventCode": "0xae",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to an integer physical register file resource stall.",
    "UMask": "0x01"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part1.load_queue_rsrc_stall",
    "EventCode": "0xae",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to a lack of load queue tokens.",
    "UMask": "0x02"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part1.store_queue_rsrc_stall",
    "EventCode": "0xae",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to a lack of store queue tokens.",
    "UMask": "0x04"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part1.taken_brnch_buffer_rsrc",
    "EventCode": "0xae",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to a taken branch buffer resource stall.",
    "UMask": "0x10"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part1.fp_sch_rsrc_stall",
    "EventCode": "0xae",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to a floating-point non-schedulable queue token stall.",
    "UMask": "0x40"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part2.al_tokens",
    "EventCode": "0xaf",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to unavailability of ALU tokens.",
    "UMask": "0x01"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part2.ag_tokens",
    "EventCode": "0xaf",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to unavailability of agen tokens.",
    "UMask": "0x02"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part2.ex_flush_recovery",
    "EventCode": "0xaf",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to a pending integer execution flush recovery.",
    "UMask": "0x04"
  },
  {
    "EventName": "de_dispatch_stall_cycle_dynamic_tokens_part2.retq",
    "EventCode": "0xaf",
    "BriefDescription": "Cycles where a dispatch group is valid but does not get dispatched due to unavailability of retire queue tokens.",
    "UMask": "0x20"
  },
  {
    "EventName": "de_no_dispatch_per_slot.no_ops_from_frontend",
    "EventCode": "0x1a0",
    "BriefDescription": "In each cycle counts dispatch slots left empty because the front-end did not supply ops.",
    "UMask": "0x01"
  },
  {
    "EventName": "de_no_dispatch_per_slot.backend_stalls",
    "EventCode": "0x1a0",
    "BriefDescription": "In each cycle counts ops unable to dispatch because of back-end stalls.",
    "UMask": "0x1e"
  },
  {
    "EventName": "de_no_dispatch_per_slot.smt_contention",
    "EventCode": "0x1a0",
    "BriefDescription": "In each cycle counts ops unable to dispatch because the dispatch cycle was granted to the other SMT thread.",
    "UMask": "0x60"
  },
  {
    "EventName": "de_additional_resource_stalls.dispatch_stalls",
    "EventCode": "0x1a2",
    "BriefDescription": "Counts additional cycles where dispatch is stalled due to a lack of dispatch resources.",
    "UMask": "0x30"
  }

  {
    "EventName": "ex_ret_instr",
    "EventCode": "0xc0",
    "BriefDescription": "Retired instructions."
  },
  {
    "EventName": "ex_ret_ops",
    "EventCode": "0xc1",
    "BriefDescription": "Retired macro-ops."
  },
  {
    "EventName": "ex_ret_brn",
    "EventCode": "0xc2",
    "BriefDescription": "Retired branch instructions (all types of architectural control flow changes, including exceptions and interrupts)."
  },
  {
    "EventName": "ex_ret_brn_misp",
    "EventCode": "0xc3",
    "BriefDescription": "Retired branch instructions mispredicted."
  },
  {
    "EventName": "ex_ret_brn_tkn",
    "EventCode": "0xc4",
    "BriefDescription": "Retired taken branch instructions (all types of architectural control flow changes, including exceptions and interrupts)."
  },
  {
    "EventName": "ex_ret_brn_tkn_misp",
    "EventCode": "0xc5",
    "BriefDescription": "Retired taken branch instructions mispredicted."
  },
  {
    "EventName": "ex_ret_brn_far",
    "EventCode": "0xc6",
    "BriefDescription": "Retired far control transfers (far call/jump/return, IRET, SYSCALL and SYSRET, plus exceptions and interrupts). Far control transfers are not subject to branch prediction."
  },
  {
    "EventName": "ex_ret_near_ret",
    "EventCode": "0xc8",
    "BriefDescription": "Retired near returns (RET or RET Iw)."
  },
  {
    "EventName": "ex_ret_near_ret_mispred",
    "EventCode": "0xc9",
    "BriefDescription": "Retired near returns mispredicted. Each misprediction incurs the same penalty as a mispredicted conditional branch instruction."
  },
  {
    "EventName": "ex_ret_brn_ind_misp",
    "EventCode": "0xca",
    "BriefDescription": "Retired indirect branch instructions mispredicted (only EX mispredicts). Each misprediction incurs the same penalty as a mispredicted conditional branch instruction."
  },
  {
    "EventName": "ex_ret_mmx_fp_instr.x87",
    "EventCode": "0xcb",
    "BriefDescription": "Retired x87 instructions.",
    "UMask": "0x01"
  },
  {
    "EventName": "ex_ret_mmx_fp_instr.mmx",
    "EventCode": "0xcb",
    "BriefDescription": "Retired MMX instructions.",
    "UMask": "0x02"
  },
  {
    "EventName": "ex_ret_mmx_fp_instr.sse",
    "EventCode": "0xcb",
    "BriefDescription": "Retired SSE instructions (includes SSE, SSE2, SSE3, SSSE3, SSE4A, SSE41, SSE42 and AVX).",
    "UMask": "0x04"
  },
  {
    "EventName": "ex_ret_ind_brch_instr",
    "EventCode": "0xcc",
    "BriefDescription": "Retired indirect branch instructions."
  },
  {
    "EventName": "ex_ret_cond",
    "EventCode": "0xd1",
    "BriefDescription": "Retired conditional branch instructions."
  },
  {
    "EventName": "ex_div_busy",
    "EventCode": "0xd3",
    "BriefDescription": "Number of cycles the divider is busy."
  },
  {
    "EventName": "ex_div_count",
    "EventCode": "0xd4",
    "BriefDescription": "Divide ops executed."
  },
  {
    "EventName": "ex_no_retire.empty",
    "EventCode": "0xd6",
    "BriefDescription": "Cycles with no retire due  to the lack of valid ops in the retire queue (may be caused by front-end bottlenecks or pipeline redirects).",
    "UMask": "0x01"
  },
  {
    "EventName": "ex_no_retire.not_complete",
    "EventCode": "0xd6",
    "BriefDescription": "Cycles with no retire while the oldest op is waiting to be executed.",
    "UMask": "0x02"
  },
  {
    "EventName": "ex_no_retire.other",
    "EventCode": "0xd6",
    "BriefDescription": "Cycles with no retire caused by other reasons (retire breaks, traps, faults, etc.).",
    "UMask": "0x08"
  },
  {
    "EventName": "ex_no_retire.thread_not_selected",
    "EventCode": "0xd6",
    "BriefDescription": "Cycles with no retire because thread arbitration did not select the thread.",
    "UMask": "0x10"
  },
  {
    "EventName": "ex_no_retire.load_not_complete",
    "EventCode": "0xd6",
    "BriefDescription": "Cycles with no retire while the oldest op is waiting for load data.",
    "UMask": "0xa2"
  },
  {
    "EventName": "ex_no_retire.all",
    "EventCode": "0xd6",
    "BriefDescription": "Cycles with no retire for any reason.",
    "UMask": "0x1b"
  },
  {
    "EventName": "ex_ret_ucode_instr",
    "EventCode": "0x1c1",
    "BriefDescription": "Retired microcoded instructions."
  },
  {
    "EventName": "ex_ret_ucode_ops",
    "EventCode": "0x1c2",
    "BriefDescription": "Retired microcode ops."
  },
  {
    "EventName": "ex_ret_msprd_brnch_instr_dir_msmtch",
    "EventCode": "0x1c7",
    "BriefDescription": "Retired branch instructions mispredicted due to direction mismatch."
  },
  {
    "EventName": "ex_ret_uncond_brnch_instr_mispred",
    "EventCode": "0x1c8",
    "BriefDescription": "Retired unconditional indirect branch instructions mispredicted."
  },
  {
    "EventName": "ex_ret_uncond_brnch_instr",
    "EventCode": "0x1c9",
    "BriefDescription": "Retired unconditional branch instructions."
  },
  {
    "EventName": "ex_tagged_ibs_ops.ibs_tagged_ops",
    "EventCode": "0x1cf",
    "BriefDescription": "Ops tagged by IBS.",
    "UMask": "0x01"
  },
  {
    "EventName": "ex_tagged_ibs_ops.ibs_tagged_ops_ret",
    "EventCode": "0x1cf",
    "BriefDescription": "Ops tagged by IBS that retired.",
    "UMask": "0x02"
  },
  {
    "EventName": "ex_tagged_ibs_ops.ibs_count_rollover",
    "EventCode": "0x1cf",
    "BriefDescription": "Ops not tagged by IBS due to a previous tagged op that has not yet signaled interrupt.",
    "UMask": "0x04"
  },
  {
    "EventName": "ex_ret_fused_instr",
    "EventCode": "0x1d0",
    "BriefDescription": "Retired fused instructions."
  }

  {
    "EventName": "fp_ret_x87_fp_ops.add_sub_ops",
    "EventCode": "0x02",
    "BriefDescription": "Retired x87 floating-point add and subtract ops.",
    "UMask": "0x01"
  },
  {
    "EventName": "fp_ret_x87_fp_ops.mul_ops",
    "EventCode": "0x02",
    "BriefDescription": "Retired x87 floating-point multiply ops.",
    "UMask": "0x02"
  },
  {
    "EventName": "fp_ret_x87_fp_ops.div_sqrt_ops",
    "EventCode": "0x02",
    "BriefDescription": "Retired x87 floating-point divide and square root ops.",
    "UMask": "0x04"
  },
  {
    "EventName": "fp_ret_x87_fp_ops.all",
    "EventCode": "0x02",
    "BriefDescription": "Retired x87 floating-point ops of all types.",
    "UMask": "0x07"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.add_sub_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point add and subtract ops.",
    "UMask": "0x01"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.mult_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point multiply ops.",
    "UMask": "0x02"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.div_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point divide and square root ops.",
    "UMask": "0x04"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.mac_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point multiply-accumulate ops (each operation is counted as 2 ops).",
    "UMask": "0x08"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.bfloat16_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point bfloat16 ops.",
    "UMask": "0x20"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.scalar_single_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point scalar single-precision ops.",
    "UMask": "0x40"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.packed_single_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point packed single-precision ops.",
    "UMask": "0x60"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.scalar_double_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point scalar double-precision ops.",
    "UMask": "0x80"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.packed_double_flops",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point packed double-precision ops.",
    "UMask": "0xa0"
  },
  {
    "EventName": "fp_ret_sse_avx_ops.all",
    "EventCode": "0x03",
    "BriefDescription": "Retired SSE and AVX floating-point ops of all types.",
    "UMask": "0x0f"
  },
  {
    "EventName": "fp_ops_retired_by_width.x87_uops_retired",
    "EventCode": "0x08",
    "BriefDescription": "Retired x87 floating-point ops.",
    "UMask": "0x01"
  },
  {
    "EventName": "fp_ops_retired_by_width.mmx_uops_retired",
    "EventCode": "0x08",
    "BriefDescription": "Retired MMX floating-point ops.",
    "UMask": "0x02"
  },
  {
    "EventName": "fp_ops_retired_by_width.scalar_uops_retired",
    "EventCode": "0x08",
    "BriefDescription": "Retired scalar floating-point ops.",
    "UMask": "0x04"
  },
  {
    "EventName": "fp_ops_retired_by_width.pack_128_uops_retired",
    "EventCode": "0x08",
    "BriefDescription": "Retired packed 128-bit floating-point ops.",
    "UMask": "0x08"
  },
  {
    "EventName": "fp_ops_retired_by_width.pack_256_uops_retired",
    "EventCode": "0x08",
    "BriefDescription": "Retired packed 256-bit floating-point ops.",
    "UMask": "0x10"
  },
  {
    "EventName": "fp_ops_retired_by_width.pack_512_uops_retired",
    "EventCode": "0x08",
    "BriefDescription": "Retired packed 512-bit floating-point ops.",
    "UMask": "0x20"
  },
  {
    "EventName": "fp_ops_retired_by_width.all",
    "EventCode": "0x08",
    "BriefDescription": "Retired floating-point ops of all widths.",
    "UMask": "0x3f"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_add",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point add ops.",
    "UMask": "0x01"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_sub",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point subtract ops.",
    "UMask": "0x02"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_mul",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point multiply ops.",
    "UMask": "0x03"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_mac",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point multiply-accumulate ops.",
    "UMask": "0x04"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_div",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point divide ops.",
    "UMask": "0x05"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_sqrt",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point square root ops.",
    "UMask": "0x06"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_cmp",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point compare ops.",
    "UMask": "0x07"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_cvt",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point convert ops.",
    "UMask": "0x08"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_blend",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point blend ops.",
    "UMask": "0x09"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_other",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point ops of other types.",
    "UMask": "0x0e"
  },
  {
    "EventName": "fp_ops_retired_by_type.scalar_all",
    "EventCode": "0x0a",
    "BriefDescription": "Retired scalar floating-point ops of all types.",
    "UMask": "0x0f"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_add",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point add ops.",
    "UMask": "0x10"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_sub",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point subtract ops.",
    "UMask": "0x20"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_mul",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point multiply ops.",
    "UMask": "0x30"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_mac",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point multiply-accumulate ops.",
    "UMask": "0x40"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_div",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point divide ops.",
    "UMask": "0x50"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_sqrt",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point square root ops.",
    "UMask": "0x60"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_cmp",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point compare ops.",
    "UMask": "0x70"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_cvt",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point convert ops.",
    "UMask": "0x80"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_blend",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point blend ops.",
    "UMask": "0x90"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_shuffle",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point shuffle ops (may include instructions not necessarily thought of as including shuffles e.g. horizontal add, dot product, and certain MOV instructions).",
    "UMask": "0xb0"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_logical",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point logical ops.",
    "UMask": "0xd0"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_other",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point ops of other types.",
    "UMask": "0xe0"
  },
  {
    "EventName": "fp_ops_retired_by_type.vector_all",
    "EventCode": "0x0a",
    "BriefDescription": "Retired vector floating-point ops of all types.",
    "UMask": "0xf0"
  },
  {
    "EventName": "fp_ops_retired_by_type.all",
    "EventCode": "0x0a",
    "BriefDescription": "Retired floating-point ops of all types.",
    "UMask": "0xff"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_add",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer add.",
    "UMask": "0x01"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_sub",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer subtract ops.",
    "UMask": "0x02"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_mul",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer multiply ops.",
    "UMask": "0x03"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_mac",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer multiply-accumulate ops.",
    "UMask": "0x04"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_cmp",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer compare ops.",
    "UMask": "0x07"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_shift",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer shift ops.",
    "UMask": "0x09"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_mov",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer MOV ops.",
    "UMask": "0x0a"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_shuffle",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer shuffle ops (may include instructions not necessarily thought of as including shuffles e.g. horizontal add, dot product, and certain MOV instructions).",
    "UMask": "0x0b"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_pack",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer pack ops.",
    "UMask": "0x0c"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_logical",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer logical ops.",
    "UMask": "0x0d"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_other",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer multiply ops of other types.",
    "UMask": "0x0e"
  },
  {
    "EventName": "sse_avx_ops_retired.mmx_all",
    "EventCode": "0x0b",
    "BriefDescription": "Retired MMX integer ops of all types.",
    "UMask": "0x0f"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_add",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer add ops.",
    "UMask": "0x10"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_sub",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer subtract ops.",
    "UMask": "0x20"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_mul",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer multiply ops.",
    "UMask": "0x30"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_mac",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer multiply-accumulate ops.",
    "UMask": "0x40"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_aes",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer AES ops.",
    "UMask": "0x50"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_sha",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer SHA ops.",
    "UMask": "0x60"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_cmp",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer compare ops.",
    "UMask": "0x70"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_clm",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer CLM ops.",
    "UMask": "0x80"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_shift",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer shift ops.",
    "UMask": "0x90"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_mov",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer MOV ops.",
    "UMask": "0xa0"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_shuffle",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer shuffle ops (may include instructions not necessarily thought of as including shuffles e.g. horizontal add, dot product, and certain MOV instructions).",
    "UMask": "0xb0"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_pack",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer pack ops.",
    "UMask": "0xc0"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_logical",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer logical ops.",
    "UMask": "0xd0"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_other",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer ops of other types.",
    "UMask": "0xe0"
  },
  {
    "EventName": "sse_avx_ops_retired.sse_avx_all",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE and AVX integer ops of all types.",
    "UMask": "0xf0"
  },
  {
    "EventName": "sse_avx_ops_retired.all",
    "EventCode": "0x0b",
    "BriefDescription": "Retired SSE, AVX and MMX integer ops of all types.",
    "UMask": "0xff"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_add",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point add ops.",
    "UMask": "0x01"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_sub",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point subtract ops.",
    "UMask": "0x02"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_mul",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point multiply ops.",
    "UMask": "0x03"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_mac",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point multiply-accumulate ops.",
    "UMask": "0x04"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_div",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point divide ops.",
    "UMask": "0x05"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_sqrt",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point square root ops.",
    "UMask": "0x06"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_cmp",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point compare ops.",
    "UMask": "0x07"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_cvt",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point convert ops.",
    "UMask": "0x08"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_blend",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point blend ops.",
    "UMask": "0x09"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_shuffle",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point shuffle ops (may include instructions not necessarily thought of as including shuffles e.g. horizontal add, dot product, and certain MOV instructions).",
    "UMask": "0x0b"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_logical",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point logical ops.",
    "UMask": "0x0d"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_other",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point ops of other types.",
    "UMask": "0x0e"
  },
  {
    "EventName": "fp_pack_ops_retired.fp128_all",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 128-bit packed floating-point ops of all types.",
    "UMask": "0x0f"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_add",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point add ops.",
    "UMask": "0x10"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_sub",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point subtract ops.",
    "UMask": "0x20"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_mul",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point multiply ops.",
    "UMask": "0x30"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_mac",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point multiply-accumulate ops.",
    "UMask": "0x40"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_div",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point divide ops.",
    "UMask": "0x50"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_sqrt",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point square root ops.",
    "UMask": "0x60"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_cmp",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point compare ops.",
    "UMask": "0x70"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_cvt",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point convert ops.",
    "UMask": "0x80"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_blend",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point blend ops.",
    "UMask": "0x90"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_shuffle",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point shuffle ops (may include instructions not necessarily thought of as including shuffles e.g. horizontal add, dot product, and certain MOV instructions).",
    "UMask": "0xb0"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_logical",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point logical ops.",
    "UMask": "0xd0"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_other",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point ops of other types.",
    "UMask": "0xe0"
  },
  {
    "EventName": "fp_pack_ops_retired.fp256_all",
    "EventCode": "0x0c",
    "BriefDescription": "Retired 256-bit packed floating-point ops of all types.",
    "UMask": "0xf0"
  },
  {
    "EventName": "fp_pack_ops_retired.all",
    "EventCode": "0x0c",
    "BriefDescription": "Retired packed floating-point ops of all types.",
    "UMask": "0xff"
  },
  {
    "EventName": "packed_int_op_type.int128_add",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer add ops.",
    "UMask": "0x01"
  },
  {
    "EventName": "packed_int_op_type.int128_sub",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer subtract ops.",
    "UMask": "0x02"
  },
  {
    "EventName": "packed_int_op_type.int128_mul",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer multiply ops.",
    "UMask": "0x03"
  },
  {
    "EventName": "packed_int_op_type.int128_mac",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer multiply-accumulate ops.",
    "UMask": "0x04"
  },
  {
    "EventName": "packed_int_op_type.int128_aes",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer AES ops.",
    "UMask": "0x05"
  },
  {
    "EventName": "packed_int_op_type.int128_sha",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer SHA ops.",
    "UMask": "0x06"
  },
  {
    "EventName": "packed_int_op_type.int128_cmp",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer compare ops.",
    "UMask": "0x07"
  },
  {
    "EventName": "packed_int_op_type.int128_clm",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer CLM ops.",
    "UMask": "0x08"
  },
  {
    "EventName": "packed_int_op_type.int128_shift",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer shift ops.",
    "UMask": "0x09"
  },
  {
    "EventName": "packed_int_op_type.int128_mov",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer MOV ops.",
    "UMask": "0x0a"
  },
  {
    "EventName": "packed_int_op_type.int128_shuffle",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer shuffle ops (may include instructions not necessarily thought of as including shuffles e.g. horizontal add, dot product, and certain MOV instructions).",
    "UMask": "0x0b"
  },
  {
    "EventName": "packed_int_op_type.int128_pack",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer pack ops.",
    "UMask": "0x0c"
  },
  {
    "EventName": "packed_int_op_type.int128_logical",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer logical ops.",
    "UMask": "0x0d"
  },
  {
    "EventName": "packed_int_op_type.int128_other",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer ops of other types.",
    "UMask": "0x0e"
  },
  {
    "EventName": "packed_int_op_type.int128_all",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 128-bit packed integer ops of all types.",
    "UMask": "0x0f"
  },
  {
    "EventName": "packed_int_op_type.int256_add",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer add ops.",
    "UMask": "0x10"
  },
  {
    "EventName": "packed_int_op_type.int256_sub",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer subtract ops.",
    "UMask": "0x20"
  },
  {
    "EventName": "packed_int_op_type.int256_mul",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer multiply ops.",
    "UMask": "0x30"
  },
  {
    "EventName": "packed_int_op_type.int256_mac",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer multiply-accumulate ops.",
    "UMask": "0x40"
  },
  {
    "EventName": "packed_int_op_type.int256_cmp",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer compare ops.",
    "UMask": "0x70"
  },
  {
    "EventName": "packed_int_op_type.int256_shift",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer shift ops.",
    "UMask": "0x90"
  },
  {
    "EventName": "packed_int_op_type.int256_mov",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer MOV ops.",
    "UMask": "0xa0"
  },
  {
    "EventName": "packed_int_op_type.int256_shuffle",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer shuffle ops (may include instructions not necessarily thought of as including shuffles e.g. horizontal add, dot product, and certain MOV instructions).",
    "UMask": "0xb0"
  },
  {
    "EventName": "packed_int_op_type.int256_pack",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer pack ops.",
    "UMask": "0xc0"
  },
  {
    "EventName": "packed_int_op_type.int256_logical",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer logical ops.",
    "UMask": "0xd0"
  },
  {
    "EventName": "packed_int_op_type.int256_other",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer ops of other types.",
    "UMask": "0xe0"
  },
  {
    "EventName": "packed_int_op_type.int256_all",
    "EventCode": "0x0d",
    "BriefDescription": "Retired 256-bit packed integer ops of all types.",
    "UMask": "0xf0"
  },
  {
    "EventName": "packed_int_op_type.all",
    "EventCode": "0x0d",
    "BriefDescription": "Retired packed integer ops of all types.",
    "UMask": "0xff"
  },
  {
    "EventName": "fp_disp_faults.x87_fill_fault",
    "EventCode": "0x0e",
    "BriefDescription": "Floating-point dispatch faults for x87 fills.",
    "UMask": "0x01"
  },
  {
    "EventName": "fp_disp_faults.xmm_fill_fault",
    "EventCode": "0x0e",
    "BriefDescription": "Floating-point dispatch faults for XMM fills.",
    "UMask": "0x02"
  },
  {
    "EventName": "fp_disp_faults.ymm_fill_fault",
    "EventCode": "0x0e",
    "BriefDescription": "Floating-point dispatch faults for YMM fills.",
    "UMask": "0x04"
  },
  {
    "EventName": "fp_disp_faults.ymm_spill_fault",
    "EventCode": "0x0e",
    "BriefDescription": "Floating-point dispatch faults for YMM spills.",
    "UMask": "0x08"
  },
  {
    "EventName": "fp_disp_faults.sse_avx_all",
    "EventCode": "0x0e",
    "BriefDescription": "Floating-point dispatch faults of all types for SSE and AVX ops.",
    "UMask": "0x0e"
  },
  {
    "EventName": "fp_disp_faults.all",
    "EventCode": "0x0e",
    "BriefDescription": "Floating-point dispatch faults of all types.",
    "UMask": "0x0f"
  }

  {
    "EventName": "ic_cache_fill_l2",
    "EventCode": "0x82",
    "BriefDescription": "Instruction cache lines (64 bytes) fulfilled from the L2 cache."
  },
  {
    "EventName": "ic_cache_fill_sys",
    "EventCode": "0x83",
    "BriefDescription": "Instruction cache lines (64 bytes) fulfilled from system memory or another cache."
  },
  {
    "EventName": "ic_fetch_ibs_events.fetch_tagged",
    "EventCode": "0x188",
    "BriefDescription": "Fetches tagged by Fetch IBS. Not all tagged fetches result in a valid sample and an IBS interrupt.",
    "UMask": "0x02"
  },
  {
    "EventName": "ic_fetch_ibs_events.sample_discarded",
    "EventCode": "0x188",
    "BriefDescription": "Fetches discarded after being tagged by Fetch IBS due to reasons other than IBS filtering.",
    "UMask": "0x04"
  },
  {
    "EventName": "ic_fetch_ibs_events.sample_filtered",
    "EventCode": "0x188",
    "BriefDescription": "Fetches discarded after being tagged by Fetch IBS due to IBS filtering.",
    "UMask": "0x08"
  },
  {
    "EventName": "ic_fetch_ibs_events.sample_valid",
    "EventCode": "0x188",
    "BriefDescription": "Fetches tagged by Fetch IBS that result in a valid sample and an IBS interrupt.",
    "UMask": "0x10"
  },
  {
    "EventName": "ic_tag_hit_miss.instruction_cache_hit",
    "EventCode": "0x18e",
    "BriefDescription": "Instruction cache hits.",
    "UMask": "0x07"
  },
  {
    "EventName": "ic_tag_hit_miss.instruction_cache_miss",
    "EventCode": "0x18e",
    "BriefDescription": "Instruction cache misses.",
    "UMask": "0x18"
  },
  {
    "EventName": "ic_tag_hit_miss.all_instruction_cache_accesses",
    "EventCode": "0x18e",
    "BriefDescription": "Instruction cache accesses of all types.",
    "UMask": "0x1f"
  },
  {
    "EventName": "op_cache_hit_miss.op_cache_hit",
    "EventCode": "0x28f",
    "BriefDescription": "Op cache hits.",
    "UMask": "0x03"
  },
  {
    "EventName": "op_cache_hit_miss.op_cache_miss",
    "EventCode": "0x28f",
    "BriefDescription": "Op cache misses.",
    "UMask": "0x04"
  },
  {
    "EventName": "op_cache_hit_miss.all_op_cache_accesses",
    "EventCode": "0x28f",
    "BriefDescription": "Op cache accesses of all types.",
    "UMask": "0x07"
  }

  {
    "EventName": "l2_request_g1.group2",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests of non-cacheable type (non-cached data and instructions reads, self-modifying code checks).",
    "UMask": "0x01"
  },
  {
    "EventName": "l2_request_g1.l2_hw_pf",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests: from hardware prefetchers to prefetch directly into L2 (hit or miss).",
    "UMask": "0x02"
  },
  {
    "EventName": "l2_request_g1.prefetch_l2_cmd",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests: prefetch directly into L2.",
    "UMask": "0x04"
  },
  {
    "EventName": "l2_request_g1.cacheable_ic_read",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests: instruction cache reads.",
    "UMask": "0x10"
  },
  {
    "EventName": "l2_request_g1.ls_rd_blk_c_s",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests: data cache shared reads.",
    "UMask": "0x20"
  },
  {
    "EventName": "l2_request_g1.rd_blk_x",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests: data cache stores.",
    "UMask": "0x40"
  },
  {
    "EventName": "l2_request_g1.rd_blk_l",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests: data cache reads including hardware and software prefetch.",
    "UMask": "0x80"
  },
  {
    "EventName": "l2_request_g1.all_dc",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests of common types from L1 data cache (including prefetches).",
    "UMask": "0xe0"
  },
  {
    "EventName": "l2_request_g1.all_no_prefetch",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests of common types not including prefetches.",
    "UMask": "0xf1"
  },
  {
    "EventName": "l2_request_g1.all",
    "EventCode": "0x60",
    "BriefDescription": "L2 cache requests of all types.",
    "UMask": "0xf7"
  },
  {
    "EventName": "l2_request_g2.ls_rd_sized_nc",
    "EventCode": "0x61",
    "BriefDescription": "L2 cache requests: non-coherent, non-cacheable LS sized reads.",
    "UMask": "0x20"
  },
  {
    "EventName": "l2_request_g2.ls_rd_sized",
    "EventCode": "0x61",
    "BriefDescription": "L2 cache requests: coherent, non-cacheable LS sized reads.",
    "UMask": "0x40"
  },
  {
    "EventName": "l2_wcb_req.wcb_close",
    "EventCode": "0x63",
    "BriefDescription": "Write Combining Buffer (WCB) closures.",
    "UMask": "0x20"
  },
  {
    "EventName": "l2_cache_req_stat.ic_fill_miss",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) with status: instruction cache request miss in L2.",
    "UMask": "0x01"
  },
  {
    "EventName": "l2_cache_req_stat.ic_fill_hit_s",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) with status: instruction cache hit non-modifiable line in L2.",
    "UMask": "0x02"
  },
  {
    "EventName": "l2_cache_req_stat.ic_fill_hit_x",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) with status: instruction cache hit modifiable line in L2.",
    "UMask": "0x04"
  },
  {
    "EventName": "l2_cache_req_stat.ic_hit_in_l2",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) for instruction cache hits.",
    "UMask": "0x06"
  },
  {
    "EventName": "l2_cache_req_stat.ic_access_in_l2",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) for instruction cache access.",
    "UMask": "0x07"
  },
  {
    "EventName": "l2_cache_req_stat.ls_rd_blk_c",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) with status: data cache request miss in L2.",
    "UMask": "0x08"
  },
  {
    "EventName": "l2_cache_req_stat.ic_dc_miss_in_l2",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) for data and instruction cache misses.",
    "UMask": "0x09"
  },
  {
    "EventName": "l2_cache_req_stat.ls_rd_blk_x",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) with status: data cache store or state change hit in L2.",
    "UMask": "0x10"
  },
  {
    "EventName": "l2_cache_req_stat.ls_rd_blk_l_hit_s",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) with status: data cache read hit non-modifiable line in L2.",
    "UMask": "0x20"
  },
  {
    "EventName": "l2_cache_req_stat.ls_rd_blk_l_hit_x",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) with status: data cache read hit modifiable line in L2.",
    "UMask": "0x40"
  },
  {
    "EventName": "l2_cache_req_stat.ls_rd_blk_cs",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) with status: data cache shared read hit in L2.",
    "UMask": "0x80"
  },
  {
    "EventName": "l2_cache_req_stat.dc_hit_in_l2",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) for data cache hits.",
    "UMask": "0xf0"
  },
  {
    "EventName": "l2_cache_req_stat.ic_dc_hit_in_l2",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) for data and instruction cache hits.",
    "UMask": "0xf6"
  },
  {
    "EventName": "l2_cache_req_stat.dc_access_in_l2",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) for data cache access.",
    "UMask": "0xf8"
  },
  {
    "EventName": "l2_cache_req_stat.all",
    "EventCode": "0x64",
    "BriefDescription": "Core to L2 cache requests (not including L2 prefetch) for data and instruction cache access.",
    "UMask": "0xff"
  },
  {
    "EventName": "l2_pf_hit_l2.l2_hwpf",
    "EventCode": "0x70",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which hit in the L2 cache and are generated from L2 hardware prefetchers.",
    "UMask": "0x1f"
  },
  {
    "EventName": "l2_pf_hit_l2.l1_dc_hwpf",
    "EventCode": "0x70",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which hit in the L2 cache and are generated from L1 data hardware prefetchers.",
    "UMask": "0xe0"
  },
  {
    "EventName": "l2_pf_hit_l2.l1_dc_l2_hwpf",
    "EventCode": "0x70",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which hit in the L2 cache and are generated from L1 data and L2 hardware prefetchers.",
    "UMask": "0xff"
  },
  {
    "EventName": "l2_pf_miss_l2_hit_l3.l2_hwpf",
    "EventCode": "0x71",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which miss the L2 cache but hit in the L3 cache and are generated from L2 hardware prefetchers.",
    "UMask": "0x1f"
  },
  {
    "EventName": "l2_pf_miss_l2_hit_l3.l1_dc_hwpf",
    "EventCode": "0x71",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which miss the L2 cache but hit in the L3 cache and are generated from L1 data hardware prefetchers.",
    "UMask": "0xe0"
  },
  {
    "EventName": "l2_pf_miss_l2_hit_l3.l1_dc_l2_hwpf",
    "EventCode": "0x71",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which miss the L2 cache but hit in the L3 cache and are generated from L1 data and L2 hardware prefetchers.",
    "UMask": "0xff"
  },
  {
    "EventName": "l2_pf_miss_l2_l3.l2_hwpf",
    "EventCode": "0x72",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which miss the L2 as well as the L3 caches and are generated from L2 hardware prefetchers.",
    "UMask": "0x1f"
  },
  {
    "EventName": "l2_pf_miss_l2_l3.l1_dc_hwpf",
    "EventCode": "0x72",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which miss the L2 as well as the L3 caches and are generated from L1 data hardware prefetchers.",
    "UMask": "0xe0"
  },
  {
    "EventName": "l2_pf_miss_l2_l3.l1_dc_l2_hwpf",
    "EventCode": "0x72",
    "BriefDescription": "L2 prefetches accepted by the L2 pipeline which miss the L2 as well as the L3 caches and are generated from L1 data and L2 hardware prefetchers.",
    "UMask": "0xff"
  },
  {
    "EventName": "l2_fill_rsp_src.local_ccx",
    "EventCode": "0x165",
    "BriefDescription": "L2 cache fills from L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x02"
  },
  {
    "EventName": "l2_fill_rsp_src.near_cache",
    "EventCode": "0x165",
    "BriefDescription": "L2 cache fills from cache of another CCX when the address was in the same NUMA node.",
    "UMask": "0x04"
  },
  {
    "EventName": "l2_fill_rsp_src.dram_io_near",
    "EventCode": "0x165",
    "BriefDescription": "L2 cache fills from either DRAM or MMIO in the same NUMA node.",
    "UMask": "0x08"
  },
  {
    "EventName": "l2_fill_rsp_src.far_cache",
    "EventCode": "0x165",
    "BriefDescription": "L2 cache fills from cache of another CCX when the address was in a different NUMA node.",
    "UMask": "0x10"
  },
  {
    "EventName": "l2_fill_rsp_src.dram_io_far",
    "EventCode": "0x165",
    "BriefDescription": "L2 cache fills from either DRAM or MMIO in a different NUMA node (same or different socket).",
    "UMask": "0x40"
  },
  {
    "EventName": "l2_fill_rsp_src.alternate_memories",
    "EventCode": "0x165",
    "BriefDescription": "L2 cache fills from extension memory.",
    "UMask": "0x80"
  },
  {
    "EventName": "l2_fill_rsp_src.all",
    "EventCode": "0x165",
    "BriefDescription": "L2 cache fills from all types of data sources.",
    "UMask": "0xde"
  }

  {
    "EventName": "l3_lookup_state.l3_miss",
    "EventCode": "0x04",
    "BriefDescription": "L3 cache misses.",
    "UMask": "0x01",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_lookup_state.l3_hit",
    "EventCode": "0x04",
    "BriefDescription": "L3 cache hits.",
    "UMask": "0xfe",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_lookup_state.all_coherent_accesses_to_l3",
    "EventCode": "0x04",
    "BriefDescription": "L3 cache requests for all coherent accesses.",
    "UMask": "0xff",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency.dram_near",
    "EventCode": "0xac",
    "BriefDescription": "Average sampled latency when data is sourced from DRAM in the same NUMA node.",
    "UMask": "0x01",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency.dram_far",
    "EventCode": "0xac",
    "BriefDescription": "Average sampled latency when data is sourced from DRAM in a different NUMA node.",
    "UMask": "0x02",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency.near_cache",
    "EventCode": "0xac",
    "BriefDescription": "Average sampled latency when data is sourced from another CCX's cache when the address was in the same NUMA node.",
    "UMask": "0x04",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency.far_cache",
    "EventCode": "0xac",
    "BriefDescription": "Average sampled latency when data is sourced from another CCX's cache when the address was in a different NUMA node.",
    "UMask": "0x08",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency.ext_near",
    "EventCode": "0xac",
    "BriefDescription": "Average sampled latency when data is sourced from extension memory (CXL) in the same NUMA node.",
    "UMask": "0x10",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency.ext_far",
    "EventCode": "0xac",
    "BriefDescription": "Average sampled latency when data is sourced from extension memory (CXL) in a different NUMA node.",
    "UMask": "0x20",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency.all",
    "EventCode": "0xac",
    "BriefDescription": "Average sampled latency from all data sources.",
    "UMask": "0x3f",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency_requests.dram_near",
    "EventCode": "0xad",
    "BriefDescription": "L3 cache fill requests sourced from DRAM in the same NUMA node.",
    "UMask": "0x01",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency_requests.dram_far",
    "EventCode": "0xad",
    "BriefDescription": "L3 cache fill requests sourced from DRAM in a different NUMA node.",
    "UMask": "0x02",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency_requests.near_cache",
    "EventCode": "0xad",
    "BriefDescription": "L3 cache fill requests sourced from another CCX's cache when the address was in the same NUMA node.",
    "UMask": "0x04",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency_requests.far_cache",
    "EventCode": "0xad",
    "BriefDescription": "L3 cache fill requests sourced from another CCX's cache when the address was in a different NUMA node.",
    "UMask": "0x08",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency_requests.ext_near",
    "EventCode": "0xad",
    "BriefDescription": "L3 cache fill requests sourced from extension memory (CXL) in the same NUMA node.",
    "UMask": "0x10",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency_requests.ext_far",
    "EventCode": "0xad",
    "BriefDescription": "L3 cache fill requests sourced from extension memory (CXL) in a different NUMA node.",
    "UMask": "0x20",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  },
  {
    "EventName": "l3_xi_sampled_latency_requests.all",
    "EventCode": "0xad",
    "BriefDescription": "L3 cache fill requests sourced from all data sources.",
    "UMask": "0x3f",
    "EnAllCores": "0x1",
    "EnAllSlices": "0x1",
    "SliceId": "0x3",
    "ThreadMask": "0x3",
    "Unit": "L3PMC"
  }

  {
    "EventName": "ls_bad_status2.stli_other",
    "EventCode": "0x24",
    "BriefDescription": "Store-to-load conflicts (load unable to complete due to a non-forwardable conflict with an older store).",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_locks.bus_lock",
    "EventCode": "0x25",
    "BriefDescription": "Retired Lock instructions which caused a bus lock.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_ret_cl_flush",
    "EventCode": "0x26",
    "BriefDescription": "Retired CLFLUSH instructions."
  },
  {
    "EventName": "ls_ret_cpuid",
    "EventCode": "0x27",
    "BriefDescription": "Retired CPUID instructions."
  },
  {
    "EventName": "ls_dispatch.ld_dispatch",
    "EventCode": "0x29",
    "BriefDescription": "Number of memory load operations dispatched to the load-store unit.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_dispatch.store_dispatch",
    "EventCode": "0x29",
    "BriefDescription": "Number of memory store operations dispatched to the load-store unit.",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_dispatch.ld_st_dispatch",
    "EventCode": "0x29",
    "BriefDescription": "Number of memory load-store operations dispatched to the load-store unit.",
    "UMask": "0x04"
  },
  {
    "EventName": "ls_dispatch.all",
    "EventCode": "0x29",
    "BriefDescription": "Number of memory operations dispatched to the load-store unit.",
    "UMask": "0x07"
  },
  {
    "EventName": "ls_smi_rx",
    "EventCode": "0x2b",
    "BriefDescription": "SMIs received."
  },
  {
    "EventName": "ls_int_taken",
    "EventCode": "0x2c",
    "BriefDescription": "Interrupts taken."
  },
  {
    "EventName": "ls_stlf",
    "EventCode": "0x35",
    "BriefDescription": "Store-to-load-forward (STLF) hits."
  },
  {
    "EventName": "ls_st_commit_cancel2.st_commit_cancel_wcb_full",
    "EventCode": "0x37",
    "BriefDescription": "Non-cacheable store commits cancelled due to the non-cacheable commit buffer being full.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_mab_alloc.load_store_allocations",
    "EventCode": "0x41",
    "BriefDescription": "Miss Address Buffer (MAB) entries allocated by a Load-Store (LS) pipe for load-store allocations.",
    "UMask": "0x3f"
  },
  {
    "EventName": "ls_mab_alloc.hardware_prefetcher_allocations",
    "EventCode": "0x41",
    "BriefDescription": "Miss Address Buffer (MAB) entries allocated by a Load-Store (LS) pipe for hardware prefetcher allocations.",
    "UMask": "0x40"
  },
  {
    "EventName": "ls_mab_alloc.all_allocations",
    "EventCode": "0x41",
    "BriefDescription": "Miss Address Buffer (MAB) entries allocated by a Load-Store (LS) pipe for all types of allocations.",
    "UMask": "0x7f"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.local_l2",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from local L2 cache.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.local_ccx",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.local_all",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from local L2 cache, L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x03"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.near_cache",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from cache of another CCX when the address was in the same NUMA node.",
    "UMask": "0x04"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.dram_io_near",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from either DRAM or MMIO in the same NUMA node.",
    "UMask": "0x08"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.far_cache",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from cache of another CCX when the address was in a different NUMA node.",
    "UMask": "0x10"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.remote_cache",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from cache of another CCX when the address was in the same or a different NUMA node.",
    "UMask": "0x14"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.dram_io_far",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from either DRAM or MMIO in a different NUMA node (same or different socket).",
    "UMask": "0x40"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.dram_io_all",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from either DRAM or MMIO in the same or a different NUMA node (same or different socket).",
    "UMask": "0x48"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.far_all",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from either cache of another CCX, DRAM or MMIO when the address was in a different NUMA node (same or different socket).",
    "UMask": "0x50"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.alternate_memories",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from extension memory.",
    "UMask": "0x80"
  },
  {
    "EventName": "ls_dmnd_fills_from_sys.all",
    "EventCode": "0x43",
    "BriefDescription": "Demand data cache fills from all types of data sources.",
    "UMask": "0xff"
  },
  {
    "EventName": "ls_any_fills_from_sys.local_l2",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from local L2 cache.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_any_fills_from_sys.local_ccx",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_any_fills_from_sys.local_all",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from local L2 cache or L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x03"
  },
  {
    "EventName": "ls_any_fills_from_sys.near_cache",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from cache of another CCX when the address was in the same NUMA node.",
    "UMask": "0x04"
  },
  {
    "EventName": "ls_any_fills_from_sys.dram_io_near",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from either DRAM or MMIO in the same NUMA node.",
    "UMask": "0x08"
  },
  {
    "EventName": "ls_any_fills_from_sys.far_cache",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from cache of another CCX when the address was in a different NUMA node.",
    "UMask": "0x10"
  },
  {
    "EventName": "ls_any_fills_from_sys.remote_cache",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from cache of another CCX when the address was in the same or a different NUMA node.",
    "UMask": "0x14"
  },
  {
    "EventName": "ls_any_fills_from_sys.dram_io_far",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from either DRAM or MMIO in a different NUMA node (same or different socket).",
    "UMask": "0x40"
  },
  {
    "EventName": "ls_any_fills_from_sys.dram_io_all",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from either DRAM or MMIO in any NUMA node (same or different socket).",
    "UMask": "0x48"
  },
  {
    "EventName": "ls_any_fills_from_sys.far_all",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from either cache of another CCX, DRAM or MMIO when the address was in a different NUMA node (same or different socket).",
    "UMask": "0x50"
  },
  {
    "EventName": "ls_any_fills_from_sys.alternate_memories",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from extension memory.",
    "UMask": "0x80"
  },
  {
    "EventName": "ls_any_fills_from_sys.all",
    "EventCode": "0x44",
    "BriefDescription": "Any data cache fills from all types of data sources.",
    "UMask": "0xff"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.tlb_reload_4k_l2_hit",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB hits for 4k pages.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.tlb_reload_coalesced_page_hit",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB hits for coalesced pages. A coalesced page is a 16k page created from four adjacent 4k pages.",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.tlb_reload_2m_l2_hit",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB hits for 2M pages.",
    "UMask": "0x04"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.tlb_reload_1g_l2_hit",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB hits for 1G pages.",
    "UMask": "0x08"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.tlb_reload_4k_l2_miss",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB misses (page-table walks are requested) for 4k pages.",
    "UMask": "0x10"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.tlb_reload_coalesced_page_miss",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB misses (page-table walks are requested) for coalesced pages. A coalesced page is a 16k page created from four adjacent 4k pages.",
    "UMask": "0x20"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.tlb_reload_2m_l2_miss",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB misses (page-table walks are requested) for 2M pages.",
    "UMask": "0x40"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.tlb_reload_1g_l2_miss",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB misses (page-table walks are requested) for 1G pages.",
    "UMask": "0x80"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.all_l2_miss",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses with L2 DTLB misses (page-table walks are requested) for all page sizes.",
    "UMask": "0xf0"
  },
  {
    "EventName": "ls_l1_d_tlb_miss.all",
    "EventCode": "0x45",
    "BriefDescription": "L1 DTLB misses for all page sizes.",
    "UMask": "0xff"
  },
  {
    "EventName": "ls_misal_loads.ma64",
    "EventCode": "0x47",
    "BriefDescription": "64B misaligned (cacheline crossing) loads.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_misal_loads.ma4k",
    "EventCode": "0x47",
    "BriefDescription": "4kB misaligned (page crossing) loads.",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_pref_instr_disp.prefetch",
    "EventCode": "0x4b",
    "BriefDescription": "Software prefetch instructions dispatched (speculative) of type PrefetchT0 (move data to all cache levels), T1 (move data to all cache levels except L1) and T2 (move data to all cache levels except L1 and L2).",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_pref_instr_disp.prefetch_w",
    "EventCode": "0x4b",
    "BriefDescription": "Software prefetch instructions dispatched (speculative) of type PrefetchW (move data to L1 cache and mark it modifiable).",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_pref_instr_disp.prefetch_nta",
    "EventCode": "0x4b",
    "BriefDescription": "Software prefetch instructions dispatched (speculative) of type PrefetchNTA (move data with minimum cache pollution i.e. non-temporal access).",
    "UMask": "0x04"
  },
  {
    "EventName": "ls_pref_instr_disp.all",
    "EventCode": "0x4b",
    "BriefDescription": "Software prefetch instructions dispatched (speculative) of all types.",
    "UMask": "0x07"
  },
  {
    "EventName": "wcb_close.full_line_64b",
    "EventCode": "0x50",
    "BriefDescription": "Number of events that caused a Write Combining Buffer (WCB) entry to close because all 64 bytes of the entry have been written to.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_inef_sw_pref.data_pipe_sw_pf_dc_hit",
    "EventCode": "0x52",
    "BriefDescription": "Software prefetches that did not fetch data outside of the processor core as the PREFETCH instruction saw a data cache hit.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_inef_sw_pref.mab_mch_cnt",
    "EventCode": "0x52",
    "BriefDescription": "Software prefetches that did not fetch data outside of the processor core as the PREFETCH instruction saw a match on an already allocated Miss Address Buffer (MAB).",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_inef_sw_pref.all",
    "EventCode": "0x52",
    "BriefDescript6ion": "Software prefetches that did not fetch data outside of the processor core for any reason.",
    "UMask": "0x03"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.local_l2",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from local L2 cache.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.local_ccx",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.local_all",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from local L2 cache, L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x03"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.near_cache",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from cache of another CCX in the same NUMA node.",
    "UMask": "0x04"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.dram_io_near",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from either DRAM or MMIO in the same NUMA node.",
    "UMask": "0x08"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.far_cache",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from cache of another CCX in a different NUMA node.",
    "UMask": "0x10"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.remote_cache",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from cache of another CCX when the address was in the same or a different NUMA node.",
    "UMask": "0x14"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.dram_io_far",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from either DRAM or MMIO in a different NUMA node (same or different socket).",
    "UMask": "0x40"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.dram_io_all",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from either DRAM or MMIO in the same or a different NUMA node (same or different socket).",
    "UMask": "0x48"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.far_all",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from either cache of another CCX, DRAM or MMIO when the address was in a different NUMA node (same or different socket).",
    "UMask": "0x50"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.alternate_memories",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from extension memory.",
    "UMask": "0x80"
  },
  {
    "EventName": "ls_sw_pf_dc_fills.all",
    "EventCode": "0x59",
    "BriefDescription": "Software prefetch data cache fills from all types of data sources.",
    "UMask": "0xdf"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.local_l2",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from local L2 cache.",
    "UMask": "0x01"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.local_ccx",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x02"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.local_all",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from local L2 cache, L3 cache or different L2 cache in the same CCX.",
    "UMask": "0x03"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.near_cache",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from cache of another CCX when the address was in the same NUMA node.",
    "UMask": "0x04"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.dram_io_near",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from either DRAM or MMIO in the same NUMA node.",
    "UMask": "0x08"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.far_cache",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from cache of another CCX when the address was in a different NUMA node.",
    "UMask": "0x10"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.remote_cache",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from cache of another CCX when the address was in the same or a different NUMA node.",
    "UMask": "0x14"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.dram_io_far",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from either DRAM or MMIO in a different NUMA node (same or different socket).",
    "UMask": "0x40"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.dram_io_all",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from either DRAM or MMIO in the same or a different NUMA node (same or different socket).",
    "UMask": "0x48"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.far_all",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from either cache of another CCX, DRAM or MMIO when the address was in a different NUMA node (same or different socket).",
    "UMask": "0x50"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.alternate_memories",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from extension memory.",
    "UMask": "0x80"
  },
  {
    "EventName": "ls_hw_pf_dc_fills.all",
    "EventCode": "0x5a",
    "BriefDescription": "Hardware prefetch data cache fills from all types of data sources.",
    "UMask": "0xdf"
  },
  {
    "EventName": "ls_alloc_mab_count",
    "EventCode": "0x5f",
    "BriefDescription": "In-flight L1 data cache misses i.e. Miss Address Buffer (MAB) allocations each cycle."
  },
  {
    "EventName": "ls_not_halted_cyc",
    "EventCode": "0x76",
    "BriefDescription": "Core cycles not in halt."
  },
  {
    "EventName": "ls_tlb_flush.all",
    "EventCode": "0x78",
    "BriefDescription": "All TLB Flushes.",
    "UMask": "0xff"
  },
  {
    "EventName": "ls_not_halted_p0_cyc.p0_freq_cyc",
    "EventCode": "0x120",
    "BriefDescription": "Reference cycles (P0 frequency) not in halt .",
    "UMask": "0x1"
  }

  {
    "EventName": "umc_mem_clk",
    "PublicDescription": "Number of memory clock (MEMCLK) cycles.",
    "EventCode": "0x00",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_act_cmd.all",
    "PublicDescription": "Number of ACTIVATE commands sent.",
    "EventCode": "0x05",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_act_cmd.rd",
    "PublicDescription": "Number of ACTIVATE commands sent for reads.",
    "EventCode": "0x05",
    "RdWrMask": "0x1",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_act_cmd.wr",
    "PublicDescription": "Number of ACTIVATE commands sent for writes.",
    "EventCode": "0x05",
    "RdWrMask": "0x2",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_pchg_cmd.all",
    "PublicDescription": "Number of PRECHARGE commands sent.",
    "EventCode": "0x06",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_pchg_cmd.rd",
    "PublicDescription": "Number of PRECHARGE commands sent for reads.",
    "EventCode": "0x06",
    "RdWrMask": "0x1",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_pchg_cmd.wr",
    "PublicDescription": "Number of PRECHARGE commands sent for writes.",
    "EventCode": "0x06",
    "RdWrMask": "0x2",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_cas_cmd.all",
    "PublicDescription": "Number of CAS commands sent.",
    "EventCode": "0x0a",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_cas_cmd.rd",
    "PublicDescription": "Number of CAS commands sent for reads.",
    "EventCode": "0x0a",
    "RdWrMask": "0x1",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_cas_cmd.wr",
    "PublicDescription": "Number of CAS commands sent for writes.",
    "EventCode": "0x0a",
    "RdWrMask": "0x2",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_data_slot_clks.all",
    "PublicDescription": "Number of clock cycles used by the data bus.",
    "EventCode": "0x14",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_data_slot_clks.rd",
    "PublicDescription": "Number of clock cycles used by the data bus for reads.",
    "EventCode": "0x14",
    "RdWrMask": "0x1",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  },
  {
    "EventName": "umc_data_slot_clks.wr",
    "PublicDescription": "Number of clock cycles used by the data bus for writes.",
    "EventCode": "0x14",
    "RdWrMask": "0x2",
    "PerPkg": "1",
    "Unit": "UMCPMC"
  }

  {
    "MetricName": "total_dispatch_slots",
    "BriefDescription": "Total dispatch slots (up to 8 instructions can be dispatched in each cycle).",
    "MetricExpr": "8 * ls_not_halted_cyc",
    "ScaleUnit": "1slots"
  },
  {
    "MetricName": "frontend_bound",
    "BriefDescription": "Percentage of dispatch slots that remained unused because the frontend did not supply enough instructions/ops.",
    "MetricExpr": "d_ratio(de_no_dispatch_per_slot.no_ops_from_frontend, total_dispatch_slots)",
    "MetricGroup": "PipelineL1",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "bad_speculation",
    "BriefDescription": "Percentage of dispatched ops that did not retire.",
    "MetricExpr": "d_ratio(de_src_op_disp.all - ex_ret_ops, total_dispatch_slots)",
    "MetricGroup": "PipelineL1",
    "ScaleUnit": "100%ops"
  },
  {
    "MetricName": "backend_bound",
    "BriefDescription": "Percentage of dispatch slots that remained unused because of backend stalls.",
    "MetricExpr": "d_ratio(de_no_dispatch_per_slot.backend_stalls, total_dispatch_slots)",
    "MetricGroup": "PipelineL1",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "smt_contention",
    "BriefDescription": "Percentage of dispatch slots that remained unused because the other thread was selected.",
    "MetricExpr": "d_ratio(de_no_dispatch_per_slot.smt_contention, total_dispatch_slots)",
    "MetricGroup": "PipelineL1",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "retiring",
    "BriefDescription": "Percentage of dispatch slots used by ops that retired.",
    "MetricExpr": "d_ratio(ex_ret_ops, total_dispatch_slots)",
    "MetricGroup": "PipelineL1",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "frontend_bound_by_latency",
    "BriefDescription": "Percentage of dispatch slots that remained unused because of a latency bottleneck in the frontend (such as instruction cache or TLB misses).",
    "MetricExpr": "d_ratio((8 * cpu@de_no_dispatch_per_slot.no_ops_from_frontend\\,cmask\\=0x8@), total_dispatch_slots)",
    "MetricGroup": "PipelineL2;frontend_bound_group",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "frontend_bound_by_bandwidth",
    "BriefDescription": "Percentage of dispatch slots that remained unused because of a bandwidth bottleneck in the frontend (such as decode or op cache fetch bandwidth).",
    "MetricExpr": "d_ratio(de_no_dispatch_per_slot.no_ops_from_frontend - (8 * cpu@de_no_dispatch_per_slot.no_ops_from_frontend\\,cmask\\=0x8@), total_dispatch_slots)",
    "MetricGroup": "PipelineL2;frontend_bound_group",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "bad_speculation_from_mispredicts",
    "BriefDescription": "Percentage of dispatched ops that were flushed due to branch mispredicts.",
    "MetricExpr": "d_ratio(bad_speculation * ex_ret_brn_misp, ex_ret_brn_misp  bp_redirects.resync)",
    "MetricGroup": "PipelineL2;bad_speculation_group",
    "ScaleUnit": "100%ops"
  },
  {
    "MetricName": "bad_speculation_from_pipeline_restarts",
    "BriefDescription": "Percentage of dispatched ops that were flushed due to pipeline restarts (resyncs).",
    "MetricExpr": "d_ratio(bad_speculation * bp_redirects.resync, ex_ret_brn_misp  bp_redirects.resync)",
    "MetricGroup": "PipelineL2;bad_speculation_group",
    "ScaleUnit": "100%ops"
  },
  {
    "MetricName": "backend_bound_by_memory",
    "BriefDescription": "Percentage of dispatch slots that remained unused because of stalls due to the memory subsystem.",
    "MetricExpr": "backend_bound * d_ratio(ex_no_retire.load_not_complete, ex_no_retire.not_complete)",
    "MetricGroup": "PipelineL2;backend_bound_group",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "backend_bound_by_cpu",
    "BriefDescription": "Percentage of dispatch slots that remained unused because of stalls not related to the memory subsystem.",
    "MetricExpr": "backend_bound * (1 - d_ratio(ex_no_retire.load_not_complete, ex_no_retire.not_complete))",
    "MetricGroup": "PipelineL2;backend_bound_group",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "retiring_from_fastpath",
    "BriefDescription": "Percentage of dispatch slots used by fastpath ops that retired.",
    "MetricExpr": "retiring * (1 - d_ratio(ex_ret_ucode_ops, ex_ret_ops))",
    "MetricGroup": "PipelineL2;retiring_group",
    "ScaleUnit": "100%slots"
  },
  {
    "MetricName": "retiring_from_microcode",
    "BriefDescription": "Percentage of dispatch slots used by microcode ops that retired.",
    "MetricExpr": "retiring * d_ratio(ex_ret_ucode_ops, ex_ret_ops)",
    "MetricGroup": "PipelineL2;retiring_group",
    "ScaleUnit": "100%slots"
  }

  {
    "MetricName": "branch_misprediction_rate",
    "BriefDescription": "Execution-time branch misprediction rate (non-speculative).",
    "MetricExpr": "d_ratio(ex_ret_brn_misp, ex_ret_brn)",
    "MetricGroup": "branch_prediction",
    "ScaleUnit": "1per_branch"
  },
  {
    "MetricName": "all_data_cache_accesses_pti",
    "BriefDescription": "All data cache accesses per thousand instructions.",
    "MetricExpr": "ls_dispatch.all / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "all_l2_cache_accesses_pti",
    "BriefDescription": "All L2 cache accesses per thousand instructions.",
    "MetricExpr": "(l2_request_g1.all_no_prefetch  l2_pf_hit_l2.l2_hwpf  l2_pf_miss_l2_hit_l3.l2_hwpf  l2_pf_miss_l2_l3.l2_hwpf) / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_accesses_from_l1_ic_misses_pti",
    "BriefDescription": "L2 cache accesses from L1 instruction cache misses (including prefetch) per thousand instructions.",
    "MetricExpr": "l2_request_g1.cacheable_ic_read / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_accesses_from_l1_dc_misses_pti",
    "BriefDescription": "L2 cache accesses from L1 data cache misses (including prefetch) per thousand instructions.",
    "MetricExpr": "l2_request_g1.all_dc / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_accesses_from_l2_hwpf_pti",
    "BriefDescription": "L2 cache accesses from L2 cache hardware prefetcher per thousand instructions.",
    "MetricExpr": "(l2_pf_hit_l2.l1_dc_l2_hwpf  l2_pf_miss_l2_hit_l3.l1_dc_l2_hwpf  l2_pf_miss_l2_l3.l1_dc_l2_hwpf) / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "all_l2_cache_misses_pti",
    "BriefDescription": "All L2 cache misses per thousand instructions.",
    "MetricExpr": "(l2_cache_req_stat.ic_dc_miss_in_l2  l2_pf_miss_l2_hit_l3.l2_hwpf  l2_pf_miss_l2_l3.l2_hwpf) / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_misses_from_l1_ic_miss_pti",
    "BriefDescription": "L2 cache misses from L1 instruction cache misses per thousand instructions.",
    "MetricExpr": "l2_cache_req_stat.ic_fill_miss / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_misses_from_l1_dc_miss_pti",
    "BriefDescription": "L2 cache misses from L1 data cache misses per thousand instructions.",
    "MetricExpr": "l2_cache_req_stat.ls_rd_blk_c / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_misses_from_l2_hwpf_pti",
    "BriefDescription": "L2 cache misses from L2 cache hardware prefetcher per thousand instructions.",
    "MetricExpr": "(l2_pf_miss_l2_hit_l3.l1_dc_l2_hwpf  l2_pf_miss_l2_l3.l1_dc_l2_hwpf) / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "all_l2_cache_hits_pti",
    "BriefDescription": "All L2 cache hits per thousand instructions.",
    "MetricExpr": "(l2_cache_req_stat.ic_dc_hit_in_l2  l2_pf_hit_l2.l2_hwpf) / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_hits_from_l1_ic_miss_pti",
    "BriefDescription": "L2 cache hits from L1 instruction cache misses per thousand instructions.",
    "MetricExpr": "l2_cache_req_stat.ic_hit_in_l2 / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_hits_from_l1_dc_miss_pti",
    "BriefDescription": "L2 cache hits from L1 data cache misses per thousand instructions.",
    "MetricExpr": "l2_cache_req_stat.dc_hit_in_l2 / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_cache_hits_from_l2_hwpf_pti",
    "BriefDescription": "L2 cache hits from L2 cache hardware prefetcher per thousand instructions.",
    "MetricExpr": "l2_pf_hit_l2.l1_dc_l2_hwpf / instructions",
    "MetricGroup": "l2_cache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l3_cache_accesses",
    "BriefDescription": "L3 cache accesses.",
    "MetricExpr": "l3_lookup_state.all_coherent_accesses_to_l3",
    "MetricGroup": "l3_cache"
  },
  {
    "MetricName": "l3_misses",
    "BriefDescription": "L3 misses (including cacheline state change requests).",
    "MetricExpr": "l3_lookup_state.l3_miss",
    "MetricGroup": "l3_cache"
  },
  {
    "MetricName": "l3_read_miss_latency",
    "BriefDescription": "Average L3 read miss latency (in core clocks).",
    "MetricExpr": "(l3_xi_sampled_latency.all * 10) / l3_xi_sampled_latency_requests.all",
    "MetricGroup": "l3_cache",
    "ScaleUnit": "1ns"
  },
  {
    "MetricName": "l3_read_miss_latency_for_local_dram",
    "BriefDescription": "Average L3 read miss latency (in core clocks) for local DRAM.",
    "MetricExpr": "(l3_xi_sampled_latency.dram_near * 10) / l3_xi_sampled_latency_requests.dram_near",
    "MetricGroup": "l3_cache",
    "ScaleUnit": "1ns"
  },
  {
    "MetricName": "l3_read_miss_latency_for_remote_dram",
    "BriefDescription": "Average L3 read miss latency (in core clocks) for remote DRAM.",
    "MetricExpr": "(l3_xi_sampled_latency.dram_far * 10) / l3_xi_sampled_latency_requests.dram_far",
    "MetricGroup": "l3_cache",
    "ScaleUnit": "1ns"
  },
  {
    "MetricName": "op_cache_fetch_miss_ratio",
    "BriefDescription": "Op cache miss ratio for all fetches.",
    "MetricExpr": "d_ratio(op_cache_hit_miss.op_cache_miss, op_cache_hit_miss.all_op_cache_accesses)",
    "ScaleUnit": "100%"
  },
  {
    "MetricName": "ic_fetch_miss_ratio",
    "BriefDescription": "Instruction cache miss ratio for all fetches. An instruction cache miss will not be counted by this metric if it is an OC hit.",
    "MetricExpr": "d_ratio(ic_tag_hit_miss.instruction_cache_miss, ic_tag_hit_miss.all_instruction_cache_accesses)",
    "ScaleUnit": "100%"
  },
  {
    "MetricName": "l1_data_cache_fills_from_memory_pti",
    "BriefDescription": "L1 data cache fills from DRAM or MMIO in any NUMA node per thousand instructions.",
    "MetricExpr": "ls_any_fills_from_sys.dram_io_all / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_data_cache_fills_from_remote_node_pti",
    "BriefDescription": "L1 data cache fills from a different NUMA node per thousand instructions.",
    "MetricExpr": "ls_any_fills_from_sys.far_all / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_data_cache_fills_from_same_ccx_pti",
    "BriefDescription": "L1 data cache fills from within the same CCX per thousand instructions.",
    "MetricExpr": "ls_any_fills_from_sys.local_all / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_data_cache_fills_from_different_ccx_pti",
    "BriefDescription": "L1 data cache fills from another CCX cache in any NUMA node per thousand instructions.",
    "MetricExpr": "ls_any_fills_from_sys.remote_cache / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "all_l1_data_cache_fills_pti",
    "BriefDescription": "All L1 data cache fills per thousand instructions.",
    "MetricExpr": "ls_any_fills_from_sys.all / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_demand_data_cache_fills_from_local_l2_pti",
    "BriefDescription": "L1 demand data cache fills from local L2 cache per thousand instructions.",
    "MetricExpr": "ls_dmnd_fills_from_sys.local_l2 / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_demand_data_cache_fills_from_same_ccx_pti",
    "BriefDescription": "L1 demand data cache fills from within the same CCX per thousand instructions.",
    "MetricExpr": "ls_dmnd_fills_from_sys.local_ccx / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_demand_data_cache_fills_from_near_cache_pti",
    "BriefDescription": "L1 demand data cache fills from another CCX cache in the same NUMA node per thousand instructions.",
    "MetricExpr": "ls_dmnd_fills_from_sys.near_cache / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_demand_data_cache_fills_from_near_memory_pti",
    "BriefDescription": "L1 demand data cache fills from DRAM or MMIO in the same NUMA node per thousand instructions.",
    "MetricExpr": "ls_dmnd_fills_from_sys.dram_io_near / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_demand_data_cache_fills_from_far_cache_pti",
    "BriefDescription": "L1 demand data cache fills from another CCX cache in a different NUMA node per thousand instructions.",
    "MetricExpr": "ls_dmnd_fills_from_sys.far_cache / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_demand_data_cache_fills_from_far_memory_pti",
    "BriefDescription": "L1 demand data cache fills from DRAM or MMIO in a different NUMA node per thousand instructions.",
    "MetricExpr": "ls_dmnd_fills_from_sys.dram_io_far / instructions",
    "MetricGroup": "l1_dcache",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_itlb_misses_pti",
    "BriefDescription": "L1 instruction TLB misses per thousand instructions.",
    "MetricExpr": "(bp_l1_tlb_miss_l2_tlb_hit  bp_l1_tlb_miss_l2_tlb_miss.all) / instructions",
    "MetricGroup": "tlb",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_itlb_misses_pti",
    "BriefDescription": "L2 instruction TLB misses and instruction page walks per thousand instructions.",
    "MetricExpr": "bp_l1_tlb_miss_l2_tlb_miss.all / instructions",
    "MetricGroup": "tlb",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l1_dtlb_misses_pti",
    "BriefDescription": "L1 data TLB misses per thousand instructions.",
    "MetricExpr": "ls_l1_d_tlb_miss.all / instructions",
    "MetricGroup": "tlb",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "l2_dtlb_misses_pti",
    "BriefDescription": "L2 data TLB misses and data page walks per thousand instructions.",
    "MetricExpr": "ls_l1_d_tlb_miss.all_l2_miss / instructions",
    "MetricGroup": "tlb",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "all_tlbs_flushed_pti",
    "BriefDescription": "All TLBs flushed per thousand instructions.",
    "MetricExpr": "ls_tlb_flush.all / instructions",
    "MetricGroup": "tlb",
    "ScaleUnit": "1e3per_1k_instr"
  },
  {
    "MetricName": "macro_ops_dispatched",
    "BriefDescription": "Macro-ops dispatched.",
    "MetricExpr": "de_src_op_disp.all",
    "MetricGroup": "decoder"
  },
  {
    "MetricName": "sse_avx_stalls",
    "BriefDescription": "Mixed SSE/AVX stalls.",
    "MetricExpr": "fp_disp_faults.sse_avx_all"
  },
  {
    "MetricName": "macro_ops_retired",
    "BriefDescription": "Macro-ops retired.",
    "MetricExpr": "ex_ret_ops"
  },
  {
    "MetricName": "umc_data_bus_utilization",
    "BriefDescription": "Memory controller data bus utilization.",
    "MetricExpr": "d_ratio(umc_data_slot_clks.all / 2, umc_mem_clk)",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "100%"
  },
  {
    "MetricName": "umc_cas_cmd_rate",
    "BriefDescription": "Memory controller CAS command rate.",
    "MetricExpr": "d_ratio(umc_cas_cmd.all * 1000, umc_mem_clk)",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "1per_memclk"
  },
  {
    "MetricName": "umc_cas_cmd_read_ratio",
    "BriefDescription": "Ratio of memory controller CAS commands for reads.",
    "MetricExpr": "d_ratio(umc_cas_cmd.rd, umc_cas_cmd.all)",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "100%"
  },
  {
    "MetricName": "umc_cas_cmd_write_ratio",
    "BriefDescription": "Ratio of memory controller CAS commands for writes.",
    "MetricExpr": "d_ratio(umc_cas_cmd.wr, umc_cas_cmd.all)",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "100%"
  },
  {
    "MetricName": "umc_mem_read_bandwidth",
    "BriefDescription": "Estimated memory read bandwidth.",
    "MetricExpr": "(umc_cas_cmd.rd * 64) / 1e6 / duration_time",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "1MB/s"
  },
  {
    "MetricName": "umc_mem_write_bandwidth",
    "BriefDescription": "Estimated memory write bandwidth.",
    "MetricExpr": "(umc_cas_cmd.wr * 64) / 1e6 / duration_time",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "1MB/s"
  },
  {
    "MetricName": "umc_mem_bandwidth",
    "BriefDescription": "Estimated combined memory bandwidth.",
    "MetricExpr": "(umc_cas_cmd.all * 64) / 1e6 / duration_time",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "1MB/s"
  },
  {
    "MetricName": "umc_activate_cmd_rate",
    "BriefDescription": "Memory controller ACTIVATE command rate.",
    "MetricExpr": "d_ratio(umc_act_cmd.all * 1000, umc_mem_clk)",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "1per_memclk"
  },
  {
    "MetricName": "umc_precharge_cmd_rate",
    "BriefDescription": "Memory controller PRECHARGE command rate.",
    "MetricExpr": "d_ratio(umc_pchg_cmd.all * 1000, umc_mem_clk)",
    "MetricGroup": "memory_controller",
    "PerPkg": "1",
    "ScaleUnit": "1per_memclk"
  },
  {
    "MetricName": "dram_read_bandwidth_for_local_or_remote_socket",
    "BriefDescription": "DRAM read data bandwidth for accesses in local or remote socket.",
    "MetricExpr": "(local_or_remote_socket_read_data_beats_dram_0  local_or_remote_socket_read_data_beats_dram_1  local_or_remote_socket_read_data_beats_dram_2  local_or_remote_socket_read_data_beats_dram_3  local_or_remote_socket_read_data_beats_dram_4  local_or_remote_socket_read_data_beats_dram_5  local_or_remote_socket_read_data_beats_dram_6  local_or_remote_socket_read_data_beats_dram_7  local_or_remote_socket_read_data_beats_dram_8  local_or_remote_socket_read_data_beats_dram_9  local_or_remote_socket_read_data_beats_dram_10  local_or_remote_socket_read_data_beats_dram_11) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "dram_write_bandwidth_for_local_socket",
    "BriefDescription": "DRAM write data bandwidth for accesses in local socket.",
    "MetricExpr": "(local_socket_write_data_beats_dram_0  local_socket_write_data_beats_dram_1  local_socket_write_data_beats_dram_2  local_socket_write_data_beats_dram_3  local_socket_write_data_beats_dram_4  local_socket_write_data_beats_dram_5  local_socket_write_data_beats_dram_6  local_socket_write_data_beats_dram_7  local_socket_write_data_beats_dram_8  local_socket_write_data_beats_dram_9  local_socket_write_data_beats_dram_10  local_socket_write_data_beats_dram_11) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "dram_write_bandwidth_for_remote_socket",
    "BriefDescription": "DRAM write data bandwidth for accesses in remote socket.",
    "MetricExpr": "(remote_socket_write_data_beats_dram_0  remote_socket_write_data_beats_dram_1  remote_socket_write_data_beats_dram_2  remote_socket_write_data_beats_dram_3  remote_socket_write_data_beats_dram_4  remote_socket_write_data_beats_dram_5  remote_socket_write_data_beats_dram_6  remote_socket_write_data_beats_dram_7  remote_socket_write_data_beats_dram_8  remote_socket_write_data_beats_dram_9  remote_socket_write_data_beats_dram_10  remote_socket_write_data_beats_dram_11) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "dram_write_bandwidth_for_local_or_remote_socket",
    "BriefDescription": "DRAM write data bandwidth for accesses in local or remote socket.",
    "MetricExpr": "(local_or_remote_socket_write_data_beats_dram_0  local_or_remote_socket_write_data_beats_dram_1  local_or_remote_socket_write_data_beats_dram_2  local_or_remote_socket_write_data_beats_dram_3  local_or_remote_socket_write_data_beats_dram_4  local_or_remote_socket_write_data_beats_dram_5  local_or_remote_socket_write_data_beats_dram_6  local_or_remote_socket_write_data_beats_dram_7  local_or_remote_socket_write_data_beats_dram_8  local_or_remote_socket_write_data_beats_dram_9  local_or_remote_socket_write_data_beats_dram_10  local_or_remote_socket_write_data_beats_dram_11) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "upstream_dma_read_bandwidth_for_local_socket",
    "BriefDescription": "Upstream DMA read data bandwidth for accesses in local socket.",
    "MetricExpr": "(local_socket_upstream_read_data_beats_io_0  local_socket_upstream_read_data_beats_io_1  local_socket_upstream_read_data_beats_io_2  local_socket_upstream_read_data_beats_io_3  local_socket_upstream_read_data_beats_io_4  local_socket_upstream_read_data_beats_io_5  local_socket_upstream_read_data_beats_io_6  local_socket_upstream_read_data_beats_io_7) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "upstream_dma_write_bandwidth_for_local_socket",
    "BriefDescription": "Upstream DMA write data bandwidth for accesses in local socket.",
    "MetricExpr": "(local_socket_upstream_write_data_beats_io_0  local_socket_upstream_write_data_beats_io_1  local_socket_upstream_write_data_beats_io_2  local_socket_upstream_write_data_beats_io_3  local_socket_upstream_write_data_beats_io_4  local_socket_upstream_write_data_beats_io_5  local_socket_upstream_write_data_beats_io_6  local_socket_upstream_write_data_beats_io_7) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "upstream_dma_read_bandwidth_for_remote_socket",
    "BriefDescription": "Upstream DMA read data bandwidth for accesses in remote socket.",
    "MetricExpr": "(remote_socket_upstream_read_data_beats_io_0  remote_socket_upstream_read_data_beats_io_1  remote_socket_upstream_read_data_beats_io_2  remote_socket_upstream_read_data_beats_io_3  remote_socket_upstream_read_data_beats_io_4  remote_socket_upstream_read_data_beats_io_5  remote_socket_upstream_read_data_beats_io_6  remote_socket_upstream_read_data_beats_io_7) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "upstream_dma_write_bandwidth_for_remote_socket",
    "BriefDescription": "Upstream DMA write data bandwidth for accesses in remote socket.",
    "MetricExpr": "(remote_socket_upstream_write_data_beats_io_0  remote_socket_upstream_write_data_beats_io_1  remote_socket_upstream_write_data_beats_io_2  remote_socket_upstream_write_data_beats_io_3  remote_socket_upstream_write_data_beats_io_4  remote_socket_upstream_write_data_beats_io_5  remote_socket_upstream_write_data_beats_io_6  remote_socket_upstream_write_data_beats_io_7) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "core_inbound_data_bandwidth_for_local_socket",
    "BriefDescription": "Core inbound data bandwidth for accesses in local socket.",
    "MetricExpr": "(local_socket_inbound_data_beats_cfi_0  local_socket_inbound_data_beats_cfi_1  local_socket_inbound_data_beats_cfi_2  local_socket_inbound_data_beats_cfi_3  local_socket_inbound_data_beats_cfi_4  local_socket_inbound_data_beats_cfi_5  local_socket_inbound_data_beats_cfi_6  local_socket_inbound_data_beats_cfi_7  local_socket_inbound_data_beats_cfi_8  local_socket_inbound_data_beats_cfi_9  local_socket_inbound_data_beats_cfi_10  local_socket_inbound_data_beats_cfi_11  local_socket_inbound_data_beats_cfi_12  local_socket_inbound_data_beats_cfi_13  local_socket_inbound_data_beats_cfi_14  local_socket_inbound_data_beats_cfi_15) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "3.2e-5MB/s"
  },
  {
    "MetricName": "core_outbound_data_bandwidth_for_local_socket",
    "BriefDescription": "Core outbound data bandwidth for accesses in local socket.",
    "MetricExpr": "(local_socket_outbound_data_beats_cfi_0  local_socket_outbound_data_beats_cfi_1  local_socket_outbound_data_beats_cfi_2  local_socket_outbound_data_beats_cfi_3  local_socket_outbound_data_beats_cfi_4  local_socket_outbound_data_beats_cfi_5  local_socket_outbound_data_beats_cfi_6  local_socket_outbound_data_beats_cfi_7  local_socket_outbound_data_beats_cfi_8  local_socket_outbound_data_beats_cfi_9  local_socket_outbound_data_beats_cfi_10  local_socket_outbound_data_beats_cfi_11  local_socket_outbound_data_beats_cfi_12  local_socket_outbound_data_beats_cfi_13  local_socket_outbound_data_beats_cfi_14  local_socket_outbound_data_beats_cfi_15) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "core_inbound_data_bandwidth_for_remote_socket",
    "BriefDescription": "Core inbound data bandwidth for accesses in remote socket.",
    "MetricExpr": "(remote_socket_inbound_data_beats_cfi_0  remote_socket_inbound_data_beats_cfi_1  remote_socket_inbound_data_beats_cfi_2  remote_socket_inbound_data_beats_cfi_3  remote_socket_inbound_data_beats_cfi_4  remote_socket_inbound_data_beats_cfi_5  remote_socket_inbound_data_beats_cfi_6  remote_socket_inbound_data_beats_cfi_7  remote_socket_inbound_data_beats_cfi_8  remote_socket_inbound_data_beats_cfi_9  remote_socket_inbound_data_beats_cfi_10  remote_socket_inbound_data_beats_cfi_11  remote_socket_inbound_data_beats_cfi_12  remote_socket_inbound_data_beats_cfi_13  remote_socket_inbound_data_beats_cfi_14  remote_socket_inbound_data_beats_cfi_15) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "3.2e-5MB/s"
  },
  {
    "MetricName": "core_outbound_data_bandwidth_for_remote_socket",
    "BriefDescription": "Core outbound data bandwidth for accesses in remote socket.",
    "MetricExpr": "(remote_socket_outbound_data_beats_cfi_0  remote_socket_outbound_data_beats_cfi_1  remote_socket_outbound_data_beats_cfi_2  remote_socket_outbound_data_beats_cfi_3  remote_socket_outbound_data_beats_cfi_4  remote_socket_outbound_data_beats_cfi_5  remote_socket_outbound_data_beats_cfi_6  remote_socket_outbound_data_beats_cfi_7  remote_socket_outbound_data_beats_cfi_8  remote_socket_outbound_data_beats_cfi_9  remote_socket_outbound_data_beats_cfi_10  remote_socket_outbound_data_beats_cfi_11  remote_socket_outbound_data_beats_cfi_12  remote_socket_outbound_data_beats_cfi_13  remote_socket_outbound_data_beats_cfi_14  remote_socket_outbound_data_beats_cfi_15) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "cross_socket_inbound_data_bandwidth_for_local_socket",
    "BriefDescription": "Inbound data bandwidth for accesses between local socket and remote socket.",
    "MetricExpr": "(local_socket_inbound_data_beats_link_0  local_socket_inbound_data_beats_link_1  local_socket_inbound_data_beats_link_2  local_socket_inbound_data_beats_link_3  local_socket_inbound_data_beats_link_4  local_socket_inbound_data_beats_link_5) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  },
  {
    "MetricName": "cross_socket_outbound_data_bandwidth_for_local_socket",
    "BriefDescription": "Outbound data bandwidth for accesses between local socket and remote socket.",
    "MetricExpr": "(local_socket_outbound_data_beats_link_0  local_socket_outbound_data_beats_link_1  local_socket_outbound_data_beats_link_2  local_socket_outbound_data_beats_link_3  local_socket_outbound_data_beats_link_4  local_socket_outbound_data_beats_link_5) / duration_time",
    "MetricGroup": "data_fabric",
    "PerPkg": "1",
    "ScaleUnit": "6.4e-5MB/s"
  }
#endif 

#endif /*__GMS_ZEN5_PMU_EVENTS_DF_H__*/