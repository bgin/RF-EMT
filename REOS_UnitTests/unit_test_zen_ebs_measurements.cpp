/* Copyright (C) Bernard Gingold, 2020-2026
 *
 * Unit tests for gms::hw_profiling::zen_ebs_measurements_t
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

#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <string>
#include <array>
#include <valarray>
#include <utility>
#include <type_traits>

#include "GMS_zen_ebs_measurements.h"

namespace
{

using gms::hw_profiling::zen_ebs_measurements_t;

zen_ebs_measurements_t make_populated_instance()
{
    const std::array<std::string, 6ull> events = {
        "PERF_CTL0_CYCLES",
        "PERF_CTL1_INSTRUCTIONS",
        "PERF_CTL2_L1D_MISS",
        "PERF_CTL3_LLC_MISS",
        "PERF_CTL4_BR_MISP",
        "PERF_CTL5_FP_OPS"
    };

    zen_ebs_measurements_t obj(
        4ull, 5ull, 6ull, 7ull, 8ull, 9ull,
        "Zen4",
        "2026-10-22",
        "05:54:00",
        101,
        12345,
        67890,
        true,
        false,
        events
    );

    for (std::size_t i = 0; i < obj.m_ctr0_nsamples; ++i) {
        obj.m_ctr0_ui64data[i] = 100ULL + i;
        obj.m_ctr0_fp64data[i] = 1.5 * static_cast<double>(i + 1);
        obj.m_ctr0_meas_tsc[i] = 10000ULL + i * 10ULL;
    }
    for (std::size_t i = 0; i < obj.m_ctr1_nsamples; ++i) {
        obj.m_ctr1_ui64data[i] = 200ULL + i;
        obj.m_ctr1_fp64data[i] = 2.5 * static_cast<double>(i + 1);
        obj.m_ctr1_meas_tsc[i] = 20000ULL + i * 10ULL;
    }
    for (std::size_t i = 0; i < obj.m_ctr2_nsamples; ++i) {
        obj.m_ctr2_ui64data[i] = 300ULL + i;
        obj.m_ctr2_fp64data[i] = 3.5 * static_cast<double>(i + 1);
        obj.m_ctr2_meas_tsc[i] = 30000ULL + i * 10ULL;
    }
    for (std::size_t i = 0; i < obj.m_ctr3_nsamples; ++i) {
        obj.m_ctr3_ui64data[i] = 400ULL + i;
        obj.m_ctr3_fp64data[i] = 4.5 * static_cast<double>(i + 1);
        obj.m_ctr3_meas_tsc[i] = 40000ULL + i * 10ULL;
    }
    for (std::size_t i = 0; i < obj.m_ctr4_nsamples; ++i) {
        obj.m_ctr4_ui64data[i] = 500ULL + i;
        obj.m_ctr4_fp64data[i] = 5.5 * static_cast<double>(i + 1);
        obj.m_ctr4_meas_tsc[i] = 50000ULL + i * 10ULL;
    }
    for (std::size_t i = 0; i < obj.m_ctr5_nsamples; ++i) {
        obj.m_ctr5_ui64data[i] = 600ULL + i;
        obj.m_ctr5_fp64data[i] = 6.5 * static_cast<double>(i + 1);
        obj.m_ctr5_meas_tsc[i] = 60000ULL + i * 10ULL;
    }

    return obj;
}

void test_type_traits_and_alignment()
{
    static_assert(alignof(zen_ebs_measurements_t) == 64, "zen_ebs_measurements_t must be 64-byte aligned");
    static_assert(alignof(zen_ebs_measurements_t::hw_events_names_t) == 64, "hw_events_names_t must be 64-byte aligned");
    static_assert(std::is_nothrow_default_constructible<zen_ebs_measurements_t>::value, "Default ctor must be noexcept");
    static_assert(std::is_nothrow_destructible<zen_ebs_measurements_t>::value, "Destructor must be noexcept");
    static_assert(std::is_copy_constructible<zen_ebs_measurements_t>::value, "Must be copy constructible");
    static_assert(std::is_move_constructible<zen_ebs_measurements_t>::value, "Must be move constructible");
    static_assert(std::is_copy_assignable<zen_ebs_measurements_t>::value, "Must be copy assignable");
    static_assert(std::is_move_assignable<zen_ebs_measurements_t>::value, "Must be move assignable");

    std::cout << "[PASS] test_type_traits_and_alignment\n";
}

void test_default_constructor_and_destructor()
{
    {
        zen_ebs_measurements_t default_obj;
        assert(default_obj.m_ctr0_ui64data.size() == 0);
        assert(default_obj.m_ctr1_ui64data.size() == 0);
        assert(default_obj.m_ctr2_ui64data.size() == 0);
        assert(default_obj.m_ctr3_ui64data.size() == 0);
        assert(default_obj.m_ctr4_ui64data.size() == 0);
        assert(default_obj.m_ctr5_ui64data.size() == 0);

        assert(default_obj.m_ctr0_fp64data.size() == 0);
        assert(default_obj.m_ctr1_fp64data.size() == 0);
        assert(default_obj.m_ctr2_fp64data.size() == 0);
        assert(default_obj.m_ctr3_fp64data.size() == 0);
        assert(default_obj.m_ctr4_fp64data.size() == 0);
        assert(default_obj.m_ctr5_fp64data.size() == 0);

        assert(default_obj.m_ctr0_meas_tsc.size() == 0);
        assert(default_obj.m_ctr1_meas_tsc.size() == 0);
        assert(default_obj.m_ctr2_meas_tsc.size() == 0);
        assert(default_obj.m_ctr3_meas_tsc.size() == 0);
        assert(default_obj.m_ctr4_meas_tsc.size() == 0);
        assert(default_obj.m_ctr5_meas_tsc.size() == 0);

        assert(default_obj.m_cpu_arch.empty());
        assert(default_obj.m_date.empty());
        assert(default_obj.m_time.empty());
    } // Destructor invoked cleanly upon scope exit

    // Dynamic allocation + explicit destructor invocation
    zen_ebs_measurements_t *heap_obj = new zen_ebs_measurements_t();
    delete heap_obj;

    std::cout << "[PASS] test_default_constructor_and_destructor\n";
}

void test_parameterized_constructor()
{
    const std::array<std::string, 6ull> events = {
        "EV0", "EV1", "EV2", "EV3", "EV4", "EV5"
    };

    zen_ebs_measurements_t obj(
        10ull, 20ull, 30ull, 40ull, 50ull, 60ull,
        "Zen5",
        "22-10-2026",
        "06:00:00",
        7,
        4321,
        8765,
        false,
        true,
        events
    );

    assert(obj.m_ctr0_nsamples == 10ull);
    assert(obj.m_ctr1_nsamples == 20ull);
    assert(obj.m_ctr2_nsamples == 30ull);
    assert(obj.m_ctr3_nsamples == 40ull);
    assert(obj.m_ctr4_nsamples == 50ull);
    assert(obj.m_ctr5_nsamples == 60ull);

    assert(obj.m_ctr0_ui64data.size() == 10ull);
    assert(obj.m_ctr1_ui64data.size() == 20ull);
    assert(obj.m_ctr2_ui64data.size() == 30ull);
    assert(obj.m_ctr3_ui64data.size() == 40ull);
    assert(obj.m_ctr4_ui64data.size() == 50ull);
    assert(obj.m_ctr5_ui64data.size() == 60ull);

    assert(obj.m_ctr0_fp64data.size() == 10ull);
    assert(obj.m_ctr1_fp64data.size() == 20ull);
    assert(obj.m_ctr2_fp64data.size() == 30ull);
    assert(obj.m_ctr3_fp64data.size() == 40ull);
    assert(obj.m_ctr4_fp64data.size() == 50ull);
    assert(obj.m_ctr5_fp64data.size() == 60ull);

    assert(obj.m_ctr0_meas_tsc.size() == 10ull);
    assert(obj.m_ctr1_meas_tsc.size() == 20ull);
    assert(obj.m_ctr2_meas_tsc.size() == 30ull);
    assert(obj.m_ctr3_meas_tsc.size() == 40ull);
    assert(obj.m_ctr4_meas_tsc.size() == 50ull);
    assert(obj.m_ctr5_meas_tsc.size() == 60ull);

    assert(obj.m_cpu_arch == "Zen5");
    assert(obj.m_date == "22-10-2026");
    assert(obj.m_time == "06:00:00");
    assert(obj.m_ordinal == 7);
    assert(obj.m_pid == 4321);
    assert(obj.m_tid == 8765);
    assert(obj.m_ht0 == false);
    assert(obj.m_ht1 == true);

    assert(obj.m_events_names.m_ctr0_event_name == "EV0");
    assert(obj.m_events_names.m_ctr1_event_name == "EV1");
    assert(obj.m_events_names.m_ctr2_event_name == "EV2");
    assert(obj.m_events_names.m_ctr3_event_name == "EV3");
    assert(obj.m_events_names.m_ctr4_event_name == "EV4");
    assert(obj.m_events_names.m_ctr5_event_name == "EV5");

    std::cout << "[PASS] test_parameterized_constructor\n";
}

void test_copy_constructor()
{
    zen_ebs_measurements_t original = make_populated_instance();
    zen_ebs_measurements_t copy(original);

    assert(copy.m_ctr0_nsamples == original.m_ctr0_nsamples);
    assert(copy.m_ctr5_nsamples == original.m_ctr5_nsamples);
    assert(copy.m_cpu_arch == original.m_cpu_arch);
    assert(copy.m_date == original.m_date);
    assert(copy.m_time == original.m_time);
    assert(copy.m_ordinal == original.m_ordinal);
    assert(copy.m_pid == original.m_pid);
    assert(copy.m_tid == original.m_tid);
    assert(copy.m_ht0 == original.m_ht0);
    assert(copy.m_ht1 == original.m_ht1);
    assert(copy.m_events_names.m_ctr0_event_name == original.m_events_names.m_ctr0_event_name);
    assert(copy.m_events_names.m_ctr5_event_name == original.m_events_names.m_ctr5_event_name);

    // Deep copy verification
    assert(&copy.m_ctr0_ui64data[0] != &original.m_ctr0_ui64data[0]);
    for (std::size_t i = 0; i < copy.m_ctr0_nsamples; ++i) {
        assert(copy.m_ctr0_ui64data[i] == original.m_ctr0_ui64data[i]);
        assert(copy.m_ctr0_fp64data[i] == original.m_ctr0_fp64data[i]);
        assert(copy.m_ctr0_meas_tsc[i] == original.m_ctr0_meas_tsc[i]);
    }

    std::cout << "[PASS] test_copy_constructor\n";
}

void test_move_constructor()
{
    zen_ebs_measurements_t source = make_populated_instance();
    const std::uint64_t expected_first_val = source.m_ctr0_ui64data[0];
    const double expected_first_fp = source.m_ctr2_fp64data[0];
    const std::uint64_t expected_first_tsc = source.m_ctr5_meas_tsc[0];

    zen_ebs_measurements_t moved(std::move(source));

    assert(moved.m_ctr0_nsamples == 4ull);
    assert(moved.m_ctr5_nsamples == 9ull);
    assert(moved.m_ctr0_ui64data.size() == 4ull);
    assert(moved.m_ctr0_ui64data[0] == expected_first_val);
    assert(moved.m_ctr2_fp64data[0] == expected_first_fp);
    assert(moved.m_ctr5_meas_tsc[0] == expected_first_tsc);
    assert(moved.m_cpu_arch == "Zen4");
    assert(moved.m_ordinal == 101);
    assert(moved.m_events_names.m_ctr0_event_name == "PERF_CTL0_CYCLES");

    std::cout << "[PASS] test_move_constructor\n";
}

void test_copy_assignment_operator()
{
    zen_ebs_measurements_t original = make_populated_instance();
    zen_ebs_measurements_t target;

    target = original;

    assert(target.m_ctr0_nsamples == original.m_ctr0_nsamples);
    assert(target.m_ctr3_nsamples == original.m_ctr3_nsamples);
    assert(target.m_cpu_arch == original.m_cpu_arch);
    assert(target.m_pid == original.m_pid);
    assert(target.m_tid == original.m_tid);
    assert(target.m_ht0 == original.m_ht0);
    assert(target.m_ht1 == original.m_ht1);
    assert(target.m_events_names.m_ctr2_event_name == original.m_events_names.m_ctr2_event_name);

    assert(&target.m_ctr3_ui64data[0] != &original.m_ctr3_ui64data[0]);
    for (std::size_t i = 0; i < target.m_ctr3_nsamples; ++i) {
        assert(target.m_ctr3_ui64data[i] == original.m_ctr3_ui64data[i]);
        assert(target.m_ctr3_fp64data[i] == original.m_ctr3_fp64data[i]);
        assert(target.m_ctr3_meas_tsc[i] == original.m_ctr3_meas_tsc[i]);
    }

    // Self-assignment safety
    target = target;
    assert(target.m_ctr0_nsamples == original.m_ctr0_nsamples);
    assert(target.m_ctr3_ui64data[0] == original.m_ctr3_ui64data[0]);

    std::cout << "[PASS] test_copy_assignment_operator\n";
}

void test_move_assignment_operator()
{
    zen_ebs_measurements_t source = make_populated_instance();
    zen_ebs_measurements_t target;

    target = std::move(source);

    assert(target.m_ctr0_nsamples == 4ull);
    assert(target.m_ctr4_nsamples == 8ull);
    assert(target.m_ctr4_ui64data.size() == 8ull);
    assert(target.m_ctr4_ui64data[0] == 500ULL);
    assert(target.m_ctr4_fp64data[0] == 5.5);
    assert(target.m_ctr4_meas_tsc[0] == 50000ULL);
    assert(target.m_cpu_arch == "Zen4");
    assert(target.m_events_names.m_ctr4_event_name == "PERF_CTL4_BR_MISP");

    std::cout << "[PASS] test_move_assignment_operator\n";
}

void test_pointer_getters()
{
    zen_ebs_measurements_t obj = make_populated_instance();

    // Verify ui64data pointers
    assert(obj.get_ctr0_ui64_ptr() == &obj.m_ctr0_ui64data[0]);
    assert(obj.get_ctr1_ui64_ptr() == &obj.m_ctr1_ui64data[0]);
    assert(obj.get_ctr2_ui64_ptr() == &obj.m_ctr2_ui64data[0]);
    assert(obj.get_ctr3_ui64_ptr() == &obj.m_ctr3_ui64data[0]);
    assert(obj.get_ctr4_ui64_ptr() == &obj.m_ctr4_ui64data[0]);
    assert(obj.get_ctr5_ui64_ptr() == &obj.m_ctr5_ui64data[0]);

    assert(obj.get_ctr0_ui64_ptr()[0] == 100ULL);
    assert(obj.get_ctr1_ui64_ptr()[0] == 200ULL);
    assert(obj.get_ctr2_ui64_ptr()[0] == 300ULL);
    assert(obj.get_ctr3_ui64_ptr()[0] == 400ULL);
    assert(obj.get_ctr4_ui64_ptr()[0] == 500ULL);
    assert(obj.get_ctr5_ui64_ptr()[0] == 600ULL);

    // Verify fp64data pointers
    assert(obj.get_ctr0_fp64_ptr() == &obj.m_ctr0_fp64data[0]);
    assert(obj.get_ctr1_fp64_ptr() == &obj.m_ctr1_fp64data[0]);
    assert(obj.get_ctr2_fp64_ptr() == &obj.m_ctr2_fp64data[0]);
    assert(obj.get_ctr3_fp64_ptr() == &obj.m_ctr3_fp64data[0]);
    assert(obj.get_ctr4_fp64_ptr() == &obj.m_ctr4_fp64data[0]);
    assert(obj.get_ctr5_fp64_ptr() == &obj.m_ctr5_fp64data[0]);

    assert(obj.get_ctr0_fp64_ptr()[0] == 1.5);
    assert(obj.get_ctr1_fp64_ptr()[0] == 2.5);
    assert(obj.get_ctr2_fp64_ptr()[0] == 3.5);
    assert(obj.get_ctr3_fp64_ptr()[0] == 4.5);
    assert(obj.get_ctr4_fp64_ptr()[0] == 5.5);
    assert(obj.get_ctr5_fp64_ptr()[0] == 6.5);

    // Verify meas_tsc pointers
    assert(obj.get_ctr0_tsc_ptr() == &obj.m_ctr0_meas_tsc[0]);
    assert(obj.get_ctr1_tsc_ptr() == &obj.m_ctr1_meas_tsc[0]);
    assert(obj.get_ctr2_tsc_ptr() == &obj.m_ctr2_meas_tsc[0]);
    assert(obj.get_ctr3_tsc_ptr() == &obj.m_ctr3_meas_tsc[0]);
    assert(obj.get_ctr4_tsc_ptr() == &obj.m_ctr4_meas_tsc[0]);
    assert(obj.get_ctr5_tsc_ptr() == &obj.m_ctr5_meas_tsc[0]);

    assert(obj.get_ctr0_tsc_ptr()[0] == 10000ULL);
    assert(obj.get_ctr1_tsc_ptr()[0] == 20000ULL);
    assert(obj.get_ctr2_tsc_ptr()[0] == 30000ULL);
    assert(obj.get_ctr3_tsc_ptr()[0] == 40000ULL);
    assert(obj.get_ctr4_tsc_ptr()[0] == 50000ULL);
    assert(obj.get_ctr5_tsc_ptr()[0] == 60000ULL);

    // Verify const-correctness on a const instance
    const zen_ebs_measurements_t &cobj = obj;
    assert(cobj.get_ctr0_ui64_ptr() == &cobj.m_ctr0_ui64data[0]);
    assert(cobj.get_ctr0_fp64_ptr() == &cobj.m_ctr0_fp64data[0]);
    assert(cobj.get_ctr0_tsc_ptr() == &cobj.m_ctr0_meas_tsc[0]);

    std::cout << "[PASS] test_pointer_getters\n";
}

void test_ctr0_ui64data_equality()
{
    zen_ebs_measurements_t obj = make_populated_instance();

    // 1. Mismatched size returns empty valarray<bool>
    std::valarray<std::uint64_t> wrong_size = {100ULL, 101ULL};
    std::valarray<bool> res_mismatch_eq = obj.ctr0_ui64data_equality<1>(wrong_size);
    std::valarray<bool> res_mismatch_neq = obj.ctr0_ui64data_equality<2>(wrong_size);
    assert(res_mismatch_eq.size() == 0);
    assert(res_mismatch_neq.size() == 0);

    // 2. Partial match: m_ctr0_ui64data is {100, 101, 102, 103}
    std::valarray<std::uint64_t> other = {100ULL, 999ULL, 102ULL, 888ULL};

    // equality_type == 1 (operator ==)
    std::valarray<bool> eq_mask = obj.ctr0_ui64data_equality<1>(other);
    assert(eq_mask.size() == 4);
    assert(eq_mask[0] == true);
    assert(eq_mask[1] == false);
    assert(eq_mask[2] == true);
    assert(eq_mask[3] == false);

    // equality_type == 2 (operator !=)
    std::valarray<bool> neq_mask = obj.ctr0_ui64data_equality<2>(other);
    assert(neq_mask.size() == 4);
    assert(neq_mask[0] == false);
    assert(neq_mask[1] == true);
    assert(neq_mask[2] == false);
    assert(neq_mask[3] == true);

    std::cout << "[PASS] test_ctr0_ui64data_equality\n";
}

void test_static_ctrx_ui64data_equality()
{
    zen_ebs_measurements_t obj1 = make_populated_instance();
    zen_ebs_measurements_t obj2 = make_populated_instance();

    // Modify element 1 and 3 in obj2's ctr2
    obj2.m_ctr2_ui64data[1] = 777ULL;
    obj2.m_ctr2_ui64data[3] = 888ULL;

    // 1. Mismatched sizes across different counters
    std::valarray<bool> mismatch_eq =
        zen_ebs_measurements_t::ctrx_ui64data_equality<std::valarray<std::uint64_t>, 1>(
            obj1.m_ctr0_ui64data, obj2.m_ctr2_ui64data);
    std::valarray<bool> mismatch_neq =
        zen_ebs_measurements_t::ctrx_ui64data_equality<std::valarray<std::uint64_t>, 2>(
            obj1.m_ctr0_ui64data, obj2.m_ctr2_ui64data);
    assert(mismatch_eq.size() == 0);
    assert(mismatch_neq.size() == 0);

    // 2. Same size comparison (ctr2 has 6 elements: indices 0..5)
    std::valarray<bool> eq_mask =
        zen_ebs_measurements_t::ctrx_ui64data_equality<std::valarray<std::uint64_t>, 1>(
            obj1.m_ctr2_ui64data, obj2.m_ctr2_ui64data);
    assert(eq_mask.size() == 6);
    assert(eq_mask[0] == true);
    assert(eq_mask[1] == false);
    assert(eq_mask[2] == true);
    assert(eq_mask[3] == false);
    assert(eq_mask[4] == true);
    assert(eq_mask[5] == true);

    std::valarray<bool> neq_mask =
        zen_ebs_measurements_t::ctrx_ui64data_equality<std::valarray<std::uint64_t>, 2>(
            obj1.m_ctr2_ui64data, obj2.m_ctr2_ui64data);
    assert(neq_mask.size() == 6);
    assert(neq_mask[0] == false);
    assert(neq_mask[1] == true);
    assert(neq_mask[2] == false);
    assert(neq_mask[3] == true);
    assert(neq_mask[4] == false);
    assert(neq_mask[5] == false);

    // 3. Test static template with std::valarray<double>
    std::valarray<double> fp_lhs = {1.0, 2.0, 3.0};
    std::valarray<double> fp_rhs = {1.0, 2.5, 3.0};
    std::valarray<bool> fp_eq =
        zen_ebs_measurements_t::ctrx_ui64data_equality<std::valarray<double>, 1>(fp_lhs, fp_rhs);
    assert(fp_eq.size() == 3);
    assert(fp_eq[0] == true);
    assert(fp_eq[1] == false);
    assert(fp_eq[2] == true);

    std::cout << "[PASS] test_static_ctrx_ui64data_equality\n";
}

} // namespace

int main()
{
    test_type_traits_and_alignment();
    test_default_constructor_and_destructor();
    test_parameterized_constructor();
    test_copy_constructor();
    test_move_constructor();
    test_copy_assignment_operator();
    test_move_assignment_operator();
    test_pointer_getters();
    test_ctr0_ui64data_equality();
    test_static_ctrx_ui64data_equality();

    std::cout << "All zen_ebs_measurements_t unit tests passed successfully.\n";
    return 0;
}
