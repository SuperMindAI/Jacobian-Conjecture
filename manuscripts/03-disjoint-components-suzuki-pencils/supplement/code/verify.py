"""Verification entry point for the finite certificate used in Paper 3."""

from __future__ import annotations

from search.jc2_affine_disjoint_peripheral_actual_invariance_certificate import (
    build_certificate,
)
from search.jc2_affine_disjoint_pencil_marked_group_certificate import (
    normalized_semidirect_profile_search,
    normalized_small_degree_search,
)


def main() -> None:
    low = {degree: normalized_small_degree_search(degree) for degree in range(2, 5)}
    high = {
        degree: normalized_semidirect_profile_search(degree)
        for degree in range(5, 10)
    }
    retained = (
        low[2]["normalized_nontrivial_fixed_page_tuples"],
        low[3]["normalized_nontrivial_fixed_page_tuples"],
        low[4]["normalized_nontrivial_fixed_page_tuples"],
        int(high[5]["has_nontrivial_fixed_page_relation_tuple"]),
        int(high[6]["has_nontrivial_fixed_page_relation_tuple"]),
        int(high[7]["has_nontrivial_fixed_page_relation_tuple"]),
        high[8]["profiles"][0]["normalized_tuple_count"],
        high[9]["profiles"][0]["normalized_tuple_count"],
    )
    assert retained == (0, 0, 8, 0, 0, 0, 16, 162)
    assert high[8]["profiles"][0]["fixed_counts"] == (4, 4)
    assert high[8]["profiles"][0]["local_common_fixed_capacities"] == (0, 0)
    assert high[9]["profiles"][0]["fixed_counts"] == (3, 3)
    assert high[9]["profiles"][0]["local_common_fixed_capacities"] == (0, 0)

    report = build_certificate()
    assert report["actual_pages_must_be_peripheral_longitude_invariant"]
    assert report["marked_degrees_two_through_nine_closed"]

    rows = report["exhaustive_invariant_marking_rows"]
    assert rows[4]["normalized_relation_tuples"] == 8
    assert rows[4]["nonempty_raw_markings"] == 72
    assert rows[4]["peripheral_invariant_markings"] == 8
    assert rows[4]["coherent_peripheral_invariant_markings"] == 0
    assert rows[8]["normalized_relation_tuples"] == 16
    assert rows[8]["nonempty_raw_markings"] == 3600
    assert rows[8]["peripheral_invariant_markings"] == 16
    assert rows[8]["coherent_peripheral_invariant_markings"] == 0

    nine = report["degree_nine_capacity"]
    assert nine["prior_normalized_relation_tuple_count"] == 162
    assert nine["fixed_counts"] == (3, 3)
    assert nine["maximum_actual_sum"] == 6
    assert nine["minimum_euler_actual_sum"] == 8
    assert not nine["coherent_marking_possible"]

    assert not report["all_degree_source_filling_closed"]
    assert not report["nodal_cubic_support_excluded_all_degrees"]
    assert not report["jc2_proved"]

    print("Paper 3 finite-certificate verification: PASS")
    print("retained relation rows d=2,...,9: 0,0,8,0,0,0,16,162")
    print("degree 4 normalized/raw/peripheral/coherent: 8/72/8/0")
    print("degree 8 normalized/raw/peripheral/coherent: 16/3600/16/0")
    print("degree 9 normalized relation tuples: 162")
    print("degree 9 fixed pages / Euler minimum: 6 / 8")
    print("certified finite degree range: 2 through 9")
    print("all-degree theorem certified by this program: no")
    print("JC2 conclusion: none")


if __name__ == "__main__":
    main()
