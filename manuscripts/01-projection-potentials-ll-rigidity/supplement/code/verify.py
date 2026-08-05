"""Independent entry point for the finite certificates used in Paper 1.

The assertions below are intentionally redundant with the prose tables in
the manuscript.  A nonzero exit status means that the archived source no
longer reproduces at least one published integer or permutation count.
"""

from __future__ import annotations

from search.jc2_b1_eight_infinity_ll_certificate import (
    defect_one_profiles,
    run_certificate as run_b1_eight,
)
from search.jc2_b1_seven_atlas_certificate import (
    run_certificate as run_b1_seven,
)


def main() -> None:
    seven = run_b1_seven()
    assert seven["all_pass"]
    assert len(seven["atlas"]) == 12
    assert seven["quartic_d6_cycle_audit"]["canonical_transitive_count"] == 576
    assert seven["quartic_d6_cycle_audit"]["fixed_counts"] == {
        "simple_half_twist": 0,
        "a2_cube_half_twist": 72,
        "vertical_node_garside": 0,
        "smooth_triple_ramification": 0,
        "three_two_cusp": 0,
    }
    assert seven["b4_three_cycle_gate"] == {
        "degree": 6,
        "canonical_relation_count": 10,
        "canonical_transitive_count": 0,
        "orbit_counts": {3: 1, 4: 9},
    }

    eight = run_b1_eight()
    assert eight["complete_scalar_row_count"] == 20
    assert eight["actual_companion_row_count"] == 17
    assert eight["high_degree_row_count"] == 8
    assert eight["high_degree_rows_match"]
    assert eight["all_high_rows_are_single_component"]
    assert eight["all_high_rows_force_adjacent_cancellation"]
    assert eight["defect_one_fixed_counts"] == (429, 421)
    assert eight["defect_one_transitive_fixed_counts"] == (0, 0)
    quartic, quintic = defect_one_profiles()
    assert quartic["cycle_count"] ** (quartic["tuple_length"] - 1) == 571_536
    assert quintic["cycle_count"] ** (quintic["tuple_length"] - 1) == 1_404_928
    assert quartic["orbit_histogram"] == {4: 9, 5: 20, 6: 160, 8: 240}
    assert quintic["orbit_histogram"] == {3: 1, 5: 60, 6: 360}

    print("Paper 1 finite-certificate verification: PASS")
    print("b1=7 atlas rows: 12")
    print("quartic degree-six transitive triples: 576")
    print("quartic degree-six fixed counts: 0,72,0,0,0")
    print("B4 relation triples / transitive triples: 10 / 0")
    print("b1=8 scalar rows / high-degree rows: 20 / 8")
    print("defect-one search spaces: 571536,1404928")
    print("defect-one fixed tuples: 429,421")
    print("defect-one transitive fixed tuples: 0,0")
    print("defect-one orbit histograms: 4:9,5:20,6:160,8:240 / 3:1,5:60,6:360")
    print("JC2 conclusion: none")


if __name__ == "__main__":
    main()
