"""Grassmann tangent for the three-entry primitive-fourth-root surface.

The family has two ordinary parameters and generic orbit dimension fifteen.
This necessary-scheme tangent does not establish an ambient component.
"""
from verify_moduli_cy_external_components import check_tangent
from verify_scalar_minus_zero_rank_five_complement_three_fourth_regular import (
    A, columns, h,
)


def main():
    # The published coordinates are A and D=A*h. At A=h=1 the
    # determinant criterion becomes 5-i, a unit in the Gaussian rationals.
    relation = columns(A, h, [A, h])
    check_tangent("three-entry, I=i, epsilon=1", relation, {A: 1, h: 1},
                  (44, 41, 15, 2, 17))


if __name__ == "__main__":
    main()
