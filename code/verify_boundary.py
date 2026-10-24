#!/usr/bin/env python3
"""Exact certificate for all 64 coordinate boundary patterns of quantum A^4.

Relations in A: x_j*x_i = q_ij*x_i*x_j, i<j.
Relations in E=A!: y_i^2=0, y_i*y_j=-q_ij*y_j*y_i, i<j.

For each pattern, zero parameters are set to zero and remaining parameters to
distinct primes. Pairing ranks are computed by Fraction Gaussian elimination,
independently compared with counts of upper sets in the zero-edge poset.
Determinants are compared with the exact complement-pair product formula.
No floating-point arithmetic or external dependencies are used.

This is an exact re-verification of elementary proved formulas in this fixed
family, not a new classification and not a general finite Koszulity criterion.
It does not prove global exhaustivity for AS-regular algebras. It tests only this explicitly specified six-parameter
family. The 64 cases are coordinate zero patterns, not isomorphism classes.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import comb, prod
from pathlib import Path


N = 4
EDGES = tuple(combinations(range(1, N + 1), 2))
PRIMES = (2, 3, 5, 7, 11, 13)


def normal_a(word, q, rightmost=False):
    """Reduce an A word to ascending order by an explicit reduction path."""
    word = list(word)
    coefficient = 1
    while True:
        positions = [i for i in range(len(word)-1) if word[i] > word[i+1]]
        if not positions:
            return coefficient, tuple(word)
        i = positions[-1] if rightmost else positions[0]
        left, right = word[i], word[i+1]
        coefficient *= q[(right, left)]
        word[i], word[i+1] = right, left


def normal_e(word, q):
    """Reduce an E word to descending square-free order."""
    word = list(word)
    coefficient = 1
    while True:
        positions = [i for i in range(len(word)-1) if word[i] <= word[i+1]]
        if not positions:
            return coefficient, tuple(word)
        i = positions[0]
        left, right = word[i], word[i+1]
        if left == right:
            return 0, ()
        coefficient *= -q[(left, right)]
        if coefficient == 0:
            return 0, ()
        word[i], word[i+1] = right, left


def exact_rank(matrix):
    """Rank over Q, via exact row reduction."""
    a = [[Fraction(x) for x in row] for row in matrix]
    rows = len(a)
    columns = len(a[0]) if rows else 0
    pivot_row = 0
    for column in range(columns):
        pivot = next((r for r in range(pivot_row, rows) if a[r][column]), None)
        if pivot is None:
            continue
        a[pivot_row], a[pivot] = a[pivot], a[pivot_row]
        factor = a[pivot_row][column]
        a[pivot_row] = [x / factor for x in a[pivot_row]]
        for r in range(pivot_row+1, rows):
            factor = a[r][column]
            if factor:
                a[r] = [x-factor*y for x,y in zip(a[r],a[pivot_row])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def exact_determinant(matrix):
    """Determinant over Z, via exact Fraction elimination."""
    a = [[Fraction(x) for x in row] for row in matrix]
    size = len(a)
    result = Fraction(1)
    for column in range(size):
        pivot = next((r for r in range(column, size) if a[r][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            a[column], a[pivot] = a[pivot], a[column]
            result = -result
        factor = a[column][column]
        result *= factor
        for r in range(column+1, size):
            scale = a[r][column]/factor
            for c in range(column+1, size):
                a[r][c] -= scale*a[column][c]
            a[r][column] = 0
    assert result.denominator == 1
    return result.numerator


def pairing_matrix(p, q):
    left = list(combinations(range(1,N+1), p))
    right = list(combinations(range(1,N+1), N-p))
    matrix = []
    for I in left:
        row = []
        for J in right:
            coefficient, word = normal_e(tuple(reversed(I))+tuple(reversed(J)),q)
            row.append(coefficient if word == (4,3,2,1) else 0)
        matrix.append(row)
    return matrix


def poset_closure(zero_edges):
    closure = set(zero_edges)
    while True:
        new = {(i,k) for i,j in closure for j2,k in closure if j == j2}
        if new <= closure:
            return closure
        closure |= new


def upper_sets_of_size(closure, p):
    result = []
    for subset in combinations(range(1,N+1),p):
        subset_set = set(subset)
        if all(not (i in subset_set and j not in subset_set) for i,j in closure):
            result.append(list(subset))
    return result


def build_certificate():
    records = []
    distribution = Counter()
    overlap_count = 0
    all_one_q = dict.fromkeys(EDGES, 1)
    determinant_signs = {
        p: exact_determinant(pairing_matrix(p,all_one_q)) for p in (1,2,3)
    }
    for mask in range(1 << len(EDGES)):
        q = {edge: (0 if (mask >> i)&1 else PRIMES[i])
             for i,edge in enumerate(EDGES)}
        zeros = {edge for edge in EDGES if q[edge] == 0}
        closure = poset_closure(zeros)
        for i,j,k in combinations(range(1,N+1),3):
            left = normal_a((k,j,i),q,rightmost=False)
            right = normal_a((k,j,i),q,rightmost=True)
            assert left == right, (mask, (i,j,k), left, right)
            overlap_count += 1
        ranks = []
        determinants = []
        upper_counts = []
        upper_sets = []
        matrices = []
        for p in (1,2,3):
            matrix = pairing_matrix(p,q)
            rank = exact_rank(matrix)
            determinant = exact_determinant(matrix)
            subsets = upper_sets_of_size(closure,p)
            expected_det = determinant_signs[p]*prod(q[e] for e in EDGES)**comb(N-2,p-1)
            assert rank == len(subsets), (mask,p,rank,subsets)
            assert determinant == expected_det, (mask,p,determinant,expected_det)
            ranks.append(rank)
            determinants.append(determinant)
            upper_counts.append(len(subsets))
            upper_sets.append(subsets)
            matrices.append(matrix)
        regular = ranks == [4,6,4]
        assert regular == (not zeros)
        distribution[tuple(ranks)] += 1
        records.append({
            "mask":mask,
            "zero_parameters":[f"q{i}{j}" for i,j in sorted(zeros)],
            "sample_parameters":{f"q{i}{j}":q[(i,j)] for i,j in EDGES},
            "poset_strict_relations":[list(edge) for edge in sorted(closure)],
            "pairing_ranks":ranks,
            "pairing_determinants":determinants,
            "pairing_matrices":matrices,
            "upper_set_counts":upper_counts,
            "upper_sets_by_size_1_2_3":upper_sets,
            "as_regular_in_this_family":regular,
        })
    assert len(records) == 64
    assert sum(distribution.values()) == 64
    assert len(distribution) == 15
    return {
        "status":"PASS",
        "arithmetic":"exact rational and integer arithmetic; no floating-point",
        "scope":"six-parameter skew polynomial family including zero coefficients; coordinate patterns, not algebra isomorphism classes",
        "relations_A":"x_j*x_i = q_ij*x_i*x_j for i<j",
        "relations_E":"y_i^2=0; y_i*y_j=-q_ij*y_j*y_i for i<j",
        "edge_order":[f"q{i}{j}" for i,j in EDGES],
        "pattern_count":len(records),
        "cubic_overlaps_checked":overlap_count,
        "pairing_matrices_checked":3*len(records),
        "rank_formulas_verified":3*len(records),
        "determinant_formulas_verified":3*len(records),
        "distinct_rank_triples":len(distribution),
        "rank_distribution":[{"ranks":list(ranks),"patterns":count}
                             for ranks,count in sorted(distribution.items())],
        "determinant_signs_for_lexicographic_subset_bases":determinant_signs,
        "regular_pattern_count":sum(r["as_regular_in_this_family"] for r in records),
        "patterns":records,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    default_output = Path(__file__).resolve().parents[1] / "certificates" / "boundary_certificate.json"
    parser.add_argument("--output",type=Path,default=default_output,
                        help="JSON output path (default: ../certificates/boundary_certificate.json).")
    args = parser.parse_args()
    certificate = build_certificate()
    encoded = json.dumps(certificate,ensure_ascii=False,indent=2)+"\n"
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(encoded,encoding="utf-8")
        summary = {key:value for key,value in certificate.items()
                   if key not in {"patterns","rank_distribution"}}
        summary["output"] = str(args.output.resolve())
        print(json.dumps(summary,ensure_ascii=False,indent=2))
    else:
        print(encoded,end="")


if __name__ == "__main__":
    main()
