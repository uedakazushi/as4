#!/usr/bin/env python3
"""Exact signed-cyclic tensor checks for diagonal four-dimensional spectra.

The candidate space is ker((nu tensor id^3) tau + id) on V^{tensor 4}, where
tau(i,j,k,l)=(l,i,j,k) and nu(x_i)=lambda_i*x_i. All 256 words are enumerated
and partitioned into cyclic orbits. On each orbit a matrix is constructed
directly from this operator, and its kernel dimension is found by rational
Gaussian elimination. This is independent of the partition-type formula
against which the results are compared.

Only Python's standard library is used. Fractions, ranks, and resonances are
exact; no floating-point arithmetic or random parameter sampling is used.

These are finite linear-algebra checks of elementary proved formulas and
specified examples. A candidate tensor need not define an AS-regular algebra.
This script is neither a new classification nor a general finite Koszulity
criterion, and it does not assert exhaustivity of any regular-algebra family.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from math import prod
from pathlib import Path


N = 4
WORDS = tuple(product(range(N), repeat=4))
TYPE_ORDER = ((4,), (3,1), (2,2), (2,1,1), (1,1,1,1))
SQUAREFREE = (1,1,1,1)


def fraction_text(value):
    value = Fraction(value)
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def rotate(word):
    return word[-1:] + word[:-1]


def exponents(word):
    return tuple(word.count(i) for i in range(N))


def exponent_type(alpha):
    return tuple(sorted((a for a in alpha if a), reverse=True))


def type_name(partition):
    return "(" + ",".join(map(str,partition)) + ")"


def enumerate_orbits():
    unseen = set(WORDS)
    result = []
    while unseen:
        start = min(unseen)
        orbit = [start]
        next_word = rotate(start)
        while next_word != start:
            assert next_word not in orbit
            orbit.append(next_word)
            next_word = rotate(next_word)
        unseen.difference_update(orbit)
        result.append(tuple(orbit))
    assert sum(map(len,result)) == len(WORDS) == 256
    assert len(result) == 70
    assert len({w for orbit in result for w in orbit}) == 256
    assert Counter(map(len,result)) == Counter({1:4,2:6,4:60})
    return tuple(result)


def exact_rank(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    rows = len(a)
    columns = len(a[0]) if rows else 0
    pivot_row = 0
    for column in range(columns):
        pivot = next((r for r in range(pivot_row,rows) if a[r][column]), None)
        if pivot is None:
            continue
        a[pivot_row],a[pivot] = a[pivot],a[pivot_row]
        divisor = a[pivot_row][column]
        a[pivot_row] = [x/divisor for x in a[pivot_row]]
        for r in range(pivot_row+1,rows):
            scale = a[r][column]
            if scale:
                a[r] = [x-scale*y for x,y in zip(a[r],a[pivot_row])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def operator_matrix(orbit,lambdas):
    """Columns are images under L=id+(nu tensor id^3)tau."""
    positions = {word:index for index,word in enumerate(orbit)}
    size = len(orbit)
    matrix = [[Fraction(0) for _ in orbit] for _ in orbit]
    for column,word in enumerate(orbit):
        matrix[column][column] += 1
        image = rotate(word)
        matrix[positions[image]][column] += lambdas[image[0]]
    return matrix


def formula_by_type(lambdas):
    """The five partition-type formulas stated in the research notes."""
    out = {}
    out[(4,)] = sum(lambdas[i] == -1 for i in range(N))
    out[(3,1)] = sum(lambdas[i]**3*lambdas[j] == 1
                       for i in range(N) for j in range(N) if i != j)
    out[(2,2)] = sum(int((lambdas[i]*lambdas[j])**2 == 1)
                       + int(lambdas[i]*lambdas[j] == 1)
                       for i,j in combinations(range(N),2))
    out[(2,1,1)] = 3*sum(lambdas[i]**2*lambdas[j]*lambdas[k] == 1
                        for i in range(N)
                        for j,k in combinations([a for a in range(N) if a != i],2))
    out[(1,1,1,1)] = 6*int(prod(lambdas) == 1)
    return out


def all_quartic_exponents():
    result = tuple(alpha for alpha in product(range(5),repeat=N) if sum(alpha) == 4)
    assert len(result) == 35
    return result


def quartic_resonances(lambdas):
    return [alpha for alpha in all_quartic_exponents()
            if prod(lambdas[i]**alpha[i] for i in range(N)) == 1]


def check_case(name,raw_lambdas,orbits,expected_dimension=None,expected_resonances=None):
    lambdas = tuple(Fraction(x) for x in raw_lambdas)
    assert len(lambdas) == N and all(lambdas)
    observed = Counter()
    orbit_records = []
    for orbit in orbits:
        matrix = operator_matrix(orbit,lambdas)
        rank = exact_rank(matrix)
        nullity = len(orbit)-rank
        assert nullity in (0,1)
        partition = exponent_type(exponents(orbit[0]))
        observed[partition] += nullity
        # A separate consistency check of the primitive-period criterion.
        primitive = orbit[0][:len(orbit)]
        primitive_product = prod(lambdas[i] for i in primitive)
        primitive_condition = primitive_product == (-1)**len(orbit)
        assert nullity == int(primitive_condition), (name,orbit,nullity)
        orbit_records.append({
            "representative":"".join(str(i+1) for i in orbit[0]),
            "words":["".join(str(i+1) for i in w) for w in orbit],
            "period":len(orbit),
            "exponents":list(exponents(orbit[0])),
            "type":type_name(partition),
            "operator_matrix":[[fraction_text(x) for x in row] for row in matrix],
            "matrix_rank":rank,
            "kernel_dimension":nullity,
            "primitive_product":fraction_text(primitive_product),
            "primitive_condition":primitive_condition,
        })
    predicted = formula_by_type(lambdas)
    for partition in TYPE_ORDER:
        assert observed[partition] == predicted[partition], (name,partition,observed,predicted)
    dimension = sum(observed.values())
    assert dimension == sum(predicted.values())
    if expected_dimension is not None:
        assert dimension == expected_dimension, (name,dimension,expected_dimension)
    resonances = quartic_resonances(lambdas)
    if expected_resonances is not None:
        assert set(resonances) == set(expected_resonances), (name,resonances,expected_resonances)
    return {
        "name":name,
        "lambdas":[fraction_text(x) for x in lambdas],
        "determinant":fraction_text(prod(lambdas)),
        "candidate_dimension":dimension,
        "formula_dimension":sum(predicted.values()),
        "contributions_by_type":[{
            "type":type_name(p),"orbit_linear_algebra":observed[p],"type_formula":predicted[p]
        } for p in TYPE_ORDER],
        "quartic_resonances":[list(alpha) for alpha in resonances],
        "quartic_resonance_count":len(resonances),
        "only_squarefree_quartic_resonance":resonances == [SQUAREFREE],
        "orbits":orbit_records,
    }


def build_certificate():
    orbits = enumerate_orbits()
    cases = [
        check_case("CY_identity",("1","1","1","1"),orbits,expected_dimension=66),
        check_case("NR",("2","3","5","1/30"),orbits,
                   expected_dimension=6,expected_resonances=[SQUAREFREE]),
        check_case("firstwall_31",("1/2","8","15/7","7/60"),orbits,
                   expected_dimension=7,expected_resonances=[SQUAREFREE,(3,1,0,0)]),
        check_case("negative_identity",("-1","-1","-1","-1"),orbits,expected_dimension=70),
        check_case("repeated_split_signs",("-1","-1","1","1"),orbits),
        check_case("repeated_reciprocal",("2","2","1/2","1/2"),orbits,expected_dimension=26),
        check_case("negative_determinant",("-1","2","3","1/6"),orbits),
        check_case("mixed_signed_reciprocals",("-2","-1/2","3","1/3"),orbits),
        check_case("mixed_nonresonance_pure_fourth",("-1","2","3","-1/6"),orbits,
                   expected_dimension=7,expected_resonances=[SQUAREFREE,(4,0,0,0)]),
    ]
    assert cases[0]["quartic_resonance_count"] == 35
    return {
        "status":"PASS",
        "arithmetic":"Fraction-based exact rational Gaussian elimination; no floating-point",
        "scope":"diagonal signed-cyclic candidate tensor spaces and specified spectra only; no regularity or general Koszul criterion",
        "operator":"L=id+(nu tensor id^3)tau; tau(abcd)=dabc",
        "word_count":len(WORDS),
        "cyclic_orbit_count":len(orbits),
        "orbit_period_counts":{str(period):count for period,count in sorted(Counter(map(len,orbits)).items())},
        "quartic_exponent_count":len(all_quartic_exponents()),
        "case_count":len(cases),
        "orbit_matrices_checked":len(cases)*len(orbits),
        "partition_formula_comparisons":len(cases)*len(TYPE_ORDER),
        "cy_identity_character_check":(4**4-4+4**2-4)//4,
        "cases":cases,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    default_output = Path(__file__).resolve().parents[1]/"certificates"/"spectral_certificate.json"
    parser.add_argument("--output",type=Path,default=default_output,
                        help="JSON output path (default: ../certificates/spectral_certificate.json).")
    args = parser.parse_args()
    certificate = build_certificate()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(certificate,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    summary = {key:value for key,value in certificate.items() if key != "cases"}
    summary["cases"] = [{
        "name":case["name"],"lambdas":case["lambdas"],
        "candidate_dimension":case["candidate_dimension"],
        "quartic_resonance_count":case["quartic_resonance_count"]
    } for case in certificate["cases"]]
    summary["output"] = str(args.output.resolve())
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
