#!/usr/bin/env python3
"""Exact, standard-library verifier for a quadratic non-Koszul Frobenius algebra.

Usage from the repository root:
    python3 code/verify_frobenius_witness.py
    python3 code/verify_frobenius_witness.py --full-tor

The default checks a finite Diamond Lemma proof and an explicit bar cycle /
annihilating functional.  It does not discover a cycle or rely on any rank
calculation.  All coefficients lie in Z[1/2], and the witness evaluation is
-32, so this proof applies over every field of characteristic other than 2.
The optional flag independently recomputes exact rational bar ranks and
verifies dim Tor^E_4(k,k)_5 = 2 in characteristic zero. No CAS is required.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import time

DEFINING_RELATIONS = [
    {"XX": 1}, {"TT": 1}, {"ZT": 1}, {"TZ": 1},
    {"XY": 1, "YX": 1}, {"YZ": 1, "ZY": 1},
    {"XZ": 1, "ZX": 1, "YY": -1}, {"TY": 1, "YT": -1},
    {"TX": 1, "XT": -1, "YZ": 2},
    {"ZZ": 2, "XT": -2, "TX": -2, "YT": 1},
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def add(p, key, value):
    if value:
        p[key] = p.get(key, Q(0)) + value
        if not p[key]:
            del p[key]


def lincomb(terms):
    result = {}
    for scalar, poly in terms:
        for word, coefficient in poly.items():
            add(result, word, scalar * coefficient)
    return result


def rational_poly(raw):
    return {w: Q(c) for w, c in raw.items() if Q(c)}


def dyadic(value):
    denominator = value.denominator
    return denominator > 0 and denominator & (denominator - 1) == 0


def normalizer(rules):
    """Leftmost rule first; termination is checked separately by term order."""
    lengths = sorted({len(word) for word in rules})

    @lru_cache(None)
    def normal(word):
        for offset in range(len(word)):
            for length in lengths:
                lead = word[offset:offset + length]
                if len(lead) == length and lead in rules:
                    return lincomb(
                        (c, normal(word[:offset] + tail + word[offset + length:]))
                        for tail, c in rules[lead].items()
                    )
        return {word: Q(1)}
    return normal


def rule_polynomial(lead, rules):
    return lincomb([(Q(1), {lead: Q(1)}), (Q(-1), rules[lead])])


def one_step_normal(word, offset, lead, rules, normal):
    require(word[offset:offset + len(lead)] == lead, "invalid reduction site")
    return lincomb(
        (c, normal(word[:offset] + tail + word[offset + len(lead):]))
        for tail, c in rules[lead].items()
    )


def determinant(matrix):
    a = [list(map(Q, row)) for row in matrix]
    det = Q(1)
    for i in range(len(a)):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            return Q(0)
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            det = -det
        value = a[i][i]
        det *= value
        for j in range(i + 1, len(a)):
            factor = a[j][i] / value
            for k in range(i + 1, len(a)):
                a[j][k] -= factor * a[i][k]
    return det


def column_rank(columns):
    """Sparse Gaussian elimination over Q, with no precomputed pivots."""
    pivots = {}
    for column in columns:
        p = dict(column)
        while p:
            lead = min(p)
            if lead not in pivots:
                coefficient = p[lead]
                pivots[lead] = {i: value / coefficient for i, value in p.items()}
                break
            coefficient = p[lead]
            for i, value in pivots[lead].items():
                add(p, i, -coefficient * value)
    return len(pivots)


def verify(certificate, full_tor=False):
    c = certificate
    require(c["schema"] == "as4-frobenius-witness-v1", "unknown certificate schema")
    require(c["defining_relations"] == DEFINING_RELATIONS, "the defining algebra changed")
    require(c["alphabet"] == ["X", "Y", "Z", "T"], "unexpected alphabet")
    alphabet = "XYZT"
    order = lambda w: tuple(alphabet.index(x) for x in w)
    relations = list(map(rational_poly, DEFINING_RELATIONS))
    rules = {w: rational_poly(p) for w, p in c["rewrite_rules"].items()}
    require(len(rules) == 12, "expected ten quadratic and two cubic rules")
    for lead, rhs in rules.items():
        require(len(lead) in (2, 3), "invalid rule length")
        for word, coefficient in rhs.items():
            require(len(word) == len(lead) and order(word) > order(lead),
                    "rule is not decreasing in degree lexicographic order X>Y>Z>T")
            require(dyadic(coefficient), "non-dyadic rewrite coefficient")
    quadratic = {w: p for w, p in rules.items() if len(w) == 2}
    require(len(quadratic) == 10, "expected ten quadratic rules")
    qnormal = normalizer(quadratic)
    # Each quadratic rule belongs to the original ten-dimensional relation span.
    for lead, rhs in quadratic.items():
        derivation = c["quadratic_rule_derivations"][lead]
        require(all(dyadic(Q(v)) for v in derivation.values()), "non-dyadic derivation")
        relation = lincomb((Q(value), relations[int(i)]) for i, value in derivation.items())
        require(relation == rule_polynomial(lead, rules), "wrong quadratic derivation: " + lead)
    # Distinct triangular leading words give linear independence over any field.
    for relation in relations:
        require(not lincomb((v, qnormal(w)) for w, v in relation.items()),
                "original relation does not reduce to zero")
    # Cubic rules are consequences, derived from two overlaps of quadratic rules.
    obstruction_xzt = lincomb([
        (Q(1), one_step_normal("XZT", 0, "XZ", quadratic, qnormal)),
        (Q(-1), one_step_normal("XZT", 1, "ZT", quadratic, qnormal)),
    ])
    obstruction_xzy = lincomb([
        (Q(1), one_step_normal("XZY", 0, "XZ", quadratic, qnormal)),
        (Q(-1), one_step_normal("XZY", 1, "ZY", quadratic, qnormal)),
    ])
    qz = rule_polynomial("ZZZ", rules)
    qy = rule_polynomial("YYY", rules)
    require(not lincomb([(Q(1), obstruction_xzt), (Q(1), qz)]), "wrong ZZZ derivation")
    require(not lincomb([(Q(1), obstruction_xzy), (Q(1, 8), qz), (Q(-1), qy)]),
            "wrong YYY derivation")
    normal = normalizer(rules)
    overlap_count = 0
    inclusion_count = 0
    for left in rules:
        for right in rules:
            for offset in range(1, len(left)):
                overlap = len(left) - offset
                if overlap >= len(right) or left[offset:] != right[:overlap]:
                    continue
                word = left[:offset] + right
                a = one_step_normal(word, 0, left, rules, normal)
                b = one_step_normal(word, offset, right, rules, normal)
                require(a == b, "unresolved overlap: " + word)
                overlap_count += 1
            if left == right:
                continue
            for offset in range(len(left) - len(right) + 1):
                if left[offset:offset + len(right)] == right:
                    inclusion_count += 1
                    a = one_step_normal(left, 0, left, rules, normal)
                    b = one_step_normal(left, offset, right, rules, normal)
                    require(a == b, "unresolved inclusion: " + left)
    require(overlap_count == c["expected_overlap_count"] == 35, "unexpected overlap count")
    require(inclusion_count == 0, "unexpected inclusion ambiguity")
    basis = {
        n: ["".join(word) for word in product(alphabet, repeat=n)
            if not any(lead in "".join(word) for lead in rules)]
        for n in range(6)
    }
    require(basis == {int(n): words for n, words in c["basis"].items()}, "normal word basis mismatch")
    require(not basis[5], "normal words of degree five remain")
    # Every longer irreducible word would have an irreducible prefix of length 5.
    top = c["trace_word"]
    pairings = {
        (p, 4 - p): [[normal(u + v).get(top, Q(0)) for v in basis[4 - p]]
                     for u in basis[p]] for p in range(5)
    }
    for name, p, q in [("pairing_13", 1, 3), ("pairing_22", 2, 2)]:
        require(pairings[p, q] == [list(map(Q, row)) for row in c[name]], "trace matrix mismatch")
    determinants = {}
    for (p, q), matrix in pairings.items():
        det = determinant(matrix)
        require(det in (Q(1), Q(-1)), "trace pairing is not unimodular over Z[1/2]")
        determinants[str(p) + str(q)] = str(det)
        for i in range(len(basis[p])):
            for j in range(len(basis[q])):
                require(matrix[i][j] == (-1) ** (p * q) * pairings[q, p][j][i],
                        "trace is not graded symmetric")
    for key, value in c["expected_pairing_determinants"].items():
        require(determinants[key] == value, "pairing determinant mismatch")
    positive = [w for n in range(1, 5) for w in basis[n]]

    @lru_cache(None)
    def bars(n, degree):
        if n == 0:
            return ((),) if degree == 0 else ()
        return tuple((w,) + tail for w in positive if len(w) <= degree - n + 1
                     for tail in bars(n - 1, degree - len(w)))

    bar_basis = {n: bars(n, 5) for n in range(1, 6)}
    bar_index = {n: {w: i for i, w in enumerate(words)} for n, words in bar_basis.items()}
    for n, dim in c["bar_dimensions"].items():
        require(len(bar_basis[int(n)]) == dim, "bar dimension mismatch")

    @lru_cache(None)
    def boundary(word):
        result = {}
        for i in range(len(word) - 1):
            for factor, coefficient in normal(word[i] + word[i + 1]).items():
                term = word[:i] + (factor,) + word[i + 2:]
                require(term in bar_index[len(word) - 1], "non-basis factor in bar boundary")
                add(result, term, (-1) ** i * coefficient)
        return result

    def read_witness(key):
        result = {}
        for term in c[key]:
            word, coefficient = tuple(term["bar"]), term["coefficient"]
            require(type(coefficient) is int and coefficient != 0, "witness coefficient not a nonzero integer")
            require(word in bar_index[4] and word not in result, "invalid or repeated witness bar")
            result[word] = Q(coefficient)
        return result

    cycle, cocycle = read_witness("cycle"), read_witness("cocycle")
    require(len(cycle) == 41 and len(cocycle) == 52, "unexpected witness support size")
    require(not lincomb((value, boundary(word)) for word, value in cycle.items()), "bar chain is not a cycle")
    for word in bar_basis[5]:
        require(sum(value * cocycle.get(term, 0) for term, value in boundary(word).items()) == 0,
                "functional does not annihilate boundaries")
    evaluation = sum(value * cocycle.get(word, 0) for word, value in cycle.items())
    require(evaluation == c["expected_evaluation"] == -32, "wrong witness evaluation")
    result = {
        "status": "verified", "coefficient_ring": "Z[1/2]",
        "hilbert_dimensions": [len(basis[n]) for n in range(6)],
        "rewrite_rules": len(rules), "resolved_overlaps": overlap_count,
        "trace_pairing_determinants": determinants,
        "bar_cycle_terms": len(cycle), "bar_cocycle_terms": len(cocycle),
        "bar_witness_evaluation": str(evaluation),
        "proved": "quadratic graded-symmetric Frobenius and non-Koszul over every field of characteristic != 2",
    }
    if full_tor:
        differential = {
            n: [{bar_index[n - 1][w]: v for w, v in boundary(word).items()}
                for word in bar_basis[n]] for n in range(2, 6)
        }
        for n in range(3, 6):
            for column in differential[n]:
                require(not lincomb((v, differential[n - 1][i]) for i, v in column.items()),
                        "successive bar differentials do not compose to zero")
        ranks = {str(n): column_rank(columns) for n, columns in differential.items()}
        require(ranks == c["rational_bar_ranks"], "rational bar ranks mismatch")
        tor_dimension = len(bar_basis[4]) - ranks["4"] - ranks["5"]
        require(tor_dimension == c["rational_tor_4_5_dimension"] == 2, "wrong Tor dimension")
        result.update(rational_bar_ranks=ranks, rational_tor_4_5_dimension=tor_dimension)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path,
                        default=Path(__file__).resolve().parents[1] / "certificates/frobenius_witness.json")
    parser.add_argument("--full-tor", action="store_true", help="also recompute all four rational bar ranks")
    args = parser.parse_args()
    start = time.monotonic()
    result = verify(json.loads(args.certificate.read_text(encoding="utf-8")), args.full_tor)
    result["elapsed_seconds"] = round(time.monotonic() - start, 3)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
