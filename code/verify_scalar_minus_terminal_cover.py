"""Verify the Jordan partition index for the scalar-negative terminal atlas."""
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
import re

import sympy as sp
from verify_paper_series import read_series_sources


ROOT = Path(__file__).resolve().parents[1]


def partitions(n, minimum=1):
    if n == 0:
        yield ()
    for first in range(minimum,n+1):
        for tail in partitions(n-first,first):
            yield (first,)+tail


def matrix_rank(blocks):
    jordan = sp.diag(*(sp.jordan_cell(i,size) for i,partition in enumerate(blocks) for size in partition))
    columns = []
    for a,b in combinations(range(4),2):
        skew = sp.zeros(4)
        skew[a,b],skew[b,a] = 1,-1
        value = jordan*skew-skew*jordan.T
        columns.append(value.reshape(16,1))
    return sp.Matrix.hstack(*columns).rank()


def check():
    grouped = defaultdict(set)
    for multiplicities in partitions(4):
        for raw in product(*(partitions(m) for m in multiplicities)):
            blocks = tuple(sorted(raw))
            rank = 6-sum(min(a,b) for parts in blocks for a,b in combinations(parts,2))
            assert matrix_rank(blocks) == rank
            grouped[rank].add(blocks)
    assert {rank:len(types) for rank,types in grouped.items()} == {0:1,3:2,4:2,5:4,6:5}
    # Check the manuscript uses only traceable terminal results. The earlier files
    # supply mathematical sufficiency, which is not a consequence of counting rows.
    folder = ROOT / 'research/proofs'
    sources = read_series_sources(ROOT)
    stem = 'SCALAR_MINUS_TERMINAL_COVER'
    section = (folder/(stem+'.tex')).read_text()
    uses = set(re.findall(r'\\ref\{([^}]+)\}',section))
    section_path = f'research/proofs/{stem}.tex'
    assert section_path in sources.proofs
    labels = {label for label, locations in sources.labels.items()
              if any(location['path'] != section_path for location in locations)}
    assert len(uses)>=26 and uses<=labels, uses-labels
    print('PASS: all fourteen colored Jordan partitions and the references of the scalar-negative terminal cover agree.')


if __name__ == '__main__':
    check()
