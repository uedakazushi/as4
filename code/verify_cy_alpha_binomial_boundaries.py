"""Degree-four dimensions from the binomial presentations at rho=2, gamma=1."""

from collections import Counter, defaultdict
from itertools import product


def component_sizes(identifications, zero_pairs):
    """A component contributes one class unless it contains a zero word."""
    words = {''.join(letters) for letters in product('bcd', repeat=4)}
    neighbors = defaultdict(set)
    for word in words:
        for start in range(3):
            pair = word[start:start + 2]
            if pair in identifications:
                other = word[:start] + identifications[pair] + word[start + 2:]
                neighbors[word].add(other)
                neighbors[other].add(word)
    surviving = Counter()
    count = 0
    while words:
        root = words.pop()
        component = {root}
        pending = [root]
        while pending:
            new = neighbors[pending.pop()] & words
            words.difference_update(new)
            component.update(new)
            pending.extend(new)
        count += 1
        if all(pair not in word for word in component for pair in zero_pairs):
            surviving[len(component)] += 1
    return count, surviving


def main():
    cases = [
        ("node", {"dc": "bb", "bd": "cc"}, {"cb"}, 31, {1: 9, 2: 4, 3: 4}),
        ("secant conic", {"cb": "dd"}, {"dc", "bd"}, 55, {1: 16, 2: 5}),
        ("triangle", {}, {"dc", "bd", "cb"}, 81, {1: 24}),
    ]
    for name, identifications, zero_pairs, count, sizes in cases:
        assert component_sizes(identifications, zero_pairs) == (count, sizes), name
        print(f"PASS: {name}: {count} components, degree-four dimension {sum(sizes.values())}")


if __name__ == "__main__":
    main()
