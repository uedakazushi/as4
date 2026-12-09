"""Check the order-three weight argument for three unshared CY projections."""

from itertools import permutations, product


def verify_projection(quadrics):
    """Work in an eigenbasis for the two intrinsic planes and the indicated axes."""
    simple_weight = (0, 0, 1, -1)
    symmetric_support = {(0, 2), (0, 3), (1, 2), (1, 3), *quadrics}
    valid_marks = 0
    for weights in sorted(set(permutations(simple_weight))):
        if len({(weights[i] + weights[j]) % 3 for i, j in quadrics}) != 1:
            continue
        valid_marks += 1
        for word in product(range(4), repeat=4):
            total = sum(weights[i] for i in word)
            if total == 0 or total % 3:
                continue
            assert abs(total) == 3
            assert any(
                weights[i] and i == word[(pos + 1) % 4] and (i, i) not in symmetric_support
                for pos, i in enumerate(word)
            )
    assert valid_marks
    return valid_marks


if __name__ == "__main__":
    rows = {"ab": ((0, 1),), "a²+c²": ((0, 0), (2, 2)), "ab+cd": ((0, 1), (2, 3))}
    for name, quadrics in rows.items():
        print(f"{name}: {verify_projection(quadrics)} diagonal markings checked")
