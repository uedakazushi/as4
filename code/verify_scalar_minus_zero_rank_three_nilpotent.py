"""Verify the forbidden rank-two binary projection from the native cyclic words."""

from itertools import product

import sympy as sp


def orbit(word):
    return {word[i:] + word[:i] for i in range(len(word))}


def native(word):
    rotations = orbit(word)
    if any(x.startswith(("ux", "yu")) for x in rotations):
        return sp.S.Zero
    return sp.Symbol(min(rotations))


def main():
    eta, d, s, h = map(native, ["uuyx", "uuuu", "uyxx", "uyyx"])
    frame = ["uu", "xu", "uy"]
    binary = ["xx", "xy", "yx", "yy"]
    for word in product("xy", repeat=4):
        word = "".join(word)
        assert word[1] + word[0] + word[3] + word[2] in orbit(word)
    gram = sp.Matrix([[native(v + w) for w in frame] for v in frame])
    assert gram == sp.Matrix([[d, 0, 0], [0, 0, eta], [0, eta, 0]])
    rows = sp.Matrix([[native(v + w) for w in binary] for v in frame])
    assert rows == sp.Matrix([[0, 0, eta, 0], [0, 0, s, h], [s, 0, h, 0]])
    component = rows.T * gram.inv() * rows
    swap = [binary.index(w[::-1]) for w in binary]
    defect = component - component.extract(swap, swap)
    assert defect[0, 2] == s**2 / eta
    assert defect[3, 2] == h**2 / eta
    assert defect[2, 2].subs({s: 0, h: 0}) == eta**2 / d
    print("PASS: native Gram, three binary rows, simultaneous reversal obstruction")


if __name__ == "__main__":
    main()
