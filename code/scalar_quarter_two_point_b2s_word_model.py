"""Twelve native cyclic-word coordinates on the two balanced B2s projection charts."""
from functools import lru_cache
from itertools import product

import sympy as sp

from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel


x,y,z,w = Y
A,B = sp.symbols("A B",real=True)
phases = sp.symbols("v:12")
PAIR_WORDS = ("xzwz","xwzw","yzwz","ywzw","xxzw","xxwz",
              "xyzw","xzxw","xzyw","yzyw","xxxz","xxxw")


def quadrics(chart):
    base = [x*x,x*z,y*y-y*z,y*w,y*z-x*w]
    if chart=="zw":
        return base+[z*w+A*x*y+B*x*w]
    if chart=="difference":
        quadrics = base+[w*w-z*z+A*x*y+B*x*w]
        return [q.subs({z:z+w,w:z-w},simultaneous=True) for q in quadrics]
    raise ValueError(chart)


@lru_cache(None)
def word_model(chart):
    data = reconstruct_unit_kernel(quadrics(chart),[A,B],())
    assert data["kernel"].cols==12
    native = data["tensor_columns"]*data["kernel"]
    words = ["".join(letters) for letters in product("xyzw",repeat=4)]
    inds = [words.index(word) for word in PAIR_WORDS]
    change = native[inds,:]
    det = sp.expand_complex(change.det(method="domain-ge")).expand()
    assert det and not det.free_symbols
    normalized = native*change.inv(method="DM")
    coefficients = normalized*sp.Matrix(phases)
    return {word:sp.expand(value) for word,value in zip(words,coefficients)}
