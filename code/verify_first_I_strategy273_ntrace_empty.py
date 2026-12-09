#!/usr/bin/env python3
"""Exact boundary lengths and residual coprimality for the n trace."""
from math import comb
import resource
import signal

from flint import fmpq_mat, nmod_mat, nmod_poly
import verify_first_I_strategy269_rminus_empty as local
from verify_first_I_strategy273_ntrace_plane import DEGREES, grids

PRIME = 65537


def scalar_tables():
    return [[fmpq_mat([[pair[h] for pair in row] for row in grid]) for h in (0,1)]
            for grid in grids()]


def strict_transform(jet, slope):
    coefficients, precision = jet
    order = local.jet_order(jet)
    powers = [local.ONE]
    for _ in range(precision):
        powers.append(local.multiply(powers[-1], slope))
    transformed = {}
    for (i,j), value in coefficients.items():
        b = i+j-order
        for a in range(i+1):
            if a+b >= precision-order:
                continue
            factor = local.scale(local.multiply(value, powers[i-a]), comb(i,a))
            transformed[a,b] = local.add(transformed.get((a,b), local.ZERO), factor)
    return {m:c for m,c in transformed.items() if c != local.ZERO}, precision-order


def boundary_orders(tables):
    def jet(index, tau, v):
        return local.jet(tables[index], DEGREES[index], tau, v, 16)

    for v in (0,-1,None):
        assert local.jet_order(jet(0,7,v)) == 0
    scores = []
    for index in (1,2):
        def at(tau,v,slopes=()):
            first, second = jet(0,tau,v), jet(index,tau,v)
            result = local.jet_order(first)*local.jet_order(second)
            for slope in slopes:
                f = strict_transform(first,slope)
                g = strict_transform(second,slope)
                result += local.jet_order(f)*local.jet_order(g)
            return result

        slopes = ((-4,0),(0,4)) if index==2 else ()
        scores.append([at(0,0)+at(1,0), at(-1,-1), at(0,None)+at(1,None,slopes)])
    assert scores == [[192,20,65],[152,20,65]]
    print('Exact local intersection lower bounds',scores,flush=True)
    return list(map(min,zip(*scores)))


def barycentric_weights(points):
    result = []
    for x in points:
        derivative = 1
        for y in points:
            if x != y:
                derivative = derivative*(x-y)%PRIME
        result.append(pow(derivative,-1,PRIME))
    return result


def residual_rank(tables,exponents):
    sections = [local.sections(tab,degree) for tab,degree in zip(tables,DEGREES)]
    transforms = [local.interp_inv(d[0]) for d in DEGREES]

    def values(v):
        polys = []
        for cols,transform in zip(sections,transforms):
            coefficients = transform*nmod_mat([[int(c(v))] for c in cols],PRIME)
            polys.append(nmod_poly([int(c) for c in coefficients.entries()],PRIME))
        if any(p.degree()!=d[0] for p,d in zip(polys,DEGREES)):
            return None
        unit = pow(pow(v,exponents[0],PRIME)*pow(v+1,exponents[1],PRIME)%PRIME,-1,PRIME)
        return [int(polys[0].resultant(p))*unit%PRIME for p in polys[1:]]

    ds, dv = DEGREES[0]
    d_f, d_g = [ds*q+dv*p-sum(exponents) for p,q in DEGREES[1:]]
    assert (d_f,d_g) == (1297,967)
    points, f_values, g_values = [], [], []
    for v in range(2,PRIME-1):
        pair = values(v)
        if pair and pair[1]:
            points.append(v)
            f_values.append(pair[0])
            g_values.append(pair[1])
        if len(points) == d_g+d_f+2:
            break
    assert len(points) == d_g+d_f+2

    # Coordinates in the quotient by G are values at the d_g distinct a_i.
    a = points[:d_g]
    extra = points[d_g]
    b = points[d_g+1:]
    a_weights = barycentric_weights(a)
    b_weights = barycentric_weights(b)
    g_a = g_values[:d_g]
    p_extra = 1
    for x in a:
        p_extra = p_extra*(extra-x)%PRIME
    leading = (g_values[d_g]*pow(p_extra,-1,PRIME)
               -sum(w*y*pow(extra-x,-1,PRIME) for w,y,x in zip(a_weights,g_a,a)))%PRIME
    assert leading

    # F/P_B is the sum of F(b_j)/P_B'(b_j) times 1/(v-b_j).
    numerators = [w*y%PRIME for w,y in zip(b_weights,f_values[d_g+1:])]
    inverses = [pow(y,-1,PRIME) for y in g_values[d_g+1:]]
    values_on_a = []
    for x,g_x in zip(a,g_a):
        value = sum(h*(1-g_x*inverse)*pow(x-y,-1,PRIME)
                    for h,inverse,y in zip(numerators,inverses,b))%PRIME
        values_on_a.append(value)

    corrections = [value*pow(leading,-1,PRIME)%PRIME for value in g_a]
    action = nmod_mat(d_g,d_g,PRIME)
    for j in range(d_g):
        top = sum(x*w for x,w in zip(values_on_a,a_weights))%PRIME
        for i,value in enumerate(values_on_a):
            action[i,j] = value
            values_on_a[i] = (a[i]*value-top*corrections[i])%PRIME
    assert action.rank() == d_g
    print('Residual quotient multiplication rank', d_g, flush=True)


def main():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    tables = scalar_tables()
    signal.alarm(120)
    residual_rank(tables,boundary_orders(tables))
    print('PASS entire closed n=1+s/r+r/s AS empty, all k embeddings.')


if __name__=='__main__':
    main()
