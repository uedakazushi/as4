#!/usr/bin/env python3
"""All-coefficient checks for the semisimple (2,2) relative Aut tables.

Requires sympy and sem22_relations.py.
The proof supplies monomiality, the eight-permutation reduction, reduced
irreducible components, and the free four-dimensional fiber action.
No generic specialization substitutes for a zero-coefficient stratum.
"""
import json
from itertools import permutations
from pathlib import Path
import sys
import sympy as s

HERE = Path(__file__).resolve().parent
# The second directory is used only before the fragments are integrated.
for directory in (HERE, HERE.parent / "sem22_images"):
    if (directory / "sem22_relations.py").is_file():
        sys.path.insert(0, str(directory))
        break
from sem22_relations import first_table, second_table

U,V,l,al,ga,C=s.symbols('U V lambda alpha gamma C')
q,xi=s.symbols('q xi')
z1,z2,z3=s.symbols('z1 z2 z3')
u,v,A=s.symbols('u v A')
ident=(0,1,2,3)
pa=(1,0,3,2)
pb=(2,3,0,1)
pc=(3,2,1,0)
eight=[p for p in permutations(range(4))
       if set(p[:2]) in [{0,1},{2,3}]]
piv_plus=[1,4,3,12,2,7]
piv_zero=[1,4,3,12,2,8]
R=first_table(U,V,l,al,ga,C)
R0=second_table(u,v,A,C)


def ag(expr):
    """Reduce alpha*gamma=1+lambda^2 without inverting alpha or gamma."""
    num,den=s.cancel(expr).as_numer_denom()
    poly=s.Poly(num,al,ga)
    value=0
    for (a,b),coeff in poly.terms():
        m=min(a,b)
        value+=coeff*al**(a-m)*ga**(b-m)*(1+l*l)**m
    return s.cancel(value/den)


def zero(M,reducer=s.cancel):
    assert all(reducer(x)==0 for x in M)


def transform(M,perm,z):
    out=s.zeros(16,6)
    for i in range(4):
        for j in range(4):
            out[4*perm[i]+perm[j],:]=z[i]*z[j]*M[4*i+j,:]
    return out


# This inverse is valid on the entire first source, including alpha=0.
Wi=-s.Matrix([[1-l,-al],[-ga,1-l]])/(2*l)
PI=s.eye(6)
PI[4:6,4:6]=Wi
PI[4:6,0:4]=-Wi*s.Matrix([[U,0,0,0],[0,V,0,0]])
norm=R*PI
zero(norm[piv_plus,:]-s.eye(6),ag)
zero(R0[piv_zero,:]-s.eye(6))
assert ag(R[piv_plus,:].det()+2*l)==0


def residual(perm,z,second=False):
    matrix,piv,normalized=(R0,piv_zero,R0) if second else (R,piv_plus,norm)
    out=transform(matrix,perm,z)
    return out-normalized*out[piv,:]


def unit_monomial(expr,units):
    expr=s.cancel(expr)
    if expr==0:
        return False
    num,den=expr.as_numer_denom()
    for part in [num,den]:
        if not part.free_symbols:
            continue
        poly=s.Poly(part,*sorted(part.free_symbols,key=str))
        if len(poly.terms())!=1 or not part.free_symbols<=set(units):
            return False
    return True


def contains_condition(M,condition,units,reducer=ag):
    """One residual is exactly a nonzero unit monomial times this condition."""
    condition=reducer(condition)
    for x in M:
        y=reducer(x)
        if y!=0 and unit_monomial(s.cancel(y/condition),units):
            return True
    return False


def plus_tables():
    general={p:residual(p,[1,z1,z2,z3]) for p in eight}
    units=[l,C,z1,z2,z3]
    for p in set(eight)-{ident,pa,pb,pc}:
        assert any(unit_monomial(ag(x),units) for x in general[p])
    # The common rows force the scalar normalizations in the proof.
    for p,c1,c2 in [
        (ident,z1-z2*z3,z3-z1*z2),
        (pa,z1-z2*z3,C*C*z3-z1*z2),
        (pb,z1-z2*z3,C*C*z3+z1*z2),
        (pc,z1-z2*z3,z3+z1*z2),
    ]:
        assert contains_condition(general[p],c1,units)
        assert contains_condition(general[p],c2,units)

    X=q*q-1
    for eps in [s.S.One,-s.S.One]:
        rid=residual(ident,[1,q,eps,eps*q])
        required=[U*(q-eps),V*(q-eps),(1+l*l)*X,
                  al*(l-1)*X,ga*(l-1)*X]
        assert all(contains_condition(rid,e,[l,C,q]) for e in required)
        # All three diagonal strata, with their entire free coefficients.
        zero(residual(ident,[1,eps,eps,1]),ag)
        zero(residual(ident,[1,-eps,eps,-1]).subs({U:0,V:0}),ag)
        for omega in [s.I,-s.I]:
            zero(rid.subs({U:0,V:0,al:0,ga:0,l:omega}))
        D=al-ga*q*q
        ra=residual(pa,[1,eps*C*q,eps*C,q])
        assert all(contains_condition(ra,e,[l,C,q])
                   for e in [U-V*q,al*D,ga*D,(l-1)*D])
        # Rational parametrization covers the entire a-permutation source.
        lam=(xi-1/xi)/2
        w=(xi+1/xi)/2
        zero(ra.subs({U:V*q,l:lam,al:w*q,ga:w/q}))
        # Necessity at alpha=0 or gamma=0 follows from a polynomial identity.
        assert ag(ga*al*D-(l+1)*(l-1)*D-2*D)==0

    # Uniform contradictions for the remaining two double transpositions.
    rb=residual(pb,[1,s.I*C*q,s.I*C,q])
    e1=(l*l+1)*q*q-(l*l-2*l-1)
    eg=ga*((l-1)*q*q-(l+1))
    assert contains_condition(rb,e1,[l,C,q])
    assert contains_condition(rb,eg,[l,C,q])
    assert ag((l-1)*e1-al*eg-4*l*l)==0
    rc=residual(pc,[1,s.I*q,s.I,q])
    ep=(l-1)*ga*q*q-(l+1)*al
    em=(l+1)*ga*q*q-(l-1)*al
    ec=ga*ga*q*q-l*l+2*l+1
    assert all(contains_condition(rc,e,[l,C,q]) for e in [ep,em,ec])
    assert s.expand((l+1)*ep-(l-1)*em+4*l*al)==0
    assert s.expand((l+1)*em-(l-1)*ep-4*l*ga*q*q)==0
    for omega in [s.I,-s.I]:
        assert s.simplify(ec.subs({al:0,ga:0,l:omega}))!=0
    return {'eight_permutations_checked':8,
            'surviving_permutations':['identity','(xy)(pq)'],
            'all_zero_coefficient_strata':True,
            'reduced_relative_components':10,
            'component_dimensions_with_scalar':[6,6,4,4,3,3,3,3,5,5]}


def zero_tables():
    general={p:residual(p,[1,z1,z2,z3],True) for p in eight}
    units=[u,v,C,z1,z2,z3]
    for p in set(eight)-{ident,pa,pb,pc}:
        assert any(unit_monomial(x,units) for x in general[p])
    # Selected equations give necessity, because every listed scalar is a unit.
    equations={
        ident:[z3-z1*z2,z3-1,z1-z2*z3],
        pa:[C*C*z3-z1*z2,u-v*z3,z1-z2*z3,A*(u+v*z3)],
        pb:[C*C*z3+z1*z2,z1+z2,z1-z2*z3,A*(z1-z2)],
        pc:[z3+z1*z2,u*z2+v*z1,z1-z2*z3],
    }
    for p,eqs in equations.items():
        assert all(contains_condition(general[p],eq,units,s.cancel) for eq in eqs)
    for eps in [s.S.One,-s.S.One]:
        zero(residual(ident,[1,eps,eps,1],True))
        zero(residual(pc,[1,eps*s.I*u/v,-eps*s.I,-u/v],True))
        zero(residual(pa,[1,eps*C*u/v,eps*C,u/v],True).subs(A,0))
        zero(residual(pb,[1,eps*s.I*C,-eps*s.I*C,-1],True).subs(A,0))
    return {'all_eight_permutations_checked':8,
            'surviving_permutations':['identity','(xy)(pq)','(xp)(yq)','(xq)(yp)'],
            'two_extra_permutations_require_A_zero':True,
            'reduced_relative_components':8,
            'component_dimensions_with_scalar':[5,5,5,5,4,4,4,4]}


def torus_action():
    a,b,c=s.symbols('a b c',nonzero=True)
    d=a*b/c
    rr=c/b
    dd=s.diag(a,b,c,d)
    cp=a*d*C/(b*c)
    target=first_table(rr*U,V/rr,l,rr*rr*al,ga/(rr*rr),cp)
    column=s.diag(a*b,a*b,a*d,a*d,a*c,b*d)
    zero(s.kronecker_product(dd,dd)*R-target*column)
    target0=second_table(rr*u,v/rr,rr*rr*A,cp)
    column0=s.diag(a*b,a*b,a*d,a*d,a*c,a*c)
    zero(s.kronecker_product(dd,dd)*R0-target0*column0)
    return {'torus_dimension':3,'both_entire_coefficient_sources_preserved':True,
            'all_96_coefficients_per_table':True,
            'fiber_action_with_H_scalars_dimension':4}


def universal_diagonal_twist():
    J=s.diag(1,-1,-1,1)
    target=first_table(U,V,-l,-al,-ga,-C)
    column=s.diag(-1,1,1,1,1,1)
    column[4:6,4:6]=s.Matrix([[l,-al],[ga,-l]])
    zero(s.kronecker_product(s.eye(4),J)*R-target*column,ag)
    assert ag(column.det()+1)==0
    # The extra finite diagonal sign on U=V=0 is already isomorphic
    # to the original source point; no alpha or gamma is inverted.
    E=s.diag(1,-1,1,-1)
    G=s.diag(-1,1,1,1)
    extra_column=s.diag(1,-1,1,-1,-1,-1)
    zero((s.kronecker_product(G,G)*s.kronecker_product(s.eye(4),E)*R
          -R*extra_column).subs({U:0,V:0}))
    return {'universal_diagonal_twist_returns_to_source':True,
            'column_determinant':-1,
            'extra_finite_diagonal_twist_is_original_point_up_to_GL4':True,
            'all_96_coefficients_each':True}


if __name__=='__main__':
    print(json.dumps({'status':'PASS','first_table':plus_tables(),
                      'second_table':zero_tables(),'torus':torus_action(),
                      'diagonal_twist':universal_diagonal_twist(),
                      'scope':'Full symbolic relation-space equalities; '
                              'component irreducibility and dimension bounds are proved in TeX.'},
                     ensure_ascii=False,indent=2))

