"""Primitive Schur equations on a declared all-coordinate-unit chart."""
from itertools import combinations
import math
from flint import fmpq_mpoly_ctx

def primitive_parameter_content(poly,context,w_count=9):
    if not poly:return poly,[0]*(context.nvars()-w_count)
    terms=poly.to_dict();exponents=[min(m[j] for m in terms) for j in range(w_count,context.nvars())]
    unit=context.constant(1)
    for j,e in enumerate(exponents,w_count):unit*=context.gen(j)**e
    quotient=poly//unit;assert quotient*unit==poly
    return quotient,list(map(int,exponents))

def primitive_schur_script(native,zero=(),one=None,invert_coordinate=None,marker='PRIMITIVE_SCHUR_UNIT_PASS',pivot_four=None):
    ctx=native['context'];gens=ctx.gens();assert ctx.nvars()==12
    zero=tuple(zero);assert one is None or one not in zero
    assert invert_coordinate is None or invert_coordinate not in zero and invert_coordinate!=one
    substitutions=[ctx.constant(0) if j in zero else ctx.constant(1) if j==one else g for j,g in enumerate(gens)]
    remaining=[j for j in range(9) if j not in zero and j!=one]
    P=native['SS'].compose(*substitutions)
    if pivot_four is None:indices=[tuple(range(6))+(j,k) for j,k in combinations(range(6,12),2)]
    else:
        pivot_four=tuple(pivot_four);rest=[j for j in range(12) if j not in pivot_four]
        indices=[tuple(sorted(pivot_four+ix)) for ix in combinations(rest,4)]
    polys=[]
    for ix in indices:
        pp=native['pfaffian'](ix).compose(*substitutions)
        if pp:polys.append(primitive_parameter_content(pp,ctx)[0])
    names=['v'+str(j) for j in remaining]+['x','y','z','u','h']+(['t'] if invert_coordinate is not None else [])
    target=fmpq_mpoly_ctx.get(tuple(names),ordering='lex');vs=target.gens();aux=3 if invert_coordinate is not None else 2
    def convert(pp):return target.from_dict({tuple(mon[j] for j in remaining)+mon[9:]+(0,)*aux:co for mon,co in pp.to_dict().items()})
    def integer(pp):
        scale=1
        for co in pp.to_dict().values():scale=math.lcm(scale,int(co.denominator))
        pp*=scale;content=0
        for co in pp.to_dict().values():content=math.gcd(content,int(co.numerator))
        pp=pp/content if content else pp
        assert all(int(co.denominator)==1 for co in pp.to_dict().values())
        return pp
    n=len(remaining);equations=[integer(convert(pp)) for pp in polys]
    equations.extend([vs[n+3]*vs[n]*vs[n+1]*vs[n+2]-1,integer(vs[n+4]*convert(P)-1)])
    if invert_coordinate is not None:equations.append(vs[n+5]*vs[remaining.index(invert_coordinate)]-1)
    script='ring r=0,('+','.join(names)+'),dp;\nideal I='+','.join(map(str,equations))+';\n'
    script+='ideal G=slimgb(I);if(reduce(poly(1),G)!=0){ERROR("Unit control");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original equation");}}print("'+marker+'");quit;\n'
    return script,{'previous_zero':list(zero),'one':one,'inverted_coordinate':invert_coordinate,'declared_parameter_units':['x','y','z'],'raw_Pfaffian_count':len(indices),'nonzero_primitive_count':len(polys),'auxiliary_units_separate':True}
