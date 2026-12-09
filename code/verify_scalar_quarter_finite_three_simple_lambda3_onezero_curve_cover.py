"""Pointwise canonical cover of the F!=0 onezero line and first conic.

All source equations are rebuilt from the primitive model. For the conic,
two checked rational-function membership identities cover the complement of
one explicit cubic; that cubic is checked over its exact number field.
"""
import json,time
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import build_onezero_model,cross_kernel_atlas,specialize_onezero_model
from scalar_quarter_finite_three_simple_lambda3_onezero_cas import clear_chart,flint_context,flint_polynomial,integer_polynomial,emit_fraction_field_poly
from scalar_quarter_nonreduced_211_cas import replay

ROOT=Path(__file__).resolve().parents[1];start=time.monotonic()
D=build_model(True,'simple3_lambda3');root=build_onezero_model(D);atlas=cross_kernel_atlas(D)
r,ell,u,z=s.symbols('r ell u z');K=s.QQ.frac_field(u);free=atlas['finite']['free']
R,*_=ring(list(free)+[z],K);zz=R.gens[-1]
records=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_curves.json').read_text())
subdir='finite_three_simple_lambda3_onezero_curve_cover';reports=[]
base=u*(u*u-1)*(u*u+1)

def polynomial_text(expr):
    return emit_fraction_field_poly(R.from_expr(expr))

def coefficient_denominators_regular(polynomials,minpoly):
    for pp in polynomials:
        for co in pp.values():
            den=s.Poly(co.denom.as_expr(),u,domain=s.QQ)
            assert den.gcd(minpoly).degree()==0

def field_head(source):
    return 'ring T=(0,u),('+','.join(map(str,R.symbols))+'),dp;ideal J='+','.join(emit_fraction_field_poly(q)for q in source)+';'

def algebraic_case(source,targets,minpoly,name,unit=False):
    assert minpoly.is_irreducible
    coefficient_denominators_regular(source+targets,minpoly)
    head=field_head(source);pos=head.index('dp;')+3
    head=head[:pos]+'minpoly='+polynomial_text(minpoly.as_expr())+';'+head[pos:]
    if unit:
        check='if(reduce(poly(1),G)!=0){ERROR("Unitexpected");}'
    else:
        head+='ideal TARGET='+','.join(emit_fraction_field_poly(q)for q in targets)+';'
        check='if(reduce(poly(1),G)==0){ERROR("Propertwopointexpected");}ideal RED=reduce(TARGET,G);for(int a=1;a<=ncols(RED);a++){if(RED[a]!=0){ERROR("Targetnotnecessary");}}'
    marker='ONEZERO_CURVE_ALGEBRAIC_COVER_PASS'
    return replay(head+'ideal G=std(J);'+check+'print("'+marker+'");quit;',name,subdir=subdir,marker=marker,timeout=90)

for name,rec in records.items():
    maps={r:K.from_sympy(s.sympify(rec['r'],locals={'u':u})),ell:K.from_sympy(s.sympify(rec['ell'],locals={'u':u}))}
    case=specialize_onezero_model(root,atlas['finite'],R,maps)
    source=[q for q in case['constraints']if q]+[zz*case['P']-R.one]
    alpha=[s.sympify(rec['odd_coordinates_over_scale'][str(q)],locals={'u':u})for q in free]
    targets=[R.from_expr(q-a*z)for q,a in zip(free,alpha)]+[R.from_expr(z*z-s.sympify(rec['scale_squared'],locals={'u':u}))]
    report={'curve':name,'physical_inverse_Pfaffian_retained':True,'source_reconstructed_from_primitive_model':True}
    if name=='line':
        flat=clear_chart(dict(case,constraints=source),[u],base)
        target_flat=clear_chart(dict(case,constraints=targets),[u],base)
        ctx=flint_context(flat['ring'])
        emit=lambda pp:integer_polynomial(flint_polynomial(pp,ctx))[0]
        head='ring T=0,('+','.join(map(str,flat['ring'].symbols))+',yy),dp;ideal J='+','.join([emit(q)for q in flat['constraints']]+['yy*('+emit(flat['base'])+')-1'])+';'
        marker='ONEZERO_LINE_GLOBAL_CANONICAL_COVER_PASS'
        script=head+'ideal G=slimgb(J);if(reduce(poly(1),G)==0){ERROR("Propercandidateexpected");}ideal TARGET='+','.join(emit(q)for q in target_flat['constraints'])+';ideal RED=reduce(TARGET,G);for(int a=1;a<=ncols(RED);a++){if(RED[a]!=0){ERROR("Targetnotnecessary");}}print("'+marker+'");quit;'
        report['whole_QQ_cover']=replay(script,'line_global',subdir=subdir,marker=marker,timeout=90)
        report['remaining_u_squared_plus_one_unit']=algebraic_case(source,[],s.Poly(u*u+1,u,domain=s.QQ),'line_I_unit',True)
    else:
        clear_chart(dict(case,constraints=source+targets),[u],base)
        report['all_source_and_target_denominators_units_on_base']=True
        denominator_products=[];lifts=[]
        for order in ('original','reverse'):
            head=field_head(source if order=='original'else list(reversed(source)))
            marker='ONEZERO_CONIC_CANONICAL_LIFT_PASS'
            script=head+'ideal TARGET='+','.join(emit_fraction_field_poly(q)for q in targets)+''';matrix LL=lift(J,TARGET);matrix ER=matrix(J)*LL-matrix(TARGET);int a,b;for(a=1;a<=nrows(ER);a++){for(b=1;b<=ncols(ER);b++){if(ER[a,b]!=0){ERROR("Scalaridentity");}}}short=0;print("DENOMS_BEGIN");poly pp;for(b=1;b<=ncols(LL);b++){for(a=1;a<=nrows(LL);a++){pp=LL[a,b];while(pp!=0){print(string(denominator(leadcoef(pp))));pp=pp-lead(pp);}}}print("DENOMS_END");print("'''+marker+'");quit;'
            result=replay(script,'conic1_'+order+'_lift',subdir=subdir,marker=marker,timeout=90,return_stdout=True)
            output=result.pop('stdout');part=output.split('DENOMS_BEGIN\n',1)[1].split('DENOMS_END',1)[0]
            denominator=s.Poly(1,u,domain=s.QQ)
            for text in sorted(set(q.strip()for q in part.splitlines()if q.strip())):
                pp=s.Poly(s.sympify(text.replace('^','**'),locals={'u':u}),u,domain=s.QQ)
                assert pp;denominator=denominator.lcm(pp.sqf_part()).monic()
            denominator_products.append(denominator);lifts.append(dict(result,denominator_squarefree_product=str(s.factor(denominator.as_expr()))))
        common=denominator_products[0].gcd(denominator_products[1]);bad=common
        base_poly=s.Poly(base,u,domain=s.QQ)
        while bad.degree()>0:
            factor=bad.gcd(base_poly)
            if factor.degree()==0:break
            bad=bad.exquo(factor)
        expected=s.Poly(5*u**3+14*u*u+9*u-4,u,domain=s.QQ).monic()
        assert bad.monic()==expected,(str(bad),str(expected))
        report.update(lifts=lifts,common_denominator_bad_polynomial=str(s.factor(common.as_expr())),remaining_cubic=str(expected.as_expr()))
        report['cubic_all_roots_cover']=algebraic_case(source,targets,expected,'conic1_cubic')
    reports.append(report);print('ONEZERO_CANONICAL_CURVE_COVER_PASS',name,flush=True)

report={'status':'PASS','scope':'AllFnonzerofiniteonezerocandidatesonthelineandfirstconicarecanonical,includingalllift-denominatorexceptions;lineu²+1rootsexcluded.','curves':reports,'all_scalar_lift_entries_checked':True,'limitations':['SecondconicgeneratortranspositionandF0chartsareseparate.','Independent audit pending;novelty unsearched;globalclassificationincomplete;finite-three30/31.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_curve_cover_certificate.json').write_text(json.dumps(report,indent=2)+'\n')
print('PASS:pointwisecanonicalonezerolineandfirstconiccoverage',flush=True)
