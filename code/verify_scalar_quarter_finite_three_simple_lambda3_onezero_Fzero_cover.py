"""Whole QQ parameter-base candidate covers in the onezero F=0 charts."""
import json,time
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import build_onezero_model,cross_kernel_atlas,specialize_onezero_model
from scalar_quarter_finite_three_simple_lambda3_onezero_cas import clear_chart,flint_context,flint_polynomial,integer_polynomial
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic()
D=build_model(True,'simple3_lambda3');v=D['symbols'];r,ell,z=s.symbols('r ell z');atlas=cross_kernel_atlas(D);root=build_onezero_model(D,s.Integer(1),solve_high=False)
fixture=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_Fzero.json').read_text());loc={str(q):q for q in list(v)+[ell,z]};reports=[]
subdir='finite_three_simple_lambda3_onezero_Fzero_cover'

def emit_primitive(poly,ctx):return integer_polynomial(flint_polynomial(poly,ctx))[0]

def verify(flat,targets,name,extra=None,unit=False,dimension=None):
    T=flat['ring'];ctx=flint_context(T);emit=lambda pp:emit_primitive(pp,ctx)
    names=['yy','z']+[str(q)for q in T.symbols if q!=z]
    # Keep the historical elimination order, with the parameter last.
    if 'ell'in names:names.remove('ell');names.append('ell')
    items=[emit(q)for q in flat['constraints']if q]+['yy*('+emit(flat['base'])+')-1']
    if extra is not None:items.append(emit(T.from_expr(extra)))
    head='ring T=0,('+','.join(names)+'),dp;ideal J='+','.join(items)+';ideal G=slimgb(J);'
    if unit:check='if(reduce(poly(1),G)!=0){ERROR("Unitexpected");}'
    else:
        check='if(reduce(poly(1),G)==0){ERROR("Properidealexpected");}'
        if dimension is not None:check+='if(vdim(G)!='+str(dimension)+'){ERROR("Wrongfinitedimension");}'
        check+='ideal TARGET='+','.join(emit(q)for q in targets)+';ideal RED=reduce(TARGET,G);for(int a=1;a<=ncols(RED);a++){if(RED[a]!=0){ERROR("Targetnotnecessary");}}'
    marker='ONEZERO_FZERO_WHOLE_QQ_COVER_PASS'
    return replay(head+check+'print("'+marker+'");quit;',name,subdir=subdir,marker=marker,timeout=90)

K=s.QQ.frac_field(ell);free=atlas['finite']['free']+[v[j]for j in(11,12,14)];R,*_=ring(free+[z],K)
case=specialize_onezero_model(root,atlas['finite'],R,{r:K.one,ell:K.from_sympy(ell)})
source=[q for q in case['constraints']if q]+[R.gens[-1]*case['P']-R.one]
flat=clear_chart(dict(case,constraints=source),[ell],ell*ell-1);T=flat['ring']
targets=[T.from_expr(s.sympify(text,locals=loc))for text in fixture['whole_QQ_triangular_targets']]
reports.append(verify(flat,targets,'finite_global_triangular'))
reports.append(verify(flat,[],'finite_I_unit',extra=ell*ell+1,unit=True))
j,h,t=v[13],v[10],v[14]
zero_targets=[v[11]+2,v[12]+2,8*t+ell+2,4*j*j+1,4*h-j*(ell-1),2*v[8]-j*(3*ell+7),v[9]-j*(ell+2),3*z-16*j*(ell+2)]
reports.append(verify(flat,[T.from_expr(s.expand(q))for q in zero_targets],'finite_zero_four_points',extra=ell*ell+4*ell+1,dimension=4))
disc_targets=[v[11]+2,v[12]+2,80*t*t+72*t*ell+48*t-45,4*j*j-1,24*h+12*j*t*ell-4*j*t+27*j*ell+33*j,6*v[9]-4*j*t+9*j*ell+6*j,12*v[8]+12*j*t*ell+20*j*t+45*j*ell+21*j,15*z+80*j*t+36*j*ell+24*j]
reports.append(verify(flat,[T.from_expr(s.expand(q))for q in disc_targets],'finite_disc_eight_points',extra=3*ell*ell+4*ell+3,dimension=8))

free=atlas['infinity']['free']+[v[k]for k in(11,12,14)];R,*_=ring(free+[z],s.QQ)
case=specialize_onezero_model(root,atlas['infinity'],R,{r:s.QQ.one})
source=[q for q in case['constraints']if q]+[R.gens[-1]*case['P']-R.one]
flat=clear_chart(dict(case,constraints=source),[],s.Integer(1));T=flat['ring']
infinity_targets=[v[14],v[11]+2,v[12]+2,v[9]-2*h,v[5]+h,3*j+z*(8*z*z+35),4*h+z*(8*z*z+33),64*z**4+272*z*z+1]
reports.append(verify(flat,[T.from_expr(s.expand(q))for q in infinity_targets],'infinity_four_points',dimension=4))

report={'status':'PASS','scope':'Fzeroonezeroell!=+-1finitewholecandidatecanonicaltriangularnecessitywithallthreequadraticexceptioncoversandinfinityfourpointcover;growthandcornerregularityseparate.','all_sources_reconstructed_from_primitive_model':True,'parameter_denominators_units_checked':True,'finite_base':'ell²-1!=0','finite_generic_extra_factors':'(ell²+1)(ell²+4ell+1)(3ell²+4ell+3)','cases':reports,'exceptional_targets':{'zero':[str(q)for q in zero_targets],'disc':[str(q)for q in disc_targets],'infinity':[str(q)for q in infinity_targets]},'limitations':['Exactgrowthofthesemodelsandwholeonezerointegrationremainseparate.','Independent audit pending;novelty unsearched;globalclassificationincomplete;finite-three30/31.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_Fzero_cover_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholeQQFzerocoversincludingallfiniteexceptionsandinfinity',flush=True)
