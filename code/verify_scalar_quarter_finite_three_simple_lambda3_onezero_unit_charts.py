"""Four whole-parameter onezero charts have no rank-six/PSS nonzero candidates."""
import json,time
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import build_onezero_model,cross_kernel_atlas,specialize_onezero_model
from scalar_quarter_finite_three_simple_lambda3_onezero_cas import clear_chart,unit_script
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();D=build_model(True,'simple3_lambda3');r,ell=s.symbols('r ell');atlas=cross_kernel_atlas(D);root=build_onezero_model(D);cases=[]
for name,mode,model,rvalue,parameters,base,highfree in[
 ('Fnonzero_plus','plus',root,r,[r],r*(r-1)*(r+1),False),
 ('Fnonzero_infinity','infinity',root,r,[r],r*(r-1),False),
 ('Fnonzero_rankdrop_corner','corner_-1',build_onezero_model(D,s.Integer(-1)),s.Integer(-1),[],s.Integer(1),False),
 ('Fzero_plus','plus',build_onezero_model(D,s.Integer(1),solve_high=False),s.Integer(1),[],s.Integer(1),True)]:
 K=s.QQ.frac_field(*parameters)if parameters else s.QQ;free=atlas[mode]['free']+([D['symbols'][j]for j in(11,12,14)]if highfree else[]);R,*_=ring(free,K);maps={r:K.from_sympy(rvalue),ell:K.from_sympy(rvalue)};case=specialize_onezero_model(model,atlas[mode],R,maps);flat=clear_chart(case,parameters,base);script=unit_script(flat,'ONEZERO_FOUR_UNIT_CHART_PASS');evidence=replay(script,name,subdir='finite_three_simple_lambda3_onezero_unit_charts',marker='ONEZERO_FOUR_UNIT_CHART_PASS',timeout=90);evidence.update({'base':str(base),'primitive_equations':len(case['constraints']),'coefficient_denominators_checked_as_units':True,'odd_free':list(map(str,atlas[mode]['free']))});cases.append(evidence)
report={'status':'PASS','scope':'WholenormalizedonezerochartsFnonzeroplus/infinity/r=-1ell=-1cornerandF0ell=1areexcludedbyprimitiveQQunitideals.','cases':cases,'coverage_domains':['r!=0,+-1,ell=r','r!=0,1,infinity','r=-1,ell=-1:rank4kernelrecomputed','r=1,ell=1:high3retained'],'method':'Originalcompleteprimitivekernel,exacthighsystemwheninvertible,crosskernelatlas,allrank4SchurPfaffiansandnecessaryQ;everyparameterdenominatorunitcheckedbeforeQQclearing.','limitations':['Remainingfinitecurvecharts,F0finite/infinityintegration,andwholeclassificationareseparate.','Independent audit pending;novelty unsearched;finite-threecount30/31.'],'elapsed_seconds':time.monotonic()-start};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_unit_charts_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:fourwholeparameteronezerounitchartsincludingrankdropcorner',flush=True)
