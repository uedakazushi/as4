from pathlib import Path
import json,time
import sympy as S
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));h,y,t,v4,v5=S.symbols('hh y t v4 v5');r=S.Symbol('r');qs=[S.sympify(q.replace('^','**'))for q in d['quadrics']];records=[]
for name,root in [('simple_root',r**-2),('repeated_root',r)]:
    sub={h:root,y:2*r+r**-2};out=[]
    for q in qs:
        num,den=S.cancel(q.subs(sub,simultaneous=True)).as_numer_denom();num=S.factor(num);out.append(num)
    rr=S.factor(S.resultant(*out,v5));factors=S.factor_list(rr)[1];rows=[{'polynomial':str(q),'multiplicity':int(e),'coordinate_degree':int(S.Poly(q,v4,v5).total_degree())}for q,e in factors];record={'marker':name,'root':str(root),'quadrics':list(map(str,out)),'resultant_v5':str(rr),'resultant_factors':rows};records.append(record)
    print('UNIFORM_DOUBLE_MARKED_QUADRICS',name,'term_counts',[len(S.Poly(q,r,t,v4,v5).terms())for q in out],'resultant_factors',[(row['coordinate_degree'],row['multiplicity'])for row in rows],'seconds',time.monotonic()-st,flush=True)
Path('work/5682_double_root_marked_quadrics.json').write_text(json.dumps({'status':'EXACT_MARKED_CONSTRUCTION_DISCOVERY_NOT_ORIGINAL_CANDIDATE_EXHAUSTION','parameterization':{'x':'r²+2/r','y':'2r+r^-2','double_root':'r','simple_root':'r^-2'},'charts':records,'seconds':time.monotonic()-st},indent=2)+'\n')
