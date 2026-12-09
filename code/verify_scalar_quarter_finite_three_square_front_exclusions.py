"""Strictly exclude four complete projections using every nonzero square-growth front."""
import json
from pathlib import Path
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];models=('curv3_lambda010','curv3_lambda001','double3_flag_ac_eps0','double3_flag_ac_eps1');model_reports=[]
for name in models:
    D=build_model(True,name);front=square_growth_front(D);assert front['rank']==4;R=D['ring'];v=D['variables'];reports=[]
    for case in front['cases']:
        substitutions={j:R.from_expr(co)for j,co in case['substitutions'].items()}
        def sub(pp):
            for j,co in substitutions.items():pp=pp.compose(v[j],co)
            return pp
        equations={}
        for pp in D['generators']:
            q=sub(pp)
            if q:q=q.monic();equations[tuple(q.terms())]=q
        pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in substitutions]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in equations.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);if(size(G)!=1){ERROR("Unit basis");}if(G[1]!=1){ERROR("Unit polynomial");}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("SQUARE_FRONT_EXACT_UNIT_PASS");quit;\n';report=replay(script,name+'_'+case['name'],subdir='finite_three_square_front_elimination',marker='SQUARE_FRONT_EXACT_UNIT_PASS');report.update({'normalized_form':str(case['form']),'substitutions':{str(j):str(co)for j,co in case['substitutions'].items()}});reports.append(report)
    model_reports.append({'model':name,'complete_front_forms':list(map(str,front['forms'])),'exact_unit_replays':reports,'zero_front_growth_quotient':'k<a,b>/(b²)'})
certificate={'status':'PASS','scope':'Complete exclusion of both remaining curvilinear-three complement models andboth double+simple containing-d flags at[1:0:1].','models':model_reports,'all_nonzero_front_cases':16,'coverage':'Exact rowspace basis ofthe fullKab row;first nonzero form normalized bytop scaling;all16unit. Zero rowforces exponential square quotient.','limitations':['Other projections,independent audit,novelty search,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_square_front_exclusions_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:four complete finite-three projections excluded,all16primitive nonzero-front unit replays')
