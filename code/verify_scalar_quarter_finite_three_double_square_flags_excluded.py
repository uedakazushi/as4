"""Exclude two complete double+simple flags by actual d² relations or zero-row growth."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];model_reports=[]
for name,proper_case in(('double3_flag_a_eps0',1),('double3_flag_c',2)):
    D=build_model(True,name);sv=D['symbols'];R=D['ring'];v=D['variables'];h=s.Symbol('h');S=D['matrix'][:6,:6];P=D['pfaffian'].as_expr();Q=s.zeros(6)
    for i in range(6):
        for j in range(i+1,6):
            a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
    assert(S*Q-P*s.eye(6)).applyfunc(s.expand)==s.zeros(6);assert D['frame'][:,5]==s.eye(16)[:,15];targets=(D['matrix'][6:,:6]*Q[:,5]).applyfunc(s.expand);front=square_growth_front(D);assert front['rank']==3;reports=[]
    def fmt(pol):
        if hasattr(pol,'ring'):return str(pol).replace('**','^')
        terms=[]
        for mon,co in s.Poly(pol,*sv,h,domain=s.QQ).terms():
            word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
        return '+'.join(terms).replace('+-','-')or'0'
    for index,case in enumerate(front['cases']):
        su=case['substitutions'];substitutions={j:R.from_expr(co)for j,co in su.items()}
        def sub(pp):
            for j,co in substitutions.items():pp=pp.compose(v[j],co)
            return pp
        equations={}
        for pp in D['generators']:
            q=sub(pp)
            if q:q=q.monic();equations[tuple(q.terms())]=q
        pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);'
        if index!=proper_case:script+='if(size(G)!=1){ERROR("Unit basis");}if(G[1]!=1){ERROR("Unit polynomial");}'
        else:
            actual=targets.subs({sv[j]:co for j,co in su.items()},simultaneous=True).applyfunc(s.expand);script+='if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal REDT=reduce(T,G);for(int k=1;k<=ncols(REDT);k++){if(REDT[k]!=0){ERROR("Actual square");}}'
        script+='ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("DOUBLE3_SQUARE_FLAG_EXACT_PASS");quit;\n';report=replay(script,name+'_'+case['name'],subdir='finite_three_double_square_flags_elimination',marker='DOUBLE3_SQUARE_FLAG_EXACT_PASS');report['unit']=index!=proper_case;report['substitutions']={str(j):str(co)for j,co in su.items()};reports.append(report)
    model_reports.append({'model':name,'complete_nonzero_front_forms':list(map(str,front['forms'])),'exact_replays':reports,'proper_front_actual_square':'CSSQ=PI andKSQe5=0 imply actuald²relation','zero_front':'Exponential square quotient'})
certificate={'status':'PASS','scope':'Complete scalar +/-iI,c0 exclusion for U=<b²,bc-ad,ac,bd,cd,d²> andU=<b²-cd,bc,ac,ad,bd,d²>.','models':model_reports,'actual_square_obstruction':'Finite quadraticdual cannot surject tok[D].','limitations':['Other double+simple projections,independent audit,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_double_square_flags_excluded_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:two entire double+simple flags excluded,sixstrictreplays,actualsquares andzero-row growth')
