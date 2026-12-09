"""Exclude the last curvilinear-three projection by an actual square relation."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'curv3_flag_a');S=D['matrix'][:6,:6];Q=s.zeros(6);sv=D['symbols'];h=s.Symbol('h');P=D['pfaffian'].as_expr()
for i in range(6):
    for j in range(i+1,6):
        a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
assert(S*Q-P*s.eye(6)).applyfunc(s.expand)==s.zeros(6)
assert D['frame'][:,5]==s.eye(16)[:,15]
targets=(D['matrix'][6:,:6]*Q[:,5]).applyfunc(s.expand);front=square_growth_front(D);assert list(map(str,front['forms']))==['v0','v3','v5 + 2*v7 + 2*v8'];reports=[];R=D['ring'];v=D['variables']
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
    if index<2:script+='if(size(G)!=1){ERROR("Unit basis");}if(G[1]!=1){ERROR("Unit polynomial");}'
    else:
        actual=targets.subs({sv[j]:co for j,co in su.items()},simultaneous=True).applyfunc(s.expand)
        script+='if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal REDT=reduce(T,G);for(int k=1;k<=ncols(REDT);k++){if(REDT[k]!=0){ERROR("Actual square target");}}'
    script+='ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("CURV3_LAST_FLAG_EXACT_PASS");quit;\n';report=replay(script,case['name'],subdir='finite_three_curv_last_flag_elimination',marker='CURV3_LAST_FLAG_EXACT_PASS');report.update({'unit':index<2,'substitutions':{str(j):str(co)for j,co in su.items()}});reports.append(report)
# The exact first-six block identity makes the full relation d² after allsix targets vanish.
assert(D['matrix'][:6,:6]*Q[:,5]-P*s.eye(6)[:,5]).applyfunc(s.expand)==s.zeros(6,1)
for filename in('scalar_quarter_finite_three_complement_kernels_certificate.json','scalar_quarter_finite_three_square_front_exclusions_certificate.json','scalar_quarter_finite_three_curv_flags_b_excluded_certificate.json'):
    assert json.loads((ROOT/'certificates'/filename).read_text())['status']=='PASS'
certificate={'status':'PASS','scope':'All scalar +/-iI,c0 candidates with a finite curvilinear length-three base excluded:three complement models andfour containing-d flags.','last_model':'U=<ac-b²,bc,c²-ad,bd,cd,d²>','nonzero_front_forms':list(map(str,front['forms'])),'last_exact_replays':reports,'Pfaffian_inverse_identity':'CSS*Q=P*I6,verified as polynomial identities','last_relation_obstruction':'Allsix KS*Q*e5 entries vanish;P!=0 gives actual relation d²;quadraticdual surjects tok[D],contrary tofinite Koszul dual.','dependencies':['scalar_quarter_finite_three_projection_geometry_certificate.json','scalar_quarter_finite_three_complement_kernels_certificate.json','scalar_quarter_finite_three_square_front_exclusions_certificate.json','scalar_quarter_finite_three_curv_flags_b_excluded_certificate.json'],'limitations':['Independent audit,novelty search,other finite base types,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_curvilinear_complete_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:all curvilinear length-three bases excluded,lastflag by actualsquare;allsevenprojections covered')
