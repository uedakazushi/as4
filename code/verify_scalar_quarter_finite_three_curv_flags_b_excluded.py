"""Exclude three curvilinear-three containing-d flags,including allnonzero fronts."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
from verify_scalar_quarter_finite_three_curv_flag_b0_excluded import report as zero_residual_replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'curv3_flag_b_eps1');R=D['ring'];v=D['variables'];sv=D['symbols'];reports=[zero_residual_replay]
cases={'v0one':{0:1},'v1one':{0:0,1:1},'v5one':{0:0,1:0,5:1},'Lone':{0:0,1:0,5:0,8:1-v[2]/2-v[4]}}
for name,su in cases.items():
    def sub(pp):
        for j,co in su.items():pp=pp.compose(v[j],co if hasattr(co,'ring')else R(co))
        return pp
    equations={}
    for pp in D['generators']:
        q=sub(pp)
        if q:q=q.monic();equations[tuple(q.terms())]=q
    pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in equations.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);if(size(G)!=1){ERROR("Unit basis");}if(G[1]!=1){ERROR("Unit polynomial");}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("CURV3_FLAG_B1_UNIT_PASS");quit;\n';report=replay(script,name,subdir='finite_three_curv_flag_b1_elimination',marker='CURV3_FLAG_B1_UNIT_PASS');report['substitutions']={str(j):str(co)for j,co in su.items()};reports.append(report)
C=D['matrix'].subs({sv[0]:0,sv[1]:0,sv[5]:0,sv[8]:-sv[2]/2-sv[4]});assert all(s.expand(co)==0 for co in C[6,:]);image=D['frame']*C;assert all(s.expand(image[j,k])==0 for j in(0,1,4)for k in range(12))
# The remaining zero-lift flag at the third direction has no rank-six candidates.
DD=build_model(True,'curv3_flag_c');source='ring r=0,('+','.join(map(str,DD['variables']))+',h),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in DD['generators'])+',h*('+str(DD['pfaffian']).replace('**','^')+')-1;\nideal G=slimgb(J);if(size(G)!=1){ERROR("Unit basis");}if(G[1]!=1){ERROR("Unit polynomial");}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("CURV3_FLAG_C_UNIT_PASS");quit;\n';reports.append(replay(source,'global_unit',subdir='finite_three_curv_flag_c_elimination',marker='CURV3_FLAG_C_UNIT_PASS'))
certificate={'status':'PASS','scope':'Three scalar +/-iI,c0,curvilinear-three containing-d flags:the extra U=<ac-b²,bc,c²,ad,bd,d²> is unit;also both projections U=<ac-b²,bc,c²-epsilon bd,ad,cd,d²>,epsilon0/1,excluded.','exact_replays':reports,'nonzero_front_coverage':'epsilon1:ordered v0,v1,v5,L=v2/2+v4+v8 nonzero charts normalize byoverall top scaling;allunit.','growth':'The remaining Kab rowiszero;all relations atc=d0are multiplesofb²;exponential quotient.','limitations':['Other curvilinear projections,independent audit,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_curv_flags_b_excluded_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:three curvilinear-three flags excluded,six strict replays andfull nonzero-front coverage')
