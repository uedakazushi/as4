from pathlib import Path
import sys,json,itertools,time
sys.path.insert(0,'code')
from first_I_tzero_global_candidate_intersection import construct_homogeneous_candidate_model
st=time.monotonic();m=construct_homogeneous_candidate_model('.');ctx,S,C,f,I,H,y,x,V,red,param,zero,one,Qh,Rh,d=[m[k]for k in ['ctx','S','C','f','I','H','y','x','V','red','param','zero','one','Qh','Rh','d']]
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));raw=[red(sum((param(t)*v for t,v in zip(row,V)),zero))for row in ref['reflection_T']]
assert raw[4]==H*S and red(raw[5]+f*I)==zero
sub=[raw[4],raw[6],raw[5],H,I,x]
assert all(not red(v.compose(*sub)-w)for v,w in zip(V,raw));assert not red(x.compose(*sub)-y)
print('ACTUAL_RAW_J_C',str(raw[6]),'normalizedC',str(red(raw[6]*I)),flush=True)
records=[]
for name,G in [('Q',Qh),('R',Rh)]:
 G=red(G.compose(*sub));coefC2=G.compose(zero,one,zero,I,H,y);lam=red(coefC2*I**4/4);U=red(G-lam*Qh)
 coef=U.compose(one,one,zero,I,H,y)-U.compose(one,zero,zero,I,H,y)-U.compose(zero,one,zero,I,H,y)
 assert not red(d*U-coef*Rh);records.append({'quadric':name,'lambda':str(lam),'mu_times_d':str(red(coef))})
weights=[0,4,1,2,4,4];fw=[5,1,0,3,2,4,5,2,1,1,0,3];pairs=list(itertools.combinations(range(12),2));family=m['family'];vc=[(fw[pairs[k][0]]+fw[pairs[k][1]])%6 for k in family['compact_free_rows']];assert vc[4]==3
for j,v in enumerate(V):assert all(sum(a*b for a,b in zip(ex,weights))%6==(vc[j]-3)%6 for ex in v.monoms())
report={'status':'PASS_GLOBAL_CANDIDATE_ACTUAL_12COORDINATE_D_J_ACTIONS_AND_TWO_CONIC_PRESERVATION','raw_J_S':'H*S','raw_J_f':'-f/H','raw_J_C':str(raw[6]),'normalized_J_C':str(red(raw[6]*I)),'normalized_J_f':'-f/H²','normalized_J_H':'1/H','normalized_J_y':'x','normalized_J_tensor_scale_expected':'H','D_tensor_scale_expected':'q³','Q_R_preservation':records,'seconds':time.monotonic()-st};Path('work/5412_global_candidate_normalizer_probe.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
