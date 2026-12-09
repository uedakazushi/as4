from pathlib import Path
import runpy,json,time,math
from flint import fmpq_mpoly_ctx
st=time.monotonic();m=runpy.run_path('work/5889_build_double_surface_global_split_model.py');pols=m['pols'];small=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));Z=list(small.gens());out=[]
for kval in[8,27,2,-1]:
 ss=Z+[small.constant(kval),small.constant(2)];pp=[p.compose(*ss)for p in pols];primitive=[]
 for p in pp:
  if not p:primitive.append(p);continue
  den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));primitive.append(p/g)
 pp=primitive;prefix='work/5930_tau2_raw_k'+str(kval).replace('-','m');text='ring R=1009,('+','.join('z'+str(i)for i in range(12))+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in pp[:30]if p)+';\npoly P='+str(pp[30])+';\nprint("LOADED");\nideal G=std(I);\nprint("RAW_GB");size(G);dim(G);\nideal J=quotient(G,ideal(P));\nprint("FIRST_COLON");size(J);dim(J);\nfor(int j=1;j<=size(J);j++){if(deg(J[j])<=1){print("L1");J[j];}}\nideal K=quotient(J,ideal(P));\nprint("SECOND_COLON");size(K);dim(K);\nK;\nquit;\n';Path(prefix+'.sing').write_text(text);out.append({'k':kval,'tau':2,'source':prefix+'.sing'})
Path('work/5930_tau2_raw_points.json').write_text(json.dumps({'status':'GF_ONLY_POINT_GEOMETRY_INPUT_NOT_GENERIC_PROOF','records':out,'seconds':time.monotonic()-st},indent=2)+'\n');print('TAU2_RAW_POINT_INPUTS_PREPARED',time.monotonic()-st,flush=True)
