import sys,json,math,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
t=s.Symbol('t',real=True);rec=json.load(open('certificates/scalar_quarter_two_point_unbalanced_double_curve_linear_reduction_certificate.json'));N=s.Matrix([[s.sympify(co,locals={'t':t})for co in row]for row in rec['six_coordinate_kernel']]);records=[]
for branch in [1]:
 B=s.zeros(6,4);B[0,0]=1;B[1,2]=s.Rational(1,2) if branch==1 else -s.Rational(1,2)
 if branch==2:B[1,0]=3
 B[2,1]=1;B[3,2]=1;B[4,0]=2;B[4,2]=-s.Rational(3,2);B[5,3]=1;NN=(N*B).applyfunc(s.cancel);data=native_pfaffians(NN,(t,),(t,));ctx=data['context'];tg=ctx.gens()[-1]
 def sub(pp):
  dd={}
  for mon,co in pp.to_dict().items():
   mm=tuple(int(e)for e in mon[:2])+(0,)+tuple(int(e)for e in mon[3:]);dd[mm]=dd.get(mm,0)+co*2**int(mon[2])
  return ctx.from_dict(dd)
 def primitive(pp):
  if not pp:return pp
  dd=pp.to_dict();m=min(mon[-1]for mon in dd);qq=ctx.from_dict({tuple(int(e)for e in mon[:-1])+(int(mon[-1])-m,):co for mon,co in dd.items()});co=next(iter(qq.to_dict().values()));qq=qq/co;assert pp==co*tg**m*qq;return qq
 def fmt(pp):
  if not pp:return'0'
  den=math.lcm(*[int(co.denominator)for co in pp.to_dict().values()]);return str(pp*den)
 raw=[primitive(sub(data['pfaffian'](tuple(range(6))+(j,k))))for j,k in itertools.combinations(range(6,12),2)];P=primitive(sub(data['SS']));script='ring splitQring=0,(v0,v1,v3,t,h),dp;\nideal I='+','.join(fmt(pp)for pp in raw if pp)+',h*t*('+fmt(P)+')-1;\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("CURVE_SPLIT_Q_QQ_DISCOVERY_PASS");quit;\n';Path('work/2204_curve_A_two'+str(branch)+'.sing').write_text(script);print('SPLIT_BRANCH_START',branch,len(script),flush=True)
 try:
  rr=replay(script,'curve_A_two'+str(branch)+'_QQ','scalar_quarter_Kronecker_samples_discovery','CURVE_SPLIT_Q_QQ_DISCOVERY_PASS',timeout=60,return_stdout=True);txt=rr.pop('stdout');rr['unit']='IS_UNIT'in txt;rr['output']=txt;print('SPLIT_BRANCH_RESULT',branch,txt[-18000:],flush=True)
 except Exception as error:rr={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(rr,flush=True)
 rr['qbranch']=branch;records.append(rr);Path('work/2204_curve_A_two_charts.json').write_text(json.dumps(records,indent=2)+'\n')
