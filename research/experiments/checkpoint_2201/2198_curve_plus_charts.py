import sys,json,math,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
t=s.Symbol('t',real=True);rec=json.load(open('certificates/scalar_quarter_two_point_unbalanced_double_curve_linear_reduction_certificate.json'));N=s.Matrix([[s.sympify(co,locals={'t':t})for co in row]for row in rec['six_coordinate_kernel']]);B=s.zeros(6,5)
for j in [0,1,2,3]:B[j,j]=1
B[4,0]=2;B[4,3]=-s.Rational(3,2);B[5,4]=1;NN=(N*B).applyfunc(s.cancel);data=native_pfaffians(NN,(t,),(t,));ctx=data['context'];tg=ctx.gens()[-1]
def sub(pp,value):
 dd={}
 for mon,co in pp.to_dict().items():
  if value==0 and mon[0]:continue
  mm=(0,)+tuple(int(e)for e in mon[1:]);dd[mm]=dd.get(mm,0)+co
 return ctx.from_dict(dd)
def primitive(pp):
 if not pp:return pp
 dd=pp.to_dict();m=min(mon[-1]for mon in dd);qq=ctx.from_dict({tuple(int(e)for e in mon[:-1])+(int(mon[-1])-m,):co for mon,co in dd.items()});co=next(iter(qq.to_dict().values()));qq=qq/co;assert pp==co*tg**m*qq;return qq

def fmt(pp):
 if not pp:return'0'
 den=math.lcm(*[int(co.denominator)for co in pp.to_dict().values()]);return str(pp*den)
records=[]
for value,limit in [(0,30),(1,45)]:
 raw=[primitive(sub(data['pfaffian'](tuple(range(6))+(j,k)),value))for j,k in itertools.combinations(range(6,12),2)];P=primitive(sub(data['SS'],value));script='ring curvePlusRing=0,(v1,v2,v3,v4,t,h),dp;\nideal I='+','.join(fmt(pp)for pp in raw if pp)+',h*t*('+fmt(P)+')-1;\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("CURVE_PLUS_CHART_QQ_DISCOVERY_PASS");quit;\n';Path('work/2198_curve_plus_p'+str(value)+'.sing').write_text(script);print('PLUS_CHART_START',value,len(script),'native tscale',data['unit_denominator_exponents'],flush=True)
 try:
  rr=replay(script,'curve_plus_p'+str(value)+'_QQ','scalar_quarter_Kronecker_samples_discovery','CURVE_PLUS_CHART_QQ_DISCOVERY_PASS',timeout=limit,return_stdout=True);txt=rr.pop('stdout');rr['unit']='IS_UNIT'in txt;rr['output']=txt;print('PLUS_CHART_RESULT',value,txt[-6000:],flush=True)
 except Exception as error:rr={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(rr,flush=True)
 rr['p']=value;records.append(rr);Path('work/2198_curve_plus_charts.json').write_text(json.dumps(records,indent=2)+'\n')
