import sympy as s,json,sys,time,re
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_nonreduced_211_cas import replay
x,y,t=s.symbols('x y t',real=True);par=(x,y,t);K=s.QQ.algebraic_field(s.sqrt(7)+s.I*s.sqrt(5));theta=s.Symbol('theta');k=s.I*s.sqrt(5);f=s.sqrt(7)*(3+4*k)/178;g=3*(-17+7*k)/178
v=s.Matrix([-6*f,(29+9*k)/89,-12*f,(91-27*k)/89,(-20+3*k)/89,-2*f,-g,f,g,-2*f,-6*f,1]);vfield=DM.from_Matrix(v).convert_to(K).to_list()
record=json.load(open('work/2282_balanced_nondeg_three_parameter_kernel.json'));NK=s.Matrix([[s.sympify(c,locals={str(p):p for p in par})for c in row]for row in record['kernel']]);u=s.symbols('u:11')
def coefstring(value):
 cs=value.to_list();return str(sum(s.Rational(int(c.numerator),int(c.denominator))*theta**(len(cs)-1-j)for j,c in enumerate(cs))).replace('**','^')
def powers(sour):return re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',sour)
minimal=coefstring(K.mod);lines=['ring localBalancedRing=(0,theta),('+','.join(map(str,u))+',x,y,t),ds;','minpoly='+minimal+';','matrix C[12][12];']
for row,(i,j)in enumerate(PAIRS):
 terms=[]
 for col in range(12):
  cc=NK[row,col]
  if not cc:continue
  coefficient=str(cc).replace('**','^');value=coefstring(vfield[col][0]);vv='('+value+')'if col==11 else'('+str(u[col])+'+('+value+'))';terms.append('('+coefficient+')*'+vv)
 if terms:lines+=['C['+str(i+1)+','+str(j+1)+']='+'+'.join(terms)+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
old=Path('work/2289_balanced_nondeg_local.sing').read_text();tail=old[old.index('list PC;'):];src=powers('\n'.join(lines))+'\n'+tail
# Extra checks avoid accepting fake computations from damaged input.
src=src.replace('print("LOCAL_ORIGINAL_PF_READY");','int nz=0;for(j=1;j<=ncols(I);j++){if(I[j]!=0){nz++;}if(leaddeg(I[j])<1){ERROR("nonzero seed residual");}}if(nz!=15){ERROR("missing Pfaffians");}print("LOCAL_ORIGINAL_PF_READY");')
Path('work/2292_balanced_nondeg_local_quartic_field.sing').write_text(src);print('MINIMAL_FIELD',minimal,'INPUT',len(src),flush=True)
start=time.monotonic()
try:
 out=replay(src,'balanced_nondeg_three_param_local_quartic_field','scalar_quarter_Kronecker_samples_discovery','BALANCED_THREE_PARAMETER_LOCAL_QQ_ALGEBRAIC_PASS',timeout=65,return_stdout=True);print(out['stdout'],flush=True)
except Exception as e:out={'status':'UNRESOLVED','reason':type(e).__name__+':'+str(e)[-5000:]};print(out,flush=True)
out['seconds']=time.monotonic()-start;Path('work/2292_balanced_nondeg_local_quartic_field.json').write_text(json.dumps(out,indent=2)+'\n')
