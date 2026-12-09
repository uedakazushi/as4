from pathlib import Path
import struct,json,time
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=0

def ui():
 global pos
 v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v

def uq():
 global pos
 v=struct.unpack_from('<Q',data,pos)[0];pos+=8;return v
assert ui()==0x4153344B;ui();ns,nt=ui(),ui();assert(ns,nt)==(708,9);ctx=fmpq_mpoly_ctx.get(('k','tau'));zero=ctx.constant(0);one=ctx.constant(1);cols=[];keys=[];rows=set()
for j in range(ns+nt):
 keys.append(ui());col={}
 for i in range(ui()):
  r=uq();dd={}
  for n in range(ui()):
   ex=ui();length=ui();co=int(data[pos:pos+length]);pos+=length;assert not ex>>16;dd[(ex&255,(ex>>8)&255)]=co
  col[r]=ctx.from_dict(dd);rows.add(r)
 cols.append(col)
assert pos==len(data);rows=sorted(rows);assert len(rows)==495;kw,tw=S.symbols('k tau');lines=[s.strip().rstrip(';')for s in Path('work/5898_conditional_linear_pilot/coefficients.txt').read_text().splitlines()if s.strip()];assert len(lines)==18;rats=[]
for text in lines:
 n,d=S.fraction(S.cancel(S.sympify(text.replace('^','**'),locals={'k':kw,'tau':tw})));rats.append((fmpq_mpoly(str(n).replace('**','^'),ctx),fmpq_mpoly(str(d).replace('**','^'),ctx)))
targets=[];targetmeta=[]
for i in range(3):
 D=one
 for n,d in rats[6*i:6*i+6]:D=D//D.gcd(d)*d
 assert D;coeff=[D if j==i else zero for j in range(9)]
 for j,(n,d)in enumerate(rats[6*i:6*i+6]):coeff[j+3]=-n*(D//d)
 target={r:sum((c*cols[ns+j].get(r,zero)for j,c in enumerate(coeff)if c),zero)for r in rows};target={r:p for r,p in target.items()if p};targets.append(target);targetmeta.append({'denominator':str(D),'linear_coefficients':list(map(str,coeff))})
def vector(col):return '['+','.join(str(col.get(r,zero))for r in rows)+']'
for characteristic in[0,1009]:
 text='ring R='+str(characteristic)+',(k,tau),dp;\noption(redSB);\nmodule M='+',\n'.join(vector(c)for c in cols[:ns])+';\nmodule B='+',\n'.join(vector(c)for c in targets)+';\nmodule MB=M,B;\nprint("PARAM_MODULE_LOADED");\nmodule SZ=syz(MB);\nprint("SYZ_SIZE");size(SZ);\nint count=0;\nfor(int j=1;j<=size(SZ);j++){if(SZ[j][709]!=0 || SZ[j][710]!=0 || SZ[j][711]!=0){count++;print("TARGET_SYZ_BEGIN_"+string(count));for(int i=1;i<=711;i++){if(SZ[j][i]!=0){print("COEF_"+string(i)+"="+string(SZ[j][i]));}}print("TARGET_SYZ_END_"+string(count));if(count>=8){break;}}}\nprint("TARGET_SYZ_COUNT");count;\nquit;\n';Path('work/5900_conditional_parameter_module_'+str(characteristic)+'.sing').write_text(text)
report={'status':'CONDITIONAL_PARAMETER_MODULE_AND_PILOT_TARGETS_PREPARED_NOT_MEMBERSHIP_PROOF','source_vectors':708,'module_positions':495,'parameter_variables':['k','tau'],'targets':targetmeta,'pilot_reconstruction_is_not_proof':True,'seconds':time.monotonic()-st};Path('work/5900_conditional_parameter_module.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
