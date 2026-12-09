from pathlib import Path
import re,struct,json,hashlib,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly
st=time.monotonic();prime=1009;log=Path('work/5980_primary_univariate_module_GF_k8_poly.txt');text=log.read_text();assert 'TARGET_SYZYGY_COUNT\n1'in text and '?'not in text;uc=fmpz_mpoly_ctx.get(('tau',));parsed={}
for index,value in re.findall(r'^COEF_(\d+)=(.*)$',text,re.M):
 p=fmpz_mpoly(value,uc);dd=p.to_dict();degree=max((int(ex[0])for ex in dd),default=-1);coeff=[0]*(degree+1)
 for(ex,),c in dd.items():coeff[int(ex)]=int(c)%prime
 parsed[int(index)-1]=nmod_poly(coeff,prime)
assert parsed.get(708)and all(0<=j<=708 for j in parsed);data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=0

def ui():
 global pos
 x=struct.unpack_from('<I',data,pos)[0];pos+=4;return x

def uq():
 global pos
 x=struct.unpack_from('<Q',data,pos)[0];pos+=8;return x
assert ui()==0x4153344B;ui();ns,nt=ui(),ui();assert(ns,nt)==(708,9);cols=[];allrows=set()
for j in range(ns+nt):
 ui();col={}
 for i in range(ui()):
  row=uq();d={}
  for h in range(ui()):
   ex=ui();length=ui();co=int(data[pos:pos+length]);pos+=length;a,b=ex&255,(ex>>8)&255;d[b]=(d.get(b,0)+co*pow(8,a,prime))%prime
  coeff=[d.get(h,0)for h in range(max(d,default=-1)+1)];col[row]=nmod_poly(coeff,prime);allrows.add(row)
 cols.append(col)
assert pos==len(data);pc=fmpq_mpoly_ctx.get(('k','tau'));co=[]
for s in json.load(open('work/5900_conditional_parameter_module.json'))['targets'][0]['linear_coefficients']:
 d={}
 for(a,b),c in fmpq_mpoly(s,pc).to_dict().items():d[int(b)]=(d.get(int(b),0)+int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(a),prime))%prime
 co.append(nmod_poly([d.get(h,0)for h in range(max(d,default=-1)+1)],prime))
zero=nmod_poly([],prime);tail=parsed[708]
for row in sorted(allrows):
 target=sum((c*cols[708+j].get(row,zero)for j,c in enumerate(co)),zero);lhs=tail*target
 for j,p in parsed.items():
  if j<708 and row in cols[j]:lhs+=p*cols[j][row]
 assert not lhs,('GF_SYZYGY_ROW_FAILURE',row)
report={'status':'PASS_GF1009_K8_UNIVARIATE_MODULE_SYZYGY_ALL495_ROWS','prime':1009,'k':8,'all_rows_checked':len(allrows),'nonzero_syzygy_coefficients':len(parsed),'tail_degree_tau':tail.degree(),'maximum_coefficient_degree_tau':max(p.degree()for p in parsed.values()),'source_matrix_sha256':hashlib.sha256(data).hexdigest(),'proposal_log_sha256':hashlib.sha256(log.read_bytes()).hexdigest(),'generic_characteristic_zero_membership_proved':False,'seconds':time.monotonic()-st};Path('work/5985_verify_GF_univariate_syzygy.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
