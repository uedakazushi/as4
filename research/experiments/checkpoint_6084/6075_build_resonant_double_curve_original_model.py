from pathlib import Path
import json,time,struct,math,gzip
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
start=time.monotonic();old=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));new=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',));pc=fmpq_mpoly_ctx.get(('k','tau'));K=new.gen(9);zero=new.constant(0);model=json.load(open('work/5889_double_surface_conditional_model.json'))
def primitive(p):
 if not p:return p
 clear=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=clear;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g

def special(p):
 M=max(int(e[10])for e in p.to_dict());out=zero
 for e,c in p.to_dict().items():out+=new.from_dict({tuple(map(int,e[:9]))+(0,):c})*K**(int(e[9])+M-int(e[10]))*(K+1)**(2*int(e[10]))
 return primitive(out),M
quad=[special(fmpq_mpoly(t,old))[0]for t in model['quadrics']];P=special(fmpq_mpoly(model['P'],old))[0];data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16;Phi=[]
for j in range(717):
 pos+=4;count=struct.unpack_from('<I',data,pos)[0];pos+=4;p=old.constant(0)
 for _ in range(count):
  row,nt=struct.unpack_from('<QI',data,pos);pos+=12
  for _ in range(nt):
   e,ln=struct.unpack_from('<II',data,pos);pos+=8;co=int(data[pos:pos+ln]);pos+=ln
   if 675<=j<708:p+=old.from_dict({tuple((row>>(4*h))&15 for h in range(9))+(e&255,(e>>8)&255):co})
 if 675<=j<708:Phi.append(special(p)[0])
assert pos==len(data)and len(Phi)==33
cp=fmpq_mpoly_ctx.get(('k',));kk=cp.gen(0);checks=[]
for i in[0,1]:
 s=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity_target'+str(i)+'_integer_witness.json.gz','rt'));p=fmpq_mpoly(s['common_denominator'],pc);M=max(e[1]for e in p.to_dict());v=sum((c*kk**(int(e[0])+M-int(e[1]))*(kk+1)**(2*int(e[1]))for e,c in p.to_dict().items()),cp.constant(0));assert v;checks.append({'target':i,'cleared_k_power':int(M),'specialized_denominator_nonzero':str(v)})
report={'status':'EXACT_ORIGINAL_DOUBLE_RESONANCE_CURVE_MODEL_PREPARED_NOT_CANDIDATE_CLASSIFICATION','curve':'k^2-k*tau+2*k+1=0','coefficient_field':'QQ(k), tau=(k+1)^2/k','quadrics':list(map(str,quad)),'original_Pf33':list(map(str,Phi)),'P':str(P),'parent767_two_denominators_specialize_nonzero':checks,'seconds':time.monotonic()-start};Path('work/6075_resonant_double_curve_model.json').write_text(json.dumps(report,indent=2)+'\n')
for prime in[1009,0]:
 text='ring R=('+str(prime)+',k),(zz,'+','.join('w'+str(i)for i in range(9))+'),dp;\noption(redSB);\nideal I='+',\n'.join(map(str,quad+Phi))+',\n1-zz*('+str(P)+');\nideal G=slimgb(I);\nprint("RESONANT_DOUBLE_SIZE");size(G);\nG;\nquit;\n';Path('work/6075_resonant_double_curve_'+str(prime)+'.sing').write_text(text)
print(report['status'],'Qterms',[len(p)for p in quad],'Pfmax',max(len(p)for p in Phi),'Pterms',len(P),'seconds',report['seconds'],flush=True)
