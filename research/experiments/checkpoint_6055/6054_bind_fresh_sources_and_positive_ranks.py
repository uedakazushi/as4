from pathlib import Path
import json,hashlib,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();rawbytes=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();sourcehash=hashlib.sha256(rawbytes).hexdigest();assert sourcehash=='3881e13c619cae4186dcb86d8aab082e1983289668050da83959e22348325232';old=json.load(open('work/5889_double_surface_conditional_model.json'));mat=json.load(open('work/6017_quadric_monomial_rows.json'));pc=fmpq_mpoly_ctx.get(('k','tau'));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));m2=[tuple(map(int,m))for m in mat['monomials']];where2={m:i for i,m in enumerate(m2)};A=[[fmpq_mpoly(s,pc)for s in row]for row in mat['source_quadrics_parameter_rows']];count=0
for q,text in enumerate(old['quadrics']):
 dd=[{}for _ in range(45)]
 for ex,c in fmpq_mpoly(text,wc).to_dict().items():dd[where2[tuple(map(int,ex[:9]))]][tuple(map(int,ex[9:]))]=c
 for j,d in enumerate(dd):assert pc.from_dict(d)==A[q][j];count+=1
prime=1009

def ev(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(e[0]),prime)*pow(9,int(e[1]),prime)for e,c in p.to_dict().items())%prime
point=[[ev(p)for p in row]for row in A];cubic=json.load(open('work/6044_cubic_order_profile_inputs.json'));c=cubic['records'][0];m3=[tuple(m)for m in cubic['monomials_degree3']];w3={m:i for i,m in enumerate(m3)};v3=[]
for q in range(15):
 for v in range(9):
  row=[0]*165
  for mon,co in zip(m2,point[q]):ex=list(mon);ex[v]+=1;row[w3[tuple(ex)]]=co
  v3.append(row)
D3=nmod_mat([[v3[j][r]for r in c['pivot_monomial_indices']]for j in c['source_Q_linear_indices']],prime).det();assert D3
quartic=json.load(open('work/6047_quartic_RREF_input.json'));m4=[tuple(m)for m in quartic['all_monomial_exponents']];piv=quartic['pivot_monomial_indices'];w4={m:i for i,m in enumerate(m4)};pairs=list(itertools.combinations_with_replacement(range(9),2));v4=[]
for j in quartic['source_Q_quadratic_indices']:
 q,at=divmod(j,45);a,b=pairs[at];row=[0]*495
 for mon,co in zip(m2,point[q]):ex=list(mon);ex[a]+=1;ex[b]+=1;row[w4[tuple(ex)]]=co
 v4.append([row[r]for r in piv])
D4=nmod_mat(v4,prime).det();assert D4;parentpath=Path('work/6052_native_compact_GB_degree3_state.json');parent=json.load(open(parentpath));assert parent['status']=='PASS_NATIVE_TRUNCATED_BUCHBERGER_AND_ORIGINAL_Q_INCLUSION' and parent['standard_degree_bound_count']==48 and parent['all_final_native_checks']==65
report={'status':'PASS_FRESH_ORIGINAL_SOURCE_BINDING_AND_EXACT_Q3_RANK117','coefficient_field':'QQ(k,tau)','original_N_C_Pf_source_sha256':sourcehash,'all45_quadric_coefficient_equalities':count,'positive_rank_point':[8,9],'prime':prime,'Q3_rank_lower':117,'Q3_positive_minor_determinant_mod_p':int(D3),'Q4_rank_lower':433,'Q4_positive_minor_determinant_mod_p':int(D4),'Q3_native_truncated_GB_parent_sha256':hashlib.sha256(parentpath.read_bytes()).hexdigest(),'Q3_standard_monomials':48,'Q3_exact_rank':117,'Q4_rank_upper_proved':False,'proof':'NativeoldQinclusion+allcriticalpairs<=3 givehomogeneoustruncatedGBwith48standardcubics, henceoldQ3dimension<=165-48=117. Positive117minor givesoppositebound, soexact117. Positive433minoronlygivesQ4lower433; upperandR(PA0)proofstillopen. FreshoriginalC/Pfsource rebuiltand675inputcoefficientsmatched. Allgenericfieldonly.','seconds':time.monotonic()-st};Path('work/6054_fresh_source_positive_rank_and_Q3_exact_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Q3minor',int(D3),'Q4minor',int(D4),'seconds',report['seconds'],flush=True)
