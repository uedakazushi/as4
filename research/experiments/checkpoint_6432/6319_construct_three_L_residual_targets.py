from pathlib import Path
import json,gzip,struct,time,math
from fractions import Fraction
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));aa,bb=lit['V_x_powers'],lit['V_t_powers'];pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();oc=fmpq_mpoly_ctx.get(('x','y','t'));zero=pc.constant(0);lines=[];lineproof=[]
for row in family['linear_rows']:
 terms=[];phase=None;mk=mt=0;checks=0
 for h,text in enumerate(row):
  for ex,c in fmpq_mpoly(text,oc).to_dict().items():
   ip,jp,tp=map(int,ex);A=ip-jp+int(aa[h]);B=tp+int(bb[h]);ph=(A%3,B%2)
   if phase is None:phase=ph
   assert phase==ph,'LINEAR_ROW_ROOT_PHASE_NOT_CONSTANT';ek=-(A-ph[0])//3-jp;et=(B-ph[1])//2;mk=min(mk,ek);mt=min(mt,et);terms.append((h,c,ip,jp,ek,et));checks+=1
 coeffs=[zero for _ in range(12)]
 for h,c,ip,jp,ek,et in terms:coeffs[h]+=c*(k+2)**ip*(2*k+1)**jp*k**(ek-mk)*tau**(et-mt)
 D=math.lcm(*(int(c.denominator)for p in coeffs for c in p.to_dict().values()));coeffs=[p*D for p in coeffs];g=math.gcd(*(abs(int(c))for p in coeffs for c in p.to_dict().values()));coeffs=[p/g for p in coeffs];lines.append(coeffs);lineproof.append({'original_terms_phase_checked':checks,'removed_r_T_unit_phase':phase,'k_tau_clearing_powers':[-mk,-mt],'QQ_scale':str(Fraction(D,g))})
raw=Path('work/6316_two_parameter_unit_prefix_stage3_residual.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and ns==848 and nt==12;pos=16;source_records=[];targets={}
for j in range(ns+nt):
 begin=pos;key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={}
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   ex,nc=struct.unpack_from('<II',raw,pos);pos+=8
   if j>=ns:dd[(ex&255,(ex>>8)&255)]=int(raw[pos:pos+nc])
   pos+=nc
  if j>=ns:col[word]=pc.from_dict(dd)
 if j<ns:source_records.append(raw[begin:pos])
 else:targets[key]=col
assert pos==len(raw);scales={int(r['key']):r for r in json.load(open('work/6319_composed_three_stage_unit_prefix.json'))['composed_target_unit_scales']};reports=[];newtargets=[]
for a,coeffs in enumerate(lines):
 active=[j for j,p in enumerate(coeffs)if p];DK=max([0]+[scales[3000+j]['k_power']for j in active]);DT=max([0]+[scales[3000+j]['tau_power']for j in active]);out={}
 for j in active:
  u=scales[3000+j];q=Fraction(u['QQscalar']);co=coeffs[j]*k**(DK-u['k_power'])*tau**(DT-u['tau_power'])*fmpq(q.denominator,q.numerator)
  for word,p in targets[3000+j].items():out[word]=out.get(word,zero)+co*p
 out={w:p for w,p in out.items()if p}
 if out:
  clear=math.lcm(*(int(c.denominator)for p in out.values()for c in p.to_dict().values()));out={w:p*clear for w,p in out.items()};g=math.gcd(*(abs(int(c))for p in out.values()for c in p.to_dict().values()));mk=min(int(ex[0])for p in out.values()for ex in p.monoms());mt=min(int(ex[1])for p in out.values()for ex in p.monoms());out={w:pc.from_dict({(int(ex[0])-mk,int(ex[1])-mt):c/g for ex,c in p.to_dict().items()})for w,p in out.items()};unit={'QQ_scalar':str(Fraction(clear,g)),'k_power':DK-mk,'tau_power':DT-mt}
 else:unit={'QQ_scalar':'1','k_power':DK,'tau_power':DT}
 reports.append({'linear_index':a,'original_L_descent':lineproof[a],'descended_L_coefficients':list(map(str,coeffs)),'residual_P_times_L_unit_multiplier':unit,'residual_target_zero':not bool(out),'residual_word_rows':len(out),'residual_total_parameter_terms':sum(len(p)for p in out.values()),'residual_polynomial_coefficients':{str(w):str(p)for w,p in out.items()}});newtargets.append(out);print('EXACT_DESCENDED_L_RESIDUAL',a,'rows',len(out),'terms',reports[-1]['residual_total_parameter_terms'],'zero',not bool(out),'seconds',time.monotonic()-st,flush=True)
outpath=Path('work/6319_three_L_residual_source.bin')
with outpath.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,ns,3))
 for record in source_records:f.write(record)
 for a,col in enumerate(newtargets):
  f.write(struct.pack('<II',6000+a,len(col)))
  for word,p in sorted(col.items()):
   f.write(struct.pack('<QI',word,len(p)))
   for ex,c in sorted(p.to_dict().items()):
    assert c.denominator==1 and max(ex)<256;co=str(int(c)).encode();f.write(struct.pack('<II',(int(ex[0])|(int(ex[1])<<8)),len(co)));f.write(co)
Z=json.load(open('work/6251_tau2_global_extra_families.json'))['families'][0]['all_original12_top_coordinates_gaussian_polynomials'];counter=[]
for row in lines:
 value=[fmpq_poly([]),fmpq_poly([])]
 for j,p in enumerate(row):
  co=fmpq_poly([])
  for ex,c in p.to_dict().items():co+=fmpq_poly([0]*int(ex[0])+[c*2**int(ex[1])])
  for b in range(2):value[b]+=co*fmpq_poly(list(map(fmpq,Z[j][b])))
 counter.append([list(map(str,p.coeffs()))for p in value])
out={'status':'PASS_THREE_ORIGINAL_L_DESCENTS_AND_EXACT_RESIDUAL_TARGET_COMBINATIONS_ONLY_NOT_MEMBERSHIP','reports':reports,'tau2_global_Zplus_values_of_descended_three_L':counter,'source_count':ns,'target_keys':[6000,6001,6002],'scope':'Residualtargeta ≡ recordedκτunit *P*descendedL_a modulooriginalsource, providednativeunitprefixreplaybound. Ifnonzero no necessityclaimed. Knownτ2familiesgiveexactcountercontrols. Onlyκτunits/QQconstantnormalizations; nootherparameterfactorremoved.','seconds':time.monotonic()-st};Path('work/6319_three_L_residual_targets.json').write_text(json.dumps(out,indent=2)+'\n');print('TAU2_GLOBAL_ZPLUS_L_VALUES',counter,flush=True);print(out['status'],'seconds',out['seconds'],flush=True)
