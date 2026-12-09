"""Four scalar relations certify all added quartics lie in the original ideal."""
from pathlib import Path
import json,time,hashlib,sys,itertools
from flint import nmod_mat
source=Path('work/6057_native_RF_verify_compact_GB.py').read_text();prefix=source[:source.index("originals=json.load(open('work/5889_double_surface_conditional_model.json'))")];ns={'__name__':'as4_four_quartic_memberships'};exec(compile(prefix,'work/6057_native_RF_verify_compact_GB.py','exec'),ns)
RF,PC,G,LM,RED=ns['RF'],ns['PC'],ns['G'],ns['LM'],ns['RED'];ZERO,ONE=ns['ZERO'],ns['ONE'];key,addex,subex=ns['key'],ns['addex'],ns['subex'];start=ns['start'];limit=ns['limit'];source_hash=ns['source_hash'];selection=json.load(open('work/6061_four_quartic_relation_selection.json'));pairs=[json.load(open('work/6068_extra_quartic_patch_GF.json'))['extra_relation']['pair']];statepath=Path('work/6069_extra_quartic_membership_state.json');parentpath=Path('work/6052_native_compact_GB_degree3_state.json');parent=json.load(open(parentpath));assert parent['status']=='PASS_NATIVE_TRUNCATED_BUCHBERGER_AND_ORIGINAL_Q_INCLUSION'and parent['standard_degree_bound_count']==48;raw=json.load(open('work/6051_compact_GB_candidate_degree4.json'));assert hashlib.sha256(json.dumps([raw['variable_priority'],raw['generators'][:37]]).encode()).hexdigest()==parent['source_sha256'];lower=json.load(open('work/6054_fresh_source_positive_rank_and_Q3_exact_certificate.json'));assert lower['Q3_exact_rank']==117
index=0;phase='reduce';current=None;quotients={};quartic=[ZERO]*4;completed=[];identity_row=0;reductions=0
class Pause(Exception):
 def __init__(self,f,reason):self.poly=f;self.reason=reason
def encode_h(h):return[[j,list(shift),value.encode()]for (j,shift),value in sorted(h.items())if value]
def decode_h(records):return{(j,tuple(shift)):RF.decode(v)for j,shift,v in records}
def reduce_track(f):
 global reductions
 while f:
  if time.monotonic()-start>limit:raise Pause(f,'TIMEGUARD')
  if sum(v.complexity()for v in f.values())>1500000:raise Pause(f,'RF_SIZEGUARD')
  mons=[m for m in f if m in RED]
  if not mons:return f
  m=max(mons,key=key);j,shift=RED[m];co=f.pop(m)
  if j>=37:
   assert not any(shift);quartic[j-37]=quartic[j-37]+co
  else:
   at=(j,shift);quotients[at]=quotients.get(at,ZERO)+co
   if not quotients[at]:del quotients[at]
  for mon,c in G[j].items():
   if mon==LM[j]:continue
   at=addex(mon,shift);value=f.get(at,ZERO)-co*c
   if value:f[at]=value
   elif at in f:del f[at]
  reductions+=1
  if reductions%10==0:print('FOUR_QUARTIC_DIVISION_PROGRESS','case',index,'steps',reductions,'remainingterms',len(f),'seconds',time.monotonic()-start,flush=True)
 return f
def rhs_coefficients():
 i,j=pairs[index];lc=tuple(max(a,b)for a,b in zip(LM[i],LM[j]));b={at:-value for at,value in quotients.items()}
 for at,value in[((i,subex(lc,LM[i])),ONE),((j,subex(lc,LM[j])),-ONE)]:
  b[at]=b.get(at,ZERO)+value
  if not b[at]:del b[at]
 return b
def save(status,extra=None):
 report={'status':status,'source_sha256':source_hash,'selected_pairs':pairs,'case_index':index,'phase':phase,'current_polynomial':ns['encode'](current)if current is not None else None,'lower_division_quotients':encode_h(quotients),'quartic_division_coefficients':[c.encode()for c in quartic],'identity_next_row':identity_row,'completed_relations':completed,'reductions':reductions,'base37_native_parent_sha256':hashlib.sha256(parentpath.read_bytes()).hexdigest(),'base37_source_prefix_sha256':parent['source_sha256'],'seconds_this_run':time.monotonic()-start,'scope':'QQ(k,tau). SourceSpairsuseONLYknownG2/G3inoriginalQideal. ZeroNF plusall495coefficientrecomposition yields C_row*G4 inoldQ. Rank4C thenallG4inoldQ. NoQ4GBconfluence/rankupper orallclosedclaim.'}
 if extra:report.update(extra)
 tmp=statepath.with_suffix('.tmp');tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(statepath);return report
if statepath.exists():
 s=json.load(open(statepath));assert s['source_sha256']==source_hash and s['selected_pairs']==pairs;index=s['case_index'];phase=s['phase'];current=ns['decode'](s['current_polynomial'])if s['current_polynomial']is not None else None;quotients=decode_h(s['lower_division_quotients']);quartic=[RF.decode(c)for c in s['quartic_division_coefficients']];identity_row=s['identity_next_row'];completed=s['completed_relations'];reductions=s['reductions'];print('FOUR_QUARTIC_MEMBERSHIP_RESUME',index,phase,flush=True)
else:print('FOUR_QUARTIC_MEMBERSHIP_START',pairs,flush=True)
M4=ns['ALLMON'][4]
try:
 while index<1:
  if phase=='reduce':
   f=current if current is not None else ns['spair'](*pairs[index]);result=reduce_track(f)
   if result:
    current=result;save('REJECTED_NONZERO_SELECTED_SPOLYNOMIAL');print('REJECTED_NONZERO_SELECTED_SPOLYNOMIAL',index,flush=True);sys.exit(2)
   current=None;phase='verify_identity';identity_row=0;save('SELECTED_SPOLYNOMIAL_ZERO_RECOMPOSITION_PENDING')
  if phase=='verify_identity':
   b=rhs_coefficients();items=list(b.items())
   while identity_row<len(M4):
    if time.monotonic()-start>limit:raise Pause({},'TIMEGUARD')
    m=M4[identity_row];left=sum((c*G[37+a].get(m,ZERO)for a,c in enumerate(quartic)if c),ZERO);right=ZERO
    for (j,shift),co in items:
     if all(a<=bb for a,bb in zip(shift,m)):
      part=G[j].get(subex(m,shift),ZERO)
      if part:right=right+co*part
    assert left==right,('COEFFICIENT_IDENTITY_FAILURE',index,m);identity_row+=1
    if identity_row%100==0:print('FOUR_QUARTIC_ALL495_IDENTITY_PROGRESS',index,identity_row,'seconds',time.monotonic()-start,flush=True)
   prime=1009;point=[]
   for c in quartic:
    d=int(c.den(8,9))%prime;assert d;point.append(int(c.num(8,9))%prime*pow(d,-1,prime)%prime)
   assert point==next(r for r in selection['all_cases']if r['pair']==pairs[index])['quartic_coefficients'],('POINT_COEFFICIENT_ROW_MISMATCH',index,point);record={'pair':pairs[index],'quartic_coefficients':[c.encode()for c in quartic],'lower_generator_coefficients':encode_h(b),'all_monomial_coefficients_verified':495,'point_coefficient_row_mod1009':point};completed.append(record);print('PASS_NATIVE_FOUR_QUARTIC_RELATION_ALL495',index,'lower_terms',len(b),'seconds',time.monotonic()-start,flush=True);index+=1;phase='reduce';current=None;quotients={};quartic=[ZERO]*4;identity_row=0;save('PARTIAL_NATIVE_QUARTIC_MEMBERSHIP_RELATIONS')
 wall=json.load(open('work/6068_extra_quartic_patch_GF.json'));kv,tv=wall['point'];prime=wall['prime'];old=json.load(open('work/6063_four_quartic_membership_state.json'))['completed_relations'];pointrows=[]
 for record in old+completed:
  row=[]
  for encoded in record['quartic_coefficients']:
   c=RF.decode(encoded);den=int(c.den(kv,tv))%prime;assert den;row.append(int(c.num(kv,tv))%prime*pow(den,-1,prime)%prime)
  pointrows.append(row)
 assert nmod_mat(pointrows[:4],prime).rank()==3 and nmod_mat(pointrows,prime).rank()==4
 wallpoly=ns['fmpz_mpoly'](wall['wall_polynomial'],PC);assert int(wallpoly(kv,tv))%prime==0
 report=save('PASS_NATIVE_EXTRA_QUARTIC_RELATION_ALL495_AND_POSITIVE_WALL_POINT_RANK4',{'wall_point':[kv,tv],'prime':prime,'five_rows_at_wall_point':pointrows,'old_four_rank_at_wall_point':3,'with_extra_rank_at_wall_point':4,'scope':'Exactfifthcoefficientidentityall495;positivepointonselecteddetfactorrestoresrank4. Notallclosedmembership/exclusiontheorem. Needsourceunit/localization/othercoefficientfactors.'});print(report['status'],'point',kv,tv,'seconds',report['seconds_this_run'],flush=True)

except Pause as e:
 current=e.poly if phase=='reduce'else None;report=save('PAUSED_'+e.reason+'_FOUR_QUARTIC_MEMBERSHIPS_INCOMPLETE');print(report['status'],'case',index,'phase',phase,'seconds',report['seconds_this_run'],flush=True)
