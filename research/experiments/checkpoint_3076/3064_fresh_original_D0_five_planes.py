from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq,fmpq_mpoly,fmpz_poly,fmpq_poly
sys.path.insert(0,'code');sys.set_int_max_str_digits(0)
from exact_discriminant_parameter_polynomial import make_discriminant_Laurent_space
start=time.monotonic();root=Path.cwd()
def replay_preserve(slug):
 p=root/'certificates'/(slug+'_certificate.json');previous=p.read_bytes()
 try:return runpy.run_path(str(root/'code'/('verify_'+slug+'.py')))
 finally:p.write_bytes(previous)
v=replay_preserve('scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_model_plane_obstruction');base=v['base'];ctx=v['ctx'];g=ctx.gens();S=g[11];xi=g[-2];Laurent,zero,one,decode=make_discriminant_Laurent_space(ctx)
cubic=replay_preserve('scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities');assert cubic['n']['SS']==base['native']['SS'];assert [p for ix,p in cubic['n']['sources']]==[p for ix,p in base['native']['sources']]
with gzip.open(root/cubic['literal']['witness_stream'],'rt')as st:rawC=[fmpq_mpoly(json.loads(line)['divided_equation'],ctx)for line in st]
rawC.append(base['decode'](v['v']['witness']['expected_cubic']).p);assert len(rawC)==55
extra=[]
for n in v['witness']['selected_quartic_equations']:
 z,f=v['origin'](n['derivation'])
 for j,p in n['derivation']['reductions']:q=fmpq_mpoly(p,ctx);z=z-q*v['Z'][j];f=f-q*v['F'][j]
 p=fmpq_mpoly(n['divided_equation'],ctx);assert not z and n['u11_valuation']==1 and n['compact_degree']==4
 assert f==fmpq(n['removed_rational_leading_coefficient'])*S*g[-1]**n['removed_eta_power']*p;extra.append(p)
assert len(extra)==13
with gzip.open('work/3063_D0_five_plane_witness.json.gz','rt')as st:w=json.load(st)
def discriminant(p):
 d={}
 for m,c in p.to_dict().items():
  mm=m[:12]+(int(m[-2]+2*m[-1]),0);d[mm]=d.get(mm,fmpq(0))+c/fmpq(4)**int(m[-1])
 return ctx.from_dict(d)
raw=[p for ix,p in base['native']['sources']];sources=[]
for descriptor in w['source_descriptors']:
 kind,*args=descriptor['source']
 if kind=='original_Pf':p=raw[args[0]]
 elif kind=='global_cubic_times_variable':i,j=args;p=rawC[i]*g[j]
 else:assert kind=='proved_extra_quartic_from616';p=extra[args[0]]
 p=discriminant(p)
 for F,k in [(xi,descriptor['xi_power_removed']),(xi-2,descriptor['xi_minus2_power_removed']),(xi+2,descriptor['xi_plus2_power_removed'])]:
  assert isinstance(k,int)and k>=0
  if k:
   q,remainder=divmod(p,F**k);assert not remainder;p=q
 p=p*fmpq(descriptor['rational_scale']);assert all(sum(m[:12])==4 and m[-1]==0 for m in p.monoms());sources.append(Laurent(p))
assert len(sources)==964
print('FRESH_ORIGINAL964_D0_NECESSARY_SOURCES_PASS',time.monotonic()-start,flush=True)
def scalar(rec):
 q=decode(rec);assert all(not any(m[:12])for m in q.p.monoms());return q
basis=[]
def reduced_source(rec,bound):
 row=sources[rec['source']]
 for j,c in rec['reductions']:assert 0<=j<bound;row=row-scalar(c)*basis[j]
 return row
for i,n in enumerate(w['basis_DAG']):
 if n['origin']=='source':row=reduced_source(n,i)
 else:
  assert n['origin']=='pending_source_combination';row=zero
  for part in n['parts']:row=row+scalar(part['weight'])*reduced_source(part,i)
 scale=scalar(n['unit_normalization']);assert scale.unit();row=row*scale;assert row and all(sum(m[:12])==4 for m in row.p.monoms());basis.append(row)
 if i%100==0:print('FRESH_D0_NECESSARY_BASIS_ROW_PASS',i,time.monotonic()-start,flush=True)
assert len(basis)==632
P=Laurent(discriminant(base['native']['SS']));forms=[g[3]-g[5],g[1]-g[10]+(3-xi)*g[9]+(xi**2/2+2*xi)*S,g[4]-g[10]+2*g[9]+(xi+xi**2/4)*S,g[7]-g[10]-2*g[9]-3*xi*S,g[8]-(xi-3)*g[9]-(xi**2/2-3*xi)*S];targets=[]
for form,rec in zip(forms,w['targets']):
 assert form==fmpq_mpoly(rec['form'],ctx);row=P*Laurent(form)
 for j,c in rec['reductions']:assert 0<=j<len(basis);row=row-scalar(c)*basis[j]
 assert [row.x,row.e,list(row.loc)]==rec['units'];targets.append(row)
print('FRESH_ORIGINAL_FIVE_P_LINEAR_RESIDUALS_PASS',time.monotonic()-start,flush=True)
def integer_coefficients(row,den):
 p=row.p*int(den);groups={}
 for m,c in p.to_dict().items():
  assert c.denominator==1 and m[-1]==0;groups.setdefault(m[:12],{})[int(m[-2])]=int(c.numerator)
 return {m:fmpz_poly([d.get(k,0)for k in range(1+max(d))])for m,d in groups.items()}
def exact(a,b):
 q,r=divmod(a,b);assert not r;return q
cover_denominators=[]
for cover in w['covers']:
 selected=[]
 for rec in cover['rows']:
  row=reduced_source(rec,len(basis));assert [row.x,row.e,list(row.loc)]==rec['units'];selected.append(integer_coefficients(row,rec['integer_denominator']))
 Ds=[]
 for k,column in enumerate(cover['rational_weights']):
  assert len(column)==len(selected)==14;D=fmpz_poly([1]);weights=[]
  for aa,bb in column:
   a=fmpz_poly(aa);b=fmpz_poly(bb);assert b;weights.append((a,b));D=exact(D,D.gcd(b))*b
  multipliers=[a*exact(D,b)for a,b in weights];target=integer_coefficients(targets[k],cover['target_integer_denominators'][k]);mons=set(target)
  for d in selected:mons.update(d)
  for m in mons:
   lhs=sum((multipliers[i]*selected[i].get(m,fmpz_poly([]))for i in range(14)),fmpz_poly([]));assert lhs==D*target.get(m,fmpz_poly([]))
  Ds.append(D//D.content());print('FRESH_ORIGINAL_ALL_COEFFICIENT_P_LINEAR_IDENTITY_PASS',cover['name'],k,len(mons),time.monotonic()-start,flush=True)
 cover_denominators.append(Ds)
for k in range(5):
 A=fmpq_poly(cover_denominators[0][k].coeffs());B=fmpq_poly(cover_denominators[1][k].coeffs());dd,a,b=A.xgcd(B);assert dd==1 and a*A+b*B==1
 print('FRESH_COPRIME_PARAMETER_COVER_PASS',k,A.degree(),B.degree(),time.monotonic()-start,flush=True)
report={'status':'PASS_FRESH_ORIGINAL_FIVE_D0_MODEL_PLANES_ON_XI_XI_PLUSMINUS2_UNITS','scope':'Original P,S units, eta=xi²/4, xi*(xi-2)*(xi+2) nonzero. Five explicit necessary planes. No sixth T plane or fullD0candidate coverage claimed.','original_sources':964,'necessary_basis_rows':632,'exact_full_coefficient_identities':10,'coprime_two_chart_covers':5,'fresh_original_kernel_identities':792,'all54_global_cubic_necessities_replayed':True,'all13_global_quartic_necessities_replayed':True,'externalCAS_or_sampling_at_replay':False,'seconds':time.monotonic()-start}
Path('work/3064_fresh_original_D0_five_planes.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
