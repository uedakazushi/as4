from pathlib import Path
import json,gzip,hashlib,sys,sympy as s
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS
ell=s.Symbol('ell');lit={};dep='certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json';lit['uniform_dependency']=dep;lit['uniform_dependency_sha256']=hashlib.sha256(Path(dep).read_bytes()).hexdigest();d=json.loads(Path(dep).read_text());r=next(x for x in d['charts']if x['chart']=='v_one');x,y,u,w=s.symbols('x y u w');N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y,'u':u,'w':w}).subs({x:1,y:s.Rational(1,2),u:0,w:0})for c in row]for row in r['polynomial_kernel']]);mat=json.loads(Path('work/3372_formIII_primitive_original_kernel_map.json').read_text())
def fixed(rows):return s.Matrix([[s.sympify(c,locals={'ell':ell}).subs(ell,s.Rational(1,2))for c in row]for row in rows])
Map=fixed(mat['original_compact_map']);F=fixed(mat['frame_F']);scale=s.sympify(mat['common_C_scalar']).subs(ell,s.Rational(1,2));NN=s.zeros(66,12)
for k in range(12):
 C=s.zeros(12)
 for co,(i,j)in zip(N*Map[:,k],PAIRS):C[i,j]=co;C[j,i]=-co
 CC=scale*F*C*F.T
 for j,(a,b)in enumerate(PAIRS):NN[j,k]=CC[a,b]
lit.update({'scope':'ENTIRE fixed FormIII projection lambda=1/2: exactly displayed rho-family AS4 per scalar sign; full within-family iso/Aut by629. Not other lambda/global AS4.','original_compact_map':[[str(c)for c in row]for row in Map.tolist()],'frame_congruence':[[str(c)for c in row]for row in F.tolist()],'common_scalar':str(scale)})
nn=native_pfaffians(NN,(),());ctx=nn['context'];raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));ctxp=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');sub=list(ctxp.gens());sub[-1]=ctxp.constant(fmpq(1,2))
def val(p):
 q=fmpq_mpoly(p,ctxp).compose(*sub);return ctx.from_dict({m[:12]:c for m,c in q.to_dict().items()})
raw_pf=list(map(val,raw['pf']));rawP=val(raw['P']);freshpf=[p for ix,p in nn['sources']];scales=[]
for p,q in zip(raw_pf,freshpf):
 if not q:assert not p;scales.append('1');continue
 ratio=p.leading_coefficient()/q.leading_coefficient();assert p==q*ratio;scales.append(str(ratio))
pscale=rawP.leading_coefficient()/nn['SS'].leading_coefficient();assert rawP==nn['SS']*pscale;lit['pf_scales']=scales;lit['P_scale']=str(pscale)
first=json.loads(gzip.decompress(Path('work/3414_half_fixed_M5_exact.json.gz').read_bytes()));second=json.loads(gzip.decompress(Path('work/3420_half_minus_linear_exact.json.gz').read_bytes()));extra=json.loads(Path('work/3419_half_parity_linear_targets.json').read_text());pids=[i for i,(sg,j)in enumerate(raw['forms_origin'])if sg==1][:3];ident=[]
for j,k in enumerate(pids):
 assert first['records'][j]['full_QQ_coefficient_identity'];ident.append({'form':str(val(raw['forms'][k])),'weights':first['weights'][j]})
for j in range(1,5):
 assert second['records'][j]['full_QQ_coefficient_identity'];ident.append({'form':extra['primitive_forms'][j],'weights':second['weights'][j]})
lit['necessary_square_identities']=ident;cover=json.loads(Path('work/3421_half_seven_planes_restriction.json').read_text());lit['restricted_kernel_map']=cover['kernel_map'];lit['restricted_free_original_rows']=cover['free_original_rows'];lit['closed_cover']=json.loads(Path('work/3423_half_cover_lift.json').read_text())['records'];lit['scope_limitations']=['Other FormIII lambda are not classified.','Global AS4 coverage, independent audit and novelty remain open.']
old=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_III_eight_plane_complete_witnesses.json.gz').read_bytes()));lit['nonAS_models']=[[str(s.sympify(c).subs(ell,s.Rational(1,2)))for c in old[k]]for k in ['first_candidate','second_candidate']]
for k,p in {'half_family_verifier':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_III_half_family_complete.py','half_family_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_III_half_family_complete.json','nonAS_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_MIXED_CORRECTION_NONAS_FAMILY.tex','nonAS_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_mixed_correction_nonAS_family.json','nonAS_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_mixed_correction_nonAS_family_certificate.json'}.items():lit[k]=p;lit[k+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
p=Path('work/3424_half_exhaustion_input.json.gz');p.write_bytes(gzip.compress(json.dumps(lit,ensure_ascii=False,default=int).encode()));print('PREPARED',p,p.stat().st_size,'seven exact witnesses',len(ident))
