from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'original_formIII_native_polynomials','exec'))
from flint import fmpq_mpoly
model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());subs=list(g);den=s.Integer(1)
for rec in model['ten_linear_conditions_on_both_candidates']:
 i=rec['coordinate'];a=s.sympify(rec['intercept_v10'],locals={'ell':ell});b=s.sympify(rec['slope_v11'],locals={'ell':ell});e=a*s.Symbol('ss')+b*s.Symbol('tt');p=s.Poly(s.expand(e*ell**4),s.Symbol('ss'),s.Symbol('tt'),ell,domain=s.QQ);subs[i]=ctx.from_dict({(0,)*10+(m[0],m[1],m[2]):fmpq(str(c))for m,c in p.terms()})
subs[10]=g[10]*g[-1]**4;subs[11]=g[11]*g[-1]**4;q=g[11]*(g[11]+g[-1]*g[10]);polys=[p.compose(*subs)for ix,p in nn['sources']];PP=P.compose(*subs);gg=None;records=[];simple=[]
for i,p in enumerate(polys):
 if not p:continue
 gg=p if gg is None else gg.gcd(p);quo,rem=divmod(p,q*q)
 if not rem and all(not any(m[:12])for m in quo.monoms()):simple.append({'original_Pf_index':i,'q_power':2,'parameter_coefficient':str(quo)})
 if len(records)<6:records.append({'original_Pf_index':i,'terms':len(p)})
print('CANDIDATE_PLANE_RESTRICTED_PFAFFIANS','nonzero',sum(bool(p)for p in polys),'gcd',str(gg),'Pterms',len(PP),'simpleq2',len(simple),time.monotonic()-start,flush=True)
report={'status':'EXACT_QQ_ORIGINAL_ALL495_PFAFFIANS_RESTRICTED_TO_CONJECTURAL_CANDIDATE_PLANE','plane_necessary_proved':False,'parameter_common_clear_power':4,'P':str(PP),'allPf_gcd':str(gg),'simple_q_squared_identities':simple[:20],'sample_nonzero_Pf_rows':records,'seconds':time.monotonic()-start};Path('work/3300_formIII_candidate_plane_restriction.json').write_text(json.dumps(report,indent=2)+'\n')
