"""Independently expanded all-parameter unit witnesses for higher repeated supports."""
import json,re,os,shutil,subprocess,resource,tempfile,hashlib
from fractions import Fraction
from itertools import combinations,permutations
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1];base=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());assert base['status']=='PASS'
z=s.symbols('z0:18');h,g=s.symbols('h g');N=s.Matrix([[s.sympify(v)for v in row]for row in base['kernel']]);C=s.zeros(12)
for val,(j,k)in zip(N.T*s.Matrix(z),combinations(range(12),2)):C[j,k]=val;C[k,j]=-val
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for j,k in combinations(range(6),2):adj[j,k]=(-1)**(j+k)*pf([a for a in range(6)if a not in[j,k]]);adj[k,j]=-adj[j,k]
B=C[:6,6:];E=(p*C[6:,6:]+B.T*adj*B).applyfunc(s.expand);vs=[z[j]for j in[4,5,8,10,11,14]];weights=[tuple(w)for w in base['weights']];lookup={w:j for j,w in enumerate(weights)};seen={n:set()for n in range(7,12)};covered={n:set()for n in range(7,12)};cas_records=[];candidate_records=[]
proof=json.loads((ROOT/'research_inputs/scalar_quarter_zero_commutator_higher_weights_witness.json').read_text())
def parse_expanded(expr,PR,variables):
 names={str(v):j for j,v in enumerate(variables)};terms={}
 for term in re.findall(r'[+-]?[^+-]+',expr.replace(' ','')):
  co=Fraction(1);powers=[0]*len(variables)
  if term.startswith('-'):co=-co;term=term[1:]
  elif term.startswith('+'):term=term[1:]
  for factor in term.split('*'):
   if '^'in factor:name,exp=factor.split('^');powers[names[name]]+=int(exp)
   elif factor in names:powers[names[factor]]+=1
   else:co*=Fraction(factor.strip('()'))
  mon=tuple(powers);terms[mon]=terms.get(mon,PR.domain.zero)+PR.domain(co.numerator,co.denominator)
 return PR.from_dict(terms)
for rec in proof['records']:
 rep=rec['representative'];assert len(rep)==rec['support_size'];basis=rec['basis'];assert len(basis)==4 and set(basis)<=set(rep) and s.Matrix([weights[j]for j in basis]).det()!=0;pars=[z[j]for j in rep if j not in basis];sub={zz:0 for zz in z};sub.update({z[j]:1 for j in basis});sub.update({zz:zz for zz in pars+vs});actual=[s.expand(E[j,k].subs(sub))for j,k in combinations(range(6),2)];actual=[e for e in actual if e!=0];pv=s.expand(p.subs(sub));variables0=vs+pars;PP=s.Poly(pv,*variables0);units=pars+[v for v in vs if min(ex[variables0.index(v)]for ex,co in PP.terms())>0];reduced=[]
 for e in actual:
  poly=s.Poly(e,*variables0);mon=s.prod(v**min(ex[variables0.index(v)]for ex,co in poly.terms())for v in units);reduced.append(s.cancel(e/mon))
 actual=reduced+[h*pv-1,g*s.prod(pars)-1];variables=vs+pars+[h,g];PR,*_=ring(variables,s.QQ);ns={str(v):v for v in variables};pol=lambda v:PR.from_expr(s.sympify(v.replace('^','**'),locals=ns))
 assert [pol(str(v))for v in actual]==list(map(pol,rec['generators']))
 qq=list(map(pol,rec['generators']))
 targets=[]
 if rec['expected_kind']=='point':
  a=z[14];su={z[4]:0,z[5]:0,z[8]:0,z[10]:-2*a,z[11]:-2*a,z[0]:4*a**2,z[1]:-4*a**3,z[2]:4*a**3,z[13]:-4*a**3,z[16]:4*a**3,h:a,g:4*a**2}
  targets=[v-e for v,e in su.items()]+[8*a**4+1]
  for q0 in actual:
   e=s.cancel(q0.subs(su,simultaneous=True));num,den=e.as_numer_denom();assert s.rem(den,8*a**4+1,a)!=0 and s.rem(num,8*a**4+1,a)==0
 elif rec['expected_kind']=='curve':
  a=z[14];su={z[4]:0,z[8]:0,z[10]:0,z[5]:2*a,z[11]:2*a,z[15]:2*a**2,z[12]:2*a**2,z[2]:-4*a**3,z[1]:4*a**3,z[9]:-1/(2*a**2),z[0]:(1+8*a**4)/(2*a**2),h:a/(2*(1+4*a**4)),g:1/(16*a**6*(1+8*a**4))}
  targets=[s.fraction(s.cancel(v-e))[0]for v,e in su.items()]
  for q0 in actual:assert s.cancel(q0.subs(su,simultaneous=True))==0
 if 'lift'in rec:
  assert rec['expected_kind']=='unit'
  ll=[parse_expanded(e,PR,variables)for e in rec['lift']];assert len(qq)==len(ll)and sum(a*b for a,b in zip(qq,ll))==PR.one
 else:
  # CAS-dependent steps are explicitly distinguished from expanded multiplier proofs.
  def fmt(e):
   terms=[]
   for ex,co in s.Poly(e,*variables).terms():
    mon='*'.join(str(v)+('^'+str(k)if k>1 else'')for v,k in zip(variables,ex)if k)
    terms.append(str(co)+('*'+mon if mon else''))
   return '+'.join(terms).replace('+-','-')or'0'
  script='ring r=0,('+','.join(map(str,variables))+'),dp;\nideal J='+','.join(fmt(e)for e in actual)+';\nideal G=slimgb(J);\n'
  if rec['expected_kind']=='unit':script+='if(size(G)!=1){ERROR("Unit basis expected");}\nif(G[1]!=1){ERROR("Unit polynomial expected");}\n'
  else:
   script+='if(size(G)<=1){ERROR("Nonunit basis expected");}\nif(reduce(poly(1),G)!=1){ERROR("Negative membership control");}\nideal T='+','.join(map(fmt,targets))+';\nideal RED=reduce(T,G);\nfor(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target not reduced to zero");}}\n'
  script+='ideal ORIG=reduce(J,G);\nfor(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original generator reduction failed");}}\nprint("HIGHER_EXACT_REPLAY_PASS");\nquit;\n'
  outdir=ROOT/'certificates/higher_weights_elimination';outdir.mkdir(exist_ok=True);(outdir/(str(rec['support_size'])+'_'+str(rec['case'])+'.sing')).write_text(script)
  singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file(),'Singular is required for the exact replay'
  env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
  if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
  version=subprocess.run([singular,'--dump-versiontuple'],env=env,text=True,capture_output=True,timeout=10).stdout.strip();assert version.startswith('4.4.1'),version
  def limit():resource.setrlimit(resource.RLIMIT_AS,(600*1024*1024,600*1024*1024))
  with tempfile.TemporaryDirectory(prefix='as4-higher-')as folder:
   path=Path(folder)/'input.sing';path.write_text(script);result=subprocess.run([singular,'-q',str(path)],env=env,text=True,capture_output=True,timeout=30,preexec_fn=limit)
   assert result.returncode==0 and 'HIGHER_EXACT_REPLAY_PASS'in result.stdout and not any(line.lstrip().startswith('?')for line in result.stdout.splitlines()),result.stdout[-2000:]+result.stderr[-1000:]
  cas_records.append({'support_size':rec['support_size'],'case':rec['case'],'kind':rec['expected_kind'],'singular_version':version,'script_sha256':hashlib.sha256(script.encode()).hexdigest()})
 if targets:candidate_records.append({'support_size':rec['support_size'],'case':rec['case'],'targets':list(map(str,targets)),'substitution':{str(v):str(e)for v,e in su.items()},'regularity':'unproved'})
 orbit={tuple(sorted(lookup[tuple(weights[j][pp[k]]for k in range(4))]for j in rep))for pp in permutations(range(4))};assert not covered[rec['support_size']]&orbit;covered[rec['support_size']]|=orbit
 if rec['expected_kind']=='unit':seen[rec['support_size']]|=orbit
 print('EXACT_HIGHER_PASS',rec['support_size'],rec['case'],rec['expected_kind'],'multiplier'if'lift'in rec else'CAS replay',flush=True)
ri=[j for j,w in enumerate(weights)if w!=(1,1,1,1)]
for n in range(7,12):assert covered[n]==set(combinations(ri,n))
assert seen[7]==covered[7] and seen[8]==covered[8] and seen[11]==covered[11]
assert len(covered[9]-seen[9])==24 and len(covered[10]-seen[10])==12
counts={str(n):{'excluded_supports':len(seen[n]),'all_supports':len(list(combinations(ri,n))),'excluded_orbits':sum(r['support_size']==n and r['expected_kind']=='unit'for r in proof['records'])}for n in range(7,12)}
report={'status':'PASS','claim_status':'proof_written;independent audit pending;novelty unsearched','scope':'Scalar +/-i,c0,four independent base points;exactly the supports listed in the witness.','support_counts':counts,'method':'All original equations reconstructed from the primitive cyclic kernel;71 expanded rational multiplier identities and13 exact Singular4.4.1 replays;only proven units divided;all nonzero chart coefficients and the Pfaffian explicitly inverted.','expanded_multiplier_records':sum('lift'in r for r in proof['records']),'cas_replays':cas_records,'surviving_candidates':candidate_records,'limitations':['Seven,eight and eleven weights are empty;only one orbit survives at nine and one at ten. Candidate sufficiency for the rank equations is symbolic,not an AS regularity proof. Twelve weights remain open.','Other base geometries,independent audit and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_higher_weights_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: higher-support exact unit certificates',counts)
