from pathlib import Path
import os,subprocess,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly
s=time.monotonic();prime=1000000007;pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');xi,eta=pc.gens();paths=['work/3200_target_0_flat_identity.json','work/3236_frame_40_target_0.json','work/3236_frame_48_target_0.json','work/3238_frame62_40_target_0.json','work/3239_two_source_frame_target_0.json'];hs=[fmpq_mpoly(json.loads(Path(p).read_text())['nonunit_multiplier_H'],pc)for p in paths];F=xi*eta*(xi**2-4*eta)*(eta-xi+1)*(9*eta-2*xi**2-xi+1)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';code='ring R='+str(prime)+',(hh,xi,eta),dp;short=0;option(redSB);ideal J='+','.join(str(p)for p in hs)+',hh*('+str(F)+')-1;ideal G=std(J);ideal E=eliminate(G,hh*xi);int i;for(i=1;i<=ncols(E);i++){print("ELIM "+string(E[i]));}quit;\n';Path('work/3242_remaining_points.sing').write_text(code);out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/3242_remaining_points.sing'],env=env,capture_output=True,text=True,timeout=30);Path('work/3242_remaining_points.txt').write_text(out.stdout+'\n'+out.stderr);assert out.returncode==0 and not any(l.lstrip().startswith('?')for l in out.stdout.splitlines())
def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
def univ(p,var):
 cs=[0]*(int(p.degrees()[var])+1)
 for m,c in p.to_dict().items():assert m[1-var]==0;cs[int(m[var])]=mod(c)
 return nmod_poly(cs,prime)
polys=[fmpq_mpoly(l[5:],pc)for l in out.stdout.splitlines()if l.startswith('ELIM ')];assert polys;ep=univ(polys[0],1)
for p in polys[1:]:ep=ep.gcd(univ(p,1))
co,fac=ep.factor();print('REMAINING_GF_ELIM_DEGREE',ep.degree(),'factor_degrees',[(int(p.degree()),int(e))for p,e in fac],flush=True);points=[]
for p,e in fac:
 if p.degree()!=1:continue
 Y=-int(p[0])*pow(int(p[1]),-1,prime)%prime;xpoly=None
 for h in hs:
  q=univ(h.compose(xi,pc.constant(Y)),0);xpoly=q if xpoly is None else xpoly.gcd(q)
 for q,k in xpoly.factor()[1]:
  if q.degree()!=1:continue
  X=-int(q[0])*pow(int(q[1]),-1,prime)%prime
  if mod(F.compose(pc.constant(X),pc.constant(Y)).leading_coefficient())==0:continue
  assert all(mod(h.compose(pc.constant(X),pc.constant(Y)).leading_coefficient())==0 for h in hs);points.append([X,Y])
report={'status':'GF_FINITE_BAD_FRAME_POINT_SELECTION_NOT_QQ_THEOREM','prime':prime,'points':points,'eliminant_degree':int(ep.degree()),'seconds':time.monotonic()-s};Path('work/3242_remaining_frame_points_GF.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
