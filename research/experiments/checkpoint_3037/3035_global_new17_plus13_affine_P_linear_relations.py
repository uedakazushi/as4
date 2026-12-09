from pathlib import Path
import json,time,sys,sympy as s
from flint import nmod_mat,fmpq,fmpq_mat,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];cubics.append(fmpq_mpoly(json.loads(Path('work/2987_fresh_original_new_cubic_replay.json').read_text())['results'][0]['new_cubic']['polynomial'],ctx));assert len(cubics)==55;sources=[p for ix,p in nn['sources']]+[p*g[j]for p in cubics for j in range(12)];extra_parent=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());extra_selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());sources.extend(fmpq_mpoly(extra_parent['nonzero_chart_equations'][r['equation_index']]['divided_equation'],ctx)for r in extra_selection['selected']);assert len(sources)==1168;polys=[];descriptors=[]
for i,p in enumerate(sources):
 mon=p.term_content().monoms()[0];ep=int(mon[-1]);p=p//g[-1]**ep;lc=p.leading_coefficient();p=p/lc
 for a,b in [(0,0),(1,0),(0,1)]:polys.append(p*g[-2]**a*g[-1]**b);descriptors.append([i,ep,str(lc),a,b])
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11]];target_mons=[(a,b)for total in range(4)for a in range(total+1)for b in [total-a]];P=nn['SS'];ep=int(P.term_content().monoms()[0][-1]);P=P//g[-1]**ep;targetdesc=[(i,a,b)for i in range(4)for a,b in target_mons];targets=[P*forms[i]*g[-2]**a*g[-1]**b for i,a,b in targetdesc];allp=polys+targets;dicts=[p.to_dict()for p in allp];mons=sorted(set(m for dd in dicts for m in dd));where={m:i for i,m in enumerate(mons)};prime=1000000007;A=nmod_mat(len(mons),len(allp),prime);inverses={}
for j,dd in enumerate(dicts):
 for m,c in dd.items():
  den=int(c.denominator)
  if den not in inverses:inverses[den]=pow(den,-1,prime)
  A[where[m],j]=int(c.numerator)*inverses[den]%prime
print('NEW17_PLUS13_AFFINE_GLOBAL_MATRIX_READY',len(mons),len(allp),time.monotonic()-start,flush=True);RR,rank=A.rref();j=0;cols=[]
for i in range(rank):
 while not RR[i,j]:j+=1
 cols.append(j);j+=1
free=[j for j in range(len(polys),len(allp))if j not in cols];out={'status':'WIP_GF_BOUNDED_RELATIONS_NOT_QQ_PROOF'if free else'NO_RELATION_IN_SELECTED_NEW17_PLUS13_AFFINE_ANSATZ','shape':[len(mons),len(allp)],'rank':rank,'target_free_columns':free,'target_descriptors':targetdesc,'source_descriptors':descriptors,'source_target_eta_removed':ep,'seconds':time.monotonic()-start};Path('work/3035_new17_affine_global_P_linear_relations.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],rank,[(i,targetdesc[i-len(polys)])for i in free],out['seconds'],flush=True)
if not free:sys.exit()
free=free[:4];del RR;AT=A.transpose();del A;RT,rank2=AT.rref();assert rank==rank2;j=0;rows=[]
for i in range(rank):
 while not RT[i,j]:j+=1
 rows.append(j);j+=1
del AT,RT;out['pivot_columns']=cols;out['pivot_rows']=rows;Path('work/3035_new17_affine_global_P_linear_relations.json').write_text(json.dumps(out,indent=2)+'\n');zero=fmpq(0);AA=fmpq_mat([[dicts[j].get(mons[i],zero)for j in cols]for i in rows]);BB=fmpq_mat([[dicts[j].get(mons[i],zero)for j in free]for i in rows]);X=AA.solve(BB,algorithm='dixon');assert AA*X==BB;relations=[]
for k,j in enumerate(free):
 answer=sum((X[h,k]*allp[i]for h,i in enumerate(cols)if X[h,k]),ctx.constant(0));assert answer==allp[j];co={j:fmpq(1)}
 for h,i in enumerate(cols):
  if X[h,k]:co[i]=-X[h,k]
 L=ctx.constant(0)
 for i,c in co.items():
  if i>=len(polys):label,a,b=targetdesc[i-len(polys)];L=L+c*g[-2]**a*g[-1]**b*forms[label]
 assert L and all(sum(m[:12])==1 for m in L.monoms());qdict={}
 for m,c in L.to_dict().items():qdict.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
 content=None
 for dd in qdict.values():p=ctx.from_dict(dd);content=p if content is None else content.gcd(p)
 relations.append({'linear_form':str(L),'parameter_content':str(content),'full_witness':[[i,str(c)]for i,c in co.items()]});print('EXACT_NEW17_PLUS13_GLOBAL_P_LINEAR_NECESSITY',str(L),time.monotonic()-start,flush=True)
out.update(status='PASS_EXACT_QQ_NEW17_PLUS13_GLOBAL_P_LINEAR_NECESSITIES',relations=relations,forms=[str(p)for p in forms],seconds=time.monotonic()-start);Path('work/3035_new17_affine_global_P_linear_relations.json').write_text(json.dumps(out,indent=2)+'\n')
