from pathlib import Path
exec(Path('work/5574_K_surface_exact_fibers.py').read_text().split('out=[];survivors=')[0])
x=json.load(open('work/5574_K_surface_exact_fibers.json'));assert x['processed_pairs']==48
fibers={}
for r in x['fibers']:
 if not r['remaining_u_degree']:continue
 qid=r['q_id'];q=fmpq_poly(list(map(fmpq,inv['q_pool'][qid]['q'])));F=NFPoly(q);h=F.dec(r['h'])
 if qid in fibers:
  old=F.dec(fibers[qid]['h']);g=F.gcd(h,old);s,rem=F.dm(old,g);assert not rem;h=F.mul(s,h)
 h=F.radical(h)
 fibers[qid]={'q':list(map(str,q.coeffs())),'h':F.enc(h),'q_degree':q.degree(),'u_degree':len(h)-1}
keys={tuple(v['q']):i for i,v in fibers.items()};covered=set();groups=[]
for qid,v in fibers.items():
 if qid in covered:continue
 q=fmpq_poly(list(map(fmpq,v['q'])));F=NFPoly(q);h=F.dec(v['h']);covered.add(qid);group={'representative':qid,'covers':[{'q_id':qid,'k_action':'id','u_actions':['id']} ]}
 targetq=fmpq_poly([co*2**j for j,co in enumerate(q.coeffs())][::-1]);targetq/=targetq.leading_coefficient();tid=keys.get(tuple(map(str,targetq.coeffs())))
 if tid is not None and tid!=qid:
  T=NFPoly(targetq);kt=fmpq_poly([0,1]);change=(2*T.iv(kt))%targetq
  def coeff(c):
   a=z
   for co in reversed(c.coeffs()):a=(a*change+co)%targetq
   return a
  ht=[coeff(c)for c in h];ht=T.gcd(ht,[]);rev=T.gcd(list(reversed(ht)),[]);gg=T.gcd(ht,rev);quo,rem=T.dm(ht,gg);assert not rem;both=T.mul(quo,rev);want=T.dec(fibers[tid]['h']);assert not T.dm(both,want)[1],(qid,tid)
  covered.add(tid);group['covers'].append({'q_id':tid,'k_action':'2/k','u_actions':['id','1/u']})
 groups.append(group)
out={'status':'EXACT_FINITE_FIBER_UNION_AND_ACTUAL_INVOLUTION_COVER_NOT_YET_AS','fibers':fibers,'groups':groups,'remaining_irreducible_k_fibers':len(fibers),'local_representatives':len(groups),'total_geometric_points':sum(v['q_degree']*v['u_degree']for v in fibers.values()),'seconds':time.monotonic()-st};Path('work/5576_K_surface_fiber_orbits.json').write_text(json.dumps(out,indent=2)+'\n');print('FIBER_ORBITS',len(fibers),len(groups),out['total_geometric_points'],[(fibers[g['representative']]['q_degree'],fibers[g['representative']]['u_degree'])for g in groups],time.monotonic()-st)
