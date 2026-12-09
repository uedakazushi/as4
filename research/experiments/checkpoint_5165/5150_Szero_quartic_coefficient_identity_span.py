exec(open('work/5147_Szero_cubic_coefficient_identity_span.py').read().split('for d in[4,6]:')[0])
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
text=Path('work/5135_Szero_Gamma_full_Q15_15Pf_satP.in').read_text().splitlines();polys='\n'.join(text[2:]).split(',');Phi=[homogenize(q.replace('^','**'),4)for q in polys[15:30]];phpar=[]
for q in Phi:
 ee={sum(es[j]for j in odd)%2 for es in q};assert len(ee)==1;phpar.append(next(iter(ee)))
target=remG(vs[7]*P*Omega)
for d in[2,4]:
 sources=[];keys=[];monlist=[(a,b)for a in range(d+1)for b in range(d+1-a)]
 for i,q in enumerate(Q):
  for j,k in itertools.combinations_with_replacement(range(8),2):
   if (parities[i]+int(j in odd)+int(k in odd))%2:continue
   for a,b in monlist:sources.append(remG(q*vs[j]*vs[k]*x**a*y**b));keys.append(['Q',i,j,k,a,b])
 for i,q in enumerate(Phi):
  if phpar[i]:continue
  for a,b in monlist:sources.append(remG(q*x**a*y**b));keys.append(['Phi',i,a,b])
 print('S0_QUARTIC_SOURCE_READY',d,len(sources),len({m for p in sources+[target]for m in p}),time.monotonic()-st,flush=True)
 members,blocks=modular_members_by_blocks(sources,[target],65537);print('S0_QUARTIC_MODULAR_MEMBER',d,members,time.monotonic()-st,flush=True)
 Path('work/5150_Szero_quartic_span_d'+str(d)+'.json').write_text(json.dumps({'d':d,'member_GF65537':bool(members),'blocks':blocks,'sources':len(sources),'seconds':time.monotonic()-st},indent=2)+'\n')
 if members:
  cert=certify_polynomial_span_blocks(sources,[target],max_primes=8);Path('work/5150_Szero_quartic_QQ_identity.json').write_text(json.dumps({'status':'PASS_EXACT_QQ_SZERO_QUARTIC_WP_OMEGA_IDENTITY_MOD_GAMMA','degree_bound':d,'source_keys':keys,'span_certificate':cert,'seconds':time.monotonic()-st},indent=2)+'\n');break
