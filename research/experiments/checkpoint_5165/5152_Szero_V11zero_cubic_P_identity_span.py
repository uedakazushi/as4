exec(open('work/5147_Szero_cubic_coefficient_identity_span.py').read().split('for d in[4,6]:')[0])
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
Pzero=R.from_dict({es:co for es,co in P.items()if not es[7]});Qzero=[R.from_dict({es:co for es,co in q.items()if not es[7]})for q in Q];target=remG(Pzero)
for d in[0,2,4,6]:
 sources=[];keys=[]
 for i,q in enumerate(Qzero):
  for j,v in enumerate(vs[:7]):
   if(parities[i]+int(j in odd))%2!=1:continue
   for a,b in[(a,b)for a in range(d+1)for b in range(d+1-a)]:sources.append(remG(q*v*x**a*y**b));keys.append([i,j,a,b])
 print('S0_W0_CUBIC_P_SOURCE_READY',d,len(sources),time.monotonic()-st,flush=True)
 members,blocks=modular_members_by_blocks(sources,[target],65537);print('S0_W0_CUBIC_P_MODULAR_MEMBER',d,members,time.monotonic()-st,flush=True)
 Path('work/5152_Szero_V11zero_cubic_span_d'+str(d)+'.json').write_text(json.dumps({'d':d,'member_GF65537':bool(members),'blocks':blocks,'sources':len(sources),'seconds':time.monotonic()-st},indent=2)+'\n')
 if members:
  cert=certify_polynomial_span_blocks(sources,[target],max_primes=8);Path('work/5152_Szero_V11zero_cubic_P_QQ_identity.json').write_text(json.dumps({'status':'PASS_EXACT_QQ_SZERO_V11ZERO_P_IN_Q15_LINEAR_SPAN_MOD_GAMMA','degree_bound':d,'source_keys':keys,'span_certificate':cert,'seconds':time.monotonic()-st},indent=2)+'\n');break
