exec(open('work/5150_Szero_quartic_coefficient_identity_span.py').read().split('for d in[6]:')[0])
target=remG(vs[7]**2*P*Omega)
for d in[6]:
 sources=[];keys=[];monlist=[(a,b)for a in range(d+1)for b in range(d+1-a)]
 for i,q in enumerate(Q):
  for jj in itertools.combinations_with_replacement(range(8),3):
   if(parities[i]+sum(j in odd for j in jj))%2!=1:continue
   vv=vs[jj[0]]*vs[jj[1]]*vs[jj[2]]
   for a,b in monlist:sources.append(remG(q*vv*x**a*y**b));keys.append(['Q',i,*jj,a,b])
 for i,q in enumerate(Phi):
  for j,v in enumerate(vs):
   if(phpar[i]+int(j in odd))%2!=1:continue
   for a,b in monlist:sources.append(remG(q*v*x**a*y**b));keys.append(['Phi',i,j,a,b])
 print('S0_QUINTIC_SOURCE_READY',d,len(sources),len({m for p in sources+[target]for m in p}),time.monotonic()-st,flush=True)
 members,blocks=modular_members_by_blocks(sources,[target],65537);print('S0_QUINTIC_MODULAR_MEMBER',d,members,time.monotonic()-st,flush=True)
 Path('work/5178_Szero_quintic_span_d'+str(d)+'.json').write_text(json.dumps({'d':d,'member_GF65537':bool(members),'blocks':blocks,'sources':len(sources),'seconds':time.monotonic()-st},indent=2)+'\n')
 if members:print('MODULAR_POSITIVE_READY_FOR_SEPARATE_QQ_RECOVERY',flush=True)
