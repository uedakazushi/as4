from pathlib import Path
p=Path('work/3043_D0_conditional_planes.py').read_text();exec(compile(p[:p.index('subsources=')],'raw_and_planes','exec'))
w=json.loads(Path('work/3051_D0_conditional_identity_provenance.json').read_text());parts=[(r['source_index'],fmpq_mpoly(r['cleared_coefficient'],ctx))for r in w['parts']];model8=subs[8];results=[]
for omitted in [(),(8,),(9,),(8,9),(3,),(1,),(4,),(7,)]:
 ss=list(g);ss[11]=ctx.constant(1)
 if 9 not in omitted:ss[9]=-g[-2]/2
 if 3 not in omitted:ss[3]=g[5]
 if 1 not in omitted:ss[1]=g[10]-(3-g[-2])*ss[9]-(g[-2]**2/2+2*g[-2])
 if 4 not in omitted:ss[4]=g[10]-2*ss[9]-g[-2]-g[-2]**2/4
 if 7 not in omitted:ss[7]=g[10]+2*ss[9]+3*g[-2]
 if 8 not in omitted:ss[8]=-fmpq(3,2)*g[-2]+(g[-2]-3)*(ss[9]+g[-2]/2)
 answer=sum((q*sources[i].p.compose(*ss)for i,q in parts),ctx.constant(0));target=(g[-2]-2)*transform_polynomial(nn['SS']).compose(*ss);rem=target-answer;rec={'omitted_planes':list(omitted),'identity_holds':not rem,'residual_terms':len(rem)};results.append(rec);print(rec,flush=True)
Path('work/3052_D0_weaker_plane_identity.json').write_text(json.dumps({'status':'EXACT_NATIVE_SUBSET_IDENTITY_TESTS','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
