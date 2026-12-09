from pathlib import Path
s=Path('work/4546_probe_closed_flatness.py').read_text();s=s[:s.index('records=[];factors=')];s=s.replace('def profile(Q,F,NV,a,p,last):','def profile(Q,F,NV,a,p,last,targets=None):');s=s.replace(" return {'dimensions':dims,'degree_minors':records}",''' result={'dimensions':dims,'degree_minors':records}
 if targets is not None:
  flags=[]
  for label,poly in targets:
   acc={}
   for ex,c in specialize(poly,a,p).items():
    for j,v in image(ex).items():acc[j]=(acc.get(j,0)+c*v)%p
   flags.append({'label':label,'zero_GF_image':not any(acc.values())});print('EXCEPTION_TARGET',label,flags[-1]['zero_GF_image'],flush=True)
  result['target_flags']=flags
 return result''')
s+='''
old=json.load(open('work/4546_closed_flatness_profiles.json'));rec=next(r for r in old['records']if r['factor']['coefficients']==['1','-6','1']);qq,*w=ctx.gens();P=fmpq_mpoly(raw['P'],ctx);L=[w[0]-2*w[4],2*qq*(qq+1)*w[1]+(1-7*qq*qq)*w[3]-qq*qq*w[8],2*(qq+1)*w[2]+(-5*qq*qq-6*qq+5)*w[3]+qq*qq*w[8],(-qq*qq-4*qq+3)*w[3]+4*(qq+1)*w[5]+qq*qq*w[8],(qq*qq+4*qq-3)*w[3]+4*qq*(qq+1)*w[6]-qq*qq*w[8],w[7]-qq*w[4]];targets=[('P'+str(power)+'_L'+str(j),P**power*l)for power in [1,2,3]for j,l in enumerate(L)];large=profile(Qraw,Fraw,9,rec['root'],rec['prime'],10,targets);out={'status':'GF_EXCEPTION_PROPOSAL_ONLY','factor':rec['factor'],'prime':rec['prime'],'root':rec['root'],'large':large,'seconds':time.monotonic()-st};Path('work/4548_intrinsic_exception_probe.json').write_text(json.dumps(out,indent=2)+'\\n');print('EXCEPTION_DIMENSIONS',large['dimensions'],'seconds',time.monotonic()-st,flush=True)
''';Path('work/4548_intrinsic_exception_probe.py').write_text(s)
