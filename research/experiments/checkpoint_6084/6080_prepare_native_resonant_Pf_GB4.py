from pathlib import Path
s=Path('work/6079_native_resonant_curve_Q_GB.py').read_text();s=s.replace("bound=int(sys.argv[2])if len(sys.argv)>2 else 3","bound=4");s=s.replace("Path('work/6079_native_resonant_curve_Q_GB'+str(bound)+'_state.json')","Path('work/6080_native_resonant_Pf_GB4_state.json')");s=s.replace('donepairs=0;current=None;currentpair=None','donepairs=0;current=None;currentpair=None;phase="Pf";source_index=0')
s=s.replace("'bound':bound,'seed_sha256'","'phase':phase,'Pf_source_index':source_index,'bound':bound,'seed_sha256'")
s=s.replace("'scope':'EveryconstructedgeneratorbyexactS-pair/monicdivisionbelongsoriginalQidealovercurvefield. NeedallpairsfinishedforGBbound. Noallclosed/fullcandidateclassification.'","'scope':'EveryconstructedgeneratorbelongsoriginalQ+Pf33idealovercurvefieldbyexactS-pair/Pfreduction. Degree3parentcheckedprefix; all4pairsneededforfulltruncated4. Noallclosed/fullcandidateclassification.'")
s=s.replace("s['pairs_processed']\nelse:","s['pairs_processed'];phase=s['phase'];source_index=s['Pf_source_index']\nelse:")
s=s.replace(" for g in seed:insert(g)\ntry:",""" parentpath=Path('work/6079_native_resonant_curve_Q_GB3_state.json');parent=json.load(open(parentpath));assert parent['status']=='PASS_NATIVE_ORIGINAL_CURVE_Q_TRUNCATED_GB'and parent['standard_degree_bound_count']==49 and parent['seed_sha256']==seedhash
 for g in parent['generators']:insert(decode(g))
 pairs=[p for p in pairs if p[0]==4];heapq.heapify(pairs);donepairs=parent['pairs_processed'];reductions=parent['reductions']
 print('INHERITED_NATIVE_CURVE_Q3',len(G),'degree4pairs',len(pairs),flush=True)
model=json.load(open('work/6077_resonant_double_low_frame_model.json'));fullctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',))
def parse_curve(text):
 p=fmpq_mpoly(text,fullctx);D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));groups={}
 for ex,c in p.to_dict().items():groups.setdefault(tuple(map(int,ex[:9])),{})[(int(ex[9]),)]=int(c*D)
 return{m:RF(pc.from_dict(dd))for m,dd in groups.items()}
try:
 while phase=='Pf'and source_index<33:
  if current is None:current=parse_curve(model['original_Pf33'][source_index])
  current=reduce(current)
  if current:insert(current)
  current=None;source_index+=1;save('IN_PROGRESS_NATIVE_ORIGINAL_PF_INSERTION')
  print('ORIGINAL_PF_SOURCE_INSERTED',source_index,'G',len(G),'seconds',time.monotonic()-start,flush=True)
 phase='pairs'
""")
s=s.replace("r=save('PASS_NATIVE_ORIGINAL_CURVE_Q_TRUNCATED_GB')","r=save('PASS_NATIVE_ORIGINAL_CURVE_Q_PLUS_PF33_TRUNCATED_GB4')")
s=s.replace('PAUSED_TIMEGUARD_NATIVE_CURVE_Q_GB_INCOMPLETE','PAUSED_TIMEGUARD_NATIVE_CURVE_Q_PF_GB4_INCOMPLETE')
Path('work/6080_native_resonant_Pf_GB4.py').write_text(s)
