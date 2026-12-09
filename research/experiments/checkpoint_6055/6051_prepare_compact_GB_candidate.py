from pathlib import Path
import json,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
bound=int(sys.argv[1]);assert bound in[3,4];qctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));pc=fmpq_mpoly_ctx.get(('k','tau'));best=json.load(open('work/6036_quadric_monomial_order_profiles.json'))['best'];gens=[]
for text in best['quadrics']:
 groups={}
 for ex,c in fmpq_mpoly(text,qctx).to_dict().items():assert c.denominator==1;groups.setdefault(tuple(map(int,ex[:9])),{})[tuple(map(int,ex[9:]))]=c
 gens.append([[list(m),str(pc.from_dict(dd))]for m,dd in groups.items()])
C=json.load(open('work/6050_cubic_RREF_cleared_generators.json'));assert C['variable_priority']==best['variable_priority'];gens.extend(C['generators'])
if bound==4:
 Q=json.load(open('work/6050_quartic_RREF_cleared_generators.json'));assert Q['variable_priority']==best['variable_priority'];gens.extend(Q['generators'])
report={'status':'COMPACT_GB_CANDIDATE_UNVERIFIED_UNTIL_ALL_NATIVE_TRUNCATED_BUCHBERGER_GATES','degree_bound':bound,'variable_priority':best['variable_priority'],'generators':gens,'counts':{'quadrics':15,'cubics':22,'quartics':4 if bound==4 else 0},'scope':'FieldQQ(k,tau) only. OriginalQ inclusion and allcriticalpairs throughbound mustpass; matchingpositiveoriginalMacaulayrank needed to proveimageequality. NoA0necessity yet.'};Path('work/6051_compact_GB_candidate_degree'+str(bound)+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'degreebound',bound,'generators',len(gens))
