from pathlib import Path
import json,gzip,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
start=time.monotonic();s=json.load(open('work/6120_k2plus1_unconditional_fibre.json'));spec=json.load(open('work/5875_double_surface_extra_Pf_selection.json'));allix=list(itertools.combinations(range(12),8));wanted=[tuple(range(6))+tuple(ij)for ij in itertools.combinations(range(6,12),2)]+[tuple(ix)for ix in spec['extra_Pf_subsets']];assert len(set(wanted))==33
Phi=[s['original_all495_Pf8'][allix.index(ix)]for ix in wanted];pc=fmpq_mpoly_ctx.get(('k',));k=pc.gen(0);mod=fmpq_poly([1,0,1]);L2gcd=k*k*(k-1)*(2*k+1)
def remainder(p):
 d=p.to_dict();return fmpq_poly([d.get((e,),0)for e in range(max((e[0]for e in d),default=-1)+1)])%mod
assert remainder(L2gcd);cover=json.load(open('work/6101_kplusone_closed_originalL_cover.json'))
parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kplusone_curve_closed_three_linear_necessity.json'))
E2=fmpq_mpoly(json.load(gzip.open(parent['integer_witnesses'][1],'rt'))['common_denominator'],pc);assert remainder(E2)
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('i',));polys=[fmpq_mpoly(t,ctx)for t in s['quadrics']+Phi+[s['construction_linears'][0],s['construction_linears'][2]]];P=fmpq_mpoly(s['P'],ctx)
for characteristic in [1013,0]:
 if characteristic:
  def enc(p):
   terms=[]
   for ex,c in p.to_dict().items():
    co=int(c.numerator)*pow(int(c.denominator)%characteristic,-1,characteristic)*pow(45,int(ex[12]),characteristic)%characteristic
    if co:terms.append(str(co)+''.join('*z'+str(j)+('^'+str(e)if e!=1 else'')for j,e in enumerate(ex[:12])if e))
   return'+'.join(terms)or'0'
  ring='ring R=1013,(zz,'+','.join('z'+str(j)for j in range(12))+'),dp;\n'
 else:
  enc=str;ring='ring R=(0,i),(zz,'+','.join('z'+str(j)for j in range(12))+'),dp;\nminpoly=i^2+1;\n'
 text=ring+'option(redSB);\nideal I='+',\n'.join(map(enc,polys))+',\n1-zz*('+enc(P)+');\nideal G=slimgb(I);\nprint("SMALL_ORIGINAL_K2PLUS1_SIZE");size(G);\nG;\nquit;\n'
 Path('work/6130_k2plus1_Q33_L0L2_'+str(characteristic)+'.sing').write_text(text)
report={'status':'EXACT_K2PLUS1_ORIGINAL_Q_PF33_PLUS_PROVED_L0_L2_PILOT_PREPARED_NOT_CLASSIFICATION','original_Pf8_subsets':wanted,'L2_denominator_nonzero_mod_k2plus1':list(map(str,remainder(E2).coeffs())),'L2_old_new_gcd_mod_k2plus1':list(map(str,remainder(L2gcd).coeffs())),'L0_from_L2_at_conjugate_fibre_and_verified_original_J':True,'scope':'Existing native all494 L2 integer identity has nonzeroE2 at k²+1, validoriginalprefixunits; originalJ mapsL2toL0/2. Thus L0=L2necessary onbothfibres. Remaining33Pf areoriginalsubset, alloriginalcandidates included; CASoutputonlyproposal.','seconds':time.monotonic()-start}
Path('work/6130_small_k2plus1_fibre.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds'],flush=True)
