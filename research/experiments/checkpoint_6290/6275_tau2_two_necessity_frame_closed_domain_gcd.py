from pathlib import Path
import json,gzip,sys,time
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau','unused'));stage=sys.argv[1]
def parse(t):
 p=fmpq_mpoly(t,pc);assert all(e[1:]==(0,0)for e in p.monoms());dd={int(e[0]):c for e,c in p.to_dict().items()};return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
def rad(p):assert p;q=p//p.gcd(p.derivative());return q/q.leading_coefficient()
def enc(p):return list(map(str,p.coeffs()))
def factors(p):return [{'coefficients':enc(f),'multiplicity':int(e)}for f,e in p.factor()[1]]
old,new,nt,nfree={'initial':('6209_tau2_initial_integer_positive','6262_tau2_initial_second_positive',3,9),'middle':('6231_tau2_nine_integer_positive','6265_tau2_middle_second_positive',3,6)}[stage]
for prefix in [old,new]:assert json.load(open('work/'+prefix+'.json'))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
neg=new.replace('_positive','_negative_control');assert json.load(open('work/'+neg+'.json'))['status'].startswith('PASS_ACTUAL_')
unions=[fmpq_poly([1]),fmpq_poly([1])];K=fmpq_poly([1]);co=[]
for a in range(nt):
 data=[]
 for b,prefix in enumerate([old,new]):
  obj=json.load(gzip.open('work/'+prefix+'.target'+str(a)+'.literal.json.gz','rt'));D=parse(obj['common_denominator']);N=list(map(parse,obj['cleared_residual_source_numerators'][-nfree:]));data.append((D,N));unions[b]=unions[b]//unions[b].gcd(D)*D
  assert obj['target_key']==3000+nfree+a
 D,N=data[0];DD,NN=data[1]
 assert all(x*DD==y*D for x,y in zip(N,NN)),'TWO_FRAMES_DO_NOT_GIVE_SAME_NECESSARY_LINEAR_KERNEL'
 row=[]
 for x in N:
  g=x.gcd(D);d=D//g;n=x//g;lc=d.leading_coefficient();d/=lc;n/=lc;row.append({'n':enc(n),'d':enc(d)});K=K//K.gcd(d)*d
 co.append(row)
domains=[rad(u*K)for u in unions];cover=rad(domains[0].gcd(domains[1]));out={'status':'PASS_EXACT_TWO_ORIGINAL_NECESSITY_FRAMES_SAME_FULL_KERNEL_AND_CLOSED_PARAMETER_GCD_COVER','stage':stage,'all_rational_free_coefficients_exactly_equal':True,'full_kernel_common_denominator':enc(K),'free_coefficients':co,'old_Dunion_K_radical':enc(domains[0]),'new_Dunion_K_radical':enc(domains[1]),'two_frame_gcd_radical':enc(cover),'two_frame_gcd_factors':factors(cover),'scope':'At every closedκ outside displayed gcd either old OR new necessary allrowidentityD/Kframe applies, SAMEfullkernel byexactrationalcoefficient equality. Sourcecontentdomains from prior stages remain required; no inference at commonzeros.','seconds':time.monotonic()-st}
Path('work/6275_tau2_'+stage+'_two_frame_closed_gcd.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],stage,'factors',out['two_frame_gcd_factors'],'seconds',out['seconds'],flush=True)
