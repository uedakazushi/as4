from pathlib import Path
import json,gzip,time,math,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
start=time.monotonic();sourcepath=sys.argv[1]if len(sys.argv)>1 else'work/6146_axis_full_rational_source.json';metapath=sys.argv[2]if len(sys.argv)>2 else'work/6148_axis_combined_constant_matrix.json';positive=sys.argv[3]if len(sys.argv)>3 else'work/6153_axis_seven_linear_positive';prefix=sys.argv[4]if len(sys.argv)>4 else'work/6154_axis_five_model';s=json.load(open(sourcepath));meta=json.load(open(metapath));report=json.load(open(positive+'.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS';n=meta['combined_rank'];free=meta['free_Pw_indices'];dependent=meta['dependent_Pw_indices'];assert report['source_functions_per_target']==n and report['targets']==len(dependent)and report['all_rows_checked']==meta['all_rows']
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));new=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(len(free))));H=new.gens();zero=new.constant(0);images=[None]*12;lines=[];witnesses=[]
for i,j in enumerate(free):images[j]=H[i]
for a,j in enumerate(dependent):
 obj=json.load(gzip.open(positive+'.target'+str(a)+'.literal.json.gz','rt'));assert obj['target_key']==3000+j;D=fmpq(obj['common_denominator']);N=list(map(fmpq,obj['cleared_residual_source_numerators']));assert D and len(N)==n;co=[v/D for v in N[-len(free):]];images[j]=sum((c*h for c,h in zip(co,H)),zero);line=ctx.gen(j)-sum((c*ctx.gen(h)for c,h in zip(co,free)),ctx.constant(0));lines.append(str(line));witnesses.append({'dependent_coordinate':j,'target_key':3000+j,'free_coordinate_coefficients':list(map(str,co)),'original_source_terms':len(meta['original_source_indices']),'free_Pw_source_terms':len(free),'all_original_rows_verified':meta['all_rows']})
for line in lines:assert not fmpq_mpoly(line,ctx).compose(*images)
contents=[]
def restrict(text):
 p=fmpq_mpoly(text,ctx).compose(*images)
 if not p:contents.append({'cleared_denominator':'1','integer_content':'1','zero':True});return p
 clear=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=clear;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));contents.append({'cleared_denominator':str(clear),'integer_content':str(g),'zero':False});return p/g
Q=[restrict(t)for t in s['quadrics']];Phi=[restrict(t)for t in s['original_all495_Pf8']];P=restrict(s['P']);assert not P
out={'status':'PASS_FIXED_TAU4_AXIS_NECESSARY_LINEARS_FORCE_P_ZERO_EMPTY_ORIGINAL_CHART','k':s['k'],'tau':s['tau'],'free_original_coordinate_indices':free,'dependent_original_coordinate_indices':dependent,'original12_kernel_images':list(map(str,images)),'necessary_linear_forms':lines,'necessary_linear_witnesses':witnesses,'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'removed_only_nonzero_QQ_constants':contents,'scope':'Actualoriginal1360-row positiveintegeridentities plusPunit implyall displayed necessarylinears; combinedfreePw columns movedexplicitlytoLHS. Entirekernelviaunitdependentblock. OriginalPpullbackIDENTICALLYZERO onfullkernel, so specifiedPunitrank6chartEMPTY atdisplayedfixedk,tau. NootherchartASassertion.','seconds':time.monotonic()-start}
Path(prefix+'.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'dim',len(free),'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',out['seconds'],flush=True)
