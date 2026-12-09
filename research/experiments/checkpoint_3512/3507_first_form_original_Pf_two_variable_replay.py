from pathlib import Path
import json,gzip,sys,itertools,functools
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
T=json.loads(gzip.decompress(Path('work/3504_three_latent_model.json.gz').read_bytes()));Q=json.loads(gzip.decompress(Path('work/3506_rational_cubic_base_quadrics.json.gz').read_bytes()));K=json.loads(gzip.decompress(Path('work/3474_first_form_global_canonical_kernel.json.gz').read_bytes()));L0=json.load(open('work/3494_exact_QQ_linear_relations.json'))['rows'];L4=json.load(open('work/3497_exact_QQ_linear_relations_d4.json'))['rows'];lines=['ring r=(0,hh,y,t),(v4,v5),dp;','option(redSB);','number x=(1+y*hh^2-hh^3)/hh;','number den=('+T['six_variable_denominator']+');','poly uu=('+T['six_variable_numerators'][0]+')/den;','poly v7=('+T['six_variable_numerators'][1]+')/den;','poly v9=('+T['six_variable_numerators'][2]+')/den;','poly v1=2*hh*((y-2*hh)*v4-t*v5+uu);','poly v3=(y-2*hh)*v4-2*uu;','poly v6=t*v5-uu;','poly v8=hh*uu;','poly v11=1;']
for j,row in [(0,L0[0]),(2,L4[3]),(10,L0[1])]:
 terms=['('+c+')*v'+str(k)for k,c in enumerate(row)if k!=j and c!='0'];lines.append('poly v'+str(j)+'=-('+ '+'.join(terms)+')/('+row[j]+');')
lines+=['ideal I='+','.join(Q['quadrics'])+';','ideal G=std(I);','if(vdim(G)!=4){print("ERROR_LATENT_DIM");quit;}','print("ORIGINAL_REPLAY_BASE_DIM4_PASS");','matrix C[12][12];']
for row,(i,j)in enumerate(PAIRS):
 terms=['('+c+')*v'+str(k)for k,c in enumerate(K['kernel_numerator'][row])if c!='0'];lines+=['C['+str(i+1)+','+str(j+1)+']='+('+'.join(terms)or'0')+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
@functools.cache
def pf(ix):
 if not ix:return'1'
 if len(ix)==2:return'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
 terms=[]
 for j in range(1,len(ix)):terms.append(('+'if j%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[j]+1)+']*('+pf(ix[1:j]+ix[j+1:])+')')
 name='p'+'_'.join(map(str,ix));lines.append('poly '+name+'='+''.join(terms).lstrip('+')+';');return name
lines+=['int bad=0;poly remp;']
for b,tail in enumerate(itertools.combinations(range(6,12),2)):
 name=pf(tuple(range(6))+tail);lines+=['remp=reduce('+name+',G);','if(remp!=0){bad++;print("ERROR_ORIGINAL_PF_'+str(b+1)+'");}else{print("PASS_ORIGINAL_QQ_PF_'+str(b+1)+'");}']
lines+=['print("ORIGINAL_QQ_PF_BAD="+string(bad));','print("ORIGINAL_QQ_PF_REPLAY_COMPLETE");','quit;'];Path('work/3507_original_Pf_two_variable_QQ.sing').write_text('\n'.join(lines)+'\n');Path('work/3507_original_Pf_two_variable_GF.sing').write_text('\n'.join(lines).replace('(0,hh,y,t)','(1009,hh,y,t)')+'\n');print('ORIGINAL_REPLAY_PREPARED','lines',len(lines),'cached_Pf',pf.cache_info().currsize,flush=True)
