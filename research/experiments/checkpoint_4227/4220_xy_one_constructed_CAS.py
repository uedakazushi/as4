from pathlib import Path
import json,functools,itertools
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))
for name,xval,yval in [('rational','1/hh','hh'),('quadratic','-hh^2','-1/hh^2')]:
 lines=['ring r=(0,hh),(v4,v5),dp;','short=0;','option(redSB);','number x='+xval+';','number y='+yval+';','number t=0;','number den=('+D['auxiliary_denominator']+');','if(den==0){print("ERROR_AUX_DEN_ZERO");quit;}']
 for v,q in zip(D['auxiliary_coordinates'],D['auxiliary_numerators']):lines.append('poly '+v+'=('+q+')/den;')
 lines+=['poly v1=2*hh*((y-2*hh)*v4-t*v5+uu);','poly v3=(y-2*hh)*v4-2*uu;','poly v6=t*v5-uu;','poly v8=hh*uu;','poly v11=1;']
 for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
  terms=['('+q+')*v'+str(k)for k,q in enumerate(row)if k!=j and q!='0'];lines.append('poly v'+str(j)+'=-('+'+'.join(terms)+')/('+row[j]+');')
 lines+=['ideal I='+','.join(D['quadrics'])+';','ideal G=std(I);','print("BRANCH_'+name+'_QUOTIENT_DIM="+string(vdim(G)));','print(G);','matrix C[12][12];']
 for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
  q='+'.join('('+ss+')*v'+str(k)for k,ss in enumerate(row)if ss!='0')or'0';lines+=['C['+str(i+1)+','+str(j+1)+']='+q+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
 @functools.cache
 def pf(ix):
  if not ix:return'1'
  if len(ix)==2:return'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
  terms=[]
  for j in range(1,len(ix)):terms.append(('+'if j%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[j]+1)+']*('+pf(ix[1:j]+ix[j+1:])+')')
  nm='p'+'_'.join(map(str,ix));lines.append('poly '+nm+'='+''.join(terms).lstrip('+')+';');return nm
 P=pf(tuple(range(6)));lines+=['poly PP=reduce('+P+',G);','print("BRANCH_'+name+'_P_REMAINDER="+string(PP));','ideal K=std(G,PP);','print("BRANCH_'+name+'_PZERO_LENGTH="+string(vdim(K)));','print("CONSTRUCTED_CURVE_BRANCH_DONE");','quit;'];Path('work/4220_xy_one_constructed_'+name+'.sing').write_text('\n'.join(lines)+'\n')
