from pathlib import Path
import json,sys
sys.path.insert(0,'code')
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_linear_necessity.json'));source=fresh_mu3_curve_sources(Path.cwd(),inp)
for chart in ['one','zero']:
 base=source['base'].copy();base[0]='ring r=0,(z,'+','.join('u'+str(j)for j in range(9))+'),dp;\nnumber qq=-1/9;';ss=base+['ideal I='+','.join(source['source']+['u8','u7-1'if chart=='one'else'u7','z*'+source['P']+'-1'])+';','ideal H=std(I);','print("CERT_G_BEGIN");','for(int jj=1;jj<=size(H);jj++){print(string(H[jj]));}','print("CERT_G_END");','print("CERT_VDIM="+string(vdim(H)));','print("CERT_DONE");','quit;'];Path('work/4407_minusninth_boundary_'+chart+'.sing').write_text('\n'.join(ss)+'\n')
