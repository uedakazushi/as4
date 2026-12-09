from pathlib import Path
for chart in ['one','zero']:
 p=Path('work/4236_mu3_xy_one_v11_'+chart+'.sing');s=p.read_text();s=s.replace('ring r=(0,qq),(z,u0,u1,u2,u3,u4,u5,u6,u7,u8),dp;','ring r=0,(z,u0,u1,u2,u3,u4,u5,u6,u7,u8),dp;\nnumber qq=1;');Path('work/4280_closed_q1_v11_'+chart+'.sing').write_text(s)
s=Path('work/4236_mu3_xy_one_v11_one.sing').read_text().replace('ideal G=std(I);','ideal G=slimgb(I);');Path('work/4280_generic_mu3_slimgb.sing').write_text(s)
