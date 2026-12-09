from pathlib import Path
s=Path('work/4493_discriminant_curve_QQr.sing').read_text();pname='p0_1_2_3_4_5';s=s.replace(','+pname+'-1;', ';\npoly oldP='+pname+';');i=s.index('ring new=');s=s[:i]+s[i:].replace('(u0,u1,u2,u3,u4,u5,u6,u7,u8)','(u0,u1,u2,u3,u4,u5,u6,u7,z)');i=s.index('map phi=');j=s.index(';',i)+1;maps=s[i:j]
for case,value in [('affine','1'),('boundary','0')]:
 out=s[:i]+maps.replace('(u8)','('+value+')')+s[j:];out=out.replace('ideal I=phi(oldI);','ideal I=phi(oldI),z*phi(oldP)-1;').replace('DISCRIMINANT','DISCRIMINANT_'+case.upper());Path('work/4499_discriminant_'+case+'_QQr.sing').write_text(out)
print('PROJECTIVE_CHARTS_EXPORTED')
