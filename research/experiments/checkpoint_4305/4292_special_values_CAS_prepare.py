from pathlib import Path
for name,val in [('minus_one','-1'),('minus_ninth','-1/9'),('minus25','-25'),('minus9','-9'),('minus_quarter','-1/4')]:
 for chart in ['one','zero']:
  s=Path('work/4280_closed_q1_v11_'+chart+'.sing').read_text().replace('number qq=1;','number qq='+val+';');Path('work/4292_'+name+'_'+chart+'.sing').write_text(s)
