from pathlib import Path
s=Path('work/cy0_350_C_sd.py').read_text();start=s.index('for name,U,pars,sample in ');end=s.index(':\n print(\'MODEL\'',start)
models="""for name,U,pars,sample in [
 ('C_cd_B1T2',[a*c,a*d,c*c+a*b,c*d+a*a,b*c+d*d],[t],{t:0}),
 ('C_cd_B1T3',[a*c,a*d,c*c+a*b,c*d,b*c+d*d+a*a],[t],{t:0}),
 ('C_cd_B2T1',[a*c,a*d,c*c+a*a,c*d+a*b,b*c+d*d],[t],{t:0}),
 ('C_cd_B2T3',[a*c,a*d,c*c,c*d+a*b,b*c+d*d+a*a],[t],{t:0}),
 ('C_cd_B3T1',[a*c,a*d,c*c+t*a*a,c*d,b*c+d*d+a*b],[t],{t:2}),
 ('C_cd_B3T2',[a*c,a*d,c*c,c*d+a*a,b*c+d*d+a*b],[t],{t:0}),
 ('C_cd_B0T1',[a*c,a*d,c*c+a*a,c*d,b*c+d*d],[t],{t:0}),
 ('C_cd_B0T2',[a*c,a*d,c*c,c*d+a*a,b*c+d*d],[t],{t:0}),
 ('C_cd_B0T3',[a*c,a*d,c*c,c*d,b*c+d*d+a*a],[t],{t:0})]"""
s=s[:start]+models+s[end:];s=s.replace('work/350_','work/351_');Path('work/cy0_351_cd_compute.py').write_text(s)
