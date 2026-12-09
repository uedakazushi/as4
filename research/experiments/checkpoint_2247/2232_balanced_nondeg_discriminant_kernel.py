import sys,inspect,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
import scalar_quarter_parametric_unit_kernel as mod
from scalar_quarter_fixed_projection_kernel import Y
src=inspect.getsource(mod.reconstruct_unit_kernel);start=src.index('    def allowed_monomial(pp):');end=src.index('    def unit(co):',start);src=src[:start]+'''    localizer=field.from_sympy(1-4*u*w).numer
    def allowed_monomial(pp):
        if not pp:return False
        while not(len(pp)==1 and all(not e or j in allowed for j,e in enumerate(next(iter(pp))))):
            gg=pp.gcd(localizer)
            if len(gg)==1 and not any(next(iter(gg))):return False
            pp=pp.exquo(gg)
        return True
'''+src[end:];a,b,c,d=Y;x,y,u,w=s.symbols('x y u w',real=True);ns=mod.__dict__.copy();ns.update({'u':u,'w':w});exec(src,ns);print('START_DISCRIMINANT_LOCALIZED_KERNEL',flush=True);data=ns['reconstruct_unit_kernel']([a*b,a*d,b*d-a*a,c*d,d*d-a*c,x*a*a+y*a*c+u*b*b+b*c+w*c*c],(x,y,u,w),());print('DISCRIMINANT_LOCALIZED_KERNEL',data['kernel'].shape,flush=True);report={'scope':'ALLv1,discriminant1-4uwunit; original12kernel usingonlyconstant/discriminantunitpivots andindependentleftcycle.','kernel':[[str(co)for co in row]for row in data['kernel'].tolist()],'free_rows':data['free_rows'],'parameters':['x','y','u','w']};Path('work/2232_balanced_nondeg_vone_localized_kernel.json').write_text(json.dumps(report,indent=2)+'\n')
