"""The finite norm guide in the mixed (1,U,U^2,S) basis."""
from first_I_monogenic_quartic_finite_norm import Finite as MonogenicFinite


class Finite(MonogenicFinite):
    def __init__(self,E,h,t,p,imag):
        super().__init__(E,h,t,p,imag);self.table=[[[self.base(c)for c in row]for row in rows]for rows in E.table]
    def mul4(self,a,b):
        p=self.p;out=[0]*4
        for i,x in enumerate(a):
            if not x:continue
            for j,y in enumerate(b):
                if not y:continue
                for k,c in enumerate(self.table[i][j]):out[k]=(out[k]+x*y*c)%p
        return tuple(out)
