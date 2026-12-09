"""Original six symmetric quadrics in the finite radical-ratio chart."""
from itertools import product
import sympy as sp

from scalar_quarter_onepoint_radical_chart import finite_ratio,g,h,words


def equations(t):
    rows,plane = finite_ratio(t)
    cubic = {w:g(w) for w in words(3)}
    cubic['222'] = 0
    for x in '01':
        value = int(x=='0')
        cubic[x+'22'],cubic['2'+x+'2'],cubic['22'+x] = value,t*value,t*t*value
        for y in '01':
            cubic['2'+x+y] = t*cubic[x+y+'2']
    for word in ('001','011','021'):
        cubic[word]=0
    a,b,c,d = sp.symbols('a b c d')
    coords = (b,c,d)

    def evaluate(function):
        return sp.expand(sum(coords[int(x)]*coords[int(y)]*function(x+y) for x,y in product('012',repeat=2)))

    lifted = [a*c+evaluate(lambda w:cubic['0'+w]),-a*b+evaluate(lambda w:cubic['1'+w]),
              evaluate(lambda w:h(w) if w!='02' else 0)-(t-sp.I)*a*d]
    return rows,plane+lifted
