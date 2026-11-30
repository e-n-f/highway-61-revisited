"""Choose a series' lower-case stroke (lccondense.LC_LIGHT, a fraction of the capitals' stroke) so that its lower
case is no darker against its capitals than Series C, D and F's are:  python3 lccolor.py B

Colour: the a-z ink over the a-z advances times the x-height, against the A-Z ink over the A-Z advances times the cap
height.  With the capitals' stroke, Series A and B's lower cases came out darker against their capitals (1.40, 1.39)
than C, D and F's (1.33, 1.33, 1.31; mean 1.323), and read heavy (user, from a review).  The a-z advances are fixed
(as wide as the FHWA 2000 font's, by the spacing: lcspace.py), so the colour goes with the ink alone.  The width
factor is kept (the letters narrow by what the stroke loses, and the spacing takes it up); a secant step settles the
stroke.  Series A takes Series
B's fraction, as it takes B's other factors.  Needs the committed fonts (for the capitals and the reference series)
and nothing else."""
import sys, os, string
import numpy as np
from shapely.geometry import Polygon
from fontTools.ttLib import TTFont
from fontTools.pens.basePen import BasePen
import lccondense
W=os.path.dirname(os.path.abspath(__file__)); DIST=os.path.join(W,'..','..')
class _P(BasePen):
    def __init__(s,gs): super().__init__(gs); s.rings=[]; s.cur=[]
    def _moveTo(s,p): s.cur=[p]
    def _lineTo(s,p): s.cur.append(p)
    def _curveToOne(s,a,b,c):
        p0=np.array(s.cur[-1])
        for t in np.linspace(0,1,12)[1:]:
            s.cur.append(tuple((1-t)**3*p0+3*(1-t)**2*t*np.array(a)+3*(1-t)*t*t*np.array(b)+t**3*np.array(c)))
    def _closePath(s): s.rings.append(s.cur); s.cur=[]
def _area(rings):
    g=Polygon()
    for r in rings:
        if len(r)>2: g=g.symmetric_difference(Polygon(r).buffer(0))
    return g.area
def font_colour(S):
    """(a-z colour, A-Z colour) of the committed font"""
    f=TTFont(os.path.join(DIST,'otf','Highway61Revisited-%s.otf'%S)); gs=f.getGlyphSet(); cm=f.getBestCmap(); hm=f['hmtx']
    def col(chars,h):
        ink=0
        for c in chars: p=_P(gs); gs[cm[ord(c)]].draw(p); ink+=_area(p.rings)
        return ink/sum(hm[cm[ord(c)]][0] for c in chars)/h
    return col(string.ascii_lowercase,517.5),col(string.ascii_uppercase,690)
def ink(S,f):
    out=lccondense.series(S,f)
    return sum(_area(lccondense.strokeop.to_polygons(out[c])) for c in string.ascii_lowercase)
if __name__=='__main__':
    S=sys.argv[1]
    ref=np.mean([np.divide(*font_colour(R)) for R in 'CDF'])
    lc0,uc=font_colour(S); L0=lccondense.LC_LIGHT.get(S,1.0); i0=ink(S,lccondense.F_LC[S])
    print(S,'reference %.3f  now %.3f (stroke x %.3f, f %.3f)'%(ref,lc0/uc,L0,lccondense.F_LC[S]),flush=True)
    def ratio(L):
        lccondense.LC_LIGHT[S]=L; r=lc0*ink(S,lccondense.F_LC[S])/i0/uc
        print('  stroke x %.4f  ratio %.4f'%(L,r),flush=True); return r
    a=L0; ra=ratio(a); b=a*0.95; rb=ratio(b)
    for _ in range(3):
        c=b+(ref-rb)*(b-a)/(rb-ra); a,ra=b,rb; b=round(c*1000)/1000; rb=ratio(b)
        if abs(rb-ref)<0.002: break
    print(S,'RESULT LC_LIGHT %.3f'%b)
