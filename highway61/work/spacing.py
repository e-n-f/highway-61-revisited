"""Spacing by the standard tables (spacingcheck.py has them): side bearings and class kerning such that every pair
the tables cover is spaced exactly as they say.

The tables give the space between extreme edges from the preceding character and the class of the following one
only, so each character gets its own right side bearing and every character of a following class the same left
side bearing; least squares chooses them (pulled weakly towards the current ones, which fixes the split between
left and right), and the remainder for each (preceding character, following class) becomes a kerning value.

Capitals and figures: Table I/II codes, space = factor x series stroke (E(M): Series E's spaces).  Lower case: the
1966 E(M) table (capitals and lower case preceding), scaled for the other series by their lower-case stroke over
E(M)'s and tightened to the FHWA 2000 alphabet widths (LC_TIGHT).  Pairs the tables do not cover (lower case before a capital, letters and figures, punctuation) are left to
the side bearings."""
import numpy as np
import spacingcheck as sc
NAME=sc.NAME
def classes():
    """(preceding characters, following classes as strings) for the three tables"""
    cap_f=['BDEFHIKLMNPRU','CGOQSXZ','AJTVWY']; num_f=['15','236890','47']
    return cap_f,num_f,sc.LCCOLS
# Lower-case spaces relative to the E(M) table scaled by lower-case stroke, solved by lcspace.py so that each
# series' a-z advances add up to the FHWA 2000 font's (as the lower-case widths are, lcwidth.py).  E(M) is the
# table itself; Series A (no FHWA font) keeps the a-z length it had with Series B's factor (lcwidth.A_TOTAL).
LC_TIGHT={'A':0.754,'B':0.713,'C':0.684,'D':0.769,'E':0.707,'F':0.826}
def lc_scale(S):
    """lower-case table scale for series S: E(M) 1, others their lower-case stroke over E(M)'s times LC_TIGHT"""
    import lccondense, variant
    if variant.NAME=='matched':                 # FHWA's spacing (lcmatch.py; Series A: Series B's factor)
        return lccondense.stroke(S)/lccondense.V_EM*variant.matched()['B' if S=='A' else S].get('tight',1.0)
    if S=='EM': return 1.0
    return lccondense.stroke(S)/lccondense.V_EM*LC_TIGHT.get(S,1.0)
_JOV_EM=[]
def jov_em():
    """how far E(M)'s j's tail reaches left of its stem (units; 102.4)"""
    if not _JOV_EM:
        import lcE
        from shapely.geometry import box
        g,_=lcE.series()['j']; _JOV_EM.append((g&box(-1e4,50,1e4,1e4)).bounds[0]-g.bounds[0])
    return _JOV_EM[0]
# Optical allowance.  The table spaces are between extreme edges; beside a diagonal or a round the letter's own open
# area adds to the space the eye sees, and that area does not shrink when the spaces are tightened, so tightening the
# table uniformly (LC_TIGHT) left v w x y z (and rounds) loose and straight-sided pairs tight (user, from a review).
# Each side of a letter gets an allowance: ALLOW_W times its mean depth, over the x-height band, from its extreme edge
# to the ink (each depth at most ALLOW_D).  The space seen is the table space plus the two allowances; that is what
# is scaled (by the lower-case scale), and the series' own allowances are then taken off again:
#     space = r (table + allowances in E(M)) - allowances in the series
# E(M) (r = 1) keeps the table exactly.  ALLOW_W = 0: the table scaled uniformly, as before.
ALLOW_W=0.5
ALLOW_D=130.0
def allowances(poly,chars,X=517.5,n=48):
    """{char: (left allowance, right allowance)} (units) for the glyphs poly(char).  For the j the left side is measured
    from its stem (the tail is below the band; its spaces are measured to the stem, targets())"""
    from shapely.geometry import LineString
    out={}
    for ch in chars:
        g=poly(ch); x0,_,x1,_=g.bounds
        if ch=='j':
            from shapely.geometry import box
            x0=(g&box(-1e4,1,1e4,X-1)).bounds[0]
        L=[];R=[]
        for y in np.linspace(0,X,n+2)[1:-1]:
            s=g&LineString([(x0-10,y),(x1+10,y)])
            if s.is_empty: L.append(ALLOW_D); R.append(ALLOW_D); continue
            a,_,b,_=s.bounds; L.append(min(a-x0,ALLOW_D)); R.append(min(x1-b,ALLOW_D))
        out[ch]=(ALLOW_W*float(np.mean(L)),ALLOW_W*float(np.mean(R)))
    return out
_ALLOW_EM={}
def allow_em():
    """E(M)'s allowances: its lower case as constructed (lcE), its capitals Series E's (vgeom), which E(M)'s offset
    leaves nearly the same"""
    if not _ALLOW_EM:
        import lcE, vgeom, string
        lc=lcE.series(); caps=vgeom.series('E')
        _ALLOW_EM.update(allowances(lambda ch: lc[ch][0] if ch in lc else caps[ch],
                                    string.ascii_lowercase+string.ascii_uppercase))
    return _ALLOW_EM
# Clearance floor.  The allowances average a side's openness over its height, and cannot see where two letters'
# openings fall: the r's lies under its arm and the v's beside its foot, but at the x-height both reach their edges,
# and r-t, r-v, r-y, r-z came to touch in Series A (user).  The 1966 table never brings two lower-case letters closer,
# as ink, than the r-t pair, a third of the n-n gap (0.33 in E(M); the uniform tightening kept that in every series).
# So no lower-case-table pair may come closer than that fraction (clear_em()) of the series' own n-n gap, the
# distance measured between the two letters' outlines (exactly, shapely).  CLEAR_FLOOR = False: no floor
CLEAR_FLOOR=True
def _shapes(poly,chars):
    """{char: (outline moved to start at x = 0, its width)}"""
    from shapely import affinity
    out={}
    for ch in chars:
        g=poly(ch); out[ch]=(affinity.translate(g,-g.bounds[0],0),g.bounds[2]-g.bounds[0])
    return out
def _dist(G,a,b,s):
    """the distance between a's and b's ink with s between their extreme edges"""
    from shapely import affinity
    return G[a][0].distance(affinity.translate(G[b][0],G[a][1]+s,0))
def _space_for(G,a,b,s,F):
    """the least space, at least s, at which a and b are F apart (bisection; at a space of F they are)"""
    if _dist(G,a,b,s)>=F: return s
    lo,hi=s,max(s,F)
    for _ in range(30):
        m=(lo+hi)/2
        if _dist(G,a,b,m)>=F: hi=m
        else: lo=m
    return hi
_CLEAR_EM=[]
def clear_em():
    """the 1966 table's least lower-case distance in E(M) (lcE's letters at the table's spaces), as a fraction of its
    n-n distance"""
    if not _CLEAR_EM:
        import lcE, string
        lc=lcE.series(); G=_shapes(lambda ch: lc[ch][0],string.ascii_lowercase); nn=None; low=np.inf
        for row,vals in zip(sc.LCROWS,sc.LCRATIO):
            for cls,v in zip(sc.LCCOLS,vals):
                for a in row:
                    if a not in G: continue
                    for b in cls:
                        d=_dist(G,a,b,v*sc.XH); low=min(low,d)
                        if a=='n' and b=='n': nn=d
        _CLEAR_EM.append(low/nn)
    return _CLEAR_EM[0]
def geometry(poly,chars):
    """what the j column's spaces need from a font's glyphs (poly(char) -> shapely geometry): how far its j's tail
    reaches left of the stem, and for each character with a descender, how far that stops short of its right edge"""
    from shapely.geometry import box
    g=poly('j'); jov=(g&box(-1e4,50,1e4,1e4)).bounds[0]-g.bounds[0]; desc={}
    for ch in chars:
        g=poly(ch); lo=g&box(-1e4,-1e4,1e4,-20)
        if not lo.is_empty: desc[ch]=g.bounds[2]-lo.bounds[2]
    import string
    lc=[c for c in chars if c in string.ascii_lowercase]
    return {'jov':jov,'desc':desc,'allow':allowances(poly,[c for c in chars if c in string.ascii_letters]) if ALLOW_W else None,
            'shapes':_shapes(poly,lc) if CLEAR_FLOOR else None}
def targets(S,lc=None,geo=None):
    """{(preceding char, following class name): space in font units}; lc overrides the lower-case scale.  geo
    (geometry()): the j column is spaced by E(M)'s stem-to-stem gap, scaled.  The table gives the space to the j's
    extreme edge, the end of its tail, and the tail does not shrink with the spaces (Series E's reaches as far as
    E(M)'s, whose spaces it has at 0.4), so scaling the space alone left a gap before every j (i-j 1.55 of i-i in
    E, against E(M)'s 0.96).  Characters with a descender keep at least the scaled table space at its level."""
    cap_f,num_f,lc_f=classes(); st=sc.STROKE[S]; out={}
    for a,codes in sc.CODES.items():
        for g,cls in enumerate(cap_f): out[(a,cls)]=sc.FACTOR[codes[g]]*st
    for a,codes in sc.NCODES.items():
        for g,cls in enumerate(num_f): out[(a,cls)]=sc.FACTOR[codes[g]]*st
    r=lc_scale(S) if lc is None else lc
    al=geo.get('allow') if geo is not None and S!='EM' else None
    ae=allow_em() if al else None
    def allow(A,a,cls): return A[a][1]+np.mean([A[ch][0] for ch in cls])
    for row,vals in zip(sc.LCROWS,sc.LCRATIO):
        for cls,v in zip(lc_f,vals):
            for a in row:
                oe,os_=(allow(ae,a,cls),allow(al,a,cls)) if al else (0.0,0.0)
                t=(v*sc.XH+oe)*r-os_
                if cls=='j' and geo is not None:
                    t2=(v*sc.XH+jov_em()+oe)*r-geo['jov']-os_
                    if a in geo['desc']: t2=max(t2,v*sc.XH*r-geo['desc'][a])
                    t=t2
                out[(a,cls)]=t
    G=geo.get('shapes') if geo is not None and S!='EM' else None
    if G:                                       # the clearance floor (CLEAR_FLOOR): lower-case pairs only
        F=clear_em()*_dist(G,'n','n',out[('n','bhiklmnpru')])
        for row in sc.LCROWS:
            for a in row:
                if a not in G: continue
                for cls in lc_f: out[(a,cls)]=max(_space_for(G,a,b,out[(a,cls)],F) for b in cls)
    return out
def solve(S,cur,lc=None,geo=None):
    """cur: {char: (lsb, rsb)} now; geo: geometry().  Returns ({char: (lsb, rsb)}, {(char, class): kern})"""
    T=targets(S,lc,geo); pre=sorted({a for a,_ in T}); cls=sorted({c for _,c in T})
    ip={a:i for i,a in enumerate(pre)}; ic={c:len(pre)+i for i,c in enumerate(cls)}; n=len(pre)+len(cls)
    rows=[]; y=[]
    for (a,c),v in T.items():
        r=np.zeros(n); r[ip[a]]=1; r[ic[c]]=1; rows.append(r); y.append(v)
    w=0.05                                          # weak pull towards the current bearings
    for a in pre:
        r=np.zeros(n); r[ip[a]]=w; rows.append(r); y.append(w*cur[a][1])
    for c in cls:
        r=np.zeros(n); r[ic[c]]=w; rows.append(r); y.append(w*np.mean([cur[ch][0] for ch in c]))
    x,*_=np.linalg.lstsq(np.array(rows),np.array(y),rcond=None)
    rsb={a:x[ip[a]] for a in pre}; lsb={ch:x[ic[c]] for c in cls for ch in c}
    sb={ch:(round(lsb.get(ch,cur[ch][0])),round(rsb.get(ch,cur[ch][1]))) for ch in cur}
    kern={}
    for (a,c),v in T.items():
        k=round(v-sb[a][1]-sb[c[0]][0])
        if k: kern[(a,c)]=k
    return sb,kern
def fea(kern,gname):
    """feature file text: one class per following class, a pair rule per (preceding glyph, class)"""
    cls=sorted({c for _,c in kern}); cn={c:'@F%d'%i for i,c in enumerate(cls)}
    lines=['%s = [%s];'%(cn[c],' '.join(gname(ch) for ch in c)) for c in cls]
    lines.append('feature kern {')
    for (a,c),k in sorted(kern.items()): lines.append('    pos %s %s %d;'%(gname(a),cn[c],k))
    lines.append('} kern;')
    return '\n'.join(lines)
