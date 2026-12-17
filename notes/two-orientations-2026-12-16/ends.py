# Lemma 6 (an exposed column end costs waste): cheapest possible waste outside the slits to the left of a tilted line of length l,
# over all starting phases, with the worst half of the heights blocked.  Left of the line only upright squares and gaps:
# the gaps at a height add up to x mod 1, and at most eps of the first unit of gap is hidden in a vertical slit.
import numpy as np, math
worst=9
for eps in (1e-2,3e-3,1e-3,1e-4):
    for rat in (2,1,.3,.05,.01):                       # theta/eps
        th=rat*eps
        for S in (2,2.3,2.7,3.2,5,20):                 # l sin(theta): number of phases swept, >= 2
            l=S/math.sin(th); t=(np.arange(40000)+.5)/40000
            for p0 in np.arange(0,1,.02):
                w=np.maximum(((p0-t*S)%1)-eps,0)       # waste per unit height at each point of the line
                w=np.sort(w); n=len(w)
                free=w[:n//2]                          # exposed half chosen against us
                hid=3*eps                              # fraction of heights in horizontal slits, removed at the top value
                v=(free.mean()*.5-hid*free.max())*math.cos(th)
                worst=min(worst,v)
print('least waste per unit length of the end: %.4f (claimed .03)'%worst)
