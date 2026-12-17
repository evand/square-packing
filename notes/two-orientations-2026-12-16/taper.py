# Lemma 9, tapered band end.  Heights y in [0,H] (H = half the length of the column next to the block, upper or lower taper), tilt th.
# The exposed left side has phase  -y th + r(y),  r monotone with total rise v (v = drift available from the columns of the taper).
# Cheapest mean of (phase - eps)+ over the heights, by dynamic programming over r: shows how much drift is needed to avoid the cost.
import numpy as np
eps=1e-3
def cheapest(T,v,G=100):                  # T = H*th periods swept; r increases in steps of 1/G period, v in periods
    nv=int(round(v*G)); ny=int(T*G)
    c=np.full((G,nv+1),np.inf); c[:,0]=0   # state: start phase p0 (index), rise used so far
    P=np.arange(G)[:,None]; R=np.arange(nv+1)[None,:]
    for y in range(ny):
        c=np.minimum.accumulate(c,axis=1)  # jumps cost nothing here
        c=c+np.maximum(((P-y+R)%G+.5)/G-eps,0)
    return c.min()/ny
for T in (25,50):
    print('periods swept',T,' '.join('v/T=%.2f: %.3f'%(q,cheapest(T,q*T)) for q in (0,.02,.04,.1,.25,.5,.75,1.0)))
