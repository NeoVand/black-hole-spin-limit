"""The closed form for the equality surfaces with |mu|<1, against a direct solution of the shape equation with the pole conditions as unknowns."""
import numpy as np, math
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from fam import fam
gx,gw=np.polynomial.legendre.leggauss(400)
k=brentq(lambda k:2*k*((1+k*k)*math.atan(1/k)-k)-1,.1,5,xtol=1e-16); print('kappa* = %.15f'%k)
print('integral form 2 int (1-u^2) k^2/(k^2+u^2) = %.12f ; limits 0 and %.6f'%(((1-((gx+1)/2)**2)*k*k/(k*k+((gx+1)/2)**2)*gw).sum(),((1-((gx+1)/2)**2)*1e12/(1e12+((gx+1)/2)**2)*gw).sum()))
def closed(p,t):
    s=p*p+t*t; d=1-s; N=d*d+4*t*t; T=-d/t**2+N/(2*t**3)*math.atan(2*t/d) if t>0 else 8/(3*d); den=(3-s)*T-4
    c=2/den; return 3*((1-s)*T-2)/den,c,t*c*T,p*c*T/4,T,den
b,c,j,P,T,_=closed(.5,.5); print('mu=(1+i)/2: T-(5 atan 2 - 2) = %.1e ; b %.8f c %.8f j %.8f P %.8f'%(T-5*math.atan(2)+2,b,c,j,P))
rng=np.random.default_rng(3); w=0;mn=9;dm=9;n=0
while n<250:
    p,t=rng.uniform(.03,.98),rng.uniform(0,.98)
    if p*p+t*t>=.97: continue
    n+=1; b,c,j,P,T,den=closed(p,t if n%7 else 0.); t=t if n%7 else 0.; f=fam(-p,t); w=max(w,abs(b-f[0])/(1+abs(b)),abs(c-f[1])/(1+c),abs(j-f[2])/(1+abs(j)),abs(P-abs(f[3])/2)/(1+P)); mn=min(mn,f[5]); dm=min(dm,den)
print('250 random mu, |mu|<1: worst difference from the direct solution %.1e, smallest F inside %.1e, smallest denominator %.3f'%(w,mn,dm))
# Lambda=0: every root of b=0 on random rays has the same ratio
R=[]
for p in np.linspace(.02,.995,40):
    g=lambda t:closed(p,t)[0]; hi=math.sqrt(1-p*p)*(1-1e-9)
    if g(1e-3)*g(hi)<0: t=brentq(g,1e-3,hi,xtol=1e-15); b,c,j,P,_,_=closed(p,t); R.append((c/j,(1+k*k)*j*j+16*P*P,P))
R=np.array(R); print('Lambda=0: %d surfaces, P from %.4f to %.4f; Q^2/2J-kappa* worst %.1e; ellipse worst %.1e'%(len(R),R[:,2].min(),R[:,2].max(),abs(R[:,0]-k).max(),abs(R[:,1]-1).max()))
print('meeting point j %.8f c %.8f'%(1/math.sqrt(1+k*k),k/math.sqrt(1+k*k)))
