"""The flux bound is approached by smooth electrovacuum fields: z' = exp(i chi(x)) z0' with chi(-x) = pi - chi(x) smooth and constant for |x| > eps. |z'| is unchanged, rho = 0.
Also: 8 pi J/A of Kerr is a/r_+, not a/M."""
import numpy as np
from scipy.optimize import brentq
x=np.concatenate([np.linspace(-1,-.06,20001)[:-1],np.linspace(-.06,.06,120001),np.linspace(.06,1,20001)[1:]]); dx=np.diff(x)
integ=lambda f:np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*dx)])
def step(y): # smooth from 0 (y<=-1) to 1 (y>=1), step(y)+step(-y)=1
    e=lambda s:np.where(s>0,np.exp(-1/np.maximum(s,1e-12)),0); return e(1+y)/(e(1+y)+e(1-y))
for a,b in((0.,0.),(.6,0.),(.8,-2.),(1.2,-5.)):
    s=a*a; c0=(1-b-s*(1-b/3))/(1+s); dz=np.sqrt(c0)*(1+s)/(1-1j*a*x)**2; F=(1-x*x)/(1+s*x*x)*(1+s-b*s/3*(1-x*x)); w=a*F/(1+s*x*x)
    for eps in(.05,.005):
        fld=lambda al:np.exp(1j*(al+(np.pi-2*al)*step(x/eps)))*dz
        al=brentq(lambda t:integ(fld(t))[-1].imag,np.arctan(a)-.3,np.arctan(a)+.3) if a else 0.
        z1=fld(al) if a else np.exp(1j*np.pi*step(x/eps))*dz
        if not a: z1=z1-0
        z=integ(z1); q=z[-1]/2; z=z-q; av=lambda f:integ(f)[-1]/2; j=av(w+(z.conj()*z1).imag); p=2*av(x*abs(z1)**2); N=1-b/3+abs(q)**2; gap=1-b-abs(q)**2-(j*j+p*p)/N
        print('a=%.1f Lambda R^2=%4.1f eps=%.3f: |charge| %.1e  P %.1e  flux^2/(pi A)/bound = %.5f'%(a,b,eps,abs(q),p/4,abs(z[np.argmin(abs(x))]+0)**2/gap))
M=1.
for a in(.3,.9): r=M+np.sqrt(M*M-a*a); print('Kerr a/M=%.1f: 8 pi J/A = %.6f, a/r_+ = %.6f, a/M = %.1f'%(a,8*np.pi*a*M/(4*np.pi*(r*r+a*a)),a/r,a/M))
