"""1. The asymmetry P is not a force on a black hole: in a uniform field E0 the Schwarzschild horizon has E_nu = Q/R^2 + E0 x (Wald), so P = Q E0/3, not Q E0.
2. Flux through half of a horizon. With N = 1-b/3+c, D = (1-b-c)N - j^2 - (4P)^2, mu = (4P + i j)/N:  |z(0) + mu q|^2 <= D/N.
   For q = 0 the flux through the half x > 0 is Phi_E + i Phi_B = -2 pi R z(0), so |Phi|^2 <= pi A D/N.
3. The horizons that reach the limit as initial data on R x S^2: Hamiltonian constraint."""
import numpy as np
from fam import fam
P=np.polynomial.polynomial; rng=np.random.default_rng(77); gx,gw=np.polynomial.legendre.leggauss(200); A=lambda f:(gw*f).sum()/2
R,Q,E0=1.7,.8,.05; print('P/(Q E0) on a Schwarzschild horizon in a uniform field: %.6f'%(R*R*A(gx*(Q/R**2+E0*gx)**2)/2/(Q*E0)))
n=0;bad=0;best=0;bestq=0;err=0;tight=[]
while n<60000:
    U=[1,0,-1]; Fp=P.polymul(U,P.polyadd([1],P.polymul(U,rng.normal(size=rng.integers(1,5))*rng.uniform(0,.5)))); F=P.polyval(gx,Fp)
    if F.min()<=0: continue
    n+=1; F2=P.polyval(gx,P.polyder(Fp,2)); aa=rng.uniform(-1.3,1.3); h=1+aa*aa*gx**2
    # half of the samples near the extreme shape
    if n%2: s=aa*aa; bb=rng.uniform(-6,.9); F=(1-gx**2)/h*(1+s-bb*s/3*(1-gx**2)); xx=np.poly1d; F2=None
    if F.min()<=0: continue
    if F2 is None:
        e=1e-4; f=lambda t:(1-t*t)/(1+s*t*t)*(1+s-bb*s/3*(1-t*t)); F2=(-f(gx+2*e)+16*f(gx+e)-30*f(gx)+16*f(gx-e)-f(gx-2*e))/(12*e*e); v=F*aa*aa*gx/h; w=aa*F/h
        dv=(lambda k:(k(gx-2*e)-8*k(gx-e)+8*k(gx+e)-k(gx+2*e))/(12*e))(lambda t:f(t)*aa*aa*t/(1+aa*aa*t*t))
    else:
        m=rng.normal(size=3)*.5; v=F*P.polyval(gx,m); dv=P.polyval(gx,P.polyder(P.polymul(Fp,m))); w=F*P.polyval(gx,rng.normal(size=3)*.8)
    q=0 if n%4<2 else (rng.normal()+1j*rng.normal())*.5; zp=P.polyadd([0,q],P.polymul(U,(rng.normal(size=4)+1j*rng.normal(size=4))*rng.uniform(0,.5))); z,z1=P.polyval(gx,zp),P.polyval(gx,P.polyder(zp)); c=abs(q)**2
    r0=-F2/2-dv-(v*v+w*w)/F-abs(z1)**2; b=r0.min(); N=1-b/3+c; j=A(w+(z.conj()*z1).imag); p=2*A(gx*abs(z1)**2); D=(1-b-c)*N-j*j-p*p; mu=(p+1j*j)/N
    lhs=abs(P.polyval(0,zp)+mu*q)**2; bad+=lhs>D/N*(1+1e-9)+1e-9
    if q==0: best=max(best,lhs*N/D)
    else: bestq=max(bestq,lhs*N/D)
print('%d random horizons: violations %d; largest ratio of the two sides: uncharged %.3f, charged %.3f'%(n,bad,best,bestq))
for be,al in((.9,.131),(.99,.0149)): b,c,j,M1,d,Fm,CH=fam(be,al); print('mu=%.2f+%.4fi: Lambda R^2 %.4f, charge %.4f, spin %.4f, P %.5f, min F %.1e'%(be,al,b,c,j,abs(M1)/2,Fm))
