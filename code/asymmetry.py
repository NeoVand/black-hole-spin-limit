"""The polar asymmetry P = (1/8 pi) int x (E_nu^2 + B_nu^2) dA = M1/2.
1. On a round conductor in a uniform field in flat space P equals the force Q E0. On a black hole it does NOT: see flux.py (one third of it
   for a Schwarzschild horizon, zero for an extreme one). P is therefore not called a force in the Letter.
2. The one complex scalar product: <conj(alpha) beta> = 4 P - i j.
3. Horizons without spin that reach the limit: b = c = 3(1-B^2)/(2(3+B^2)), P = B/(3+B^2)."""
import numpy as np
from fam import fam
gx,gw=np.polynomial.legendre.leggauss(200); A=lambda f:(gw*f).sum()/2
for Q,E0,R in((1.3,.07,2.),(.4,-.3,1.1)): print('conductor: P %.12f, Q E0 %.12f'%(R*R*A(gx*(Q/R**2+3*E0*gx)**2)/2,Q*E0))
w=0
for B in(.1,.3,.5,.7,.9,.97):
    b,c,j,M1,d,Fm,CH=fam(B,0.); w=max(w,abs(b-1.5*(1-B*B)/(3+B*B)),abs(c-1.5*(1-B*B)/(3+B*B)),abs(abs(M1)-2*B/(3+B*B)))
    print('B %.2f: Lambda R^2 = %.5f, Q^2/R^2 = %.5f, P = %.6f, min F %.1e'%(B,b,c,abs(M1)/2,Fm))
print('closed form against the numerical solution: %.1e'%w)
rng=np.random.default_rng(1); P=np.polynomial.polynomial; e=0;big=0
for _ in range(4000):
    U=[1,0,-1]; Fp=P.polymul(U,P.polyadd([1],P.polymul(U,rng.normal(size=3)*.4))); F=P.polyval(gx,Fp)
    if F.min()<=0: continue
    F2=P.polyval(gx,P.polyder(Fp,2)); m=rng.normal(size=3)*.5; vx=F*P.polyval(gx,m); dv=P.polyval(gx,P.polyder(P.polymul(Fp,m))); ww=F*P.polyval(gx,rng.normal(size=3)*.8)
    q=(rng.normal()+1j*rng.normal())*.5; zp=P.polyadd([0,q],P.polymul(U,(rng.normal(size=3)+1j*rng.normal(size=3))*.4)); z,z1=P.polyval(gx,zp),P.polyval(gx,P.polyder(zp)); c=abs(q)**2
    r0=-F2/2-dv-(vx**2+ww**2)/F-abs(z1)**2; b=r0.min(); rho=r0-b; u=vx+1j*ww
    ip=A((u/np.sqrt(F)).conj()*(np.sqrt(F)-gx*u/np.sqrt(F)))+A((z1-q).conj()*(z+gx*z1))+A(-gx*rho)
    j=A(ww+(z.conj()*z1).imag); M1=A(gx*abs(z1)**2); e=max(e,abs(ip-(2*M1-1j*j))/(1+abs(ip))); big=max(big,(j*j+4*M1*M1+(c+b/3)**2)/(1-2*b/3)**2)
print('complex inner product = 2 M1 - i j, worst error %.1e; largest (j^2+(4P)^2+(c+b/3)^2)/(1-2b/3)^2 on random data %.3f'%(e,big))
