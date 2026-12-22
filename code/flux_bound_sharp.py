"""1. Any cap x>x0 and any charge: g=(1-mu x)z-q(x-mu) vanishes at the poles, |g(x0)|^2 <= (1-x0^2) gap.
2. Sharpness for P=0: extreme horizon, normal field rephased on the two halves so that the charge vanishes.
3. Kerr in Wald's weak field, no charge: flux through half of the horizon from the vector potential."""
import numpy as np
P_=np.polynomial.polynomial; rng=np.random.default_rng(9); gx,gw=np.polynomial.legendre.leggauss(160); A=lambda f:(gw*f).sum()/2; n=bad=0; big=0
while n<15000:
    U=[1,0,-1]; Fp=P_.polymul(U,P_.polyadd([1],P_.polymul(U,rng.normal(size=4)*rng.uniform(0,.5)))); F=P_.polyval(gx,Fp)
    if F.min()<=0: continue
    n+=1; F2=P_.polyval(gx,P_.polyder(Fp,2)); m=rng.normal(size=3)*.5; v=F*P_.polyval(gx,m); dv=P_.polyval(gx,P_.polyder(P_.polymul(Fp,m))); w=F*P_.polyval(gx,rng.normal(size=3)*.8)
    q=(rng.normal()+1j*rng.normal())*rng.uniform(0,.8); zp=P_.polyadd([0,q],P_.polymul(U,(rng.normal(size=4)+1j*rng.normal(size=4))*rng.uniform(0,.5))); z,z1=P_.polyval(gx,zp),P_.polyval(gx,P_.polyder(zp)); c=abs(q)**2
    b=(-F2/2-dv-(v*v+w*w)/F-abs(z1)**2).min(); N=1-b/3+c; j=A(w+(z.conj()*z1).imag); p=2*A(gx*abs(z1)**2); gap=1-b-c-(j*j+p*p)/N; mu=(p+1j*j)/N
    x0=rng.uniform(-.98,.98,20); r=abs((1-mu*x0)*P_.polyval(x0,zp)-q*(x0-mu))**2/((1-x0**2)*gap); bad+=(r>1+1e-9).sum(); big=max(big,r.max())
print('caps and charges: 300000 tests, violations %d, largest ratio %.3f'%(bad,big))
h1,hw=np.polynomial.legendre.leggauss(200); xp=(h1+1)/2
for a,b in((0,0),(.6,0),(1.,0),(.8,-2.),(1.2,-5.),(.5,.4)):
    s=a*a; c0=(1-b-s*(1-b/3))/(1+s)
    if c0<0: print('a=%.1f b=%.1f no such horizon'%(a,b)); continue
    x=np.concatenate([-xp[::-1],xp]); W=np.concatenate([hw[::-1],hw])/4; av=lambda f:(W*f).sum()
    F=(1-x*x)/(1+s*x*x)*(1+s-b*s/3*(1-x*x)); zk=lambda t:np.sqrt(c0)*(t-1j*a)/(1-1j*a*t); dz=np.sqrt(c0)*(1+s)/(1-1j*a*x)**2; r=np.sqrt(1+s); e1,e2=(1+1j*a)/r,(-1+1j*a)/r
    z0=e1*(zk(0.)+np.sqrt(c0)); z=np.where(x<0,e1*(zk(x)+np.sqrt(c0)),z0+e2*(zk(x)-zk(0.))); z1=np.where(x<0,e1,e2)*dz
    j=av(a*F/(1+s*x*x)+(z.conj()*z1).imag); p=2*av(x*abs(z1)**2); gap=1-b-(j*j+p*p)/(1-b/3); print('a=%.1f Lambda R^2=%5.1f: charge %.1e, spin %.4f, P %.1e, flux^2/(pi A) %.10f, bound %.10f'%(a,b,abs(av(z1)),j,p/4,abs(z0)**2,gap))
B,M=.01,1.
for a in(.3,.9,.99,.999):
    r=M+np.sqrt(M*M-a*a); e=a/r; Aphi=B/2*((r*r+a*a)**2/r**2+2*a*(-2*M*a/r)); Phi=2*np.pi*Aphi; Ar=4*np.pi*(r*r+a*a); j=8*np.pi*a*M/Ar
    print('Kerr a=%.3f: flux^2/(pi A) %.4e | (1-j^2)^2 B^2r^2(1+e^2)/4 %.4e '%(a,Phi**2/np.pi/Ar,(1-j*j)**2*B*B*r*r*(1+e*e)/4))
