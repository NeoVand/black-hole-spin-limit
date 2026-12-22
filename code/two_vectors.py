"""Two-vector proof on random data. R=1. V = D log psi - X with psi NOT axisymmetric, X smooth with an arbitrary meridional part.
rho := K - div V - |V|^2 - b - |z'|^2, and b is the largest number for which rho >= 0 everywhere."""
import numpy as np
P=np.polynomial.polynomial; rng=np.random.default_rng(1222)
gx,gw=np.polynomial.legendre.leggauss(90); nph=32; ph=2*np.pi*np.arange(nph)/nph
X,PH=np.meshgrid(gx,ph,indexing='ij'); W2=(gw[:,None]/2)*np.ones((1,nph))/nph; A=lambda u:(W2*u).sum()
pv=lambda p,d=0:P.polyval(X,P.polyder(p,d) if d else p)
E={k:0. for k in('|P|^2+<rho>=C','|W|^2+<x^2 rho>=H','(P,W)=j','deficit identity','|P^|^2=C','|W^|^2=H','(P^,W^)=j','(P^,IW^)=-2M1')}
bad=dict(basic=0,refined=0,strong=0); n=0; best=0; bestM=0
while n<3000:
    u=[1,0,-1]; Fp=P.polymul(u,P.polyadd([1],P.polymul(u,rng.normal(size=rng.integers(1,5))*rng.uniform(0,.6)))); F=pv(Fp)
    if F.min()<=0: continue
    n+=1; F1,F2=pv(Fp,1),pv(Fp,2); S=np.sqrt(1-X*X); am=rng.uniform(0,.5) if n%3 else 0
    p0,p1=rng.normal(size=4)*rng.uniform(0,.6),rng.normal(size=3)*am; c1,s1=np.cos(PH),np.sin(PH)
    Lx=pv(p0,1)+c1*(-X/S*pv(p1)+S*pv(p1,1)); Lph=-s1*S*pv(p1)
    Lxx=pv(p0,2)+c1*(-pv(p1)/S**3-2*X/S*pv(p1,1)+S*pv(p1,2)); Lpp=-c1*S*pv(p1)
    m=rng.normal(size=3)*rng.uniform(0,.6); wp=P.polymul(Fp,rng.normal(size=3)*rng.uniform(0,1.2)); w=pv(wp)
    Vx=F*(Lx-pv(m)); Vph=Lph+w                                   # V^x = V.Dx, and V.eta = d_phi log psi + w
    div=F1*Lx+F*Lxx+Lpp/F-(F1*pv(m)+F*pv(m,1)); V2=Vx**2/F+Vph**2/F
    q=(rng.normal()+1j*rng.normal())*rng.uniform(0,.9); zp=P.polyadd([0,q],P.polymul(u,(rng.normal(size=3)+1j*rng.normal(size=3))*rng.uniform(0,.5))); z,z1=pv(zp),pv(zp,1); c=abs(q)**2
    r0=-F2/2-div-V2-abs(z1)**2; b=r0.min(); rho=r0-b
    C,H=1-b-c,1-b/3+c; j=A(w+(z.conj()*z1).imag); M1=A(X*abs(z1)**2)
    # tangent vectors in the orthonormal frame e1 = Dx/|Dx|, e2 = eta/|eta|; quarter turn e1->e2
    V=(Vx+1j*Vph)/np.sqrt(F); Dx=np.sqrt(F)+0j; dot=lambda a,bb:A((a.conj()*bb).real)
    P1,P2,P3=V,z1-q,np.sqrt(rho); W1,Wb,W3=1j*(Dx-X*V),1j*(z+X*z1),-1j*X*np.sqrt(rho)
    ip=lambda a,bb:sum(dot(s,t) for s,t in zip(a,bb)); a=j/H; s=1+abs(C)+abs(H)+A(V2)
    def rec(k,v): E[k]=max(E[k],abs(v)/s)
    rec('|P|^2+<rho>=C',ip((P1,P2),(P1,P2))+A(rho)-C); rec('|W|^2+<x^2 rho>=H',ip((W1,Wb),(W1,Wb))+A(X*X*rho)-H); rec('(P,W)=j',ip((P1,P2),(W1,Wb))-j)
    D=(P1-a*W1,P2-a*Wb); rec('deficit identity',(C*H-j*j)/H-ip(D,D)-A((1+a*a*X*X)*rho))
    Ph,Wh=(P1,P2,P3),(W1,Wb,W3); IW=tuple(1j*t for t in Wh)
    rec('|P^|^2=C',ip(Ph,Ph)-C); rec('|W^|^2=H',ip(Wh,Wh)-H); rec('(P^,W^)=j',ip(Ph,Wh)-j); rec('(P^,IW^)=-2M1',ip(Ph,IW)+2*M1)
    g,e=A(abs(w)),A((z.conj()*z1).imag); t=1e-9*s*s
    bad['basic']+=j*j>C*H+t; bad['refined']+=j*j+4*M1*M1>C*H+t; bad['strong']+=np.hypot(g,M1)+np.hypot(e,M1)>np.sqrt(C*H)+1e-9*s
    best=max(best,(j*j+4*M1*M1)/(C*H)); bestM=max(bestM,4*M1*M1/(C*H))
print('3000 random horizons, two thirds with psi depending on phi; worst relative error')
for k,v in E.items(): print('  %-22s %.1e'%(k,v))
print('violations: without the asymmetry %d, with it %d, stronger form with |w| %d; largest (j^2+4M1^2)/CH %.3f, largest share of M1 %.3f'%(bad['basic'],bad['refined'],bad['strong'],best,bestM))
