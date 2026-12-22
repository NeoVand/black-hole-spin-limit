"""<(1-x)^2|z'|^2> <= 2-8P at Lambda=0 on random stable data (rho >= 0, b shifted into rho), and the energy away from the pole."""
import numpy as np
P_=np.polynomial.polynomial; rng=np.random.default_rng(6); gx,gw=np.polynomial.legendre.leggauss(160); A=lambda f:(gw*f).sum()/2; n=bad=0; big=0
while n<20000:
    U=[1,0,-1]; Fp=P_.polymul(U,P_.polyadd([1],P_.polymul(U,rng.normal(size=4)*rng.uniform(0,.6)))); F=P_.polyval(gx,Fp)
    if F.min()<=0: continue
    F2=P_.polyval(gx,P_.polyder(Fp,2)); m=rng.normal(size=4)*.6; v=F*P_.polyval(gx,m); dv=P_.polyval(gx,P_.polyder(P_.polymul(Fp,m))); w=F*P_.polyval(gx,rng.normal(size=3)*rng.uniform(0,.8))
    S=-F2/2-dv-(v*v+w*w)/F
    if S.min()<=0: continue
    n+=1; e=S*rng.uniform(.3,1)*(1 if n%2 else rng.uniform(0,1,size=S.size)); p=A(gx*e)/2; bad+=A((1-gx)**2*e)>2-8*p+1e-9; big=max(big,p)
print('20000 random stable surfaces at Lambda=0: violations %d, largest P %.4f'%(bad,big))
