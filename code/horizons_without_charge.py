"""The figure eight: Lambda=J=Q_E=Q_B=0 with P -> 1/4. Everything computed from the metric and the field, including the Hamiltonian constraint of the cylinder."""
import numpy as np
gx,gw=np.polynomial.legendre.leggauss(4000); A=lambda f:(gw*f).sum()/2
def F(x,m): return (1-m*m)*(1-x*x)*((m*x)**3+(m*x)**2-3*(2+m*m)*m*x+6+m*m)/(2*(3+m*m)*(1-m*x)**2*(1+m*x))
vv=np.linspace(0,2*np.pi,400001); dG=np.cos(vv)+2j*np.cos(2*vv); arc=np.concatenate([[0],np.cumsum((abs(dG[1:])+abs(dG[:-1]))/2*np.diff(vv))]); Ltot=arc[-1]
print('   u    |  P (computed)  u/(3+u^2) | charge |q|   spin j     | constraint residual | min F      | <(1-x)^2|z\'|^2> <= 2-8P')
for u in (.0,.3,.6,.9,.97,.995):
    b0=1.5*(1-u*u)/(3+u*u); m2=lambda x:b0+b0*(1-u*u)**2/(1-u*x)**4; m=lambda x:np.sqrt(m2(x))
    X=(1-np.cos(np.linspace(0,np.pi,200001)))-1; M=np.concatenate([[0],np.cumsum((m(X[1:])+m(X[:-1]))/2*np.diff(X))]); L=M[-1]; sc=L/Ltot
    v=np.interp(np.interp(gx,X,M)/sc,arc,vv); z=sc*(np.sin(v)+1j*np.sin(2*v)); z1=m(gx)*(np.cos(v)+2j*np.cos(2*v))/abs(np.cos(v)+2j*np.cos(2*v))
    x=np.linspace(-.97,.97,195); e=2e-4; f=lambda t:F(t,u); d1=lambda g:(g(x-2*e)-8*g(x-e)+8*g(x+e)-g(x+2*e))/(12*e); d2=lambda g:(-g(x+2*e)+16*g(x+e)-30*g(x)+16*g(x-e)-g(x-2*e))/(12*e*e)
    psi=lambda t:1+u*t; K=-d2(f)/2; res=K-(d1(f)*u)/psi(x)-m2(x); P=A(gx*abs(z1)**2)/2
    print('%6.3f | %.10f  %.10f | %.1e   %+.1e | %.1e             | %.1e    | %.4f <= %.4f'%(u,P,u/(3+u*u),abs(A(z1)),A((z.conj()*z1).imag),abs(res).max()/abs(m2(x)).max(),f(np.linspace(-.999,.999,2001)).min(),A((1-gx)**2*abs(z1)**2),2-8*P))
