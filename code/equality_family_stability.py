"""Independent check of the saturating data: feed F, w, z into the scalar stability inequality only. Its lowest eigenvalue must be zero,
F must be a smooth positive shape with the right poles, and 1/2 int must reproduce j, M1, b, c by plain quadrature."""
import numpy as np
from fam import fam
from scipy.integrate import solve_ivp
L=np.polynomial.legendre; gx,gw=L.leggauss(300); N=36
V=L.legvander(gx,N-1); D=np.stack([L.legval(gx,L.legder(np.eye(N)[i])) if i else 0*gx for i in range(N)],1)
print('  beta alpha |    b      c   |    j      M1   | lowest eigenvalue | (j^2+4M1^2)/CH | <|w|>, |e|     | poles F(-1), F\'(-1)')
for be,al in((.2,.6),(.5,.5),(.8,.8),(.2,1.),(.3,.45),(.5,0.),(1e-3,.55)):
    b,c,j,M1,_,_,CH=fam(be,al); g=-be+1j*al; q=np.sqrt(c)
    hg=abs(1+g*gx)**2; G=lambda x:(g/(1+g*x)).real; dG=lambda x:-(g*g/(1+g*x)**2).real; m2=lambda x:abs(g)**2/abs(1+g*x)**2; src=lambda x:abs(1-g*g)**2/abs(1-g*x)**4
    s=solve_ivp(lambda x,y:[y[1],-2*(b+c*src(x)+y[1]*G(x)+y[0]*dG(x)+y[0]*m2(x))],(1,-1),[0,-2],rtol=1e-12,atol=1e-13,dense_output=True,method='DOP853')
    F,F1=s.sol(gx); F2=-2*(b+c*src(gx)+F1*G(gx)+F*dG(gx)+F*m2(gx)); w=al*F/hg; z=q*(gx-g)/(1-g*gx); z1=q*(1-g*g)/(1-g*gx)**2
    pot=-F2/2-w*w/F-abs(z1)**2-b
    M=(D*(gw*F)[:,None]).T@D+(V*(gw*pot)[:,None]).T@V; B=(V*gw[:,None]).T@V; C=np.linalg.cholesky(B); mu=np.linalg.eigvalsh(np.linalg.solve(C,np.linalg.solve(C,M).T))[0]
    A=lambda u:(gw*u).sum()/2; e=A((z.conj()*z1).imag); j2=A(w)+e; m=A(gx*abs(z1)**2)
    print('%6.3f %5.2f | %7.4f %6.4f | %7.4f %7.4f | %+.1e         | %.12f | %.4f %.4f | %+.0e %.8f'%(be,al,b,c,j2,m,mu,(j2**2+4*m*m)/((1-b-c)*(1-b/3+c)),A(abs(w)),abs(e),s.y[0,-1],s.y[1,-1]))
