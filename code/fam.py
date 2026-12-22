"""Can j^2+4M1^2 = CH hold with M1 != 0?  Equality in Bessel: P^ = alpha W^ + beta I W^, so rho = 0 and with g = -beta + i alpha
 V = g Dx/(1+g x),  z = q (x-g)/(1-g x).   Then F solves  -F''/2 = b + |z'|^2 + div V + |V|^2, linear in F, with sources b and c.
 F(1)=0, F'(1)=-2, F(-1)=0, F'(-1)=2 give two linear equations for (b,c) for each g with Re g != 0."""
import numpy as np
from scipy.integrate import solve_ivp
def fam(be,al,ts=None):
    g=-be+1j*al; hg=lambda x:abs(1+g*x)**2; he=lambda x:abs(1-g*x)**2
    G=lambda x:(g/(1+g*x)).real; dG=lambda x:-(g*g/(1+g*x)**2).real; m2=lambda x:abs(g)**2/hg(x)
    src=lambda x:abs(1-g*g)**2/he(x)**2
    # F'' = -2[ b + c src + (F G)' + F m2 ]
    def run(b,c,F0,F1,dense=False): return solve_ivp(lambda x,y:[y[1],-2*(b+c*src(x)+y[1]*G(x)+y[0]*dG(x)+y[0]*m2(x))],(1,-1),[F0,F1],rtol=1e-12,atol=1e-13,dense_output=dense,method='DOP853')
    h=run(0,0,0,-2).y[:,-1]; B=run(1,0,0,0).y[:,-1]; Cc=run(0,1,0,0).y[:,-1]
    M=np.array([[B[0],Cc[0]],[B[1],Cc[1]]]); b,c=np.linalg.solve(M,[-h[0],2-h[1]])
    s=run(b,c,0,-2,True); xs=np.linspace(-.999,.999,400); Fm=s.sol(xs)[0].min()
    gx,gw=np.polynomial.legendre.leggauss(200); F=s.sol(gx)[0]; q=np.sqrt(c) if c>=0 else np.nan
    z=q*(gx-g)/(1-g*gx); z1=q*(1-g*g)/(1-g*gx)**2; w=al*F/hg(gx); A=lambda u:(gw*u).sum()/2
    j=A(w+(z.conj()*z1).imag); M1=A(gx*abs(z1)**2); C,H=1-b-c,1-b/3+c
    return b,c,j,M1,C*H-j*j-4*M1*M1,Fm,C*H
