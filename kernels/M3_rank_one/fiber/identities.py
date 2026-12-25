"""Exact algebra checks for the rank-one geometric calculations. Requires SymPy."""
from sympy import symbols, Matrix, eye, Rational, expand, rem, factor, trace, Poly
assert __debug__
checks=0
def zero(u):
    global checks
    assert factor(u)==0,factor(u)
    checks+=1
def sq(x):return x.dot(x)
def dy(x):return x*x.T
def triple():
    x=Matrix(symbols('x y'));y=Matrix(symbols('u v'));z=-(x+y)
    K=dy(x)+dy(y)+dy(z)
    zero(sq(x)**2+sq(y)**2+sq(z)**2-trace(K)**2/6-trace(K*K)/3)
    M=Matrix.hstack(x,y,z);R=M.T*M
    P=eye(3)-Matrix.ones(3)/3
    for t in R-3*P*(Matrix.diag(*R.diagonal())-trace(K)*eye(3)/3)*P-trace(K)*P/2:zero(t)
    # L has zero diagonal in the m axes.
    a,b,m,h=symbols('a b m h')
    c=Matrix([a,b]);m=Matrix([m,0]);z=-3*c-2*m
    C=-3*dy(c)-2*dy(m)-dy(z);L=Matrix([[0,h],[h,0]])
    X=c.dot(L*c);Y=c.dot(L*m)
    zero(2*trace(C*L)/3+8*X+8*Y)
    zero(3*(4*X+8*Y)+24*X-4*(m+z).dot(L*(m+z)))
    zero(sq(m)*(3*X+4*Y)+2*m.dot(z)*Y)
def four():
    A,x,y=symbols('A x y')
    labels=[A+2*x,A-2*x,-A+2*y,-A-2*y]
    G=x*x+y*y;F=x*x-y*y;V=A*A+2*G
    for n,e in enumerate([0,V,6*A*F,V*V+4*A*A*V-4*A**4+4*F*F],1):
        zero(sum(t**n for t in labels)/4-e)
    b,l,d,m=symbols('b l d m')
    A=b/2-2*l;J=-b/2-2*l
    zero(A*(m+b*d)-J*(m-b*d)-b*(m-4*l*d))
    zero((A*A-J*J)*(m-A*A-J*J)+(-2*J*d)**2-(-2*A*d)**2+4*b*l*(m-A*A-J*J-4*d*d))
def collinear():
    a,L,s,R,d0,d1,p0,p1,u,q,z,r0,r1,b,tau=symbols('a L s R d0 d1 p0 p1 u q z r0 r1 b tau')
    B=(a+1)*((a-1)**2-L)
    g=rem(p0+a*a*p1-2*a*u-4*a*s*(d0+a*a*d1),B,a)
    h=rem(2*(r0+a*a*r1-2*a*z)-b*b/4-4*s*s*a*a-4*(d0+a*a*d1)**2,B,a)
    C=Poly(g,a);H=Poly(h,a)
    zero(C.nth(2)-p1+4*s*d1)
    zero(C.nth(0)-p0-4*s*d1*(1-L))
    zero(H.nth(1)+4*z+8*L*d1*d1)
    zero(H.nth(0)-2*r0+b*b/4+4*d0*d0-4*(1-L)*d1*d1)
    zero((2*s*(-2*L*d1*d1)-R*4*s*d1)+(1-L)*4*s*d1-4*s*d1*(1-L-R-L*d1))
    zero(C.nth(1).subs(d1,0)+2*(u+2*s*d0))
    zero(H.nth(2).subs(d1,0)-2*r1+4*s*s)
    zero(tau-6*(R-(R-2*s*s))-(2+L)-(tau-12*s*s-2-L))
    zero((12*s*s+2+L)-6*s*s-(2+L)-6*s*s)
def independent():
    X,Y,R,x,y,a,v,k=symbols('X Y R x y a v k')
    # Vectors in orthonormal axes, X,Y will represent squared coordinates here.
    b2=a*a-v*v/3
    p=2*(R*a+x*x*a+2*v*x*y+3*a*y*y)-b2-4*R*x*x-(R+x*x-3*y*y)**2
    target=(1-3*y*y/x**2)*(4*x*x*(x*x-a)+v*v/3)
    zero((p-target).subs(a,R+x*x-3*y*y-v*y/x))
    q=2*(R*a+X*a+3*a*y*y-2*R*k*y)-(a*a-k*k*R/3)-4*R*X-(R+X-3*y*y)**2
    zero(q.subs(X,a-R+3*y*y-k*y)-(12*a-12*R-k*k)*(y*y-R/3))
    U,V=symbols('U V')
    h=lambda i,j:i*i-3*j*j+k*j
    zero((h(x+U,y+V)-h(x-U,y-V))/2-2*x*U+6*y*V-k*V)
    zero((h(x+U,y+V)+h(x-U,y-V))/2-h(-x,-y)-U*U+3*V*V-2*k*y)
    zero((2*x*U-6*y*V+k*V).subs(x,-U*V/(2*y))*y/V-(k*y-U*U-6*y*y))
    zero((U*U-3*V*V+2*(6*y*y+U*U))-3*(U*U+4*y*y-V*V))
    zero((6*R+2*X+U*U-2*Y-(U*U+4*Y))/2-(3*R+X-3*Y))
    # X and Y denote X_coord^2 and Y_coord^2 here. Solve the three
    # source equations, keeping the sign of the linear R term.
    from sympy import solve
    K = solve(k*y+2*R,k)[0]
    A1 = solve(K*K-12*(a-R),a)[0].subs(y**2,Y)
    XX = solve(3*R+X-3*Y-A1,X)[0]
    zero(XX-(R-3*Y)**2/(3*Y))
    delta=(-2*(R+3*Y))*(-2*(R+Y))-4*XX*Y
    zero(delta-8*R*(R+9*Y)/3)
    assert factor(XX-(R+3*Y)**2/(3*Y))==-4*R
    zero(delta.subs(R,-9*Y))
    assert all((9*i*pow(4,-1,17))%17 for i in range(1,17))
    assert all(t%17 for t in [8**2-(-6)**2,8**2-4,(-6)**2-4,1-7**2])
if __name__=='__main__':
    triple();four();collinear();independent()
    print('PASS',checks,'symbolic identities and residue conditions')
