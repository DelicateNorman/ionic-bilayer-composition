"""Diagnostic, not needed for the certificate. NumPy, SciPy, Python 3."""
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import roots_legendre

if not __debug__:
    raise RuntimeError("run without -O")
sg=np.array([[1.],[-1.]])
m=np.array([[1.],[4.]])
t,w=roots_legendre(160)
t=(1+t)/2
w=w/2
k=1-t*t
def G(z):
    return 16/3*np.log1p(.75*np.expm1(z))-4*z
def cell(e,logs,full):
    A,B=np.exp(logs)
    x=brentq(lambda x:G(x)-G(x-e)-A+B,0,e,xtol=1e-15)
    T=G(x)-A
    assert T>0
    X=np.array([[x],[e-x]])
    target=np.array([[A],[B]])+T*t*t
    q=np.sqrt(2*target)
    def vals(z):
        c=1/(1+3*np.exp(z))
        return sg*(.25-c)*16/3,c*(1-c)*16/3
    for _ in range(8):
        q-=(G(sg*q)-target)/vals(sg*q)[0]
    z=sg*q
    g,gp=vals(z)
    gx,gpx=vals(sg*X)
    L=sg*m*(27*np.exp(z)+6-np.exp(-z))/64
    Lp=m*(27*np.exp(z)+np.exp(-z))/64
    theta=np.stack([sg*gx+np.zeros_like(k),-k+np.zeros_like(g)])
    d=(1/g)@w
    d0=d.sum()
    f=d[1]/d0
    J=(L@w).sum()
    DJ=(theta*Lp/g)@w
    Dd=-(theta*gp/g**3)@w
    prices=np.linalg.solve(Dd,-DJ.sum(axis=1))
    res=J+prices@d
    if not full:
        return f,res
    Lpp=sg*m*(27*np.exp(z)-np.exp(-z))/64
    gpp=sg*(2/(1+3*np.exp(z))-1)*gp
    H2=(Lpp*g-Lp*gp)/g**3+prices[:,None]*(3*gp*gp-g*gpp)/g**5
    H=np.einsum('aik,bik,ik,k->ab',theta,theta,H2,w)
    H[0,0]+=np.sum(gpx.ravel()*(DJ+prices*Dd)[0]/(sg*gx).ravel())
    grad=(Dd[:,1]-f*Dd.sum(axis=1))/d0
    curvature=1/(d0*grad@np.linalg.solve(H,grad))
    assert grad[0]>0 and min(prices)>0 and prices@[1.6,2.1]<1
    assert min(np.linalg.eigvalsh(H))>0
    return 1+3*f+J/d0,3+prices[0]-prices[1],curvature,2*np.sqrt(2*T)*d0
def solve(e,f,start):
    z=least_squares(lambda logs:np.subtract(cell(e,logs,False),(f,0)),start,
                    bounds=(-21,-.9),gtol=1e-13,xtol=1e-13,ftol=1e-13)
    assert max(abs(z.fun))<2e-10,(e,f,z.x,z.fun)
    return np.array(cell(e,z.x,True)),z.x
print('e fraction value slope curvature period; finite-difference errors (value to slope, slope to curvature)')
for e in [np.log(4),2.,2.6]:
    for f in [.3,.5,.7]:
        point,logs=solve(e,f,[-6*(1-f),-6*f] if f==.5 else [-10*(1-f),-10*f])
        h=.0001
        delta=(solve(e,f+h,logs)[0]-solve(e,f-h,logs)[0])/(2*h)
        error=abs(delta[:2]-point[1:3])
        print(e,f,*point,*error,flush=True)
        assert point[2]>0 and max(error)<2e-5
print("PASS")
