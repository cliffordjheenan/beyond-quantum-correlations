"""Does the price depend on the guidance law? Singlet, impulse magnets (branches moving at +/-K, spreading), 60,000 Born-drawn places. Second law: before the magnets act, turn the (z1,z2) plane by an angle alpha*(theta/theta0 - 1), theta the setting difference,
theta0 that of the three equal pairs; a turn keeps the round Gaussian, so every quantum value stays. Expected before the run: correlations unchanged within sampling error 0.004; extremal class changed; alpha = 0 gives cos(pi/4)."""
import numpy as np
rng=np.random.default_rng(3); N=60000; z0=rng.normal(size=(2,N)); K=10.; T=2.; n=2000; S=[(1,1),(-1,-1),(1,-1),(-1,1)]
def out(th,turn):
    c,s=np.cos(turn),np.sin(turn); z=np.stack([c*z0[0]-s*z0[1],s*z0[0]+c*z0[1]]); W=[np.sin(th/2)**2/2 if a==b else np.cos(th/2)**2/2 for a,b in S]
    def v(z,t):
        s2=1+t*t/4; L=np.array([np.log(w)-((z[0]-a*K*t)**2+(z[1]-b*K*t)**2)/(2*s2) for w,(a,b) in zip(W,S)]); w=np.exp(L-L.max(0)); w/=w.sum(0)
        return np.array([sum(w[i]*(S[i][k]*K+(z[k]-S[i][k]*K*t)*t/4/s2) for i in range(4)) for k in(0,1)])
    for i in range(n): t=T*(i/n)**2; h=T*((i+1)/n)**2-t; z=z+h*v(z+h/2*v(z,t),t+h/2)
    return np.sign(z[0]*z[1])
th=np.pi/4; p1=out(th,0)
for deg in(0,22.5,45,90):
    p3=out(3*th,np.radians(deg)); f=np.mean((p1<0)&(p3>0)); print(f'turn {deg:4} deg: E {p1.mean():+.4f}, {p3.mean():+.4f} (quantum -0.7071, +0.7071); extremal class {f:.4f}; cost of |S| = 4: {-np.log(f):.4f} nats')
