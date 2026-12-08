import numpy as np
beta, sigma, kappa = 0.99, 1.0, 0.1
# RE roots: (1-p)(1-beta p) = sigma kappa p
r = np.roots([beta, -(1+beta+sigma*kappa), 1.0]); r=np.sort(r.real)
phs, phu = r[0], r[1]

def coeffs(afun, K=2**16, kmin=-4000, kmax=4):
    # a(t)=sum_k e_k t^{-k}, k = lead (k>0 future, k<=0 past)
    w = 2*np.pi*np.arange(K)/K; t=np.exp(1j*w)
    av = afun(t)
    # e_k = (1/K) sum a(t) t^{k}
    c = np.fft.fft(av)/K   # c_m = (1/K) sum a e^{-i m w} -> coefficient of t^{m}... a=sum e_k t^{-k}: c_m = e_{-m}
    ks = np.arange(kmin, kmax+1)
    e = np.array([c[(-k)%K] for k in ks]).real
    return ks, e

def winding(afun, ph, K=2**18):
    w = np.linspace(0,2*np.pi,K); v = afun(np.exp(1j*w))-ph
    return np.round((np.unwrap(np.angle(v))[-1]-np.unwrap(np.angle(v))[0])/(2*np.pi)).astype(int), np.min(np.abs(v))

def build_E(ks, e, N):
    E = np.zeros((N,N))
    for k,ek in zip(ks,e):
        if ek==0: continue
        idx = np.arange(N); j = idx+k; m=(j>=0)&(j<N)
        E[idx[m], j[m]] += ek
    return E

def solve(E, i):
    N=len(i); I=np.eye(N); Z=np.zeros((N,N))
    # x - E x - sigma E pi = -sigma i ; -kappa x + (I - beta E) pi = 0
    A = np.block([[I-E, -sigma*E],[-kappa*I, I-beta*E]])
    b = np.concatenate([-sigma*i, np.zeros(N)])
    s = np.linalg.solve(A,b); return s[:N], s[N:]

def msv_pi0(rho): return -sigma*kappa/(beta*(rho-phs)*(rho-phu))
def lim_pi0(rho,tau): # predicted limit y0 = -sum tau^{k+1} g_k, g_k = (s k/b) rho^k/(phu-rho)
    g0 = sigma*kappa/beta/(phu-rho); return -tau*g0/(1-tau*rho)
