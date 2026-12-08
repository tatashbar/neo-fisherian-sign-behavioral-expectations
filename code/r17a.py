# Round 9: hand lemmas T1-T4, Gamma, S1, then Lemma M (slack form of (F), on all of (0,1]) on what is left.
import numpy as np, sys, os, r16a
NOM=os.environ.get('NOM')=='1'
from r15a import WMAX
def certM(t1,t2,w1,w2):
    ok,Nlo,Nhi,okN,al,ga=r16a.certifyN(t1,t2,w1,w2)
    n=len(t1); okH=np.ones(n,bool); okHM=np.ones(n,bool)
    for N in range(max(1,Nlo.min()),Nhi.max()+1):
        sel=(Nlo<=N)&(N<=Nhi)
        gT=okN[N][1] if N in okN else np.zeros(n,bool)
        if N==1: gT=np.ones(n,bool)                      # Corollary S1
        if os.environ.get('NOG')!='1': gT=gT|r16a.gamma_ok(al,ga,N)   # Lemma Gamma
        if N>=2: gT=gT|r16a.lemmaB2_ok(t1,t2,w1,w2,N)   # Lemma B (closed form)
        okH&=~sel|gT
        need=np.where(sel&~gT)[0]
        gM=np.zeros(n,bool)
        if len(need) and not NOM:
            gM[need]=r16a.lemmaM2_ok(t1[need],t2[need],w1[need],w2[need],int(N),nr=128,M=20,whole_box=False)
        okHM&=~sel|gT|gM
    good=(Nhi<80)&((Nhi-Nlo)<=2)
    okH&=good; okHM&=good
    return okH, okHM&~okH
def run(th0,th1,nth,nw,maxdepth):
    T=np.linspace(th0,th1,nth+1); W=np.linspace(0.0,WMAX,nw+1)
    t1,w1=np.meshgrid(T[:-1],W[:-1],indexing='ij'); t2,w2=np.meshgrid(T[1:],W[1:],indexing='ij')
    boxes=np.stack([t1.ravel(),t2.ravel(),w1.ravel(),w2.ravel()],1); tot=(th1-th0)*WMAX
    aH=aM=0.
    for d in range(maxdepth+1):
        okH,okM=certM(*boxes.T)
        ar=(boxes[:,1]-boxes[:,0])*(boxes[:,3]-boxes[:,2])
        aH+=ar[okH].sum(); aM+=ar[okM].sum()
        boxes=boxes[~(okH|okM)]
        print('  depth',d,'left',len(boxes),'hand %.5f lemmaM %.5f'%(aH/tot,aM/tot),flush=True)
        if d==maxdepth or len(boxes)==0: break
        tm=(boxes[:,0]+boxes[:,1])/2; wm=(boxes[:,2]+boxes[:,3])/2; b=boxes
        boxes=np.concatenate([np.stack([b[:,0],tm,b[:,2],wm],1),np.stack([tm,b[:,1],b[:,2],wm],1),
                              np.stack([b[:,0],tm,wm,b[:,3]],1),np.stack([tm,b[:,1],wm,b[:,3]],1)])
    ld=os.environ.get('LEFTDIR','r18'); os.makedirs(ld,exist_ok=True)   # folder for the boxes left over
    np.save(ld+'/left_%s.npy'%th0,boxes)
    print('theta %.4f-%.4f: hand %.4f + Lemma M %.4f = %.5f; left %.5f'%(th0,th1,aH/tot,aM/tot,(aH+aM)/tot,1-(aH+aM)/tot),flush=True)
if __name__=='__main__':
    run(float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))
