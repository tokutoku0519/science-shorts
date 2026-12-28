import sys, numpy as np, cv2
def load(p):
    b=open(p,'rb').read(); o=0; fr=[]
    while o<len(b):
        n=np.frombuffer(b,np.int32,1,o)[0]; o+=4
        a=np.frombuffer(b,np.float32,n*3,o).reshape(n,3); o+=n*12
        fr.append((a[:,:2].copy(), a[:,2].view(np.int32).copy()))
    return fr
if __name__=='__main__':
    p,Lx,Ly=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); fr=load(p)
    sc=10; tiles=[]
    for k in np.linspace(0,len(fr)-1,4).astype(int):
        im=np.zeros((int(Ly*sc),int(Lx*sc),3),np.uint8)
        for x,y in fr[k][0]: cv2.circle(im,(int(x*sc),int((Ly-y)*sc)),int(0.5*sc),(80,140,255),-1)
        cv2.putText(im,str(k),(5,20),0,0.6,(255,255,255),1); tiles.append(im)
    cv2.imwrite(sys.argv[4],np.hstack([np.pad(t,((2,2),(2,2),(0,0)),constant_values=128) for t in tiles]))
    ys=[np.percentile(f[0][:,1],98) for f in fr]; print('n',len(fr), 'top98 first/last', round(ys[0],2), round(ys[-1],2))
