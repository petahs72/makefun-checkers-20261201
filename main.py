import json,os,urllib.request as U
E=os.environ["MAKEFUN_ENV_URL"];M=0xFFFFFFFF;L=[1<<i for i in range(32)];BC=int.bit_count
XY=[(2*(i%4)+(i//4&1),i//4)for i in range(32)];SQ=[chr(97+x)+str(y+1)for x,y in XY]
D=(-1,1),(1,1),(-1,-1),(1,-1)
ST=[[((y+dy)*4+(x+dx)//2,d)for d,(dx,dy)in enumerate(D)if(x+dx,y+dy)in XY]for x,y in XY];JU=[[((y+dy)*4+(x+dx)//2,(y+2*dy)*4+(x+2*dx)//2,d)for d,(dx,dy)in enumerate(D)if(x+2*dx,y+2*dy)in XY]for x,y in XY]
EV=0xF0F0F0F;OD=M^EV;K0=0x11111111;K3=0x88888888;UP=lambda p:(((p&EV&~K0)<<3)|((p&EV)<<4)|((p&OD)<<4)|((p&OD&~K3)<<5))&M;DN=lambda p:(((p&EV&~K0)>>5)|((p&EV)>>4)|((p&OD)>>4)|((p&OD&~K3)>>3))&M
PM=[[4,3,5,7,10,16,28,0][y]+2*((x in(3,4))-(x in(0,7)))for x,y in XY];PK=[14-abs(2*x-7)-abs(2*y-7)for x,y in XY];PW=[PM[(7-y)*4+(7-x)//2]for x,y in XY];SM=lambda T,b:sum(T[i]for i in BT(b))
def BT(b):
 while b:i=(b&-b).bit_length()-1;yield i;b^=L[i]
def G(bm,bk,wm,wk,t):
 mn,kg,en,md,fr=((bm,bk,wm|wk,3,15<<28),(wm,wk,bm|bk,12,15))[t];oc=bm|bk|wm|wk;cp=[];qu=[]
 def df(p,oc,en,k,pa,cm):
  for m,l,d in JU[p]:
   if(k or md>>d&1)and en&L[m]and~oc&L[l]:
    nc=cm|L[m]
    if not k and L[l]&fr:cp.append((pa+(l,),nc,1))
    else:
     n0=len(cp);df(l,oc^L[p]^L[m]^L[l],en^L[m],k,pa+(l,),nc)
     if len(cp)==n0:cp.append((pa+(l,),nc,0))
 for i in BT(mn|kg):
  df(i,oc,en,kg&L[i],(i,),0);qu+=[((i,l),0,L[l]&fr if not kg&L[i]else 0)for l,d in ST[i]if(kg&L[i]or md>>d&1)and~oc&L[l]]
 return cp or qu
def A(z,m):
 v=[*z[:4]];t=z[4];p,cm,cr=m;a=L[p[0]];o=2*t;v[o+bool(v[o+1]&a or cr)]|=L[p[-1]];v[o]&=~a;v[o+1]&=~a;v[o^2]&=~cm;v[o^3]&=~cm;return *v,1-t,0 if cm else z[5]+1,z[6]+1
def V(bm,bk,wm,wk,t,nc):
 nb,nw,kb,kw=map(BC,(bm,wm,bk,wk));mt=100*(nb-nw)+160*(kb-kw);tt=nb+nw+kb+kw;s=mt+SM(PM,bm)-SM(PW,wm)+SM(PK,bk)-SM(PK,wk)
 em=M&~(bm|bk|wm|wk);mb=(UP(bm|bk)|DN(bk))&em;mw=(DN(wm|wk)|UP(wk))&em;s+=5*(BC(mb)-BC(mw))+mt*(24-tt)//48;s=60*(kb-kw)+2*(BC(mb)-BC(mw))if nb+nw==0 and -2<kb-kw<2 else s+120*((kb and not kw+nb and nw<3)-(kw and not kb+nw and nb<3))if tt<=7 else s;return(s*(64-nc)//40 if nc>24 else s)*(1-2*t)
MT=10**5;TT={};HS=[0]*1024;KL=[(0,0)]*99;ND=0;LM=0;X=Exception
S=lambda z,m,tm,y:1<<24 if m==tm else(1000+100*BC(m[1])+300*BC(m[1]&z[3]if z[4]==0 else m[1]&z[1])if m[1]else 1<<20 if m in KL[y]else 0)+HS[m[0][0]*32+m[0][-1]]//16
def B(z,d,a,b,y):
 global ND;ND+=1;assert ND<=LM;v=G(*z[:5])
 if z[5]>=40 or z[6]>=400 and v:return 0
 if not v:return-MT+y
 if d<=0 and not v[0][1]:
  s=V(*z[:6]);return s if s>=b else max(a,s)
 k6=z[:6];en=d>0 and TT.get(k6)
 if en and en[0]>=d and(en[2]==0 or en[2]==1 and en[1]>=b):return en[1]
 v.sort(key=lambda m:-S(z,m,en and en[3],y));bs=-MT;a0=a
 for i,m in enumerate(v):
  nd=d-1+(m[1]and d<4)
  if i==0:s=-B(A(z,m),nd,-b,-a,y+1)
  else:
   s=-B(A(z,m),nd-(d>2 and i>1 and not m[1])-(i>4),-a-1,-a,y+1)
   if s>a:s=-B(A(z,m),nd,-b,-a,y+1)
  bs,b0=(s,m)if s>bs else(bs,b0);a=max(a,s)
  if a>=b:
   if not m[1]:HS[m[0][0]*32+m[0][-1]]+=d*d;KL[y]=(m,KL[y][0])
   break
 if d>0:TT[k6]=(d,bs,(bs>=b)-(bs<=a0),b0)
 return bs
def SR(z,lim):
 global ND,LM;ND=0;LM=lim;len(TT)>4e5 and TT.clear();v=G(*z[:5]);bt,bs=v[0],0
 if len(v)==1:return bt,0
 for d in range(1,48):
  try:
   w=bs;bs=B(z,d,w-50,w+50,0)
   if abs(bs-w)>=50:bs=B(z,d,-MT-1,MT+1,0)
   bt=TT[z[:6]][3]
  except X:break
 return bt,bs
def P(pos):
 f=pos.split();v=[0,0,0,0]
 for i,ch in enumerate(f[0]):v['bBwW'.find(ch)]|=L[i]*(ch!='.')
 return *v,f[1]=='w',int(f[2])
def O(p,b):return json.load(U.urlopen(U.Request(E+p,data=json.dumps(b).encode())))
BK=7600000
def MN():
 global BK;g=O("/game",{})
 while g["status"]!="done":
  while g["status"]=="your_move":
   lg=g["legal_moves"]
   try:
    if len(lg)==1:mv=lg[0]
    else:
     z=P(g["position"])+(g["plies"],);r=g["opponent_rating"];f=min(1.9,.05+r/900)*(1+.6*len(g["handicap"]))*(1+.4*(BC(z[0]|z[1]|z[2]|z[3])<11))
     m=SR(z,max(2500,min(160000,int(BK*f/((g["games"]-g["game"])*30+max(6,30-z[6]//2))))))[0];BK-=ND;mv="".join(SQ[i]for i in m[0]);mv=mv if mv in lg else lg[0]
   except X:mv=lg[0]
   g=O("/move",{"game":g["game"],"move":mv})
  g=O("/game",{})
if __name__=="__main__":MN()
