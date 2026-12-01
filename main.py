# tiny checkers engine v1: deterministic alpha-beta + transposition table + capture quiescence, fixed 20000-node budget per move
import json as J,os,sys,urllib.request as R
U=os.environ.get("MAKEFUN_ENV_URL") or sys.exit(1)
N=20000
RC=[(i//4,(i&3)*2+(i//4&1)) for i in range(32)]
NM=[chr(97+c)+str(r+1) for r,c in RC]
IX={n:i for i,n in enumerate(NM)}
def nb(i):
 r,c=RC[i];o=[]
 for a,b in((1,-1),(1,1),(-1,-1),(-1,1)):
  x,y=r+a,c+b
  if 0<=x<8 and 0<=y<8 and not(x+y)&1:o.append(((x*4+(y-(x&1))//2),a,b))
 return o
NB=[nb(i) for i in range(32)]
JM=[]
for i in range(32):
 l=[]
 for m,a,b in NB[i]:
  for n,a2,b2 in NB[m]:
   if a2==a and b2==b:l.append((m,n,a))
 JM.append(l)
def C(b,w,k,t):
 o=b if t else w;p=w if t else b;f=1 if t else -1;r=[];m=o
 while m:
  z=m&-m;s=z.bit_length()-1;m^=z;g=(k>>s)&1;S=[(s,b,w,k,(s,),0)]
  while S:
   u,bb,ww,kk,ph,cp=S.pop();v=0
   for md,ld,dr in JM[u]:
    if g or dr==f:
     om=ww if t else bb
     if om>>md&1 and not(bb|ww)>>ld&1:
      x,y,z2=bb,ww,kk
      if t:y&=~(1<<md)
      else:x&=~(1<<md)
      if t:x&=~(1<<u);x|=1<<ld
      else:y&=~(1<<u);y|=1<<ld
      cr=not g and((t and ld//4==7)or(not t and ld//4==0))
      if cr:z2|=1<<ld;r.append((ph+(ld,),x,y,z2,cp+1))
      else:S.append((ld,x,y,z2,ph+(ld,),cp+1))
      v=1
   if cp and not v:r.append((ph,bb,ww,kk,cp))
 return r
def G(b,w,k,t):
 c=C(b,w,k,t)
 if c:return c
 o=b if t else w;f=1 if t else -1;r=[];a=b|w;m=o
 while m:
  z=m&-m;s=z.bit_length()-1;m^=z;g=(k>>s)&1
  for u,dr,dc in NB[s]:
   if(g or dr==f)and not a>>u&1:
    x,y,z2=b,w,k
    if t:x&=~(1<<s);x|=1<<u
    else:y&=~(1<<s);y|=1<<u
    if not g and((t and u//4==7)or(not t and u//4==0)):z2|=1<<u
    r.append(((s,u),x,y,z2,0))
 return r
PM=[r*7+(3-abs(c-3.5)) for r,c in RC]
PK=[(3-abs(c-3.5))*2+(3-abs(r-3.5)) for r,c in RC]
def E(b,w,k):
 s=100*((b&~k).bit_count()-(w&~k).bit_count())+250*((b&k).bit_count()-(w&k).bit_count())
 for m,T2,g in((b&~k,PM,1),(w&~k,PM,-1),(b&k,PK,1),(w&k,PK,-1)):
  while m:
   z=m&-m;q=z.bit_length()-1;m^=z;s+=g*T2[q if g>0 else 31-q]
 return s
T={};NN=[0]
def S(b,w,k,t,d,a,be):
 NN[0]+=1
 if NN[0]>N:raise StopIteration
 if d<=0:return Q(b,w,k,t,a,be)
 y=(b,w,k,t,d);e=T.get(y)
 if e:
  v,f=e
  if f==0 or(f==1 and v>=be)or(f==2 and v<=a):return v
 mv=G(b,w,k,t)
 if not mv:return -99988-d
 mv.sort(key=lambda z:(-z[4],-(z[0][-1]//4 if t else 7-z[0][-1]//4)))
 bs=-10**9;a0=a
 for _,x,y2,z2,_ in mv:
  v=-S(x,y2,z2,not t,d-1,-be,-a)
  if v>bs:bs=v
  if bs>a:a=bs
  if a>=be:break
 if len(T)>300000:T.clear()
 T[y]=(bs,0 if bs>a0 and bs<be else 1 if bs>=be else 2)
 return bs
def Q(b,w,k,t,a,be):
 NN[0]+=1
 if NN[0]>N:raise StopIteration
 v=E(b,w,k)
 if not t:v=-v
 if v>=be:return be
 if v>a:a=v
 cp=C(b,w,k,t);cp.sort(key=lambda z:-z[4])
 for _,x,y2,z2,_ in cp:
  v=-Q(x,y2,z2,not t,-be,-a)
  if v>a:a=v
  if a>=be:break
 return a
def P(p):
 s=p.split()[0];b=w=k=0
 for i,ch in enumerate(s):
  if ch=='b':b|=1<<i
  elif ch=='B':b|=1<<i;k|=1<<i
  elif ch=='w':w|=1<<i
  elif ch=='W':w|=1<<i;k|=1<<i
 return b,w,k
def M(b,w,k,t,L):
 mv=G(b,w,k,t)
 if len(mv)==1:return ''.join(NM[s] for s in mv[0][0])
 E2={tuple(IX[x[i:i+2]] for i in range(0,len(x),2)):x for x in L}
 bp=None;NN[0]=0
 for d in(2,4,6,8,10,12):
  try:
   sc=[]
   for ph,x,y,z,_ in mv:
    sc.append((-S(x,y,z,not t,d-1,-10**9,10**9),ph))
   sc.sort(key=lambda z:-z[0]);bp=sc[0][1]
  except StopIteration:break
  if NN[0]>N:break
 if bp is None or tuple(bp) not in E2:return L[0]
 return E2[tuple(bp)]
def post(p,o):
 q=R.Request(U+p,data=J.dumps(o).encode(),headers={"content-type":"application/json"})
 try:
  with R.urlopen(q) as r:return J.load(r)
 except R.HTTPError as e:sys.exit(p+" HTTP "+str(e.code))
while 1:
 g=post("/game",{})
 if g["status"]=="done":break
 t=g["colour"]=="black"
 while g["status"]=="your_move":
  b,w,k=P(g["position"]);g=post("/move",{"game":g["game"],"move":M(b,w,k,t,g["legal_moves"])})
 print("game",g["game"],g["outcome"],g["reason"],file=sys.stderr)
print("done",g.get("wins"),g.get("draws"),g.get("losses"),file=sys.stderr)
