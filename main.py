import json,os
from math import*
I="insufficient_data";P='spike_recovery';R='sustained_rise'
def med(a):
 a=sorted(a);n=len(a);h=n//2;return a[h] if n%2 else (a[h-1]+a[h])/2
def mad(a,m=None):
 if m==None:m=med(a)
 return med([abs(x-m) for x in a])
def D(a):return 1.4826*mad([a[i+1]-a[i] for i in range(len(a)-1)])/sqrt(2)
def da(t,z):
 n=len(t);zs=sorted(z);lo=0;bg=.9
 for i in range(1,int(.6*n)+1):
  g=zs[i]-zs[i-1]
  if g>bg:bg=g;lo=i
 ms=zs[lo:];best=(0,ms[0]);j=0
 for i in range(len(ms)):
  while ms[i]-ms[j]>.4:j+=1
  if i-j+1>best[0]:best=(i-j+1,ms[(j+i)//2])
 L=best[1];thr=L-log(6);cd=[zi<thr for zi in z]
 if sum(cd)<=3:return[True]*n
 fa=next((i for i in range(n) if not cd[i]),n)
 if fa:
  ez=sorted((z[i],i) for i in range(fa));cl=[[ez[0]]]
  for k in range(1,len(ez)):
   if ez[k][0]-ez[k-1][0]>=.35:cl.append([])
   cl[-1].append(ez[k])
  for c in cl:
   ix=[i for _,i in c]
   if len(ix)>=6 and t[ix[-1]]-t[ix[0]]>=10 and med([z[i] for i in ix])>L-log(12):
    for i in ix:cd[i]=False
 sw=sum(1 for i in range(1,n) if cd[i]!=cd[i-1])
 if sw>=8 and sum(cd)>=10:
  runs=sum(1 for i in range(n) if cd[i] and (i==0 or not cd[i-1]));cz=sorted(z[i] for i in range(n) if cd[i]);q=len(cz);iqr=cz[3*q//4]-cz[q//4]
  if runs>=6 and iqr<.5 and med(cz)>L-log(12):return[True]*n
 return[not c for c in cd]
def dg(z):
 n=len(z);kp=[True]*n
 for _ in range(2):
  ix=[i for i in range(n) if kp[i]];m=len(ix);nk=kp[:]
  for pos,i in enumerate(ix):
   nb=[z[ix[k]] for k in range(max(0,pos-3),min(m,pos+4)) if k!=pos]
   if len(nb)<3:continue
   if max(nb)-min(nb)<.55 and abs(z[i]-med(nb))>1.1:nk[i]=False
  if nk==kp:break
  kp=nk
 return kp
def mb(t,z):
 sp=t[-1]-t[0];w=max(2.5,sp/55);minc=8
 while True:
  bn=[];cu=[];sa=t[0]
  for i in range(len(t)):
   if cu and t[i]-sa>=w and len(cu)>=minc:bn.append(cu);cu=[];sa=t[i]
   cu.append(i)
  if cu:bn.append(cu)
  if len(bn)>1 and len(bn[-1])<5:bn[-2]+=bn[-1];bn.pop()
  if len(bn)>=6 or minc<=5:break
  minc-=2
 out=[]
 for b in bn:
  zz=[z[i] for i in b];tt=[t[i] for i in b];zs=sorted(zz);nn=len(zs);p=.6*(nn-1);i=int(p);f=p-i;lvl=zs[i]*(1-f)+zs[min(i+1,nn-1)]*f
  for k in range(nn-1,0,-1):
   if zs[k]-zs[k-1]>=.4 and nn-k>=max(2,.25*nn):lvl=med(zs[k:]);break
  lb=len(b);out.append((med(tt),lvl,min(lb,10),tt[0],tt[-1],lb))
 return out
def W(xs,ys,ws,bs):
 k=len(bs);n=len(xs);X=[[f(x) for f in bs] for x in xs];w=list(ws)
 for it in range(3):
  M=[[0]*(k+1) for _ in range(k)]
  for r in range(n):
   Xr=X[r];wr=w[r];yr=ys[r]
   for a in range(k):
    Ma=M[a];Xa=Xr[a];Ma[k]+=wr*Xa*yr
    for c in range(k):Ma[c]+=wr*Xa*Xr[c]
  ok=True
  for c in range(k):
   piv=max(range(c,k),key=lambda r:abs(M[r][c]))
   if abs(M[piv][c])<1e-12:ok=False;break
   M[c],M[piv]=M[piv],M[c];Mc=M[c]
   for r in range(k):
    if r!=c:
     Mr=M[r];f=Mr[c]/Mc[c]
     for cc in range(c,k+1):Mr[cc]-=f*Mc[cc]
  if not ok:return None,inf
  cf=[M[i][k]/M[i][i] for i in range(k)];re_=[ys[r]-sum(cf[a]*X[r][a] for a in range(k)) for r in range(n)];s=1.4826*mad(re_)+1e-6;w=[ws[r]*min(1,2*s/max(abs(re_[r]),1e-9)) for r in range(n)]
 q=2*s;sse=sum(ws[r]*(re_[r]**2 if abs(re_[r])<=q else 2*q*abs(re_[r])-q*q) for r in range(n))
 return cf,sse
def B(sse,np_,k,ws2):return np_*log(max(sse,1e-12)/ws2)+k*log(max(np_,3))
def fm(bn):
 xs=[b[0] for b in bn];ys=[b[1] for b in bn];ws=[b[2] for b in bn];n=len(xs);ws2=sum(ws)
 c0,s0=W(xs,ys,ws,[lambda x:1]);cn=B(s0,n,1,ws2);best=None
 for bi in range(1,n):
  tau=(xs[bi-1]+xs[bi])/2
  for w in (0,3,7,14,28):
   sf=lambda x,tau=tau,w=w:(1 if x>=tau else 0) if w==0 else min(1,max(0,(x-tau)/w));c,s=W(xs,ys,ws,[lambda x:1,sf,lambda x,tau=tau,w=w:max(0,x-tau-w)])
   if c==None or c[1]<0:continue
   vl=B(s,n,4,ws2)
   if best==None or vl<best[0]:best=(vl,c,(tau,w))
 tr=best;pw=[0];py=[0];pyy=[0]
 for r in range(n):pw.append(pw[-1]+ws[r]);py.append(py[-1]+ws[r]*ys[r]);pyy.append(pyy[-1]+ws[r]*ys[r]*ys[r])
 ss=lambda a,b:(pyy[b]-pyy[a])-(s:=py[b]-py[a])*s/(pw[b]-pw[a])
 cs=sorted((ss(0,i1)+ss(i1,i2)+ss(i2,n),i1,i2) for i1 in range(1,n-1) for i2 in range(i1+1,n));best=None
 for _,i1,i2 in cs[:6]:
  t1=(xs[i1-1]+xs[i1])/2;t2=(xs[i2-1]+xs[i2])/2;c,s=W(xs,ys,ws,[lambda x:1,lambda x,t1=t1,t2=t2:1 if t1<=x<t2 else 0,lambda x,t2=t2:1 if x>=t2 else 0])
  if c==None:continue
  vl=B(s,n,5,ws2)
  if best==None or vl<best[0]:best=(vl,c,(t1,t2))
 return cn,tr,best
def DS(t,z):
 if len(t)>400:
  s=len(t)/400;ix=sorted(set(int(i*s) for i in range(400))|{len(t)-1});return[t[i] for i in ix],[z[i] for i in ix]
 return t,z
def HB(tau):return[lambda x:1,lambda x,tau=tau:max(0,x-tau),lambda x,tau=tau:max(0,x-tau)**2]
def rr(t,z,t0,bn=None):
 if bn and len(bn)>=5:
  xs=[b[0] for b in bn];ys=[b[1] for b in bn];ws=[b[2] for b in bn];re_=[]
  for i in range(1,len(xs)):
   tau=(xs[i-1]+xs[i])/2;c,s=W(xs,ys,ws,HB(tau))
   if c==None or c[1]<0 or c[2]<-5e-4:continue
   re_.append((s,tau))
  th=min(re_)[1] if re_ else t0
 else:th=t0
 t,z=DS(t,z);n=len(t)
 if not bn:
  re_=[]
  for tau in [(t[i-1]+t[i])/2 for i in range(1,n)]:
   c,s=W(t,z,[1]*n,HB(tau))
   if c==None or c[1]<0 or c[2]<-5e-4:continue
   re_.append((s,tau))
  if re_:th=min(re_)[1]
 pr=[z[i] for i in range(n) if th-20<=t[i]<=th+3]
 if len(pr)<3:pr=[z[i] for i in range(n) if t[i]<th]
 if not pr:return th
 ba=med(pr);se=[i for i in range(n) if th+5<=t[i]<=th+75 and z[i]>ba+.15]
 if len(se)>=5:
  tt=[t[i] for i in se];zz=[z[i] for i in se];c,s=W(tt,zz,[1]*len(tt),[lambda x:1,lambda x:x,lambda x:x*x])
  if c:
   a,b,d=c[0]-ba,c[1],c[2];rts=[]
   if abs(d)<1e-9:
    if b>1e-9:rts=[-a/b]
   else:
    dc=b*b-4*d*a
    if dc>=0:rts=[(-b-sqrt(dc))/(2*d),(-b+sqrt(dc))/(2*d)]
   rts=[r for r in rts if th-10<=r<=th+30]
   if rts:return max(rts)
 return th
def ro(t,z,kind,t0,ex=None):
 t,z=DS(t,z);n=len(t);cd=[t0]
 for i in range(1,n):
  mm=(t[i-1]+t[i])/2
  if abs(mm-t0)<=12:cd.append(mm)
 if len(cd)>80:q=len(cd)-1;cd=[cd[int(i*q/79)] for i in range(80)]
 best=(inf,t0)
 for tau in cd:
  if sum(x<tau for x in t)<3 or sum(x>=tau for x in t)<3:continue
  if kind=='spike':c,s=W(t,z,[1]*n,[lambda x:1,lambda x,tau=tau,t2=ex:1 if tau<=x<t2 else 0,lambda x,t2=ex:1 if x>=t2 else 0])
  else:c,s=W(t,z,[1]*n,[lambda x:1,lambda x,tau=tau:1 if x>=tau else 0])
  if s<best[0]:best=(s,tau)
 return best[1]
def S(t,v):
 n=len(t)
 if n==0:return(I,None)
 z=[log(max(y,1e-12)) for y in v];ac=da(t,z);ai=[i for i in range(n) if ac[i]]
 if len(ai)<15:return(I,None)
 ta=[t[i] for i in ai];za=[z[i] for i in ai]
 if ta[-1]-ta[0]<14:return(I,None)
 kp=dg(za);t2=[x for x,k in zip(ta,kp) if k];z2=[x for x,k in zip(za,kp) if k];m=len(t2);dr=set()
 for i in range(1,m):
  if t2[i]-t2[i-1]>=5:
   pr=[z2[k] for k in range(i) if t2[k]>=t2[i-1]-20]
   if len(pr)<3:continue
   ba=med(pr);j=i
   while j<m and t2[j]-t2[i]<=4 and z2[j]>ba+.25:j+=1
   g=list(range(i,j))
   if 1<=len(g)<=6 and j<m and z2[j]<=ba+.25:
    if len(g)==1 or z2[g[0]]>=z2[g[-1]]-.05:dr.update(g)
 if dr:t2=[x for i,x in enumerate(t2) if i not in dr];z2=[x for i,x in enumerate(z2) if i not in dr]
 if len(t2)<10:t2,z2=ta,za
 m=len(t2);bn=mb(t2,z2)
 if len(bn)<4:return("no_change",None)
 F=fm(bn);b0=F[0];ys=[b[1] for b in bn];sb=D(ys);sr=D(z2) if m>2 else sb;sig=max(min(sb,sr),.015);me=min(max(.16,3*sig),.45);ch=None;cd=[]
 if F[1]:
  vl,c,(tau,w)=F[1];ps=max(bn[-1][0]-tau-w,0);ef=c[1]+c[2]*ps;er=c[2]*ps
  if ef>=me and c[1]>-.05:
   if er>max(.12,.22*ef) and ps>=5:cd.append((R,vl,ef,tau,w))
   elif ps>=7 or w<=14:cd.append(('step_stable',vl,ef,tau,w))
   else:cd.append((R,vl,ef,tau,w))
 if F[2]:vl,c,(s1,s3)=F[2];cd.append((P,vl,c[1],s1,(s3,c[2])))
 cd=[c for c in cd if c[2]>=me];c2=[]
 for c in cd:
  if c[0]==P:
   s2,rc=c[4]
   if abs(rc)>.55*c[2]:continue
   po=[x for x in t2 if x>=s2]
   if len(po)<4 or (po and po[-1]-po[0]<5):continue
   el=[x for x in t2 if c[3]<=x<s2]
   if len(el)<3 or (el and el[-1]-el[0]<2):continue
  c2.append(c)
 cd=c2
 if cd:
  cd.sort(key=lambda c:c[1]);best=cd[0];sk=[c for c in cd if c[0]==P]
  if sk and best[0]!=P and sk[0][1]<=best[1]+3.5:best=sk[0]
  if b0-best[1]>=4 or (best[2]>=6*sig and b0-best[1]>=2):ch=best
 if ch:
  lb,vl,ef,tau,ex=ch;bp=med([y for x,y in zip(t2,z2) if x<tau]) if any(x<tau for x in t2) else z2[0];ei=[i for i in range(m) if t2[i]>=tau and z2[i]>bp+ef/2]
  if 2<=len(ei)<=5 and lb!=P:
   fe=t2[ei[0]];pa=[x for x in ta if x<fe]
   if pa:
    mid=(pa[-1]+fe)/2
    if ta[-1]-mid<7:return(I,None)
  pr=[x for x in ta if x<tau];po=[x for x in ta if x>=tau]
  if len(pr)>=6 and pr[-1]-pr[0]>=10 and len(po)>=7 and po[-1]-po[0]>=14:
   if lb==P:on=ro(t2,z2,'spike',tau,ex[0])
   elif lb==R:on=rr(t2,z2,tau,bn)
   else:on=ro(t2,z2,'step',tau)-.3*(ex if isinstance(ex,(int,float)) else 0)
   on=min(max(on,t[0]),t[-1]);return(lb,on)
 ba=med(z2[:max(5,m-5)]);sg=D(z2)+1e-6;te=ba+max(.35,5*sg);k=0
 for i in range(m-1,-1,-1):
  if z2[i]>te:k+=1
  else:break
 if 2<=k<=5:
  fe=t2[m-k];pt=t2[m-k-1] if m-k-1>=0 else t2[0];mid=(pt+fe)/2
  if ta[-1]-mid<7:
   gap=fe-pt;tail=z2[m-k:];dc=all(tail[i]>=tail[i+1]-.05 for i in range(k-1)) and tail[0]-tail[-1]>.3
   if not (gap>=5 and dc):return(I,None)
 return("no_change",None)
def mn():
 E=os.environ.get;J=os.path.join;I=E("MAKEFUN_INPUT_DIR","/input");O=E("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=True);fs=sorted(f for f in os.listdir(I) if f.endswith(".in")) if os.path.isdir(I) else []
 for f in fs:
  d=json.load(open(J(I,f)));lb,on=S(d["timestamps"],d["values"]);open(J(O,f[:-3]+".out"),"w").write(json.dumps({"label":lb,"onset_time":on})+"\n")
if __name__=="__main__":mn()
