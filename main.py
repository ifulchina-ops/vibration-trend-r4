import json,os,sys
from math import log,sqrt
R,L,X,N,S,T=range,len,max,min,sum,sorted
def med(a):
 s=T(a);n=L(s);return s[n//2]if n%2 else(s[n//2-1]+s[n//2])/2 if n else 0.
def qt(a,q):
 s=T(a);n=L(s)
 if n<2:return s[0]if n else 0.
 p=q*(n-1);i=int(p);return s[i]+(s[N(i+1,n-1)]-s[i])*(p-i)
def mad(a):
 m=med(a);return 1.4826*med([abs(x-m)for x in a])
def smed(y,w):
 n=L(y);h=w//2
 if w==3 and n>2:return[med(y[:2])]+[y[i-1]+y[i]+y[i+1]-N(y[i-1],y[i],y[i+1])-X(y[i-1],y[i],y[i+1])for i in R(1,n-1)]+[med(y[n-2:])]
 if w==5 and n>4:return[med(y[:3]),med(y[:4])]+[T((y[i-2],y[i-1],y[i],y[i+1],y[i+2]))[2]for i in R(2,n-2)]+[med(y[n-4:]),med(y[n-3:])]
 return[med(y[X(0,i-h):N(n,i+h+1)])for i in R(n)]
def hub(r,c):
 a=abs(r);return.5*r*r if a<=c else c*(a-.5*c)
def hs(a,Lv,c):return S(hub(x-Lv,c)for x in a)
def Rr(l,o=None):return{"label":l,"onset_time":o}
def split(t,v):
 n=L(v);lg=[log(X(x,1e-9))for x in v];y=T(lg);lr=log(X(qt(v,.9),1e-9));bg=.45;thr=None;gap=0.
 for j in R(n-1):
  g=y[j+1]-y[j]
  if g<bg or(j+1<3 and not(j+1==2 and g>=2.5)):continue
  m=j+1;lm=y[m//2]if m%2 else(y[m//2-1]+y[m//2])/2
  if lm>lr-.6 or y[j]>lr-.531:continue
  bg=g;gap=g;thr=(y[j]+y[j+1])/2
 fb=False
 if thr==None:
  r75=qt(v,.75);low=T(x for x in v if x<r75/3)
  if not low:return[0]*n
  fl=qt(low,.02)or low[0]
  if fl*2.2>=r75/2:return[0]*n
  thr=log(fl*2.2);fb=True
 ina=[1 if x<thr else 0 for x in lg];ai=[i for i in R(n)if not ina[i]];ii=[i for i in R(n)if ina[i]]
 if not ii or not ai:return[0]*n
 a8=ai[N(8,L(ai)-1)];iip=[i for i in ii if i<a8]
 if L(iip)>=6 and t[iip[-1]]-t[iip[0]]>=10:
  ais=[i for i in ai if i>iip[-1]]
  if L(ais)>=15 and t[ais[-1]]-t[ais[0]]>=14:
   md=med([lg[i]for i in ais])-med([lg[i]for i in iip])
   if md<2.1:
    dr=(L(iip)/X(t[iip[-1]]-t[iip[0]],1e-9))/(L(ais)/X(t[ais[-1]]-t[iip[-1]],1e-9));iq=qt([lg[i]for i in iip],.75)-qt([lg[i]for i in iip],.25)
    if(md<1.75 and.6<dr<1.6 and t[iip[-1]]-t[0]>.25*(t[-1]-t[0]))or(dr>.52 and iq>.35 and md<1.6):
     for i in iip:ina[i]=0
     return ina
   else:return ina
 il=[lg[i]for i in ii];al=[lg[i]for i in ai];iqr=qt(il,.75)-qt(il,.25);runs=0;rl=0
 for i in R(n):
  if ina[i]:rl+=1
  elif rl:runs+=rl>=2;rl=0
 runs+=rl>=2
 if qt(al,.05)-med(il)<1.:return[0]*n
 if not fb and gap<.8 and not(iqr<=.2 and runs<=2):return[0]*n
 return ina
def trans(t,y,sig):
 n=L(y);drop=set()
 for i in R(1,n):
  if t[i]-t[i-1]<4:continue
  j=i
  while j<n and t[j]-t[i]<=4:j+=1
  if j-i<2 or j>=n:continue
  pre=med(y[X(0,i-6):i]);aft=med(y[j:j+6]);st=S(1 for q in R(i,j)if y[q]-pre>X(3*sig,.35))
  if y[i]-pre>X(3*sig,.12)and y[i]-y[j-1]>2*sig and abs(aft-pre)<X(2.5*sig,.10)and st<3:drop.update(R(i,j))
 return drop
def conf(ct,o):
 pre=[x for x in ct if x<o];post=[x for x in ct if x>=o]
 return L(pre)>=6 and L(post)>=7 and pre[-1]-pre[0]>=10 and post[-1]-post[0]>=14
def bo(sm,lev,sr):
 cn=L(sm);bb=lev+X(2*sr,.08);bh=lev+X(3.5*sr,.15);bl=lev+X(1.5*sr,.05);nb=0;lend=-1;lstart=-1;i=0
 while i<cn:
  if sm[i]>bb:
   j=i;pk=sm[i]
   while j<cn and sm[j]>bl:pk=X(pk,sm[j]);j+=1
   if pk>bh and j-i>=2:nb+=1;lend=j-1;lstart=i
   i=j
  else:i+=1
 return nb,lend,lstart
def classify(t_all,v_all):
 n_all=L(t_all)
 if n_all==0:return Rr("insufficient_data")
 ina=split(t_all,v_all);act=[i for i in R(n_all)if not ina[i]]
 if L(act)<15:return Rr("insufficient_data")
 t=[t_all[i]for i in act];v=[v_all[i]for i in act]
 if t[-1]-t[0]<14:return Rr("insufficient_data")
 y=[log(X(x,1e-9))for x in v];n=L(y);sig=X(mad([y[i+1]-y[i]for i in R(n-1)])/sqrt(2),.02);gl=[0]*n
 for i in R(1,n-1):
  if(y[i]-y[i-1]>.8 and y[i]-y[i+1]>.8)or(y[i]-y[i-1]<-.8 and y[i]-y[i+1]<-.8):gl[i]=1
 drop=trans(t,y,sig);keep=[i for i in R(n)if not gl[i]and i not in drop]
 if L(keep)<10:keep=[i for i in R(n)if not gl[i]]
 if L(keep)<8:return Rr("insufficient_data")
 ct=[t[i]for i in keep];cy=[y[i]for i in keep];cn=L(cy);s5=smed(cy,5);s3=smed(cy,3)
 def lqa(i):return qt(cy[X(0,i-12):N(cn,i+13)],.25)
 def lqw(a,b):return[lqa(i)for i in R(X(0,a),N(cn,b))]
 sr=X(mad([cy[i]-s5[i]for i in R(cn)]),sig,.02)
 def se(a,b):return 1.5*sr*sqrt(1/X(a,1)+1/X(b,1))
 stride=cn//1200+1 if cn>1200 else 1;im=list(R(0,cn,stride))
 if im[-1]!=cn-1:im.append(cn-1)
 tt=[ct[i]for i in im];yy=[cy[i]for i in im];m=L(yy);lqt=[lqa(i)for i in im]
 if m<10:return Rr("insufficient_data")
 sy=[0.];syy=[0.]
 for i in R(m):sy.append(sy[-1]+yy[i]);syy.append(syy[-1]+yy[i]*yy[i])
 def ssec(a,b):
  s=sy[b]-sy[a];return syy[b]-syy[a]-s*s/(b-a)
 ks=N(R(4,m-4),key=lambda k:ssec(0,k)+ssec(k,m));K=im[ks];lv1=med(cy[:K]);lv2=med(cy[K:]);de=lv2-lv1;sf=de>X(4*se(K,cn-K),.12)
 tm=(ct[0]+ct[-1])/2;fh=[cy[i]for i in R(cn)if ct[i]<tm];sh=[cy[i]for i in R(cn)if ct[i]>=tm];q25s=qt(sh,.25)-qt(fh,.25);nb,lend,lstart=bo(s5,qt(cy,.25),sr);q75s=qt(sh,.75)-qt(fh,.75)
 vt=q25s<X(2*se(L(fh),L(sh)),.11)and(nb>=3 or(nb>=2 and lend<cn-3))
 if not vt and nb>=2 and q75s<X(2*se(L(fh),L(sh)),.10):
  sq=[0.];sqq=[0.]
  for i in R(m):sq.append(sq[-1]+lqt[i]);sqq.append(sqq[-1]+lqt[i]*lqt[i])
  def ssecq(a,b):
   s=sq[b]-sq[a];return sqq[b]-sqq[a]-s*s/(b-a)
  Kq=im[N(R(4,m-4),key=lambda k:ssecq(0,k)+ssecq(k,m))];qk=N(qt(cy[Kq:],.25)-qt(cy[:Kq],.25),qt(cy[Kq:],.75)-qt(cy[:Kq],.75))
  if qk<X(2.5*se(Kq,cn-Kq),.20):vt=True
 def q13(k1):
  st=X(1,k1//250);return med([qt(cy[X(0,i-6):N(cn,i+7)],.25)for i in R(0,k1,st)])
 sr3=X(mad([cy[i]-s3[i]for i in R(cn)]),.02)
 def se3(a,b):return 1.5*sr3*sqrt(1/X(a,1)+1/X(b,1))
 sp=None;spo=None;base0=med(cy[:X(6,cn//4)]);band=base0+X(2.5*sr3,.1);peaks=[]
 for i in T(R(cn),key=lambda i:-s3[i]):
  if s3[i]<=band:break
  if all(abs(i-q)>=8 for q in peaks):peaks.append(i)
  if L(peaks)>=8:break
 for p in peaks:
  k1=p
  while k1>0 and s3[k1-1]>band:k1-=1
  if k1>=3:
   lh=qt(cy[:k1],.75);ep=s3[p]-lh
   if ep<=X(4*se3(k1,5),.58)and s3[p]-q13(k1)>X(4*se3(k1,5),.4):lh=q13(k1);ep=s3[p]-lh
   if ep>X(4*se3(k1,5),.4):
    rb=lh+.4*ep;k2=p
    while k2<cn-3 and not(s3[k2]<=rb and s3[k2+1]<=rb and s3[k2+2]<=rb and med(cy[k2:k2+4])<=rb+.1*ep):k2+=1
    while k2<cn-4 and med(cy[k2:k2+4])>med(cy[X(k2,cn-8):])+.15*ep:k2+=1
    k1p=p
    while k1p>0 and s3[k1p-1]>lh+.3*ep:k1p-=1
    slope=(s3[p]-(lh+.3*ep))/X(ct[p]-ct[k1p],.5)
    if k2-k1>=2 and cn-k2>=3 and ct[k2]-ct[k1]>=1.5 and slope>.045 and S(1 for x in cy[k1:k2]if x>s3[p]-.3*ep)>=3:
     lm=med(cy[k1:k2]);lr2=med(cy[k2:]);lr2q=qt(cy[k2:],.25);mc=med(cy[:k1]);e1=se3(k1,cn-k2);e2=se3(k2-k1,cn-k2)
     if lm-lh>.35*ep and lm-mc>X(4*se3(k1,k2-k1),.24)and lr2-lh<X(3.5*e1,.45*ep)and s3[p]-lr2q>X(3.5*e2,.35*ep)and lr2q-qt(cy[:k1],.15)<X(3.5*e1,.55*ep)and med(cy[X(k1,p-2):p+3])-(lr2+lr2q)/2>X(3.5*e2,.45*ep)and lm-(lr2+lr2q)/2>X(3.5*e2,.18*ep):
      chs=X(2.5*sr,.05);spc=hs(cy[k1:k2],lm,chs)+hs(cy[k2:],lr2,chs);stf=hs(cy[K:],lv2,chs);mc1=med(cy[k1:])
      if not(sf and spc>=stf*.97)and(sf or spc<.55*(hs(cy[k1:],mc1,chs)or 1e-9)):
       nb2,_,_=bo(s5[:k1],mc,sr);qsh=qt(cy[k1:],.25)-qt(cy[:k1],.25)
       if not(qsh<X(2*se3(k1,cn-k1),.08)and nb2>=3 and ep<X(6*se3(k1,5),.5)):
        b2=lh+.35*ep;j=p
        while j>1 and s3[j-1]>b2:j-=1
        so=(ct[j-1]+ct[j])/2 if j>=1 else ct[0]
        if conf(ct,so):sp=(k1,k2,lh,ep,p);spo=so
  if sp:break
 rise=None;rto=0.
 if not vt:
  ch=X(2.5*sr,.05);l1c={}
  def bs(dt,shp):return dt if shp==1 else dt*dt if shp==2 else sqrt(dt)if dt>0 else 0.
  def kf(j):
   tj=tt[j];span=tt[-1]-tj
   if span<=0:return
   l1=l1c.get(j)
   if l1==None:l1=med(yy[:j]);l1c[j]=l1
   kt=.4*span;s11=s12=s22=r1=r2=0.
   for i in R(j,m):
    dt=tt[i]-tj;f1=N(dt,kt);f2=X(0.,dt-kt);d=yy[i]-l1;s11+=f1*f1;s12+=f1*f2;s22+=f2*f2;r1+=f1*d;r2+=f2*d
   det=s11*s22-s12*s12
   if det<=0:return
   b1=(r1*s22-r2*s12)/det;b2=(r2*s11-r1*s12)/det
   if b1<0:b1=0.;b2=r2/s22 if s22>0 else 0.
   if b2<0:b2=0.;b1=r1/s11 if s11>0 else 0.
   return b1,b2,kt,span,l1
  def hc(j,shp):
   if j<2 or j>=m-1:return
   tj=tt[j];hc2=.5*ch;l1=l1c.get(j)
   if l1==None:l1=med(yy[:j]);l1c[j]=l1
   if shp==0:
    k=kf(j)
    if k==None:return
    b1,b2,kt,span,l1=k
    if b1<=0 and b2<=0 or b1*kt<.08:return
    c=0.
    for i in R(j):
     r=yy[i]-l1;c+=.5*r*r if-ch<=r<=ch else ch*(abs(r)-hc2)
    for i in R(j,m):
     dt=tt[i]-tj;r=yy[i]-l1-b1*N(dt,kt)-b2*X(0.,dt-kt);c+=.5*r*r if-ch<=r<=ch else ch*(abs(r)-hc2)
    return c
   num=den=0.
   for i in R(j,m):
    f=bs(tt[i]-tj,shp)
    if f>0:num+=f*(yy[i]-l1);den+=f*f
   if den<=0:return
   b=num/den
   if b<=0:return
   c=0.
   for i in R(j):
    r=yy[i]-l1;c+=.5*r*r if-ch<=r<=ch else ch*(abs(r)-hc2)
   for i in R(j,m):
    r=yy[i]-l1-b*bs(tt[i]-tj,shp);c+=.5*r*r if-ch<=r<=ch else ch*(abs(r)-hc2)
   return c
  def rf(j0,shp):
   lo=X(3,j0-40);hi=N(m-4,j0+15);bj=None;bc=None;j=lo
   while j<=hi:
    c=hc(j,shp)
    if c!=None and(bc==None or c<bc):bc,bj=c,j
    j+=8
   if bj==None:return
   for j in R(X(lo,bj-8),N(hi,bj+8)+1,2):
    c=hc(j,shp)
    if c!=None and c<bc:bc,bj=c,j
   return bj
  def th3(vv,a):
   sp=tt[-1]-tt[a];r=[]
   for q in R(3):
    v=[vv[i]for i in R(a,m)if tt[a]+sp*q/3<=tt[i]<=tt[a]+sp*(q+1)/3];r.append(med(v)if v else None)
   return r
  def wg(bj):
   l1w=med(lqt[:X(6,m//5)]);tkw=X(med(lqt[-8:])-l1w,0.);i85=next((i for i in R(bj,m)if lqt[i]>l1w+.85*tkw),m-1);i15=X([i for i in R(X(0,bj-40),i85)if lqt[i]<=l1w+.05*tkw]or[X(0,bj-40)])+1
   return tt[i85]-tt[i15],med(yy[-6:])-med(yy[int(m*.75):int(m*.75)+6]),tkw
  def mp(j):
   k=im[j];return(ct[k-1]+ct[k])/2 if k>=1 else ct[0]
  def gp():return med([tt[i+1]-tt[i]for i in R(N(m-1,60))])if m>1 else 1.
  cands=[];l1t=med(yy[:ks]);l2t=med(yy[ks:]);stc=hs(yy[:ks],l1t,ch)+hs(yy[ks:],l2t,ch);cc=hs(yy,med(yy),ch)
  for shp in(1,2,.5,0):
   stp=X(1,m//20);bj=None;bc=None;j=4
   while j<=m-5:
    c=hc(j,shp)
    if c!=None and(bc==None or c<bc):bc,bj=c,j
    j+=stp
   for seed in(bj,ks,m//3)if shp==0 else(bj,ks):
    if seed==None:continue
    rj=rf(seed,shp)
    if rj!=None:
     c=hc(rj,shp)
     if c!=None:cands.append((c,rj,shp))
  if cands:
   cands.sort();bc0=cands[0][0];me=X(5,m//8);le=med(yy[m-me:]);ja=N([c[1]for c in cands if c[0]<=bc0*1.15 and c[2]!=2]or[cands[0][1]]);ql=th3(yy,ja);pref=1
   if all(x!=None for x in ql):
    tot0=le-med(yy[:ja]);curv=(ql[2]-ql[1])-(ql[1]-ql[0]);pref=2 if curv>.12*tot0 else.5 if curv<-.12*tot0 else 1
   order=cands[:];collapsed=False
   def fr(f):return f+[c for c in order if c not in f]
   def srt(a):return T(a,key=lambda c:(c[2]!=0,c[0]))
   if order[0][2]==2:
    alt=[c for c in order if c[2]in(0,1)and c[1]>order[0][1]+8 and c[0]<=bc0*1.2]
    if alt:order=fr(srt(alt));collapsed=True
   if pref==.5:
    front=[c for c in order if c[2]==.5 and c[0]<=bc0*1.06]
    if front:order=fr(front)
   if pref==2 and not collapsed:
    front=[c for c in order if c[2]==2 and c[0]<=bc0*1.06 and not any(a[2]in(0,1)and a[1]>c[1]+8 and a[0]<=bc0*1.2 for a in order)]
    if front:order=fr(front)
    order=[c for c in order if c[2]!=.5]+[c for c in order if c[2]==.5];order=T([c for c in order if c[2]==0 and c[1]>=8],key=lambda c:c[1])+[c for c in order if not(c[2]==0 and c[1]>=8)]
   if order[0][2]==2 and pref!=2:
    front=[c for c in order if c[2]in(0,1)and c[0]<=bc0*1.15]
    if front:order=fr(srt(front))
   for bc,bj,bsh in order:
    if tt[-1]-tt[bj]<14:continue
    tot=le-med(yy[:bj])
    if sf:
     if bc>=stc*(1.25 if bsh==0 else 1.05 if bsh==2 else 1.1 if bsh==.5 else.98)or tot<=.45:continue
    elif bc>=cc*.9 or tot<=X(5*se(bj,m-bj),.45):continue
    strong=sf and bc<stc*.85;tq=th3(lqt,bj)
    if any(x==None for x in tq):continue
    seth=se(X(m-bj,3)//3,X(m-bj,3)//3);midok=tq[2]-tq[1]>X(2*seth,.12*tot)and tq[1]-tq[0]>X(2*seth,.15*tot)and tq[2]-tq[0]>X(3*seth,.3*tot)
    if strong and tq[2]-tq[0]>X(3*seth,.3*tot)and tq[2]-tq[1]>X(seth,.03*tot):
     wdt,lastq,tkw=wg(bj)
     if wdt>=20 and(lastq>=.12*tkw or bc<stc*.45):midok=True
    if not midok:continue
    if sf and bc>=stc*.7:
     wdt,lastq,tkw=wg(bj)
     if wdt<20 or(bsh!=.5 and pref!=.5 and lastq<.12*tkw):continue
    rto=tot
    if bsh in(1,2,.5):
     def lc(j,shp):
      if j<3 or j>=m-2:return
      l1=med(lqt[:j]);tj=tt[j];num=den=0.
      for i in R(j,m):
       f=bs(tt[i]-tj,shp)
       if f>0:num+=f*(lqt[i]-l1);den+=f*f
      if den<=0 or num<=0:return
      b=num/den;c=0.;hc2=.5*ch
      for i in R(j):
       r=lqt[i]-l1;c+=.5*r*r if-ch<=r<=ch else ch*(abs(r)-hc2)
      for i in R(j,m):
       r=lqt[i]-l1-b*bs(tt[i]-tj,shp);c+=.5*r*r if-ch<=r<=ch else ch*(abs(r)-hc2)
      return c
     oj=bj;oc=None;ojl=bj;ocl=None
     for j in R(X(3,bj-45),N(m-4,bj+30)+1,2):
      c=hc(j,bsh)
      if c!=None and(oc==None or c<oc):oc,oj=c,j
      c=lc(j,bsh)
      if c!=None and(ocl==None or c<ocl):ocl,ojl=c,j
     for j in R(X(3,oj-2),N(m-4,oj+2)+1):
      c=hc(j,bsh)
      if c!=None and(oc==None or c<oc):oc,oj=c,j
     for j in R(X(3,ojl-2),N(m-4,ojl+2)+1):
      c=lc(j,bsh)
      if c!=None and(ocl==None or c<ocl):ocl,ojl=c,j
     if bsh==1 and oc!=None:
      l1=med(yy[:X(6,oj)]);j=oj-1
      while j>=X(3,bj-45)and med(yy[j:j+4])<l1+.1*tot:oj=j;j-=1
     if bsh==2 and oj<ks-15:rise=None;continue
     rise=N(X((mp(oj)+mp(ojl)+5*gp())/2,ct[0]),ct[-1])
    else:
     oj=bj;oc=None
     for j in R(X(3,bj-40),N(m-4,bj+25)+1):
      c=hc(j,0)
      if c!=None and(oc==None or c*(1+.004*abs(j-bj))<oc*(1+.004*abs(oj-bj))):oc,oj=c,j
     k=kf(oj);b1,b2,kt,span,l1=k if k!=None else(0.,0.,0.,tt[-1]-tt[oj],med(yy[:X(6,oj)]));l1=med(yy[:X(6,oj)]);tj=tt[oj];tk=X(le-l1,0.);l1q=med(lqt[:X(6,m//5)]);tkq=X(med(lqt[-8:])-l1q,0.)
     def lcw(f,hi):return X([i for i in R(X(0,oj-40),hi)if lqt[i]<=l1q+f*tkq]or[X(0,oj-40)])+1
     i85=next((i for i in R(oj,m)if lqt[i]>l1q+.85*tkq),m-1);i65=next((i for i in R(oj,m)if lqt[i]>l1q+.65*tkq),m-1);i15w=lcw(.15,i85);i05w=lcw(.05,i85);i35=lcw(.35,i65)
     if b2<.3*b1 and(tt[i85]-tt[i05w]<20 or tt[i65]-tt[i35]<9):rise=None;continue
     rise=mp(oj)
     if b1>0 and tk>0:
      gap=gp()
      def kbse():
       base=tt[i15w]-6.5*gap-.35*(tt[i85]-tt[i15w])
       if med(yy[oj:oj+6])<l1+.02*tk:base=X(base,tj+.18*(1-.5*N(1.,b1*span/X(tk,1e-9)))*tk/b1)
       return N(X(base,tj-2.),tj+.3*span)
      if b2>1.5*b1:
       ojq=None;ocq=None
       for j in R(X(6,oj-25),N(m-4,oj+40)+1):
        c=hc(j,2)
        if c!=None and(ocq==None or c<ocq):ocq,ojq=c,j
       if ocq!=None and oc!=None and ocq<=oc*.98 and ojq>=oj-4:rise=N(mp(ojq)+.05*(tt[-1]-tt[ojq]),ct[-1])
       elif tt[i15w]<tj-8:rise=N(X(tt[i15w]-6.5*gap,tj-2.),tj+.15*span)
       else:rise=kbse()
      elif tt[i15w]<tj-8:rise=N(X(tt[i15w]-6.5*gap,tj-2.),tj+.15*span)
      elif tj<tt[i15w]-8:
       base=tt[i15w]-6.5*gap-(.35*(tt[i85]-tt[i15w])if pref==2 else 0.)
       if med(yy[oj:oj+6])<l1+.02*tk:base=X(base,tj+.18*(1-.5*N(1.,b1*span/X(tk,1e-9)))*tk/b1)
       rise=N(X(base,tj-2.),tj+.3*span)
      else:rise=N(X(X(tj+.02*tk/b1,tt[i15w]-3*gap),tj-2.),tj+.15*span)
      rise=N(X(rise,ct[0]),ct[-1])
    break
 tail=None
 if cn>=8:
  bs0=qt(cy[X(0,cn-24):X(1,cn-8)],.6);bs=bs0+X(2*sr,.08);br=bs0+X(2.2*sr,.09);s=cn;dips=0
  while s>0:
   if s5[s-1]>bs:s-=1
   elif dips<1 and s>1 and s5[s-2]>bs:dips+=1;s-=1
   else:break
  if 0<s<cn:
   while s>0 and cy[s-1]>br:s-=1
   el=[];dips=0;i=cn-1
   while i>=s:
    if cy[i]>br:el.append(i)
    elif dips<1 and i>s and cy[i-1]>br:dips+=1
    else:break
    i-=1
   if el and med(cy[X(0,s-8):s])<=bs:
    el.reverse()
    if L(el)>=3:
     sv=T(cy[i]for i in el);gaps=[(sv[k+1]-sv[k],k)for k in R(L(sv)-1)];g0=X(gaps)if gaps else(0,0)
     if g0[0]>.3:
      thr_el=(sv[g0[1]]+sv[g0[1]+1])/2;el2=[i for i in el if cy[i]>thr_el]
      if L(el2)>=2:el=el2
    def mk():return(L(el),ct[el[0]],t[keep[el[0]]-1]if keep[el[0]]>0 else ct[el[0]])
    tail=mk()
    while tail[0]>2 and t[-1]-(tail[2]+tail[1])/2>=7 and cy[el[0]]<med([cy[i]for i in el])-.15 and ct[el[1]]-ct[el[0]]>2.:el=el[1:];tail=mk()
 if tail:
  cnt,ft,pt=tail
  if 2<=cnt<=5 and t[-1]-(pt+ft)/2<7:
   earlier=(sf and not vt and ct[K]<ft-4 and conf(ct,ct[K])and med(lqw(X(K,cn-cnt-12),cn-cnt))>lv1+.7*de)or(rise!=None and rise<ft-4 and conf(ct,rise)and med(lqw(X(0,cn-cnt-8),cn-cnt))>lv1+.85*rto)or(spo!=None and spo<ft-4 and conf(ct,spo))
   tl=med(cy[X(0,cn-cnt):]);hb=tl-X(1.2*sr,.05);eh=S(1 for x in cy[:X(0,cn-cnt)]if x>=hb)>=4;tv=cy[cn-cnt:];b0=med(cy[X(0,cn-cnt-10):cn-cnt])if cn>cnt else tv[0];gap=False
   if n-cnt>0 and t[n-cnt]-t[n-cnt-1]>=4:gap=True
   fp=act[n-cnt]if n-cnt<L(act)else 0
   if fp>0 and ina[fp-1]:gap=True
   rt=L(tv)>=2 and tv[0]-tv[-1]>X(3*sr,.25*(med(tv)-b0))and gap
   if not earlier and not eh and not rt:return Rr("insufficient_data")
 if sp and conf(ct,spo):return Rr("spike_recovery",spo)
 if rise!=None and conf(ct,rise):return Rr("sustained_rise",rise)
 if not sf or vt:return Rr("no_change")
 ej=None;es=None
 for j in R(5,m-4):
  a=lqt[X(0,j-10):j];b=lqt[j:j+10]
  if L(a)<4 or L(b)<4:continue
  sc=(med(b)-med(a))/se(L(a),L(b))
  if es==None or sc>es:es,ej=sc,j
 seed=im[ej]if(ej!=None and es>3)else K;wa=X(0,seed-30);wb=N(cn,seed+30);ch=X(2.5*sr,.05);lw=lqw(wa,wb);j0=seed;bc=None
 for j in R(X(wa+2,2),N(wb-2,cn-2)+1):
  l1=med(lw[:j-wa]);l2=med(lw[j-wa:]);c=hs(lw[:j-wa],l1,ch)+hs(lw[j-wa:],l2,ch)
  if bc==None or c<bc:bc,j0=c,j
 js=j0;ll=med(lqw(X(0,js-20),X(1,js-6)));postmed=med(cy[js:N(cn,js+10)])if js<cn else lv2;lqpost=med(lqw(js,N(cn,js+10)))if js<cn else lv2;dl=lqpost-ll;thr=ll+X(1.2*sr,.25*dl);dec=X(.03,.09*dl);j=js;pm=postmed;dips=0;stalls=0
 while j>1 and js-j<30:
  mw=med(cy[X(0,j-3):j]);ok=mw>lqpost-.08 or(mw<pm-dec and mw>ll+.4*dl)
  if mw>thr and ok:j-=1;pm=mw
  elif dips<3 and j>2 and cy[j-2]>thr and ok:dips+=1;j-=1;pm=mw
  elif stalls<2 and mw>thr and mw<lqpost+.07:stalls+=1;j-=1;pm=mw
  else:break
 fwd=0
 while j<cn-1 and cy[j]<=ll+X(sr,.05*dl)and fwd<3:j+=1;fwd+=1
 onset=(ct[j-1]+ct[j])/2 if j>=1 else ct[0];t0=tt[ks];l1t=med(yy[:ks]);l2t=med(yy[ks:]);chw=X(2.5*sr,.05);bw=0;bcw=None;c0=None
 for w in(0,3,6,9,12,18,24,36):
  c=0.
  for i in R(m):
   pr=l1t if(w==0 and tt[i]<t0)or(w and tt[i]<=t0-w/2)else l2t if w==0 or tt[i]>=t0+w/2 else l1t+(l2t-l1t)*(.5+(tt[i]-t0)/w);c+=hub(yy[i]-pr,chw)
  if w==0:c0=c
  if bcw==None or c<bcw:bcw,bw=c,w
 if bw>20 and bcw<c0*.97:return Rr("no_change")
 if de<.3 and qt(s5[K:],.75)-qt(s5[K:],.25)>.5*de:return Rr("no_change")
 if de<.5 and cn-K>24 and med(lqw(X(K,cn-12),cn))-med(lqw(K+12,N(cn,K+24)))>.25*de:return Rr("no_change")
 if conf(ct,onset):return Rr("step_stable",onset)
 return Rr("no_change")
def main():
 idir=os.environ.get("MAKEFUN_INPUT_DIR","/input");odir=os.environ.get("MAKEFUN_OUTPUT_DIR","/output");files=T(f for f in os.listdir(idir)if f.endswith(".in"))if os.path.isdir(idir)else[]
 if files:
  os.makedirs(odir,exist_ok=True)
  for f in files:
   d=json.loads(open(os.path.join(idir,f),encoding="utf-8").read().strip());o=classify([float(x)for x in d["timestamps"]],[float(x)for x in d["values"]]);open(os.path.join(odir,f[:-3]+".out"),"w",encoding="utf-8").write(json.dumps(o)+"\n")
 else:
  line=sys.stdin.read().strip()
  if line:
   d=json.loads(line);sys.stdout.write(json.dumps(classify([float(x)for x in d["timestamps"]],[float(x)for x in d["values"]]))+"\n")
if __name__=="__main__":main()
