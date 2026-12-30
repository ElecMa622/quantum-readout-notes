import numpy as np,csv
rng=np.random.default_rng(5603)
with open('validation.csv','w') as f:
 w=csv.writer(f);w.writerow("probe m events calls H0_trials Pfalsealarm Pmiss success se".split())
 for m,noise,ns in [(75,1,[5,6,7]),(13,10**(-.854),[4,5,6]),(16,1,[125,133,141]),(8,1,[1981])]:
  b=4.5;v=noise/m;k=2*b/(1+4*v);h=.8*np.exp(-2*b*b*v/(1+4*v))
  # H1 density with respect to H0 is exp(LLR). Estimate each error by sampling H0.
  for n in ns:
   R=100000 if n<100 else 20000
   scores=[]
   for j in range(0,R,500):
    y=rng.normal(0,np.sqrt(.25+v),(500,n))
    scores.extend(np.log1p(h*np.sin(k*y)).sum(1))
   q=np.array(scores);a=(q>0);c=(~a)*np.exp(np.minimum(q,0));u=1-(a+c)/2
   w.writerow(['vac' if noise==1 else 'sq',m,n,m*n,R,a.mean(),c.mean(),u.mean(),u.std()/np.sqrt(R)])
