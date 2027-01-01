// McKeen, Wang & O'Connor | Frontiers 2046815 | revised simulations
// Node.js, no packages. From nma-motivated-trial run: node revision.cjs
// To run a single cell use e.g. node revision.cjs 011 (null, band, total n=50).
// Setting IDs: hypothesis (0=null,1=alternative), rule (0=lt,1=band),
// size index (0 through 4 for n=30,50,100,150,200).
// Use node revision.cjs re for heterogeneity alone or node revision.cjs test for checks.
// Each result for Tables 2/3 is reported as rejection counts out of 5000.
// Table 10 counts in order: denominator, Method 1, Method 2, trial alone, unadjusted.
// Per tau: null then alternative; within each, known lt, known band, REML lt, REML band.
// xoshiro128** with 32-bit mixing for independent simulation blocks.
// Gaussian study: separate 32-bit counter-based generator, common draws across estimators.
const csv=require("node:fs").readFileSync("data/BRD_Arm_Network.csv","utf8");
// Input: companion repository data/BRD_Arm_Network.csv
function design(csv){
 const rows=csv.trim().split('\n').slice(1).map(l=>l.replace(/"[^"]*"/g,'').split(','));
 const names=[...new Set(rows.flatMap(r=>r.slice(10,13)).filter(Boolean))];
 const trials=rows.map(r=>Array.from({length:+r[13]},(_,k)=>[names.indexOf(r[10+k]),+r[6+k]+(r[0]==2&&k==1?1:0),+r[3+k]+(r[0]==2&&k==1?.5:0)]));
 if(trials.length!=98||names[9]!='Ceftiofur hydrochloride'||names[8]!='Trimethoprim'||names[1]!='No active control') throw Error("Check CSV");
 return trials
}
const trials=design(csv),A=9,B=8,base=1,arms=trials.flat(),tot=Array(13).fill(0);
for(let [k,n] of arms)tot[k]+=n;
let seed=1;
function u(){seed=seed+0x9e3779b9|0;let t=seed;t=Math.imul(t^t>>>16,0x21f0aaad);t=Math.imul(t^t>>>15,0x735a2d97);return ((t^t>>>15)>>>0)/4294967296}
let s0=1,s1=2,s2=3,s3=4;
function reset(x){seed=x;s0=u()*4294967296|0;s1=u()*4294967296|0;s2=u()*4294967296|0;s3=u()*4294967296|0}
function rand(){let q=s1*5|0,r=((q<<7|q>>>25)*9)>>>0,t=s1<<9;s2^=s0;s3^=s1;s1^=s2;s0^=s3;s2^=t;s3=s3<<11|s3>>>21;return r/4294967296}
const F=n=>new Float64Array(n), sq=x=>x*x,lo=(r,n)=>Math.log(r/(n-r)),iv=(r,n)=>n/(r*(n-r));
const obs=arms.map(([k,n,r])=>[lo(r,n),iv(r,n),r]);
function fit(data,nw=null,tau2=0){
 // Each multiarm precision block is the Schur complement eliminating a study intercept.
 let M=Array.from({length:13},()=>F(15)),sum=0,h=0;
 for(let trial of trials){
  let den=0,sy=0,start=h;
  for(let [k] of trial){let [y,v,r]=data[h++],w=1/(v+tau2/2);den+=w;sy+=w*y;if(k==base)sum+=r}
  for(let i=0;i<trial.length;i++){
   let k=trial[i][0],w=1/(data[start+i][1]+tau2/2);
   M[k][k]+=w;M[k][13]+=w*(data[start+i][0]-sy/den);
   for(let j=0;j<trial.length;j++)M[k][trial[j][0]]-=w/den/(data[start+j][1]+tau2/2);
  }
 }
 if(nw){let [y,v]=nw,w=1/(v+tau2);M[A][A]+=w;M[B][B]+=w;M[A][B]-=w;M[B][A]-=w;M[A][13]+=w*y;M[B][13]-=w*y}
 M[A][14]=1;M[B][14]=-1;M[base].fill(0);M[base][base]=1;
 for(let i=0;i<13;i++){
  let d=M[i][i];for(let j=i;j<15;j++)M[i][j]/=d;
  for(let k=0;k<13;k++)if(k!=i){let f=M[k][i];for(let j=i;j<15;j++)M[k][j]-=f*M[i][j]}
 }
 let y=M[A][13]-M[B][13],v=M[A][14]-M[B][14],p0=sum/tot[base],risk=M.map(r=>1/(1+(1-p0)/p0*Math.exp(-r[13])));
 return {y,v,z:y/Math.sqrt(v),risk}
}
function pool(r,m){return (r[A]*(tot[A]+m)+r[B]*(tot[B]+m))/(tot[A]+tot[B]+2*m)}
const ref=fit(obs),p0=pool(ref.risk,0);
const low=1.6448536269514722,hi=1.959963984540054,update=(y,v,a,b)=>(y*b+a*v)/Math.sqrt(v*b*(v+b));
const nn=arms.map(a=>a[1]),offset=[0];for(let n of nn)offset.push(offset.at(-1)+n+1);
const length=offset.at(-1),L=F(length),V=F(length),R=F(length),cut=F(length),other=F(length);
let work=F(5000),small=F(5000),big=F(5000);
function alias(p,n,b,C,D){
 let mode=Math.floor((n+1)*p),odds=p/(1-p),s=1;work[mode]=1;
 for(let j=mode;j>0;j--)s+=work[j-1]=work[j]*j/((n-j+1)*odds);
 for(let j=mode;j<n;j++)s+=work[j+1]=work[j]*(n-j)*odds/(j+1);
 let l=0,h=0;
 for(let j=0;j<=n;j++){if((work[j]*=(n+1)/s)<1)small[l++]=j;else big[h++]=j}
 while(l&&h){let a=small[--l],c=big[--h];C[b+a]=a+work[a];D[b+a]=b+c;if((work[c]-=1-work[a])<1)small[l++]=c;else big[h++]=c}
 while(l){let j=small[--l];C[b+j]=j+1}
 while(h){let j=big[--h];C[b+j]=j+1}
}
function prep(risk){for(let i=0;i<arms.length;i++)alias(risk[arms[i][0]],nn[i],offset[i],cut,other)}
for(let i=0;i<nn.length;i++)for(let j=0;j<=nn[i];j++){let n=nn[i],k=offset[i]+j,r=j==0?.5:j==n?n-.5:j;L[k]=lo(r,n);V[k]=iv(r,n);R[k]=r}
const idx=new Int32Array(arms.length);
function sample(){
 for(let j=0;j<nn.length;j++){
  let x=rand()*(nn[j]+1),i=offset[j]+(x|0);idx[j]=x<cut[i]?i:other[i]
 }
}
function current(){return Array.from(idx,k=>[L[k],V[k],R[k]])}
// Generate a sparse symmetric elimination for the inner loop. B is the reference here.
function solver(){
 let lines=[],h=0,edges=new Map(),rhs=Array.from({length:13},()=>[]);
 function add(i,j,w,y){
  let key=Math.min(i,j)*13+Math.max(i,j);
  if(!edges.has(key))edges.set(key,[]);
  edges.get(key).push(w);rhs[i].push('+'+y);rhs[j].push('-'+y)
 }
 for(let tr of trials){
  let a=h++,b=h++,c=tr.length==3?h++:null;
  if(c!=null)lines.push('let f'+a+'=1/(v'+a+'*v'+b+'+v'+a+'*v'+c+'+v'+b+'*v'+c+');');
  for(let [i,j,k] of c==null?[[a,b,null]]:[[a,b,c],[a,c,b],[b,c,a]]){
   let id=i+'_'+j,w='w'+id,y='y'+id;
   lines.push('let '+w+'='+(k==null?'1/(v'+i+'+v'+j+')':'v'+k+'*f'+a)+','+y+'='+w+'*(l'+i+'-l'+j+');');
   add(arms[i][0],arms[j][0],w,y)
  }
 }
 let adj=Array.from({length:13},()=>new Set()),diag=adj.map(()=>[]),edge=(i,j)=>'g'+Math.min(i,j)+'_'+Math.max(i,j);
 for(let [key,ws] of edges){
  let i=key/13|0,j=key%13,e=edge(i,j);
  lines.push('let '+e+'='+ws.join('+')+';');diag[i].push(e);diag[j].push(e);
  if(i!=B&&j!=B){adj[i].add(j);adj[j].add(i)}
 }
 for(let i=0;i<13;i++)lines.push('let d'+i+'='+diag[i].join('+')+',r'+i+'=0'+rhs[i].join('')+';');
 for(let i of [10,12,3,6,11,2,0,5,4,7,1]){
  lines.push('let t'+i+'=1/d'+i+';');
  for(let j of adj[i]){
   let e=edge(i,j),f=e+'*t'+i;
   lines.push('d'+j+'-='+e+'*'+f+';r'+j+'+=r'+i+'*'+f+';');adj[j].delete(i);
   for(let k of adj[i])if(k>j){
    lines.push((adj[j].has(k)?edge(j,k)+'+=':'let '+edge(j,k)+'=')+edge(i,k)+'*'+f+';');adj[j].add(k);adj[k].add(j)
   }
  }
 }
 lines.push('out[0]=r9/d9;out[1]=1/d9;return r9/Math.sqrt(d9);');
 return new Function('I','L','V','out',arms.map((_,i)=>'let l'+i+'=L[I['+i+']],v'+i+'=V[I['+i+']];').join('\n')+lines.join('\n'))
}
const fast=solver(),out=F(2);
const sizes=[30,50,100,150,200],bounds=[[2.05,2.06],[2.10,2.05],[2.24,2.03],[2.37,2.01],[2.49,1.99]];
function news(m,p){
 let C=F(m+1),D=F(m+1),l=F(m+1),v=F(m+1);
 for(let i=0;i<=m;i++){let r=i==0?.5:i==m?m-.5:i;l[i]=lo(r,m);v[i]=iv(r,m)}
 alias(p,m,0,C,D);
 return {l,v,set:q=>alias(q,m,0,C,D),draw(){let x=rand()*(m+1),i=x|0;return x<C[i]?i:D[i]}}
}
function outer(alt,band,N=5000){
 reset(2046815+alt*2+band);let risk=ref.risk.slice();risk[A]=alt?.35:p0;risk[B]=alt?.55:p0;prep(risk);
 let sets=[],attempt=0;
 while(sets.length<N){attempt++;sample();let z=Math.abs(fast(idx,L,V,out));if(z>low&&(!band||z<hi))sets.push(current())}
 return {sets,attempt}
}
function study(alt,band,j,sets){
 reset(4156815+100*alt+10*band+j);
 let m=sizes[j]/2,ta=news(m,alt?.35:p0),tb=news(m,alt?.55:p0),nullarm=news(m,p0),[c1,c2]=bounds[j],res=[0,0,0,0],inputs=[],err=0;
 for(let data of sets){
  let old=fit(data),a=ta.draw(),b=tb.draw(),y=ta.l[a]-tb.l[b],v=ta.v[a]+tb.v[b],combined=fit(data,[y,v]),risk=combined.risk,p=pool(risk,m);
  risk[A]=risk[B]=p;
  let t=Math.abs(update(old.y,old.v,y,v));err=Math.max(err,Math.abs(t-Math.abs(combined.z)));
  inputs.push([risk,t]);nullarm.set(p);
  let count=0;
  for(let it=0;it<1000;it++){
   let i=nullarm.draw(),k=nullarm.draw(),yn=ta.l[i]-ta.l[k],vn=ta.v[i]+ta.v[k];
   if(Math.abs(update(old.y,old.v,yn,vn))>=t-1e-12)count++
  }
  res[0]+=count<50;res[1]+=Math.abs(y/Math.sqrt(v))>hi;res[2]+=t>hi;res[3]+=Math.abs(old.z)>c1||t>c2;
 }
 return {alt,band,j,res,err,inputs}
}
function inner(alt,band,j,inputs,start=0,end=inputs.length){
 reset(6146815+100*alt+10*band+j+1000*start);
 let m=sizes[j]/2,nw=news(m,p0),rej=0,nmin=1e4,nmax=0,nkept=0;
 for(let i=start;i<end;i++){
  let [risk,t]=inputs[i];prep(risk);nw.set(risk[A]);let keep=0,count=0;
  for(let b=0;b<10000;b++){
   sample();let z=Math.abs(fast(idx,L,V,out));if(z<=low||(band&&z>=hi))continue;
   keep++;let x=nw.draw(),y=nw.draw();
   if(Math.abs(update(out[0],out[1],nw.l[x]-nw.l[y],nw.v[x]+nw.v[y]))>=t-1e-12)count++
  }
  if(!keep)throw Error("empty");nmin=Math.min(nmin,keep);nmax=Math.max(nmax,keep);nkept+=keep;rej+=count*20<keep
 }
 return {alt,band,j,start,end,rej,nmin,nmax,nkept}
}
// Gaussian random-effects indirect comparison. Known and REML plug-in.
function Phi(x){
 let z=Math.abs(x),t=1/(1+0.2316419*z),p=.3989422804014327*Math.exp(-z*z/2)*t*(.319381530+t*(-.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))));
 return x<0?p:1-p
}
function tail(c,z,w){let m=z*Math.sqrt(w),s=Math.sqrt(1-w);return Phi((m-c)/s)+Phi((-m-c)/s)}
function integrate(a,b,f,N=512){let s=0;for(let i=0;i<=N;i++)s+=(i==0||i==N?1:i%2?4:2)*f(a+i*(b-a)/N);return s*(b-a)/(3*N)}
function root(f){let a=0,b=6;for(let j=0;j<40;j++){let m=(a+b)/2;if(f(m)>0)a=m;else b=m}return (a+b)/2}
const phi=z=>Math.exp(-z*z/2)/Math.sqrt(2*Math.PI);
function critical(w,band){return root(c=>integrate(low,band?hi:9,z=>phi(z)*tail(c,z,w))-(band?.025:.05)*.05)}
function sequential(n){let w=413/(413+n),a=root(x=>Phi(-x)-2*Phi(-2.24140273/Math.sqrt(w))),b=root(c=>2*Phi(-a)+2*integrate(0,a,z=>phi(z)*tail(c,z,w))-.05);return [a,b]}
function normal(){return Math.sqrt(-2*Math.log(1-u()))*Math.cos(2*Math.PI*u())}
// Whiten the arm logits and project out study and treatment effects.
// Under heterogeneity t=tau^2, residual variances after diagonalization
// are 1+t*lambda. c gives cross-covariance coefficients with the FE estimate.
function spectral(){
 const n=arms.length,unit=i=>Float64Array.from(arms,(_,j)=>+(j===i)),dot=(x,y)=>{let a=0;for(let i=0;i<n;i++)a+=x[i]*y[i];return a};
 const sd=obs.map(x=>Math.sqrt(x[1])),basis=[],h=sd.map(x=>.5/(x*x));
 function add(x){for(let pass=0;pass<2;pass++)for(let q of basis){let a=dot(q,x);for(let i=0;i<n;i++)x[i]-=a*q[i]}
 let z=Math.sqrt(dot(x,x));if(z>1e-8)basis.push(x.map(y=>y/z))}
 let off=0;for(let tr of trials){add(Float64Array.from(arms,(_,i)=>i>=off&&i<off+tr.length?1/sd[i]:0));off+=tr.length}
 for(let k=0;k<13;k++)if(k!==base)add(Float64Array.from(arms,([j],i)=>j===k?1/sd[i]:0));
 let rank=basis.length;for(let i=0;i<n;i++)add(unit(i));
 let R=basis.slice(rank),m=R.length;if(m!==94)throw Error('rank');
 let H=R.map(x=>{let hx=x.map((a,i)=>a*h[i]);return Float64Array.from(R,y=>dot(hx,y))});
 let w=sd.map((v,i)=>fit(obs.map((o,j)=>[i==j?v:0,o[1],0])).y);
 let c=R.map(q=>dot(w.map((v,i)=>v*h[i]),q)),b0=dot(w,w),b1=dot(w,w.map((v,i)=>v*h[i]));
 for(let pass=0;pass<40;pass++){
  let mx=0;
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
   let x=H[i][j];mx=Math.max(mx,Math.abs(x));if(Math.abs(x)<1e-12)continue;
   let a=.5*Math.atan2(2*x,H[j][j]-H[i][i]),co=Math.cos(a),sn=Math.sin(a),di=H[i][i],dj=H[j][j];
   H[i][i]=co*co*di+sn*sn*dj-2*co*sn*x;H[j][j]=sn*sn*di+co*co*dj+2*co*sn*x;H[i][j]=H[j][i]=0;
   for(let k=0;k<m;k++)if(k!=i&&k!=j){let p=H[i][k],q=H[j][k];H[k][i]=H[i][k]=co*p-sn*q;H[k][j]=H[j][k]=sn*p+co*q}
   let p=c[i],q=c[j];c[i]=co*p-sn*q;c[j]=sn*p+co*q
  }
  if(mx<1e-10)break;if(pass==39)throw Error('diagonalization')
 }
 let lam=H.map((row,i)=>row[i]);
 function model(t){
  let g=lam.map((x,i)=>t*c[i]/(1+t*x)),v=b0+t*b1-t*g.reduce((z,x,i)=>z+x*c[i],0);
  if(Math.abs(v-fit(obs,null,t).v)>1e-9)throw Error('GLS variance');
  return {g,v}
 }
 return {lam,model}
}
function randomNetwork(tau,N=100000){
 seed=2046815+Math.round(tau*100)*12345;
 let {lam,model}=spectral(),m=lam.length,t=tau*tau,trueFit=model(t),sd=lam.map(l=>Math.sqrt(1+l*t)),nu=.16;
 let grid=[];
 function point(i){
  if(grid[i])return grid[i];let v=(i/100)**2,{g,v:vo}=model(v),vn=nu+v,w=vn/(vo+vn);
  let weights=Float64Array.from(lam,l=>1/(1+v*l)),ld=lam.reduce((s,l)=>s+Math.log1p(v*l),0);
  return grid[i]={g,vo,vn,w,weights,ld,crit:[critical(w,0),critical(w,1)]}
 }
 for(let i=0;i<=80;i++)point(i);
 let rows=Array.from({length:8},()=>[0,0,0,0,0]),r=F(m),q=F(m),sum=0,largest=0;
 for(let rep=0;rep<N;rep++){
  let y=Math.sqrt(trueFit.v)*normal(),nw=Math.sqrt(nu+t)*normal();
  for(let i=0;i<m;i++){r[i]=sd[i]*normal();q[i]=r[i]*r[i];y+=trueFit.g[i]*r[i]}
  let best=Infinity,idx=0;
  for(let j=0;j<=80||idx==j-1;j++){
   let p=point(j),l=p.ld;for(let i=0;i<m;i++)l+=q[i]*p.weights[i];
   if(l<best){best=l;idx=j}
  }
  sum+=idx;largest=Math.max(largest,idx);
  for(let est=0;est<=1;est++){
   let p=point(est?idx:Math.round(tau*100)),old=y;
   for(let i=0;i<m;i++)old-=p.g[i]*r[i];
   for(let alt=0;alt<=1;alt++){
    let d=alt?-.8:0,z=(old+d)/Math.sqrt(p.vo),a=Math.abs(z);if(a<=low)continue;
    let zn=(nw+d)/Math.sqrt(p.vn),stat=Math.abs(Math.sqrt(p.w)*z+Math.sqrt(1-p.w)*zn);
    for(let b=0;b<=1;b++){if(b&&a>=hi)continue;
     let row=rows[4*alt+2*est+b];row[0]++;row[1]+=stat>p.crit[b];row[2]+=tail(stat,z,p.w)<.05;row[3]+=Math.abs(zn)>hi;row[4]+=stat>hi
    }
   }
  }
 }
 return {tau,N,meanTau:sum/(100*N),maxTau:largest/100,rows}
}
function runCell(a,b,j,sets,N=5000){
 let {res,inputs,err}=study(a,b,j,sets);
 if(err>1e-9)throw Error('GLS update mismatch');
 let m1=0,retained=0,range=[10000,0];
 for(let i=0;i<N;i+=100){
  let o=inner(a,b,j,inputs,i,Math.min(i+100,N));
  m1+=o.rej;retained+=o.nkept;range=[Math.min(range[0],o.nmin),Math.max(range[1],o.nmax)]
 }
 return {a,b,n:sizes[j],N,rejections:[m1,...res],retained,range,err}
}
function main(arg,print){
 if(arg==="test"){
  reset(2183);prep(ref.risk);let e=0;
  for(let i=0;i<200;i++){
   sample();let z=fast(idx,L,V,out),f=fit(current());e=Math.max(e,Math.abs(z-f.z),Math.abs(f.v-out[1]))
  }
  if(e>1e-9||Math.abs(ref.y+.661518672746136)>1e-9)throw Error("network check");
  print({estimate:ref.y,variance:ref.v,p0,e,boundaries30:sequential(30)});
  print(runCell(0,1,0,outer(0,1,2).sets,2));return
 }
 if(!arg||arg==='re'){
  for(let tau of [.2,.4])print(randomNetwork(tau));
  if(arg)return
 }
 if(arg&&!/^[01][01][0-4]$/.test(arg))throw Error('invalid cell ID');
 for(let a of [0,1])for(let b of [0,1]){
  if(arg&&!arg.startsWith(''+a+b))continue;
  let {sets,attempt}=outer(a,b);print({a,b,attempt});
  for(let j=0;j<5;j++)if(!arg||arg[2]==j)print(runCell(a,b,j,sets))
 }
}
// Run directly for the tables; selection_rules.cjs loads the same functions with require().
if(require.main===module)main(process.argv[2],result=>console.log(JSON.stringify(result)));
else module.exports={trials,arms,tot,A,B,ref,p0,low,hi,sizes,fit,pool,update,prep,sample,current,fast,idx,L,V,out,news,reset,rand,outer,study,inner,Phi};
