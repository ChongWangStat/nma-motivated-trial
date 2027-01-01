// Table 10: random-effects meta-analysis with p-values calibrated by simulated null data (Section 2.3.5).
//
//   node random_effects.cjs                      calibration (if not yet saved), then Table 10
//   node random_effects.cjs calibrate [from to]  calibration for the grid values from..to of tau-hat (default 0..100)
//   node random_effects.cjs table                Table 10 from the saved calibration
//
// Model: normal contrasts with the treatment comparisons and within-trial covariance matrices of the 98 BRD trials,
// heterogeneity variance tau^2, and a new A-B trial with within-trial variance 0.16 (spectral() in revision.cjs).
// Analysis of a data set: REML estimate of tau on a grid of spacing 0.01, then equations (3) and (5) with the
// estimated variances (plug-in p-values p1 and p2).
// Calibration for a value g/100 of tau-hat: null data sets are simulated with tau = g/100 and analysed in the same way.
//   Method 1: a1[rule] is the 5% point of p1 among the simulated data sets that meet the selection rule.
//   Method 2: a2[z] is the level at which p2 rejects 5% of the simulated data sets whose existing z-statistic equals z.
//             Given the residual part of a simulated network its z-statistic is normal, so each simulated network is
//             weighted by the density of its z-statistic at z and the rejection probability over the new trial is
//             computed in closed form. No selection rule is used.
// A test rejects at the 5% level when its plug-in p-value is at most the calibrated level, which is the same as the
// calibrated p-value of Section 2.3.5 being at most 0.05.
// All seeds are fixed, so the saved files are reproduced exactly.
const fs=require('node:fs'),path=require('node:path');
const R=require('./revision.cjs');
const {spectral,tail,integrate,phi,Phi,normal,F,low,hi,setSeed}=R;
const {lam,model}=spectral(),m=lam.length,nu=.16,JMAX=220,GMAX=100,grid=[];
const MAIN=path.join(__dirname,'table10-calibration.json');
const Z=Array.from({length:46},(_,i)=>i/10);                                   // grid of |z| for Method 2: 0, 0.1, ..., 4.5
for(let i=0;i<=JMAX;i++){
 let v=(i/100)**2,{g,v:vo}=model(v),vn=nu+v,w=vn/(vo+vn);
 grid.push({g:Float64Array.from(g),vo,vn,w,sw:Math.sqrt(w),sc:Math.sqrt(1-w),so:Math.sqrt(vo),sn:Math.sqrt(vn),
  weights:Float64Array.from(lam,l=>1/(1+v*l)),ld:lam.reduce((s,l)=>s+Math.log1p(v*l),0)})
}
// REML estimate of tau on the grid, from the squared residual components q.
function reml(q){
 let best=Infinity,idx=0,up=0;
 for(let j=0;j<=JMAX;j++){let p=grid[j],l=p.ld,w=p.weights;for(let i=0;i<m;i++)l+=q[i]*w[i];if(l<best){best=l;idx=j;up=0}else if(++up>=12)break}
 return idx
}
// Equation (3): Method 1 p-value for |t| = c given the weight w; rule 0 is p < .10 and rule 1 is .05 < p < .10.
const p1=(c,w,rule)=>integrate(low,rule?hi:9,z=>phi(z)*tail(c,z,w),256)/(rule?.025:.05);
// Equation (5): Method 2 p-value is tail(|t|, z_old, w).

// Calibration of Method 1 for tau = g/100: M simulated null data sets.
function calibrate1(g,M=1000000){
 setSeed(918273645);
 let t=(g/100)**2,fg=model(t),gg=Float64Array.from(fg.g),sd=Float64Array.from(lam,l=>Math.sqrt(1+l*t)),sv=Math.sqrt(fg.v),sn=Math.sqrt(nu+t);
 let r=F(m),q=F(m),P=[[],[]],nsel=[0,0];
 for(let rep=0;rep<M;rep++){
  let y=sv*normal(),nw=sn*normal();
  for(let i=0;i<m;i++){let e=sd[i]*normal();r[i]=e;q[i]=e*e;y+=gg[i]*e}
  let p=grid[reml(q)],old=y,pg=p.g;for(let i=0;i<m;i++)old-=pg[i]*r[i];
  let z=old/p.so,zn=nw/p.sn,stat=Math.abs(p.sw*z+p.sc*zn),a=Math.abs(z);
  if(a<=low)continue;
  // only the lower tail of p1 is needed; p1 exceeds 0.2 whenever |t| <= 1.2
  nsel[0]++;if(stat>1.2){let v=p1(stat,p.w,0);if(v<.2)P[0].push(v)}
  if(a<hi){nsel[1]++;if(stat>1.2){let v=p1(stat,p.w,1);if(v<.2)P[1].push(v)}}
 }
 const q5=(arr,n)=>{arr.sort((x,y)=>x-y);let k=Math.floor(.05*n);if(k<1||k>arr.length)throw Error('tail');return arr[k-1]};
 return {selected:nsel,a1:[q5(P[0],nsel[0]),q5(P[1],nsel[1])]}
}
// Calibration of Method 2 for tau = g/100: K simulated null networks, conditional on each value of |z| in Z.
function calibrate2(g,K=60000){
 setSeed(192837465);
 let t=(g/100)**2,fg=model(t),gg=Float64Array.from(fg.g),sd=Float64Array.from(lam,l=>Math.sqrt(1+l*t)),sv=Math.sqrt(fg.v),sn=Math.sqrt(nu+t);
 let r=F(m),q=F(m),kk=new Int32Array(K),mu=F(K),sg=F(K),ka=F(K),used=new Set();
 for(let j=0;j<K;j++){
  for(let i=0;i<m;i++){let e=sd[i]*normal();r[i]=e;q[i]=e*e}
  let k=reml(q),p=grid[k],d=0,pg=p.g;for(let i=0;i<m;i++)d+=(gg[i]-pg[i])*r[i];
  kk[j]=k;mu[j]=d/p.so;sg[j]=sv/p.so;ka[j]=sn/p.sn;used.add(k)          // z* given the residuals is N(mu, sg^2); ka scales the new trial
 }
 const ks=[...used],crit=new Float64Array(JMAX+1),w=F(K),out=[];
 for(const z of Z){
  let sw=0;for(let j=0;j<K;j++){let a=(z-mu[j])/sg[j],b=(z+mu[j])/sg[j];w[j]=(Math.exp(-a*a/2)+Math.exp(-b*b/2))/sg[j];sw+=w[j]}
  const level=a=>{
   for(const k of ks){let p=grid[k],mm=p.sw*z,s=p.sc,lo=0,up=12;        // critical value of p2 at level a given z and w
    for(let it=0;it<50;it++){let c=(lo+up)/2;if(Phi((mm-c)/s)+Phi((-mm-c)/s)>a)lo=c;else up=c}crit[k]=(lo+up)/2}
   let s=0;for(let j=0;j<K;j++){let p=grid[kk[j]],mm=p.sw*z,d=p.sc*ka[j],c=crit[kk[j]];s+=w[j]*(Phi((mm-c)/d)+Phi((-mm-c)/d))}
   return s/sw};
  let lo=.01,up=.12;for(let it=0;it<22;it++){let a=(lo+up)/2;if(level(a)<.05)lo=a;else up=a}
  out.push((lo+up)/2)
 }
 return out
}
function calibrate(from=0,to=GMAX){
 let values=[];
 for(let g=from;g<=to;g++){let c=calibrate1(g);values.push({g,selected:c.selected,a1:c.a1,a2:calibrate2(g)});process.stderr.write(`calibrated tau = ${(g/100).toFixed(2)}\n`)}
 let whole=from===0&&to===GMAX,file=whole?MAIN:path.join(__dirname,`table10-calibration.part-${from}-${to}.json`);
 fs.writeFileSync(file,JSON.stringify({simulated:{method1:1000000,method2:60000},z:Z,values})+'\n');
 return file
}
// The saved calibration; parts written by "calibrate from to" are merged when they cover 0..100.
function load(){
 if(!fs.existsSync(MAIN)){
  let parts=fs.readdirSync(__dirname).filter(f=>/^table10-calibration\.part-\d+-\d+\.json$/.test(f)).map(f=>JSON.parse(fs.readFileSync(path.join(__dirname,f))));
  let values=parts.flatMap(p=>p.values).sort((a,b)=>a.g-b.g);
  if(values.length!==GMAX+1||values.some((v,i)=>v.g!==i))return null;
  fs.writeFileSync(MAIN,JSON.stringify({simulated:parts[0].simulated,z:Z,values})+'\n')
 }
 return JSON.parse(fs.readFileSync(MAIN)).values
}
// Table 10 for one value of tau: N networks, each evaluated under the null and with a mean A-B log odds ratio of -0.8.
// Rows: [selected, Method 1, Method 2, unadjusted] for null rule I, null rule II, alternative rule I, alternative rule II.
function simulate(tau,cal,N=1000000){
 setSeed(2046815+Math.round(tau*100)*12345);
 let t=tau*tau,tf=model(t),tg=Float64Array.from(tf.g),sd=Float64Array.from(lam,l=>Math.sqrt(1+l*t)),sv=Math.sqrt(tf.v),sn=Math.sqrt(nu+t);
 let rows=Array.from({length:4},()=>[0,0,0,0]),r=F(m),q=F(m),sum=0,largest=0;
 const level2=(c,az)=>{let x=Math.min(az,4.5)*10,i=Math.min(Math.floor(x),Z.length-2),f=x-i;return c.a2[i]*(1-f)+c.a2[i+1]*f};
 for(let rep=0;rep<N;rep++){
  let y=sv*normal(),nw=sn*normal();
  for(let i=0;i<m;i++){let e=sd[i]*normal();r[i]=e;q[i]=e*e;y+=tg[i]*e}
  let idx=reml(q),p=grid[idx],c=cal[Math.min(idx,GMAX)],old=y,pg=p.g;for(let i=0;i<m;i++)old-=pg[i]*r[i];
  sum+=idx;largest=Math.max(largest,idx);
  for(let alt=0;alt<=1;alt++){
   let d=alt?-.8:0,z=(old+d)/p.so,a=Math.abs(z);if(a<=low)continue;
   let zn=(nw+d)/p.sn,stat=Math.abs(p.sw*z+p.sc*zn),m2=tail(stat,z,p.w)<=level2(c,a);
   for(let rule=0;rule<=1;rule++){if(rule&&a>=hi)continue;
    let row=rows[2*alt+rule];row[0]++;row[1]+=stat>1.2&&p1(stat,p.w,rule)<=c.a1[rule];row[2]+=m2;row[3]+=stat>hi}
  }
 }
 return {tau,networks:N,meanTauHat:sum/(100*N),maxTauHat:largest/100,rows}
}
function table(){
 let cal=load();if(!cal)throw Error('calibration not found: run "node random_effects.cjs calibrate" first');
 let res=[.2,.4].map(tau=>simulate(tau,cal)),pc=(x,n)=>(100*x/n).toFixed(2);
 let md=['|τ|Rule|Selected null|Type I M1|Type I M2|Type I unadjusted|Selected alternative|Power M1|Power M2|','|---:|---|---:|---:|---:|---:|---:|---:|---:|'];
 for(const s of res)for(let rule=0;rule<=1;rule++){let n=s.rows[rule],a=s.rows[2+rule];
  md.push(`|${s.tau}|${rule?'II':'I'}|${n[0]}|${pc(n[1],n[0])}|${pc(n[2],n[0])}|${pc(n[3],n[0])}|${a[0]}|${pc(a[1],a[0])}|${pc(a[2],a[0])}|`)}
 fs.writeFileSync(path.join(__dirname,'table10-counts.json'),res.map(s=>JSON.stringify(s)).join('\n')+'\n');
 fs.writeFileSync(path.join(__dirname,'table10.md'),md.join('\n')+'\n');
 return md.join('\n')
}
if(require.main===module){
 let [cmd,a,b]=process.argv.slice(2);
 if(cmd==='calibrate')console.log(calibrate(a===undefined?0:+a,b===undefined?GMAX:+b));
 else if(cmd==='table')console.log(table());
 else if(!cmd){if(!load())calibrate();console.log(table())}
 else throw Error('unknown command')
}
module.exports={grid,reml,p1,calibrate1,calibrate2,simulate,load};
