// N-body: pair (apsidal precession J, weak damping) + third star + optional fourth body. Units: a_pair=1, G=1, Msun. Times in pair orbits.
const os=require('os');os.setPriority(os.constants.priority.PRIORITY_BELOW_NORMAL);
const [name,mode,m4s,P4s,e4s,norbs,P3s,e3s,js]=process.argv.slice(2);const m4=+m4s,P4=+P4s,e4=+e4s,norb=+norbs,P3=+P3s,e3=+e3s,J=+js;
const [m1,m2,m3]=process.env.MS.split(",").map(Number),M=m1+m2,n=Math.sqrt(M),P=2*Math.PI/n,NS=+(process.env.NS||200),dt=P/NS,gam=2/(norb/8*P);
const orb=(Mt,Pr,e,ph)=>{const a=Math.cbrt(Mt*(Pr*P/2/Math.PI)**2),v=Math.sqrt(Mt/a*(1-e)/(1+e));return [[-a*(1+e)*Math.cos(ph),-a*(1+e)*Math.sin(ph)],[v*Math.sin(ph),-v*Math.cos(ph)]]};
let m=[m1,m2],X=[[m2/M,0],[-m1/M,0]],v0=Math.sqrt(M*(1+3*J)),V=[[0,v0*m2/M],[0,-v0*m1/M]];
// each group: masses, positions, velocities about its own barycentre
function join(mA,XA,VA,mB,XB,VB,o){const a=mA.reduce((s,x)=>s+x,0),b=mB.reduce((s,x)=>s+x,0),t=a+b;const f=(X,d,s)=>X.map(p=>[p[0]+s*d[0],p[1]+s*d[1]]);return [mA.concat(mB),f(XA,o[0],-b/t).concat(f(XB,o[0],a/t)),f(VA,o[1],-b/t).concat(f(VB,o[1],a/t))]}
let i3=2;const Z=[[0,0]];
if(mode=='inner'){[m,X,V]=join(m,X,V,[m4],Z,Z,orb(M+m4,P4,e4,1.));[m,X,V]=join(m,X,V,[m3],Z,Z,orb(M+m4+m3,P3,e3,0));i3=3}
else if(mode=='tert'){const o=orb(m3,P4,e4,1.),B=join([m3-m4],Z,Z,[m4],Z,Z,o);[m,X,V]=join(m,X,V,...B,orb(M+m3,P3,e3,0));i3=[2,3]}
else {[m,X,V]=join(m,X,V,[m3],Z,Z,orb(M+m3,P3,e3,0));if(mode=='outer')[m,X,V]=join(m,X,V,[m4],Z,Z,orb(M+m3+m4,P4,e4,1.))}
const N=m.length,w1=1/(2-Math.cbrt(2)),W=[w1,1-2*w1,w1];const x=new Float64Array(N),y=new Float64Array(N),vx=new Float64Array(N),vy=new Float64Array(N),ax=new Float64Array(N),ay=new Float64Array(N);
for(let i=0;i<N;i++){x[i]=X[i][0];y[i]=X[i][1];vx[i]=V[i][0];vy[i]=V[i][1]}
const T=norb*NS,st=T/2|0;let S=[0,0],Q=0,c=0,mx=0,E3=[0,0],E4=[0,0],D=0,sep0=Math.hypot(x[N-1]-x[0],y[N-1]-y[0]),bad=0;
const ev=(dx,dy,ux,uy,Mt)=>{const h=dx*uy-dy*ux,d=Math.hypot(dx,dy);return [uy*h/Mt-dx/d,-ux*h/Mt-dy/d]};
// smooth osculating e over whole pair orbits
let s=[0,0],k=0,sg=[];
for(let q=0;q<T;q++){for(const w of W){const h=w*dt,g=.5*h;for(let i=0;i<N;i++){x[i]+=g*vx[i];y[i]+=g*vy[i];ax[i]=ay[i]=0}
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){const dx=x[i]-x[j],dy=y[i]-y[j],d2=dx*dx+dy*dy;let f=1/(d2*Math.sqrt(d2));if(j==1)f*=1+3*J/d2;ax[i]-=m[j]*f*dx;ay[i]-=m[j]*f*dy;ax[j]+=m[i]*f*dx;ay[j]+=m[i]*f*dy;
  if(j==1){const rv=(dx*(vx[0]-vx[1])+dy*(vy[0]-vy[1]))/d2*gam;ax[0]-=m2/M*rv*dx;ay[0]-=m2/M*rv*dy;ax[1]+=m1/M*rv*dx;ay[1]+=m1/M*rv*dy}}
 for(let i=0;i<N;i++){vx[i]+=h*ax[i];vy[i]+=h*ay[i];x[i]+=g*vx[i];y[i]+=g*vy[i]}}
 if(q>=st){const e=ev(x[0]-x[1],y[0]-y[1],vx[0]-vx[1],vy[0]-vy[1],M);s[0]+=e[0];s[1]+=e[1];if(++k==NS){s[0]/=k;s[1]/=k;const a=Math.hypot(...s);S[0]+=s[0];S[1]+=s[1];Q+=a*a;mx=Math.max(mx,a);c++;sg.push(a);s=[0,0];k=0;
   if(N>3&&mode=='inner'){const bx=(m1*x[0]+m2*x[1])/M,by=(m1*y[0]+m2*y[1])/M,ux=(m1*vx[0]+m2*vx[1])/M,uy=(m1*vy[0]+m2*vy[1])/M,e=ev(x[2]-bx,y[2]-by,vx[2]-ux,vy[2]-uy,M+m4);E4[0]+=Math.hypot(...e);if(Math.hypot(x[2]-bx,y[2]-by)>1e3)bad=1}}}}
sg.sort((a,b)=>a-b);console.log(JSON.stringify({name,mode,m4,P4,e4,P3,e3,J,mean:Math.hypot(S[0]/c,S[1]/c),med:sg[sg.length>>1],rms:Math.sqrt(Q/c),max:mx,e4mean:E4[0]/c,bad}));
