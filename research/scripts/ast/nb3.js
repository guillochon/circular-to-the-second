// 3-D version of nb.js: tilted outer orbit; mean inner eccentricity vector over the last outer periods
const os=require('os');os.setPriority(os.constants.priority.PRIORITY_BELOW_NORMAL);
const [tilt,PR,e3,J,nodd]=process.argv.slice(2).map(Number),m1=1.2,m2=.8,m3=.5,NS=80,M=m1+m2,P=2*Math.PI/Math.sqrt(M),n=Math.sqrt(M),norb=+(process.argv[7]||16000),gam=2/(norb/10*P),a3=Math.cbrt(PR*PR*(M+m3)/M),dt=P/NS;
const it=tilt*Math.PI/180,O=nodd*Math.PI/180;
const Xn=[Math.cos(O),Math.sin(O),0],Yn=[-Math.cos(it)*Math.sin(O),Math.cos(it)*Math.cos(O),Math.sin(it)];
let r=Xn.slice(),vv=Math.sqrt(M*(1+3*J)),v=Yn.map(q=>q*vv),va=Math.sqrt((M+m3)/a3*(1-e3)/(1+e3));let X=[-a3*(1+e3),0,0],V=[0,-va,0];
const w1=1/(2-Math.cbrt(2)),W=[w1,1-2*w1,w1],f1=m2/M,f2=m1/M;const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const N=norb*NS,win=Math.round(6*PR)*NS;let S=[0,0,0],L=[0,0,0],U=[0,0,0],NN=[0,0,0],c=0;
for(let i=0;i<N;i++){for(const w of W){const h=w*dt,g=.5*h;for(let k=0;k<3;k++){r[k]+=g*v[k];X[k]+=g*V[k]}
  let d2=0,rv=0,A=0,B=0;const a=[0,0,0],b=[0,0,0];for(let k=0;k<3;k++){d2+=r[k]*r[k];rv+=r[k]*v[k];a[k]=X[k]+f1*r[k];b[k]=X[k]-f2*r[k];A+=a[k]*a[k];B+=b[k]*b[k]}
  A=Math.pow(A,-1.5);B=Math.pow(B,-1.5);const kk=-M/(d2*Math.sqrt(d2))*(1+3*J/d2)-gam*rv/d2,q=-(M+m3)/M*h;
  for(let k=0;k<3;k++){v[k]+=h*(kk*r[k]+m3*(b[k]*B-a[k]*A));V[k]+=q*(m1*a[k]*A+m2*b[k]*B)}for(let k=0;k<3;k++){r[k]+=g*v[k];X[k]+=g*V[k]}}
 if(i>=N-win){const l=cross(r,v),d=Math.hypot(...r),e=cross(v,l),R=Math.hypot(...X),l3=cross(X,V),E3=cross(V,l3);for(let k=0;k<3;k++){S[k]+=e[k]/M-r[k]/d;L[k]+=l[k];NN[k]+=l3[k];U[k]+=E3[k]/(M+m3)-X[k]/R}c++}}
const u=a=>{const s=Math.hypot(...a);return a.map(q=>q/s)};console.log(JSON.stringify({tilt,PR,e3,J,e:S.map(q=>q/c),j:u(L),n:u(NN),u:u(U)}));
