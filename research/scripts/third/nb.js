// damped inner binary + eccentric tertiary (coplanar); steady eclipse offset against the secular formula
const os=require('os');os.setPriority(os.constants.priority.PRIORITY_BELOW_NORMAL);
const C=[[1.2,.8,.5,40,.4,0],[1.2,.8,.5,40,.4,3e-4],[1.2,.8,.5,40,.4,3e-3],[1.2,.8,.5,80,.4,1e-3],[1,1,.5,40,.4,3e-4],[1.2,.8,.5,40,0,3e-4]];
const [m1,m2,m3,PR,e3,J]=C[+process.argv[2]],norb=+(process.argv[3]||40000),damp=norb/12,NS=100;
const M=m1+m2,P=2*Math.PI/Math.sqrt(M),n=Math.sqrt(M),a3=Math.cbrt(PR*PR*(M+m3)/M),th=2.1,dt=P/NS,gam=2/(damp*P);
let x=1,y=0,u=0,v=Math.sqrt(M*(1+3*J)),ap=a3*(1+e3),X=ap*Math.cos(th),Y=ap*Math.sin(th),va=Math.sqrt((M+m3)/a3*(1-e3)/(1+e3)),U=-va*Math.sin(th),V=va*Math.cos(th);
const w1=1/(2-Math.cbrt(2)),W=[w1,1-2*w1,w1],f1=m2/M,f2=m1/M,O=[];
for(let i=0;i<norb*NS;i++){const y0=y,p0=v*dt;
 for(const w of W){const h=w*dt,g=.5*h;x+=g*u;y+=g*v;X+=g*U;Y+=g*V;
  const d2=x*x+y*y,d=Math.sqrt(d2),k=-M/(d2*d)*(1+3*J/d2)-gam*(u*x+v*y)/d2;
  const ax=X+f1*x,ay=Y+f1*y,bx=X-f2*x,by=Y-f2*y,A=1/Math.pow(ax*ax+ay*ay,1.5),B=1/Math.pow(bx*bx+by*by,1.5);
  u+=h*(k*x+m3*(bx*B-ax*A));v+=h*(k*y+m3*(by*B-ay*A));const q=-(M+m3)/M*h;U+=q*(m1*ax*A+m2*bx*B);V+=q*(m1*ay*A+m2*by*B);
  x+=g*u;y+=g*v;X+=g*U;Y+=g*V}
 if(y0*y<0){const p1=v*dt;let s=y0/(y0-y);for(let j=0;j<6;j++){const f=(2*s**3-3*s*s+1)*y0+(s**3-2*s*s+s)*p0+(3*s*s-2*s**3)*y+(s**3-s*s)*p1,g=(6*s*s-6*s)*y0+(3*s*s-4*s+1)*p0+(6*s-6*s*s)*y+(3*s*s-2*s)*p1;s-=f/g}
  const H=X*V-Y*U,mu=M+m3,D=Math.hypot(X,Y);O.push([(i+s)*dt,x>0?1:-1,Math.atan2(-U*H/mu-Y/D,V*H/mu-X/D)])}}
let S=[];for(let i=1;i<O.length-1;i++)if(O[i][1]>0&&O[i][0]>.7*norb*P)S.push([(O[i][0]-.5*(O[i-1][0]+O[i+1][0]))/P*Math.PI/2,O[i][2]]);
let cc=0,cs=0,ss=0,xc=0,xs=0;for(const[q,w]of S){const c=Math.cos(w),s=Math.sin(w);cc+=c*c;cs+=c*s;ss+=s*s;xc+=q*c;xs+=q*s}
const D=cc*ss-cs*cs,c1=(xc*ss-xs*cs)/D,c2=(xs*cc-xc*cs)/D;let r=0,mx=0;for(const[q,w]of S){const z=q-c1*Math.cos(w)-c2*Math.sin(w);r+=z*z}
const al=1/a3,e2=1-e3*e3,g1=.75*n*m3/M*al**3*e2**-1.5,oc=15/16*n*m3/M*(m1-m2)/M*al**4*e3*e2**-2.5,g3=.75*n/PR*m1*m2/M/M*al*al/e2**2,gx=3*J*n;
console.log(`dm=${(m1-m2).toFixed(1)} P3/P=${PR} e3=${e3} J=${J}: forced e measured ${Math.hypot(c1,c2).toExponential(2)} formula ${(oc/(g1+gx-g3)).toExponential(2)}; wobble rms ${Math.sqrt(r/S.length).toExponential(1)}; draft scale ${(m3/M/PR**2).toExponential(1)}`);
