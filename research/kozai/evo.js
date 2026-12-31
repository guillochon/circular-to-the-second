// Quadrupole Kozai-Lidov cycles + tidal/rotational precession + tidal damping (Hut 1981, pseudo-synchronous). See evo.py for the units.
const os=require('os');os.setPriority(os.constants.priority.PRIORITY_BELOW_NORMAL);
const [seed,r0,td,n,tl,noT]=process.argv.slice(2).map(Number);let s=seed*7919+13;const rnd=()=>{s|=0;s=s+0x6D2B79F5|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296};
const fe=x=>{const f3=1+15/4*x+15/8*x*x+5/64*x**3,f4=1+1.5*x+x*x/8,f5=1+3*x+3/8*x*x,f2=1+7.5*x+45/8*x*x+5/16*x**3;return Math.pow(1-x,-6.5)*(18*f3-11*f4*f2/f5)/7};
function rhs(y,d){const [a1,a2,a3,j1,j2,j3,a]=y;const x=Math.min(a1*a1+a2*a2+a3*a3,.98),q=1-x,jj=Math.sqrt(q),k=a*Math.sqrt(a),am=Math.pow(a,-6.5),gx=r0*am*(1+1.5*x+x*x/8)/(q**5)/jj;const D=noT?0:-fe(x)/td*am;
 // n=(0,0,1): v x n=(v2,-v1,0)
 const cx=j2*a3-j3*a2,cy=j3*a1-j1*a3,cz=j1*a2-j2*a1,z=2*k+gx;d[0]=k*(j3*a2-5*a3*j2)+z*cx+D*a1;d[1]=k*(-j3*a1+5*a3*j1)+z*cy+D*a2;d[2]=z*cz+D*a3;const g=D*x/q;d[3]=k*(j3*j2-5*a3*a2)-g*j1;d[4]=k*(-j3*j1+5*a3*a1)-g*j2;d[5]=-g*j3;d[6]=2*x*D/q*a}
const k1=new Float64Array(7),k2=new Float64Array(7),k3=new Float64Array(7),k4=new Float64Array(7),w=new Float64Array(7),T0=Date.now(),out=[];
for(let i=0;i<n&&Date.now()-T0<tl*1000;i++){const m=Math.pow(r0/3,.125),ai=m*Math.exp(Math.log(1.02)+rnd()*Math.log(3)),c=1.5*rnd()-.75,sn=Math.sqrt(1-c*c),ph=2*Math.PI*rnd(),e0=.03,jj=Math.sqrt(1-e0*e0);
 // j=(sn,0,c); perpendicular unit vectors (0,1,0) and (-c,0,sn)
 const y=Float64Array.from([-c*Math.sin(ph)*e0,Math.cos(ph)*e0,sn*Math.sin(ph)*e0,sn*jj,0,c*jj,ai]);let t=0,ex=0,aq=0,te=0,emax=0,un=true,st=0,e=e0;
 for(;st<1.2e6;st++){const x=Math.min(y[0]*y[0]+y[1]*y[1]+y[2]*y[2],.98),a=y[6],am=Math.pow(a,-6.5),q=1-x;e=Math.sqrt(x);if(e>emax)emax=e;const s2=1-y[5]*y[5]/(y[3]*y[3]+y[4]*y[4]+y[5]*y[5]);un=5*s2>2+r0*Math.pow(a,-8);if(un){ex=e;aq=a;te=t}else if(t-te>8)break;
  const h=.15/(4*a*Math.sqrt(a)+r0*am*(1+1.5*x)/q**5+(noT?0:fe(x)/td*am));rhs(y,k1);for(let v=0;v<7;v++)w[v]=y[v]+h/2*k1[v];rhs(w,k2);for(let v=0;v<7;v++)w[v]=y[v]+h/2*k2[v];rhs(w,k3);for(let v=0;v<7;v++)w[v]=y[v]+h*k3[v];rhs(w,k4);for(let v=0;v<7;v++)y[v]+=h/6*(k1[v]+2*k2[v]+2*k3[v]+k4[v]);t+=h;if(noT&&t>200)break;if(!noT&&t>60*td)break}
 let a=y[6];const hot=st>=1.2e6;let tt=t;if(!un){let x=e*e;const L=a*(1-x);for(let z=0;z<2e6&&x>1e-4;z++){a=L/(1-x);const g=fe(x)/td*Math.pow(a,-6.5),h=.01/g;x*=Math.exp(-2*g*h);tt+=h}a=L/(1-x);e=Math.sqrt(x);t=tt}const tau=td*Math.pow(a,6.5);out.push([r0,td,ai,c,ex,aq,a,e,emax,(un||hot)?1:0,e*Math.exp((t-te)/tau),r0*Math.pow(a,-8),st].map(v=>+v.toPrecision(5)))}
console.log(JSON.stringify(out));
