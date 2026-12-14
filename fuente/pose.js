// Cube geometry (mm) and pose estimation from any visible markers.
export const EDGE = 60, MARK = 22;
// face order 1..6 : normal n, paper-right u, paper-up v (as folded from the printed net)
const FACES = [
  [[0,1,0],[1,0,0],[0,0,-1]], [[-1,0,0],[0,0,1],[0,1,0]], [[0,0,1],[1,0,0],[0,1,0]],
  [[1,0,0],[0,0,-1],[0,1,0]], [[0,-1,0],[1,0,0],[0,0,1]], [[0,0,-1],[1,0,0],[0,-1,0]]];
const ORIGINS = [[5.5,32.5],[32.5,32.5],[5.5,5.5],[32.5,5.5]]; // lower-left of each marker
export const MARKERS = [];
FACES.forEach(([n,u,v]) => ORIGINS.forEach(([ox,oy]) => {
  const at = (x,y) => [0,1,2].map(i => n[i]*EDGE/2 + u[i]*(x-EDGE/2) + v[i]*(y-EDGE/2));
  MARKERS.push({ n,u,v, c: at(ox+MARK/2, oy+MARK/2),
    pts: [at(ox,oy+MARK), at(ox+MARK,oy+MARK), at(ox+MARK,oy), at(ox,oy)] }); // TL TR BR BL
}));
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const unit=a=>{const l=Math.hypot(...a)||1;return a.map(x=>x/l)};
const mv=(R,p)=>[dot(R[0],p),dot(R[1],p),dot(R[2],p)];
const mm=(A,B)=>A.map(r=>[0,1,2].map(j=>r[0]*B[0][j]+r[1]*B[1][j]+r[2]*B[2][j]));
function rodrigues(w){
  const th=Math.hypot(...w); if(th<1e-12) return [[1,0,0],[0,1,0],[0,0,1]];
  const [x,y,z]=w.map(a=>a/th), c=Math.cos(th), s=Math.sin(th), k=1-c;
  return [[c+x*x*k,x*y*k-z*s,x*z*k+y*s],[y*x*k+z*s,c+y*y*k,y*z*k-x*s],[z*x*k-y*s,z*y*k+x*s,c+z*z*k]];
}
function solve(A,b){ // Gaussian elimination with pivoting
  const n=b.length, M=A.map((r,i)=>[...r,b[i]]);
  for(let c=0;c<n;c++){
    let p=c; for(let r=c+1;r<n;r++) if(Math.abs(M[r][c])>Math.abs(M[p][c])) p=r;
    [M[c],M[p]]=[M[p],M[c]]; if(Math.abs(M[c][c])<1e-12) return null;
    for(let r=c+1;r<n;r++){const f=M[r][c]/M[c][c]; for(let k=c;k<=n;k++) M[r][k]-=f*M[c][k];}
  }
  const x=new Array(n).fill(0);
  for(let r=n-1;r>=0;r--){let s=M[r][n]; for(let k=r+1;k<n;k++) s-=M[r][k]*x[k]; x[r]=s/M[r][r];}
  return x;
}
function residuals(P,obs,pose,K){
  const out=[];
  for(let i=0;i<P.length;i++){
    const X=mv(pose.R,P[i]), x=X[0]+pose.t[0], y=X[1]+pose.t[1], z=Math.max(X[2]+pose.t[2],1);
    out.push(K.f*x/z+K.cx-obs[i][0], K.f*y/z+K.cy-obs[i][1]);
  }
  return out;
}
const sq=r=>r.reduce((s,x)=>s+x*x,0);
function refine(P,obs,start,K){
  let pose=start, r=residuals(P,obs,pose,K), e=sq(r), lam=1e-3;
  const step=(p,d)=>({R:mm(rodrigues([d[0],d[1],d[2]]),p.R), t:[p.t[0]+d[3],p.t[1]+d[4],p.t[2]+d[5]]});
  for(let it=0;it<25;it++){
    const J=[];
    for(let k=0;k<6;k++){
      const d=[0,0,0,0,0,0], h=k<3?1e-5:1e-3; d[k]=h;
      const r2=residuals(P,obs,step(pose,d),K); J.push(r2.map((v,i)=>(v-r[i])/h));
    }
    const A=J.map(a=>J.map(b=>a.reduce((s,v,i)=>s+v*b[i],0))), g=J.map(a=>-a.reduce((s,v,i)=>s+v*r[i],0));
    for(let k=0;k<6;k++) A[k][k]*=1+lam;
    const d=solve(A,g); if(!d) break;
    const next=step(pose,d), r2=residuals(P,obs,next,K), e2=sq(r2);
    if(e2<e){const done=e-e2<1e-6*e; pose=next; r=r2; e=e2; lam*=.3; if(done) break;} else lam*=10;
  }
  return {R:pose.R,t:pose.t,rms:Math.sqrt(e/P.length)};
}
// initial pose from the homography of a single square marker
function fromMarker(det,K){
  const m=MARKERS[det.id], h=MARK/2, loc=[[-h,h],[h,h],[h,-h],[-h,-h]], A=[], b=[];
  loc.forEach(([x,y],i)=>{
    const u=(det.corners[i].x-K.cx)/K.f, v=(det.corners[i].y-K.cy)/K.f;
    A.push([x,y,1,0,0,0,-u*x,-u*y]); b.push(u); A.push([0,0,0,x,y,1,-v*x,-v*y]); b.push(v);
  });
  const s=solve(A,b); if(!s) return null;
  let h1=[s[0],s[3],s[6]], h2=[s[1],s[4],s[7]], h3=[s[2],s[5],1];
  const l=(Math.hypot(...h1)+Math.hypot(...h2))/2;
  const r1=unit(h1), d=dot(r1,h2), r2=unit(h2.map((x,i)=>x-d*r1[i])), r3=cross(r1,r2);
  const Rl=[0,1,2].map(i=>[r1[i],r2[i],r3[i]]);
  const R=mm(Rl,[m.u,m.v,m.n]), Rc=mv(R,m.c);
  return {R, t:h3.map((x,i)=>x/l-Rc[i])};
}
const size=d=>d.corners.reduce((s,c,i)=>{const n=d.corners[(i+1)%4];return s+Math.hypot(n.x-c.x,n.y-c.y)},0);
export function estimatePose(dets,K,prev){
  let list=dets.filter(d=>d.id<24).sort((a,b)=>size(b)-size(a));
  for(let round=0; round<3 && list.length; round++){
    const P=[],obs=[];
    list.forEach(d=>MARKERS[d.id].pts.forEach((p,i)=>{P.push(p);obs.push([d.corners[i].x,d.corners[i].y])}));
    const starts=list.slice(0,3).map(d=>fromMarker(d,K)).filter(Boolean); if(prev) starts.push(prev);
    let best=null;
    for(const s of starts){const p=refine(P,obs,s,K); if(p.t[2]>0 && (!best||p.rms<best.rms)) best=p;}
    if(!best) return null;
    if(best.rms<Math.max(3,K.f*.005)) return {...best, used:list.length};
    // drop the marker that fits worst and try again
    const err=list.map(d=>sq(residuals(MARKERS[d.id].pts,d.corners.map(c=>[c.x,c.y]),best,K)));
    list.splice(err.indexOf(Math.max(...err)),1);
  }
  return null;
}
