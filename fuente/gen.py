import numpy as np, json, struct
from skimage.measure import marching_cubes
rng=np.random.default_rng(7)
def lin(h):
    c=np.array([int(h[i:i+2],16) for i in (0,2,4)])/255; return c**2.2
def blob(S,R,C,vox,k=0.007,pad=0.05):
    """smooth union of spheres -> mesh with per-vertex colour"""
    S=np.array(S);R=np.array(R);C=np.array(C)
    lo=(S-R[:,None]).min(0)-pad; hi=(S+R[:,None]).max(0)+pad
    ax=[np.arange(lo[i],hi[i],vox) for i in range(3)]
    P=np.stack(np.meshgrid(*ax,indexing='ij'),-1).astype(np.float32)
    acc=np.zeros(P.shape[:3],np.float32)
    for s,r in zip(S,R):
        d=np.linalg.norm(P-s.astype(np.float32),axis=-1)-r
        acc+=np.exp(-np.clip(d,-.05,.15)/k)
    f=-k*np.log(acc+1e-12)
    v,fc,n,_=marching_cubes(f,0,spacing=(vox,)*3); v+=lo
    d=np.linalg.norm(v[:,None]-S[None],axis=2)-R[None]
    w=np.exp(-(d-d.min(1,keepdims=True))/0.006); col=(w@C)/w.sum(1,keepdims=True)
    return v,fc[:,::-1],col
def orient(v,f):  # ensure outward winding
    a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]]
    vol=np.einsum('ij,ij->i',a-v.mean(0),np.cross(b-a,c-a)).sum()
    return f if vol>0 else f[:,::-1]
def normals(v,f):
    n=np.zeros_like(v); fn=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]])
    for i in range(3): np.add.at(n,f[:,i],fn)
    return n/(np.linalg.norm(n,axis=1,keepdims=True)+1e-12)
def cluster(center,rad,n,r):
    p=rng.normal(size=(n,3)); p/=np.linalg.norm(p,axis=1,keepdims=True)
    p*=rng.random((n,1))**(1/3); return list(center+p*rad),list(r*rng.uniform(.8,1.2,n))
# ---- spike (S) trimer, grows along +y
S=[];R=[];C=[]
for ch,hexc in enumerate(['c62828','e53935','ef6c5a']):
    ph=ch*2*np.pi/3; col=lin(hexc)
    for y in np.linspace(-.01,.22,22):
        a=ph+y*14; S.append([.022*np.cos(a),y,.022*np.sin(a)]);R.append(.019);C.append(col)
    for cen,rad,n in [((.038,.25,0),(.035,.04,.035),22),((.062,.31,0),(.048,.045,.042),38),((.048,.37,.018),(.038,.035,.038),24)]:
        x,y,z=cen; c=np.array([x*np.cos(ph)-z*np.sin(ph),y,x*np.sin(ph)+z*np.cos(ph)])
        p,r=cluster(c,np.array(rad),n,.019); S+=p;R+=r;C+=[col*rng.uniform(.85,1.15) for _ in p]
spike=blob(S,R,C,.0085)
# ---- M protein dimer
S=[];R=[];C=[]
for dx in (-.017,.017):
    p,r=cluster(np.array([dx,.012,0]),np.array([.018,.024,.02]),12,.015); S+=p;R+=r;C+=[lin('e8a33d')*rng.uniform(.85,1.1) for _ in p]
mprot=blob(S,R,C,.008)
# ---- E pentamer
S=[];R=[];C=[]
for i in range(5):
    a=i*2*np.pi/5
    for y in (0,.025,.05):
        S.append([.02*np.cos(a),y,.02*np.sin(a)]);R.append(.015);C.append(lin('43a047'))
eprot=blob(S,R,C,.007)
# ---- nucleoprotein bead
p,r=cluster(np.zeros(3),np.array([.075,.075,.075]),45,.029)
nprot=blob(p,r,[lin('3949ab')*rng.uniform(.8,1.25) for _ in p],.011,k=.008)
# ---- membrane with a quarter cut away
R0,T,vox=1.0,0.12,0.018
ax=np.arange(-1.12,1.12,vox,dtype=np.float32)
X,Y,Z=np.meshgrid(ax,ax,ax,indexing='ij'); rr=np.sqrt(X*X+Y*Y+Z*Z)
bump=0.006*(np.sin(31*X+2*np.sin(17*Y))*np.sin(29*Y+2*np.sin(19*Z))*np.sin(33*Z+2*np.sin(23*X)))
shell=np.abs(rr-R0+bump)-T/2
cut=np.minimum(np.minimum(X,Z),Y+0.25)   # >0 inside removed region
mv,mf,_,_=marching_cubes(np.maximum(shell,cut),0,spacing=(vox,)*3); mv+=ax[0]
r=np.linalg.norm(mv,axis=1); mc=np.where((r>R0)[:,None],lin('8e7cc3'),lin('b9a8dc'))
onc=np.abs(np.minimum(np.minimum(mv[:,0],mv[:,2]),mv[:,1]+.25))<vox*.6
face=np.where((np.abs(r-R0)<T*.22)[:,None],lin('f6e3a1'),lin('d99a2b')); mc=np.where(onc[:,None],face,mc)
membrane=(mv,mf,mc)
def removed(d): return d[0]>-.04 and d[2]>-.04 and d[1]>-.29
def fib(n):
    i=np.arange(n)+.5; y=1-2*i/n; a=i*np.pi*(3-5**.5); s=np.sqrt(1-y*y)
    return np.stack([s*np.cos(a),y,s*np.sin(a)],1)
def quat(d,spin,tilt=0):
    d=d+rng.normal(0,tilt,3); d/=np.linalg.norm(d)
    def mul(a,b):
        x1,y1,z1,w1=a;x2,y2,z2,w2=b
        return np.array([w1*x2+x1*w2+y1*z2-z1*y2,w1*y2-x1*z2+y1*w2+z1*x2,w1*z2+x1*y2-y1*x2+z1*w2,w1*w2-x1*x2-y1*y2-z1*z2])
    q=np.array([d[2],0,-d[0],1+d[1]]); q=q/np.linalg.norm(q) if np.linalg.norm(q)>1e-6 else np.array([1.,0,0,0])
    return mul(q,np.array([0,np.sin(spin/2),0,np.cos(spin/2)])), d
inst={'spike':[],'M':[],'E':[],'N':[]}
sd=[d for d in fib(40) if not removed(d)]
for d in sd:
    q,dd=quat(d,rng.uniform(0,6.3),.07); inst['spike'].append((d*(R0+T/2-.004),q))
for d in fib(520):
    if removed(d) or max(d@s for s in sd)>np.cos(.11): continue
    q,_=quat(d,rng.uniform(0,6.3)); inst['M'].append((d*(R0+T/2-.008),q))
for d in fib(1000)[rng.choice(1000,40,replace=False)]:
    if removed(d) or len(inst['E'])>=14 or max(d@s for s in sd)>np.cos(.11): continue
    q,_=quat(d,0); inst['E'].append((d*(R0+T/2-.008),q))
# N beads inside, linked by the RNA
pts=[]
while len(pts)<30:
    p=rng.uniform(-.78,.78,3)
    if np.linalg.norm(p)<.77 and all(np.linalg.norm(p-q)>.29 for q in pts): pts.append(p)
order=[pts.pop(0)]
while pts:
    j=min(range(len(pts)),key=lambda j:np.linalg.norm(pts[j]-order[-1])); order.append(pts.pop(j))
for p in order:
    q=rng.normal(size=4); inst['N'].append((p,q/np.linalg.norm(q)))
P=[order[0]]+order+[order[-1]]; curve=[]
for i in range(1,len(P)-2):
    a,b,c,d=P[i-1:i+3]
    for t in np.linspace(0,1,24,endpoint=False):
        curve.append(.5*(2*b+(c-a)*t+(2*a-5*b+4*c-d)*t*t+(3*b-a-3*c+d)*t**3))
curve=np.array(curve); tg=np.gradient(curve,axis=0); tg/=np.linalg.norm(tg,axis=1,keepdims=True)
up=np.array([0,1.,0]); n1=[]
for t in tg:
    up=up-t*(up@t); up/=np.linalg.norm(up); n1.append(up.copy())
n1=np.array(n1); n2=np.cross(tg,n1); a=np.arange(len(curve))*.55
curve=curve+.035*(n1*np.cos(a)[:,None]+n2*np.sin(a)[:,None])
curve=curve*np.minimum(1,.86/np.linalg.norm(curve,axis=1))[:,None]
ang=np.linspace(0,2*np.pi,8,endpoint=False)
tv=(curve[:,None]+.018*(n1[:,None]*np.cos(ang)[None,:,None]+n2[:,None]*np.sin(ang)[None,:,None])).reshape(-1,3)
tf=[]
for i in range(len(curve)-1):
    for j in range(8):
        a0=i*8+j;b0=i*8+(j+1)%8;tf+=[[a0,b0,a0+8],[b0,b0+8,a0+8]]
rna=(tv,np.array(tf),np.tile(lin('ffca28'),(len(tv),1)))
# ---- write GLB
blobbuf=bytearray();views=[];acc=[];meshes=[];nodes=[]
def add(arr,type_,ct,target,mm=False):
    while len(blobbuf)%4: blobbuf.append(0)
    b=arr.tobytes(); views.append({'buffer':0,'byteOffset':len(blobbuf),'byteLength':len(b),'target':target}); blobbuf.extend(b)
    d={'bufferView':len(views)-1,'componentType':ct,'count':len(arr),'type':type_}
    if ct==5121: d['normalized']=True
    if mm: d['min']=arr.min(0).tolist(); d['max']=arr.max(0).tolist()
    acc.append(d); return len(acc)-1
def mesh(name,m,rough):
    v,f,c=m
    if name!='Membrana lipidica': f=orient(v,f) if name!='ARN' else f
    n=normals(v,f)
    rgba=np.ones((len(v),4),np.float32); rgba[:,:3]=np.clip(c,0,1)
    attr={'POSITION':add(v.astype(np.float32),'VEC3',5126,34962,True),'NORMAL':add(n.astype(np.float32),'VEC3',5126,34962),
          'COLOR_0':add((rgba*255).round().astype(np.uint8),'VEC4',5121,34962)}
    meshes.append({'name':name,'primitives':[{'attributes':attr,'indices':add(f.astype(np.uint32).reshape(-1),'SCALAR',5125,34963),'material':rough}]})
    return len(meshes)-1
def node(name,m,p=(0,0,0),q=(0,0,0,1)):
    nodes.append({'name':name,'mesh':m,'translation':[float(x) for x in p],'rotation':[float(x) for x in q]})
node('Membrana lipidica',mesh('Membrana lipidica',membrane,0))
node('ARN',mesh('ARN',rna,1))
for key,m,name in [('spike',spike,'Espicula S'),('M',mprot,'Proteina M'),('E',eprot,'Proteina E'),('N',nprot,'Proteina N')]:
    idx=mesh(name,m,0 if key!='spike' else 1)
    for i,(p,q) in enumerate(inst[key]): node(f'{name} {i+1}',idx,p,q)
mats=[{'pbrMetallicRoughness':{'metallicFactor':0,'roughnessFactor':r}} for r in (.6,.42)]
g={'asset':{'version':'2.0'},'scene':0,'scenes':[{'nodes':list(range(len(nodes)))}],'nodes':nodes,'meshes':meshes,'materials':mats,
   'accessors':acc,'bufferViews':views,'buffers':[{'byteLength':len(blobbuf)}]}
j=json.dumps(g).encode(); j+=b' '*(-len(j)%4)
while len(blobbuf)%4: blobbuf.append(0)
open('coronavirus_SARS-CoV-2.glb','wb').write(struct.pack('<III',0x46546C67,2,28+len(j)+len(blobbuf))+struct.pack('<II',len(j),0x4E4F534A)+j+struct.pack('<II',len(blobbuf),0x004E4942)+bytes(blobbuf))
print({k:len(v) for k,v in inst.items()},'tris',{x['name']:acc[x['primitives'][0]['indices']]['count']//3 for x in meshes},'MB',round((28+len(j)+len(blobbuf))/1e6,1))
# winding checks
def vol(v,f): a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]]; return float(np.einsum('ij,ij->i',a,np.cross(b,c)).sum()/6)
print('membrane volume',round(vol(mv,mf),3),'(esperado ~+1.1)')
nn=normals(rna[0],rna[1]); print('rna outward',float(np.einsum('ij,ij->i',nn,rna[0]-np.repeat(curve,8,0)).mean())>0)
