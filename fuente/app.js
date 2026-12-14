import * as THREE from 'three';
import {GLTFLoader} from 'three/addons/loaders/GLTFLoader.js';
import {DRACOLoader} from 'three/addons/loaders/DRACOLoader.js';
import {MeshoptDecoder} from 'three/addons/libs/meshopt_decoder.module.js';
import {RoomEnvironment} from 'three/addons/environments/RoomEnvironment.js';
import {estimatePose} from './pose.js';

const $=id=>document.getElementById(id);
const video=$('video'), view=$('view');
const renderer=new THREE.WebGLRenderer({canvas:view,alpha:true,antialias:true});
renderer.toneMapping=THREE.ACESFilmicToneMapping;
const scene=new THREE.Scene();
scene.environment=new THREE.PMREMGenerator(renderer).fromScene(new RoomEnvironment(),.04).texture;
scene.environmentIntensity=.7;
const sun=new THREE.DirectionalLight(0xffffff,1.6); sun.position.set(1,2,3); scene.add(sun);
const camera=new THREE.PerspectiveCamera(); camera.matrixAutoUpdate=false;
const anchor=new THREE.Group(); anchor.visible=false; scene.add(anchor);
const holder=new THREE.Group(); anchor.add(holder);

const loader=new GLTFLoader();
loader.setDRACOLoader(new DRACOLoader().setDecoderPath('vendor/draco/'));
loader.setMeshoptDecoder(MeshoptDecoder);
let mixer=null, request=0;
function status(text,cls=''){const s=$('status'); s.textContent=text; s.className=cls;}
function note(text){const n=$('note'); n.textContent=text; n.hidden=!text; clearTimeout(note.t); if(text) note.t=setTimeout(()=>n.hidden=true,5000);}
function dispose(o){o.traverse(m=>{if(m.geometry)m.geometry.dispose(); [].concat(m.material||[]).forEach(x=>{Object.values(x).forEach(v=>v&&v.isTexture&&v.dispose()); x.dispose();});});}
async function show(buffer){
  const id=++request; note('Cargando modelo…');
  const gltf=await loader.parseAsync(buffer,'');
  if(id!==request) return;
  const model=gltf.scene, box=new THREE.Box3().setFromObject(model);
  const size=box.getSize(new THREE.Vector3()), centre=box.getCenter(new THREE.Vector3());
  const k=115/(Math.max(size.x,size.y,size.z)||1);
  const wrap=new THREE.Group(); wrap.add(model); wrap.scale.setScalar(k); wrap.position.copy(centre).multiplyScalar(-k);
  holder.children.forEach(dispose); holder.clear(); holder.add(wrap);
  mixer=null;
  if(gltf.animations.length){mixer=new THREE.AnimationMixer(model); gltf.animations.forEach(a=>mixer.clipAction(a).play());}
  note(''); document.body.dataset.model='ready';
}

// ---- library kept on this tablet
const store=(mode,fn)=>new Promise((ok,bad)=>{
  const open=indexedDB.open('cubo-ar',1);
  open.onupgradeneeded=()=>open.result.createObjectStore('modelos');
  open.onerror=()=>bad(open.error);
  open.onsuccess=()=>{const tx=open.result.transaction('modelos',mode), r=fn(tx.objectStore('modelos'));
    tx.oncomplete=()=>{ok(r.result); open.result.close();}; tx.onabort=tx.onerror=()=>bad(tx.error);};
});
const BUILTIN={'Coronavirus (SARS-CoV-2)':'modelos/coronavirus.glb'};
async function refresh(selected){
  let saved=[]; try{saved=await store('readonly',s=>s.getAllKeys());}catch{}
  const sel=$('model'); sel.replaceChildren();
  Object.keys(BUILTIN).forEach(n=>sel.add(new Option(n,'b:'+n)));
  saved.forEach(n=>sel.add(new Option('★ '+n,'s:'+n)));
  if(selected) sel.value=selected;
  $('remove').hidden=!sel.value.startsWith('s:');
}
async function choose(value){
  $('remove').hidden=!value.startsWith('s:');
  try{
    const name=value.slice(2);
    if(value[0]==='b'){const r=await fetch(BUILTIN[name]); if(!r.ok) throw new Error(); await show(await r.arrayBuffer());}
    else await show(await store('readonly',s=>s.get(name)));
  }catch(e){console.error(e); note('No se pudo cargar el modelo.');}
}
$('model').onchange=e=>choose(e.target.value);
$('file').onchange=async e=>{
  const f=e.target.files[0]; e.target.value=''; if(!f) return;
  if(!/\.glb$/i.test(f.name)){note('Elige un archivo .glb'); return;}
  const buffer=await f.arrayBuffer(), name=f.name.replace(/\.glb$/i,'');
  try{await show(buffer);}catch(err){console.error(err); note('Ese archivo no se pudo leer. Descárgalo de nuevo en formato GLB.'); return;}
  try{await store('readwrite',s=>s.put(buffer,name)); await refresh('s:'+name);}catch{note('El modelo se ve, pero no se pudo guardar en esta tableta.');}
};
$('remove').onclick=async()=>{
  const v=$('model').value; if(!v.startsWith('s:')||!confirm('¿Quitar "'+v.slice(2)+'" de esta tableta?')) return;
  await store('readwrite',s=>s.delete(v.slice(2))); await refresh(); choose($('model').value);
};
$('size').oninput=e=>holder.scale.setScalar(+e.target.value);
$('turn').onclick=()=>holder.rotation.y+=Math.PI/4;
$('full').onclick=()=>document.fullscreenElement?document.exitFullscreen():document.documentElement.requestFullscreen?.();
$('help').onclick=()=>$('helpbox').showModal();

// ---- camera + detection
const detector=new window.AR.Detector({dictionaryName:'ARUCO_MIP_36h12',maxHammingDistance:5});
const work=document.createElement('canvas'), ctx=work.getContext('2d',{willReadFrequently:true});
let facing='environment', stream=null, pose=null, seen=0, lastTime=-1, fresh=true;
const target={p:new THREE.Vector3(), q:new THREE.Quaternion()};
async function startCamera(){
  stream?.getTracks().forEach(t=>t.stop()); stream=null; pose=null;
  stream=await navigator.mediaDevices.getUserMedia({audio:false,video:{facingMode:facing,width:{ideal:1280},height:{ideal:720}}});
  video.srcObject=stream; await video.play();
  document.body.classList.toggle('mirror',stream.getVideoTracks()[0].getSettings().facingMode==='user');
}
$('start').onclick=async()=>{
  if(!navigator.mediaDevices?.getUserMedia){$('error').textContent='Este navegador no permite usar la cámara. Abre el enlace (https) en Chrome.'; return;}
  try{await startCamera(); $('intro').hidden=true; $('bar').hidden=false; $('status').hidden=false;}
  catch(e){$('error').textContent=e.name==='NotAllowedError'?'No diste permiso a la cámara. Actívalo en el candado de la barra de direcciones y vuelve a intentar.':'No se pudo abrir la cámara ('+e.name+').';}
};
$('flip').onclick=async()=>{facing=facing==='environment'?'user':'environment'; try{await startCamera();}catch{note('No se pudo cambiar de cámara.');}};

function detect(){
  const vw=video.videoWidth, vh=video.videoHeight; if(!vw) return;
  const k=Math.min(1,960/Math.max(vw,vh)), w=Math.round(vw*k), h=Math.round(vh*k);
  if(work.width!==w||work.height!==h){work.width=w; work.height=h; renderer.setSize(w,h,false); pose=null;}
  ctx.drawImage(video,0,0,w,h);
  // assumed lens: about 62 degrees across the long side
  const K={f:Math.max(w,h)/2/Math.tan(31*Math.PI/180), cx:w/2, cy:h/2};
  const n=.1*100, far=5000;
  camera.projectionMatrix.set(2*K.f/w,0,0,0, 0,2*K.f/h,0,0, 0,0,-(far+n)/(far-n),-2*far*n/(far-n), 0,0,-1,0);
  camera.projectionMatrixInverse.copy(camera.projectionMatrix).invert();
  const found=detector.detect(ctx.getImageData(0,0,w,h));
  const p=estimatePose(found,K,performance.now()-seen<400?pose:null);
  if(!p) return;
  pose=p; seen=performance.now(); document.body.dataset.used=p.used; document.body.dataset.rms=p.rms.toFixed(2);
  const [a,b,c]=p.R, t=p.t; // camera frame (y down, z forward) -> three.js (y up, z back)
  const m=new THREE.Matrix4().set(a[0],a[1],a[2],t[0], -b[0],-b[1],-b[2],-t[1], -c[0],-c[1],-c[2],-t[2], 0,0,0,1);
  m.decompose(target.p,target.q,new THREE.Vector3());
}
const clock=new THREE.Clock();
renderer.setAnimationLoop(()=>{
  const dt=clock.getDelta(); if(mixer) mixer.update(dt);
  if(!stream) return;
  if(video.currentTime!==lastTime){lastTime=video.currentTime; detect();}
  const visible=performance.now()-seen<450;
  if(visible){
    // smooth small jitters, follow big movements at once
    const jump=fresh||anchor.position.distanceTo(target.p)>40||anchor.quaternion.angleTo(target.q)>.5;
    const a=jump?1:Math.min(1,dt*18);
    anchor.position.lerp(target.p,a); anchor.quaternion.slerp(target.q,a); fresh=false;
    status('Cubo detectado','ok');
  }else{fresh=true; status('Muestra el cubo a la cámara');}
  anchor.visible=visible; renderer.render(scene,camera);
});
refresh().then(()=>choose($('model').value));
if('serviceWorker' in navigator) navigator.serviceWorker.register('sw.js').catch(()=>{});
