//@ts-check
import {worldToView} from './renderCamera.js';

function compile(gl,vs,fs) {
  const program = gl.createProgram();
  [gl.VERTEX_SHADER,gl.FRAGMENT_SHADER].forEach((type,i)=>{
    const shader = gl.createShader(type);
    gl.shaderSource(shader,[vs,fs][i]);
    gl.compileShader(shader);
    if (!gl.getShaderParameter(shader,gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(shader));
    gl.attachShader(program,shader);
    gl.deleteShader(shader);
  });
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program,gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
  const count = gl.getProgramParameter(program,gl.ACTIVE_UNIFORMS);
  program.uniforms = Object.fromEntries(Array.from({length:count},(_,i)=>{
    const {name} = gl.getActiveUniform(program,i);
    return [name,gl.getUniformLocation(program,name)];
  }));
  return program;
}

// Positive depth, with the far plane at infinity.
const near = 0.1;
const projection = `
  const float nearZ = ${near};
  uniform mat4 mv;
  uniform vec4 view;
  vec4 project(vec3 p) {
    return vec4(view.xy*p.xy, p.z-2.0*nearZ, p.z);
  }
`;

const vertex = `#version 300 es
  layout(location=0) in vec3 position;
  layout(location=1) in vec3 rgb;
  uniform float size;
  out vec3 pos, tint;
  ${projection}
  void main() {
    pos = (mv*vec4(position,1)).xyz;
    gl_Position = project(pos);
    gl_PointSize = size;
    tint = rgb;
  }
`;

const fragment = `#version 300 es
  precision highp float;
  in vec3 pos, tint;
  uniform vec4 color;
  out vec4 final;
  void main() {
    vec3 n = normalize(cross(dFdx(pos),dFdy(pos)));
    vec3 l = normalize(vec3(-1,-1,2));
    float diffuse = max(0.3,dot(n,l));
    float specular = pow(max(0.0,dot(normalize(-pos),reflect(-l,n))),12.0);
    final = vec4(diffuse*tint + 0.3*specular,1) * color.a;
  }
`;

const fragmentPoint = `#version 300 es
  precision highp float;
  uniform vec4 color;
  out vec4 final;
  void main() {
    float r = length(gl_PointCoord*2.0-1.0);
    if (r >= 1.0) discard;
    final = vec4(color.rgb,1) * color.a * (1.0-pow(r,10.0));
  }
`;

// One strip per segment. Clip before dividing by depth so a segment crossing
// the eye retains its screen-space normal.
const vertexLine = `#version 300 es
  layout(location=0) in vec3 start;
  layout(location=1) in vec3 endPoint;
  uniform float size;
  ${projection}
  void main() {
    vec3 a = (mv*vec4(start,1)).xyz, b = (mv*vec4(endPoint,1)).xyz;
    if (max(a.z,b.z)<nearZ) { gl_Position = vec4(0,0,-2,1); return; }
    if (a.z<nearZ) a = mix(a,b,(nearZ-a.z)/(b.z-a.z));
    if (b.z<nearZ) b = mix(b,a,(nearZ-b.z)/(a.z-b.z));
    vec2 d = b.xy/b.z-a.xy/a.z;
    vec2 n = vec2(-d.y,d.x)/max(length(d),1e-8);
    vec4 p = project(gl_VertexID<2 ? a : b);
    p.xy += n*view.zw*p.w*size*((gl_VertexID&1)==0 ? -1.0 : 1.0);
    gl_Position = p;
  }
`;

const fragmentLine = `#version 300 es
  precision highp float;
  uniform vec4 color;
  out vec4 final;
  void main() { final = vec4(color.rgb,1)*color.a; }
`;

// Each glyph indexes one cell in the font atlas.
const vertexFont = `#version 300 es
  layout(location=0) in float glyph;
  uniform vec4 offset;
  uniform float size;
  out vec2 tex;
  ${projection}
  void main() {
    vec2 corner = vec2(gl_VertexID&1,gl_VertexID>>1);
    tex = vec2((glyph+corner.x)/offset.w,1.0-corner.y);
    vec4 p = project(offset.xyz);
    p.xy += (corner+vec2(float(gl_InstanceID)+0.4,0.1))*vec2(1,1.5)*size*view.zw*p.w;
    gl_Position = p;
  }
`;

const fragmentFont = `#version 300 es
  precision highp float;
  in vec2 tex;
  uniform vec4 color;
  uniform sampler2D fontTexture;
  out vec4 final;
  void main() {
    final = vec4(color.rgb,1)*color.a*texture(fontTexture,tex).r;
  }
`;

const range = (start,count)=>Array.from({length:count},(_,i)=>String.fromCharCode(start+i)).join('');
const subscripts = range(0x2080,10);
const glyphs = range(32,95)+'∞≅¹²³'+subscripts+'⋀⋁∆⋅·';
function createContext(Goptions) {
  const canvas = document.createElement('canvas'), alpha = Goptions.alpha??true;
  const gl = canvas.getContext('webgl2',{alpha, antialias:true});
  if (!gl) throw Error('WebGL2 support required.');
  Object.assign(canvas.style, {width:Goptions.width||'100%', height:Goptions.height||'100%', touchAction:'none'}, Goptions.style);
  if (!alpha) gl.clearColor(1,1,1,1);
  gl.enable(gl.DEPTH_TEST);
  gl.depthFunc(gl.LEQUAL);
  gl.enable(gl.BLEND);
  gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);

  const fw = 33, font = Object.assign(document.createElement('canvas'),{width:glyphs.length*fw,height:48});
  const ctx = font.getContext('2d',{alpha:false});
  ctx.fillStyle = 'white'; ctx.font = '48px Lucida console, monospace';
  // Use the same digits on systems without Unicode subscript glyphs.
  [...glyphs].forEach((x,i)=>{
    const digit = subscripts.indexOf(x);
    if (digit < 0) return ctx.fillText(x,i*fw,40);
    ctx.save();
    ctx.translate(i*fw+3,46);
    ctx.scale(0.78,0.73);
    ctx.fillText(String(digit),0,0);
    ctx.restore();
  });
  var ftx = gl.createTexture(); gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, ftx);
  gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, font);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
  return Object.assign(canvas, {
    gl, meshes:new WeakMap(), stream:{}, text:gl.createBuffer(),
    program:compile(gl,vertex,fragment), programFont:compile(gl,vertexFont,fragmentFont),
    programPoint:compile(gl,vertex,fragmentPoint), programLine:compile(gl,vertexLine,fragmentLine)
  });
}

function rotor2matrix(options,rotor) {
  return ['e1','e2','e3','e0'].flatMap(b=>{
    const v = options.Element.vector();
    v[b] = 1;
    const p = rotor.sw(v.dual()).undual();
    return [p.e1,p.e2,p.e3,p.e0];
  });
}

// Higher-dimensional cameras have already been applied before projection to 3D.
export function viewMatrix(options,Goptions) {
  const cam = (options.p > 3 ? Goptions.viewCamera : worldToView(Goptions)) ?? options.Element.scalar(1);
  const mv = rotor2matrix(options,cam);
  mv[12] += Goptions.posx??0;
  mv[13] += Goptions.posy??0;
  mv[14] += (Goptions.z??options.perspective??5)+(Goptions.posz??0);
  return mv;
}

// Matrices are column major, with translation in the last column.
const multiply = (a,b)=>b.map((_,i)=>{
  const r = i%4, c = i-r;
  return a[r]*b[c]+a[r+4]*b[c+1]+a[r+8]*b[c+2]+a[r+12]*b[c+3];
});
const transform = (m,[,x,y,z])=>[0,1,2].map(i=>m[i]*x+m[i+4]*y+m[i+8]*z+m[i+12]);

function controls(canvas, options) {
  let drag;
  const cursor = e=>{
    const rect = canvas.getBoundingClientRect();
    return [(e.clientX-rect.left)/rect.width*2-1, 1-(e.clientY-rect.top)/rect.height*2];
  };
  if (options.n>4) canvas.oncontextmenu = e=>e.preventDefault();
  function pick(e) {
    const [x,y] = cursor(e), {items,mv,view,width,height} = canvas;
    let hit = {index:-1,depth:Infinity};
    items.forEach((p,index)=>{
      if (!Array.isArray(p) || p.length!=4 || typeof p[0]!='number') return;
      const [a,b,z] = transform(mv,p);
      if (z<near || z>=hit.depth) return;
      const dx = a*view[0]/z-x, dy = b*view[1]/z-y;
      if (Math.hypot(dx*width,dy*height)<canvas.pickSize) hit = {index,depth:z};
    });
    return hit;
  }
  canvas.onpointerdown = e=>{
    if (!canvas.view) return;
    canvas.setPointerCapture(e.pointerId);
    drag = pick(e);
  };
  canvas.onlostpointercapture = ()=>{ drag = undefined; };
  canvas.onpointermove = e=>{
    if (!canvas.view) return;
    if (!e.buttons) {
      canvas.style.cursor = pick(e).index >= 0 ? 'pointer' : '';
      return;
    }
    if (!drag || drag.index < 0) return canvas.orbit(e);
    // Invert the rigid view at the selected point's depth.
    const [x,y] = cursor(e), {mv,view} = canvas, {index,depth} = drag;
    const a = x*depth/view[0]-mv[12], b = y*depth/view[1]-mv[13], c = depth-mv[14];
    canvas.movePoint(index,...[0,4,8].map(i=>mv[i]*a+mv[i+1]*b+mv[i+2]*c));
  };
}

const batch = ()=>({points:[], lines:[], triangles:[]});
function append({points,lines,triangles}, item) {
  if (!item?.length) return;
  if (typeof item[0] == 'number') {
    if (item.length == 4 && item.every(Number.isFinite)) points.push(...item.slice(1));
    return item.slice(1);
  }
  if (!item.every(p=>p?.length == 4 && p.every(Number.isFinite))) return;
  const vertices = item.map(p=>p.slice(1));
  if (item.length == 2) lines.push(...vertices.flat());
  else if (item.length == 4) {
    const [a,b,c,d] = vertices;
    triangles.push(...a,...b,...c,...a,...c,...d);
  } else if (item.length%3 == 0) vertices.forEach(p=>triangles.push(...p));
  return vertices[0].map((_,i)=>vertices.reduce((a,p)=>a+p[i],0)/item.length);
}

function grid(size) {
  const data = batch();
  for (let i=-10; i<=10; ++i) {
    const t = size*i/10;
    data.lines.push(t,-size,size,t,-size,-size, size,-size,t,-size,-size,t,
                    t,size,size,t,-size,size, size,t,size,-size,t,size,
                    -size,t,size,-size,t,-size, -size,size,t,-size,-size,t);
  }
  return data;
}

// Dynamic batches share buffers. A cached mesh owns its buffers in this context.
function upload(gl, data, buffers = {}, dynamic = false) {
  for (const name in data) {
    const values = data[name];
    if (!values?.length) { buffers[name+'Count'] = 0; continue; }
    const indexed = name == 'idx', target = indexed ? gl.ELEMENT_ARRAY_BUFFER : gl.ARRAY_BUFFER;
    gl.bindBuffer(target, buffers[name] ??= gl.createBuffer());
    gl.bufferData(target, indexed ? new Uint32Array(values) : new Float32Array(values),
      dynamic ? gl.DYNAMIC_DRAW : gl.STATIC_DRAW);
    buffers[name+'Count'] = values.length;
  }
  return buffers;
}

function mesh(canvas,item) {
  const {rawdata,idx,color} = item;
  const key = item.source??rawdata, buffers = canvas.meshes.get(key);
  if (buffers?.rawdata !== rawdata) {
    const data = batch();
    if (idx?.length) {
      if (!rawdata.every(p=>p?.length == 4 && p.every(Number.isFinite))) return;
      rawdata.forEach(p=>data.triangles.push(...p.slice(1)));
    } else rawdata.forEach(p=>append(data,p));
    const b = upload(canvas.gl,{...data,idx,color},buffers,!!buffers);
    b.rawdata = rawdata;
    canvas.meshes.set(key,b);
  }
  return canvas.meshes.get(key);
}

export function renderGL(items = [], options, Goptions = {}, ctx) {
  if (!ctx) {
    const canvas = createContext(Goptions);
    controls(canvas,options);
    return Object.assign(canvas,{latedraw:true});
  }
  const {gl,program,programLine,programPoint,programFont} = ctx;
  const dpr = Goptions.devicePixelRatio || options.devicePixelRatio || devicePixelRatio || 1;
  const width = Math.max(1,Math.round(ctx.clientWidth*dpr)), height = Math.max(1,Math.round(ctx.clientHeight*dpr));
  if (ctx.width != width) ctx.width = width;
  if (ctx.height != height) ctx.height = height;
  gl.viewport(0,0,width,height);
  gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);

  const distance = Goptions.z??options.perspective??5;
  const scale = options.p >= 3 ? Goptions.scale??1 : 1;
  const focal = (options.perspective??5)*Math.min(width,height)*scale/2;
  const view = [focal/width,focal/height,1/width,1/height];
  const mv = viewMatrix(options,Goptions);
  const diameter = (Goptions.pointRadius??1)*dpr*9;
  Object.assign(ctx,{items,mv,view,pickSize:navigator.maxTouchPoints ? Math.max(Math.min(width,height)/10,diameter) : diameter});
  let color = [0,0,0,1];

  function use(shader,matrix,size) {
    gl.useProgram(shader);
    const u = shader.uniforms;
    gl.uniform4fv(u.color,color);
    gl.uniform4fv(u.view,view);
    if (u.mv) gl.uniformMatrix4fv(u.mv,false,matrix);
    if (u.size) gl.uniform1f(u.size,size);
  }
  function attribute(index,buffer,n,divisor=0,stride=0,offset=0) {
    gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
    gl.enableVertexAttribArray(index);
    gl.vertexAttribPointer(index,n,gl.FLOAT,false,stride,offset);
    gl.vertexAttribDivisor(index,divisor);
  }
  function draw(b,matrix=mv,lineWidth=Goptions.lineWidth??1) {
    if (!b) return;
    if (b.trianglesCount) {
      use(program,matrix,0);
      attribute(0,b.triangles,3);
      if (b.colorCount) attribute(1,b.color,3);
      else gl.vertexAttrib3f(1,color[0],color[1],color[2]);
      if (Goptions.cull) gl.enable(gl.CULL_FACE);
      if (b.idxCount) {
        gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,b.idx);
        gl.drawElements(gl.TRIANGLES,b.idxCount,gl.UNSIGNED_INT,0);
      } else gl.drawArrays(gl.TRIANGLES,0,b.trianglesCount/3);
      gl.disable(gl.CULL_FACE);
      gl.disableVertexAttribArray(1);
    }
    if (b.linesCount) {
      use(programLine,matrix,lineWidth*dpr);
      attribute(0,b.lines,3,1,24);
      attribute(1,b.lines,3,1,24,12);
      gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,4,b.linesCount/6);
      gl.disableVertexAttribArray(1);
    }
    if (b.pointsCount) {
      use(programPoint,matrix,diameter);
      attribute(0,b.points,3);
      gl.drawArrays(gl.POINTS,0,b.pointsCount/3);
    }
  }

  if (Goptions.grid) {
    const size = Goptions.gridSize??1;
    if (ctx.gridSize != size) {
      ctx.gridSize = size;
      ctx.grid = upload(gl,grid(size),ctx.grid);
    }
    color = [0.45,0.45,0.45,0.32];
    gl.depthMask(false);
    draw(ctx.grid,mv,1);
    gl.depthMask(true);
    color = [0,0,0,1];
  }

  const fontSize = (Goptions.fontSize??1)*18*dpr;
  let anchor = [-0.98*distance/view[0],Math.min(0.88,1-1.8*fontSize/height)*distance/view[1],distance];
  function label(text) {
    use(programFont,mv,fontSize);
    gl.uniform4fv(programFont.uniforms.offset,[...anchor,glyphs.length]);
    attribute(0,ctx.text,1,1);
    const chars = Array.from(text,c=>Math.max(0,glyphs.indexOf(c)));
    gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(chars),gl.DYNAMIC_DRAW);
    gl.disable(gl.DEPTH_TEST);
    gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,4,chars.length);
    gl.enable(gl.DEPTH_TEST);
    anchor[1] -= 2*fontSize*anchor[2]/focal;
  }

  let data = batch();
  function flush() {
    if (!data.points.length && !data.lines.length && !data.triangles.length) return;
    draw(upload(gl,data,ctx.stream,true));
    data = batch();
  }
  gl.depthMask(!Goptions.noZ);
  for (const item of items) {
    if (Array.isArray(item)) {
      const center = append(data,item);
      if (center) anchor = transform(mv,[1,...center]);
    } else if (item?.rawdata) {
      flush();
      draw(mesh(ctx,item),item.transform ? multiply(mv,rotor2matrix(options,item.transform)) : mv);
    } else if (typeof item == 'string') {
      flush();
      label(item);
    } else if (typeof item == 'number') {
      flush();
      color = [item>>16&255,item>>8&255,item&255,255-(item>>>24)].map(c=>c/255);
    }
  }
  flush();
  gl.depthMask(true);
  return ctx;
}
