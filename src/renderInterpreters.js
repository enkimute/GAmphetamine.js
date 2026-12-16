//@ts-check

import {worldToView} from './renderCamera.js';

/** Convert graph items to Euclidean coordinates, preserving their scene indices. */
export default function (options) {
  const PointClass = options.classes[Object.keys(options.classes)[options.n-1]];
  const LineClass = options.classes[Object.keys(options.classes)[options.n-2]];
  const PlaneClass = options.classes[Object.keys(options.classes)[options.n-3]];
  // Grade of each type if it is homogeneous, -1 otherwise. (so specialized types like 'point' or 'line' are recognized too)
  const typeGrade = options.types.map(type=>{
    const grades = type.layout.map(blade=>options.grades[options.basis.indexOf(blade)]);
    return grades.every(g=>g == grades[0]) ? grades[0] : -1;
  });
  const isPoint = item=>item instanceof PointClass || typeGrade[item.tp] === options.n-1;
  const isLine  = item=>item instanceof LineClass  || typeGrade[item.tp] === options.n-2;
  const isPlane = item=>item instanceof PlaneClass || typeGrade[item.tp] === options.n-3;
  const vector  = coeffs=>Object.assign(options.Element.vector(), coeffs);
  if (PointClass) var pt  = new PointClass();
  if (LineClass) var lt = new LineClass();
  if (options.Element.vector) {
    var origin = options.Element.vector(); origin.e0 = 1; origin = origin.dual();
  }

  // Projection onto the hyperplane where the remaining depth coordinates sum to zero.
  // Relative depth is zero at the eye and one at the origin, regardless of point weight.
  const persp = options.perspective??5, nearD = 0.1/persp;
  const coef = options.layoutValue;
  function projection(dim) {
    const keep = ['e0','e1','e2','e3'].slice(0,dim+1);
    const axes = (options.types[1]?.layout??[]).filter(b=>!keep.includes(b));
    return v=>{
      const w = coef(v,'e0');
      if (Math.abs(w) <= 0.005) return NaN;
      return axes.length ? 1 + axes.reduce((s,b)=>s+coef(v,b),0)/(w*persp*axes.length) : 1;
    };
  }
  const depth2 = projection(2), depth3 = projection(3);

  // Drag in the projected space while holding the other camera coordinates fixed.
  function movePoint(point,coords,cam,depth) {
    const v = (cam ? cam.sw(point) : point).undual();
    const w = coef(v,'e0')*depth(v);
    v.e1 = coords[0]*w; v.e2 = coords[1]*w;
    if (coords.length == 3) v.e3 = coords[2]*w;
    const moved = cam ? cam.reverse().sw(v.dual()) : v.dual();
    const type = options.types[point.tp];
    point.set(type.layout.filter((_,i)=>!type.fixed?.[i]).map(b=>coef(moved,b)));
  }

  function moveGL(point,coords,Goptions) {
    movePoint(point,coords,options.p>3 && worldToView(Goptions),depth3);
  }
  function moveSVG(point,coords,Goptions) {
    movePoint(point,coords,worldToView(Goptions),depth2);
  }

  // Clip in the source space, where the edge parameter is linear.
  function clip(vertices,z,cut) {
    if (z.every(d=>d<nearD)) return undefined;
    if (!z.some(d=>d<nearD)) return vertices;
    const edge = (i,j)=>cut(vertices[i],vertices[j],(nearD-z[i])/(z[j]-z[i]));
    if (vertices.length == 2) return vertices.map((p,i)=>z[i]<nearD ? edge(i,1-i) : p);
    return vertices.flatMap((p,i)=>{
      const j = (i+1)%vertices.length;
      return [...(z[i]<nearD ? [] : [p]), ...((z[i]<nearD)!=(z[j]<nearD) ? [edge(i,j)] : [])];
    });
  }
  const unit = p=>p.gp(1/coef(p.undual(),'e0'));
  const cut = (a,b,t)=>unit(a).gp(1-t).add(unit(b).gp(t));

  function clipMesh(item,cam) {
    const z = item.data.map(p=>depth3(cam.sw(p).undual()));
    if (!z.some(d=>d<nearD)) return item;
    const data = item.data.slice(), idx = [], color = item.color && Array.from(item.color);
    const edge = (i,j,t)=>{
      if (color) for (let k=0;k<3;++k) color.push(color[3*i+k]*(1-t)+color[3*j+k]*t);
      return data.push(cut(data[i],data[j],t))-1;
    };
    for (let i=0; i<item.idx.length; i+=3) {
      const face = Array.from(item.idx.slice(i,i+3));
      const polygon = clip(face,face.map(j=>z[j]),edge);
      if (!polygon) continue;
      idx.push(...polygon.slice(0,3));
      if (polygon.length == 4) idx.push(polygon[0],polygon[2],polygon[3]);
    }
    // Unused vertices may lie on the eye plane.
    const visible = data[idx[0]];
    return {data:idx.length ? data.map((p,i)=>z[i]<nearD ? visible : p) : [],idx,color};
  }
  const isPointLike = x=>x instanceof options.Element && (isPoint(x) || !!x.grade(options.n-1).find(x=>x));

  // In 4DPGA a motor can have a grade-four component, or even be a point.
  // Prefer an explicit type. For generic multivectors only a pure point grade counts.
  function samplesPoints(p) {
    const type = options.types[p.tp];
    if (type.name == 'motor' || type.name == 'rotor') return false;
    if (type.name == 'point' || isPoint(p)) return true;
    let point = false;
    for (const blade of type.layout) {
      if (!coef(p,blade)) continue;
      if (options.grades[options.basis.indexOf(blade)] != options.n-1) return false;
      point = true;
    }
    return point;
  }

  // The first sample determines how to interpret the entire curve or surface.
  const meshes = new WeakMap();
  function sample(f) {
    const nx = Math.max(2,f.dx||64), ny = f.length == 1 ? 1 : Math.max(2,f.dy||32);
    const data = [], idx = [];
    let points;
    for (let i=0; i<nx; ++i) for (let j=0; j<ny; ++j) {
      const u = i/(nx-1), p = ny == 1 ? f(u) : f(u,j/(ny-1));
      if (!i && !j) points = samplesPoints(p);
      data.push(points ? p : p.sw(origin));
      const k = i*ny+j;
      if (i && j) idx.push(k-ny-1,k-1,k, k-ny-1,k,k-ny);
    }
    return ny == 1 ? {data:data.slice(1).map((p,i)=>[data[i],p])} : {data,idx};
  }

  // Choose a tangent away from the pole of the plane normal.
  function planePatch(plane) {
    const {e1:x,e2:y,e3:z,e0:d} = plane, l = Math.hypot(x,y,z);
    if (!l) return;
    const a = Math.abs(z) < 0.9*l ? [-y,x,0] : [0,-z,y];
    const [u,v,w] = a.map(t=>t*l/Math.hypot(...a));
    const b = [y*w-z*v,z*u-x*w,x*v-y*u];
    return [[1,1],[-1,1],[-1,-1],[1,-1]].map(([s,t])=>
      [0,...[x,y,z].map((n,i)=>-d*n/(l*l)+s*[u,v,w][i]+t*b[i]/l)]);
  }

  var identity;
  // "Interprete" changes multivectors into arrays of euclidean coordinates.
  // it returns a new (equally long!) array where all multivectors are converted.
  // All n-dimensional PGA's are handled in the function below. 
  function interpretePGA(items, options, Goptions, nested, cam = worldToView(Goptions)) {
    if (identity === undefined) {
      identity = new options.classes.even();
      identity.s = 1;
    }
    cam ??= identity;
    const gl = Goptions.renderer == 'gl' && options.p >= 3;
    const project = options.p > (gl ? 3 : 2);
    const depth = gl ? depth3 : depth2;
    const pointRadius = (Goptions.pointRadius??1);
    return items.map(item=>{
      const source = item;
      while (item instanceof Function) {
        if (gl && (item.length == 1 || item.length == 2)) {
          const f = item;
          if (f.length == 1 || !meshes.has(f) || f.update) {
            meshes.set(f,sample(f));
            if (f.update) f.update = false;
          }
          item = meshes.get(f);
          break;
        }
        item = item();
      }
      if (item === undefined) return item;
    // Early bail colors and labels
      if (typeof item === 'number') return item;
      if (typeof item === 'string') return item;
    // Global dualisation flag.  
      if (Goptions.dual && item.dual) item = item.dual();
      if (gl && !project && item instanceof options.Element && isPlane(item)) return planePatch(item);
    // Represent infinite lines by a segment about the closest point to the origin.
      if (options.p > 2 && item instanceof options.Element && isLine(item)) {
         var pl = origin.prj(item).grade(options.n-1).normalized();
         var dl = item.ip(origin).normalized().dual().gp(Goptions.lineScale??Goptions.clip??3);
         item = [pl.add(dl), pl.sub(dl)];
         if (gl && Goptions.dual) return interpretePGA(item,options,{...Goptions,dual:false},true,cam);
      } 
    // Clip segments and polygons with the near plane. (on a copy, the input is never modified)
      if (project && item instanceof Array && item.length >= 2 && item.every(isPointLike)) {
         item = clip(item,item.map(p=>depth(cam.sw(p).undual())),cut);
         if (!item) return undefined;
         if (gl && item.length == 5) item = [item[0],item[1],item[2],item[0],item[2],item[3],item[0],item[3],item[4]];
      }
    // Broadcast over arrays  
      if (item instanceof Array) return interpretePGA(item, options, Goptions, true, cam);
    // Drop loose points behind the near plane. (vertices of clipped shapes are already in front)
      if (project && (gl || !nested) && isPointLike(item)) {
        const v = cam.sw(item).undual(), d = depth(v);
        if (!nested && d < nearD) return undefined;
        if (gl) {
          if (!Number.isFinite(d)) return undefined;
          const w = coef(v,'e0')*d;
          return [Math.sign(w)*pointRadius*0.02,coef(v,'e1')/w,coef(v,'e2')/w,coef(v,'e3')/w];
        }
      }
    // Broadcast over objects.
      if (typeof item === "object" && !(item instanceof options.Element)) {
        if (gl && item.data) {
          const modelView = project && item.transform ? cam.gp(item.transform) : cam;
          const mesh = project && item.idx?.length ? clipMesh(item,modelView) : item;
          if (project || !meshes.has(item) || item.reload || item.update) {
            meshes.set(item, interpretePGA(mesh.data, options, Goptions, !!mesh.idx, modelView));
            if (item.reload) item.reload = false;
            if (item.update) item.update = false;
          }
          return {source, rawdata:meshes.get(item), idx:mesh.idx, color:mesh.color, transform:project ? undefined : item.transform};
        }
        if (item.data && (item.reload??true)) {
          item.reload  = false; 
          item.rawdata = interpretePGA(item.data, options, Object.assign(Object.assign({},Goptions),{scale:1}));
        }
        return item; 
      }   
      if (options.p == 2 && Goptions.renderer != 'gl' && Goptions.camera) item = cam.sw(item);
    // If needed to perspective projection.
      if (!gl && project && (isPoint(item) || isLine(item))) {
        item = (cam).cprj(item.conjugate(), isLine(item) ? lt : pt); // join with camera point, intersect with camera hyperplane. 
      }
    // Points are n-1 vectors in all PGA's   
      if (isPoint(item) || item.grade(options.n-1).find(x=>x)) {
        // normalize, then dualize to be independent of basis choice. (e12 vs e21)
        const dual_point = item.undual();
        // Check for infinite point.
        if (Math.abs(dual_point.e0) <= 0.005) return gl ? undefined : [dual_point.e1, dual_point.e2, 0.0];
        // now the Euclidean positions can be trivially extracted
        const sc = (gl ? 1 : Goptions.scale || 1) / dual_point.e0;
        return [Math.sign(dual_point.e0) * pointRadius * 0.02, dual_point.e1 * sc, dual_point.e2 * sc,  (dual_point.e3??0) * sc];
      }
    // Lines are n-2 vectors in all PGA's
      if (isLine(item) || item.grade(options.n-2).find(x=>x)) {
        const dual_line = item.undual();
        // Normalized the line
        const s = (Goptions.scale??1)/(dual_line.e01 ** 2 + dual_line.e02 ** 2); 
        // Now extract the point on the line closest to the origin.
        const p = [dual_line.e12 * dual_line.e02 * s, -dual_line.e12 * dual_line.e01 * s];
        // Return two points spanning the line.
        const lineLength = 5;        
        return [
                [0, p[0] + dual_line.e01*lineLength, p[1] + dual_line.e02*lineLength],
                [0, p[0] - dual_line.e01*lineLength, p[1] - dual_line.e02*lineLength],
              ];
      }
    // Planes are n-3 vectors in all PGA's
      if (isPlane(item) || (options.n > 3 && item.grade(options.n-3).find(x=>x))) {
        const normalized_plane = item.normalized();
        const l = item.norm();
        const reference = [
          vector({e0:1, e1: l, e2: l}).dual(),
          vector({e0:1, e1: l, e2:-l}).dual(),
          vector({e0:1, e1:-l, e2:-l}).dual(),
          vector({e0:1, e1:-l, e2: l}).dual()
        ];
        const e1 = (reference[0].rp(reference[1]).rp(reference[2])).normalized().gp(options.joinDirection);
        // (check before normalizing, a plane that matches the reference has a zero halfway)
        const halfway = e1.gp(1/Math.hypot(...e1)).sub(normalized_plane);
        const out = (Math.hypot(...halfway) < 1E-5) ? reference:reference.map(x=>normalized_plane.gp(halfway.normalized()).sw(x));
        //console.log([normalized_plane,halfway,e1,R,R.sw(e1),reference[0], out[0], Math.hypot(...halfway) < 1E-5].map(x=>x+''))
        return interpretePGA([out],options,Goptions,false,cam)[0];
      }  
      return item;
    })
  };

  return {interpretePGA,moveGL,moveSVG};
}
