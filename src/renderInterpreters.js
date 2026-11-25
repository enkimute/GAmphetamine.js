//@ts-check

/** @module renderInterpreters
 * Contains algebra interpreters that convert multivectors into parametric representations that are then rendered to e.g. SVG or webGL.
 * Each of these interpreters shold process an array of items, recognize the multivectors it can represent and convert them to points,
 * line segments etc. (defined by (arrays of) Euclidean coordinates.)
 */
export default function (options) {
  const PointClass = options.classes[Object.keys(options.classes)[options.n-1]];
  const LineClass = options.classes[Object.keys(options.classes)[options.n-2]];
  const PlaneClass = options.classes[Object.keys(options.classes)[options.n-3]];
  // Grade of each type if it is homogeneous, -1 otherwise. (so specialized types like 'point' or 'line' are recognized too)
  const typeGrade = options.types.map(t=>{ const g = [...new Set(t.layout.map(b=>options.grades[options.basis.indexOf(b)]))]; return g.length == 1 ? g[0] : -1; });
  const isPoint = item=>item instanceof PointClass || typeGrade[item.tp] === options.n-1;
  const isLine  = item=>item instanceof LineClass  || typeGrade[item.tp] === options.n-2;
  const isPlane = item=>item instanceof PlaneClass || typeGrade[item.tp] === options.n-3;
  const vector  = coeffs=>Object.assign(options.Element.vector(), coeffs);
  if (PointClass) var pt  = new PointClass();
  if (LineClass) var lt = new LineClass();
  if (options.Element.vector) {
    var farPlane = options.Element.vector(); farPlane.e3 = 1; farPlane.e0 = -5;
    var origin = options.Element.vector(); origin.e0 = 1; origin = origin.dual();
  }

  // The perspective camera of cprj sits at -p on every depth axis e3,e4,.. and projects onto the
  // hyperplane through the origin where those coordinates sum to zero. Depth of a (finite) point is
  // measured along that direction, 0 at the camera and 1 at the origin, independent of the point's
  // weight (NaN for ideal points). The near plane is 0.1 in front of the camera.
  // (vector coefficients are read by layout, named accessors are limited for n > 5)
  const persp = options.perspective??5, vlayout = options.types[1]?.layout ?? [];
  const depthAxes = vlayout.filter(b=>!['e0','e1','e2'].includes(b));
  const camSum = -persp * depthAxes.length, nearD = 0.1 / persp;
  const coef = (v,b)=>{ const t = options.types[v.tp], i = t.layout.indexOf(b); return i < 0 ? 0 : t.fixed?.[i] || v[t.layout.slice(0,i).filter((_,j)=>!t.fixed?.[j]).length]; };
  const depth = (p,cam)=>{ const v = cam.sw(p).undual(), w = coef(v,'e0');
    return Math.abs(w) <= 0.005 ? NaN : (depthAxes.reduce((s,b)=>s + coef(v,b), 0)/w - camSum) / -camSum; };
  // The point where the edge a-b crosses the near plane. (interpolate the unit weight points)
  const cut = (a,b,da,db)=>{ const ua = a.gp(1/coef(a.undual(),'e0')), ub = b.gp(1/coef(b.undual(),'e0')); return ua.add(ub.sub(ua).gp((nearD-da)/(db-da))); };
  const isPointLike = x=>x instanceof options.Element && (isPoint(x) || !!x.grade(options.n-1).find(x=>x));

  var identity;
  // "Interprete" changes multivectors into arrays of euclidean coordinates.
  // it returns a new (equally long!) array where all multivectors are converted.
  // All n-dimensional PGA's are handled in the function below. 
  function interpretePGA(items, options, Goptions, nested) {
    if (identity === undefined) {
      identity = new options.classes.even();
      identity.s = 1;
    }
    var cam = Goptions.camera??Goptions.autoCamera??identity;
    const pointRadius = (Goptions.pointRadius??1);
    return items.map(item=>{
      while (item instanceof Function) item = item();  
      if (item === undefined) return item;
    // Early bail colors and labels
      if (typeof item === 'number') return item;
      if (typeof item === 'string') return item;
    // Global dualisation flag.  
      if (Goptions.dual && item.dual) item = item.dual();
    // Clip lines with front-clip plane.
      if (options.p > 2 && item instanceof options.Element && isLine(item)) {
         var pl = origin.prj(item).grade(options.n-1).normalized();
         var dl = item.ip(origin).normalized().dual().gp(Goptions.lineScale??3);
         item = [pl.add(dl), pl.sub(dl)];
      } 
    // Clip segments and polygons with the near plane. (on a copy, the input is never modified)
      if (options.p > 2 && item instanceof Array && item.length >= 2 && item.every(isPointLike)) {
         const z = item.map(p=>depth(p, cam)), behind = z.map(z=>z < nearD);
         if (behind.every(x=>x)) return undefined;
         if (behind.some(x=>x)) item = item.length == 2
           ? item.map((p,i)=>behind[i] ? cut(p, item[1-i], z[i], z[1-i]) : p)
           : item.flatMap((p,i)=>{ const j = (i+1)%item.length;
               return [...(behind[i] ? [] : [p]), ...(behind[i] != behind[j] ? [cut(p, item[j], z[i], z[j])] : [])]; });
      }
    // Broadcast over arrays  
      if (item instanceof Array) return interpretePGA(item, options, Goptions, true);
    // Drop loose points behind the near plane. (vertices of clipped shapes are already in front)
      if (options.p > 2 && !nested && isPointLike(item) && depth(item, cam) < nearD) return undefined;
    // Broadcast over objects.
      if (typeof item === "object" && !(item instanceof options.Element)) {
        if (item.data && (item.reload??true)) {
          item.reload  = false; 
          item.rawdata = interpretePGA(item.data, options, Object.assign(Object.assign({},Goptions),{scale:1}));
        }
        return item; 
      }   
    // If needed to perspective projection.
      if (options.p > (Goptions.renderer == 'gl'?3:2) && (isPoint(item) || isLine(item))) {
        item = (cam).cprj(item.conjugate(), isLine(item) ? lt : pt); // join with camera point, intersect with camera hyperplane. 
      }
    // Points are n-1 vectors in all PGA's   
      if (isPoint(item) || item.grade(options.n-1).find(x=>x)) {
        // normalize, then dualize to be independent of basis choice. (e12 vs e21)
        const dual_point = item.undual();
        // Check for infinite point.
        if (Math.abs(dual_point.e0) <= 0.005) return [dual_point.e1, dual_point.e2, 0.0];
        // now the Euclidean positions can be trivially extracted
        const sc = (Goptions.scale || 1) / dual_point.e0; 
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
        return interpretePGA([out],options,Goptions)[0];
      }  
      return item;
    })
  };

  return {interpretePGA};
}