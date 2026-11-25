//@ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// Extensors. An extensor is a linear map between multivector types, stored as its kernel :
// the matrix of the images of the basis blades of the input type.
//
// An extensor is a function, it is applied by calling it. Its kernel is created once, from any
// function that is linear in one of its arguments, after which that function is no longer needed.
//
// Example
//
//   var I    = Element.extensor(B=>mesh.reduce(...), [Element.bivector]);       // evaluates the function on the 6 basis bivectors.
//   var P    = I(B);                                                           // 6x6 kernel applied to B.
//   var Iinv = I.inverse();                                                    // the inverse map.
//
//   var M    = Element.extensor((R,p)=>R.sw(p), [rotor, Element.point]);       // arguments that are given as element are bound.
//   var L    = M.lift(Element.bivector);                                       // a map on points also gives the map on lines,
//   var l    = M(p & q);                                                       // which is also used when M is applied to a line.
//
///////////////////////////////////////////////////////////////////////////////////////////

/** Create the extensor constructor of an algebra.
 *  @param {Object} options - the algebra options. (basis, types, classes, Element)
 *  @returns {Function} extensor(func, args, output)
 */
export default function (options) {
  const basis = options.basis, scalarType = options.types.findIndex(t=>t.name === 'scalar');

  // Kernels are stored in the base type of the algebra.
  const Kernel = options.baseType || Float32Array;

  // The function that applies only the kernel of an extensor.
  const directs = new WeakMap();

  // Resolve a type from its constructor (Element.vector), an element or the type itself.
  const typeOf = t=>t?.layout ? t : options.types[t?.tp];

  // Where to find the coefficients of a list of blades in an element of a given type.
  // returns for each blade the index in the element (or -1), and its fixed value (or 0).
  const sources = (type,blades)=>blades.map(b=>{
    const i = type.layout.indexOf(b);
    if (i < 0)          return [-1, 0];
    if (type.fixed?.[i]) return [-1, type.fixed[i]];
    return [type.layout.slice(0,i).filter((_,j)=>!type.fixed?.[j]).length, 0];
  });

  // The coefficients of any value on a list of blades.
  const read = (x,blades)=>{
    if (typeof x === 'number' || x instanceof Number) return blades.map(b=>b === '1' ? Number(x) : 0);
    return sources(options.types[x.tp], blades).map(([i,fixed])=>i < 0 ? fixed : x[i]);
  }

  // A basis blade as element, and the grade of a type. (undefined if it is not homogeneous)
  const blade   = b=>b === '1' ? options.Element.scalar(1) : options.Element.coeff(b,1);
  const gradeOf = type=>{ const g = new Set(type.layout.map(b=>options.grades[basis.indexOf(b)])); return g.size === 1 ? [...g][0] : undefined; };

  // The smallest type without fixed coefficients or conditions that holds a list of blades.
  const plain = blades=>options.types.filter(t=>!t.fixed && !t.condition && blades.every(b=>t.layout.includes(b))).sort((a,b)=>a.layout.length-b.layout.length)[0];

  // Create an extensor from the images of the blades of its input type. (given on the full basis)
  const collect = (input, images, output)=>{
    const C = input.layout.length, kernel = new Float64Array(output.layout.length*C);
    output.layout.forEach((b,r)=>{ const i = basis.indexOf(b); images.forEach((v,c)=>kernel[r*C+c] = v[i]); });
    return create(input, output, Kernel.from(kernel));
  };

  /** Create an extensor from its kernel.
   *  @param {Object}       input  - the input type.
   *  @param {Object}       output - the output type.
   *  @param {Object}       kernel - the matrix, row by row and in the base type of the algebra. One row for each blade of the
   *                                 output type, one column for each blade of the input type. (fixed coefficients included)
   *  @returns {Object} the extensor, a function.
   */
  const create = (input, output, kernel)=>{
    const cols = input.layout, rows = output.layout, C = cols.length, R = rows.length;

    // Applying the kernel is unrolled, zero entries are skipped. This is generated once for each
    // type of argument, the first time it is used. Fixed coefficients of the output are not stored,
    // they only hold for arguments of the input type itself.
    const appliers = new Map();
    const applier  = tp=>{
      var f = appliers.get(tp);
      if (f) return f;
      const type = !output.fixed || options.types[tp] === input ? output : plain(rows);
      const src  = sources(options.types[tp], cols), dst = sources(type, rows), lines = [];
      rows.forEach((_,r)=>{
        if (dst[r][0] < 0) return;
        lines.push('res['+dst[r][0]+']='+(cols.map((_,c)=>{
          const k = kernel[r*C+c], [i,fixed] = src[c];
          return k === 0 || (i < 0 && fixed === 0) ? '' : 'k['+(r*C+c)+']*'+(i < 0 ? fixed : 'x['+i+']');
        }).filter(x=>x).join('+') || '0')+';');
      });
      appliers.set(tp, f = { type, scalar:type.name === 'scalar', run:/** @type {Function} */(new Function('k','x','res',lines.join('\n')+'\nreturn res;')) });
      return f;
    };

    // Apply the kernel only.
    const direct = (x,tp,res)=>{
      const f = applier(tp);
      res = f.run(kernel, tp === scalarType ? [Number(x)] : x, res ?? (f.scalar ? [0] : new options.classes[f.type.name]()));
      return f.scalar ? res[0] : res;
    };

    // An extensor on vectors or covectors also acts on the other grades of its argument, as outermorphism.
    // returns for a type of argument if the kernel applies, and the lifted extensors for its other grades.
    const grade = gradeOf(input), liftable = grade === 1 || grade === options.n-1, parts = new Map();
    const partsOf = type=>{
      var p = parts.get(type);
      if (p) return p;
      const layout = type.layout, lifted = [];
      if (liftable) for (const g of new Set(layout.map(b=>options.grades[basis.indexOf(b)]))) {
        const target = g !== grade && plain(basis.filter((_,i)=>options.grades[i] === g));
        if (target && gradeOf(target) === g) lifted.push(directs.get(extensor.lift(target, undefined)));
      }
      parts.set(type, p = { own:!lifted.length || layout.some(b=>cols.includes(b)), lifted });
      return p;
    };

    // The extensor. Broadcasts over arrays, numbers are scalars. Applied to another extensor it gives their composition.
    const extensor = (x,res)=>{
      if (x instanceof Array) return x.map(x=>extensor(x));
      if (x?.kernel) return extensor.compose(x);
      const tp = typeof x === 'number' || x instanceof Number ? scalarType : x.tp, p = partsOf(options.types[tp]);
      if (!p.lifted.length) return direct(x,tp,res);
      if (!p.own && p.lifted.length === 1) return p.lifted[0](x,tp,res);
      const result = p.lifted.reduce((s,f)=>s === undefined ? f(x,tp) : options.Element.add(s, f(x,tp)), p.own ? direct(x,tp) : undefined);
      if (res == null) return result;
      if (typeof result === 'number') { res[0] = result; return result; }
      res.set(result);
      return res;
    };
    directs.set(extensor, direct);

    extensor.input  = input;
    extensor.output = output;
    extensor.kernel = kernel;

    /** The kernel as an array of rows. */
    extensor.matrix = ()=>rows.map((_,r)=>Array.from(kernel.slice(r*C,r*C+C)));

    /** Composition. The extensor x => this(other(x)).
     *  @param {Object} other - the extensor applied first.
     */
    extensor.compose = other=>{
      // A lifted application can produce a different output grade.
      if (partsOf(other.output).lifted.length) return other.map(x=>extensor(x));
      const mid = other.output.layout, OC = other.input.layout.length;
      const K   = new Float64Array(R*OC);
      for (var r=0; r<R; ++r) for (var m=0; m<mid.length; ++m) {
        const c = cols.indexOf(mid[m]), k = c < 0 ? 0 : kernel[r*C+c];
        if (k !== 0) for (var oc=0; oc<OC; ++oc) K[r*OC+oc] += k*other.kernel[m*OC+oc];
      }
      return create(other.input, output, Kernel.from(K));
    };

    /** A new extensor on the same input, from a function of the output of this one.
     *  @param {Function} func - (output, input)=>.. , must be linear.
     */
    extensor.map = func=>build(y=>func(extensor(y), y), [options.Element[input.name]], undefined);

    /** The sandwich of an extensor. It transforms its argument like a versor does : anything is applied to, another
     *  extensor becomes the same map on the transformed elements. (this o x o inverse)
     */
    extensor.sw = x=>x?.kernel ? extensor.compose(x).compose(extensor.inverse()) : extensor(x);

    /** An integer power of an extensor. (negative powers are powers of the inverse) */
    extensor.pow = n=>{
      if (!Number.isInteger(n)) throw new Error('Only integer powers of an extensor are supported.');
      if (n < 0) return extensor.inverse().pow(-n);
      if (n === 0) { if (R !== C) throw new Error('This extensor ('+input.name+' -> '+output.name+') is not square.'); return create(input, input, Kernel.from({length:C*C},(_,i)=>+(i%(C+1) === 0))); }
      for (var res=extensor, i=1; i<n; ++i) res = res.compose(extensor);
      return res;
    };

    /** The inverse extensor, from the output type to the input type. (Gauss-Jordan with scaled partial pivoting,
     *  in double precision) Only for types that have the same number of blades.
     */
    extensor.inverse = ()=>{
      if (R !== C) throw new Error('This extensor ('+input.name+' -> '+output.name+') is not square, it has no inverse.');
      const n = R, A = Float64Array.from(kernel), B = new Float64Array(n*n);
      const rowScale = new Float64Array(n);
      for (var r=0; r<n; ++r) {
        for (var c=0; c<n; ++c) rowScale[r] = Math.max(rowScale[r], Math.abs(A[r*n+c]));
        B[r*n+r] = 1;
      }
      for (var i=0; i<n; ++i) {
        // Compare pivots relative to their original row magnitudes.
        let pivot = i, bestRatio = 0;
        for (var r=i; r<n; ++r) {
          const ratio = rowScale[r] === 0 ? 0 : Math.abs(A[r*n+i]) / rowScale[r];
          if (ratio > bestRatio) { pivot = r; bestRatio = ratio; }
        }
        if (bestRatio <= 1e-12) throw new Error('This extensor ('+input.name+' -> '+output.name+') is singular, it has no inverse.');
        if (pivot !== i) {
          [rowScale[i], rowScale[pivot]] = [rowScale[pivot], rowScale[i]];
          for (var c=0; c<n; ++c) {
            [A[i*n+c], A[pivot*n+c]] = [A[pivot*n+c], A[i*n+c]];
            [B[i*n+c], B[pivot*n+c]] = [B[pivot*n+c], B[i*n+c]];
          }
        }
        // Normalize the pivot row and eliminate its column from all others.
        for (var d=A[i*n+i], c=0; c<n; ++c) { A[i*n+c] /= d; B[i*n+c] /= d; }
        for (var r=0; r<n; ++r) if (r !== i && A[r*n+i] !== 0) for (var f=A[r*n+i], c=0; c<n; ++c) { A[r*n+c] -= f*A[i*n+c]; B[r*n+c] -= f*B[i*n+c]; }
      }
      return create(output, input, Kernel.from(B));
    };

    /** The outermorphism of this extensor on another grade. An extensor on vectors is lifted up with
     *  the outer product, f(a^b) = f(a)^f(b). An extensor on covectors (grade n-1) is lifted down
     *  with the regressive product, f(a&b) = f(a)&f(b).
     *  @param {Function|Object} type   - the input type of the lifted extensor, as constructor. (e.g. Element.bivector)
     *  @param {Function|Object} output - its output type. (default : the smallest type that holds all images)
     */
    extensor.lift = (type, output)=>{
      const target = typeOf(type), grade = gradeOf(input);
      if (!target || gradeOf(target) === undefined) throw new Error('An extensor can only be lifted to a type of a single grade.');
      const product = grade === 1 ? 'op' : grade === options.n-1 ? 'rp' : undefined;
      if (!product) throw new Error('Only extensors on vectors or covectors can be lifted, this one is on '+input.name+'.');
      // The generators and their images. (the columns of the kernel, as elements without fixed coefficients)
      const linear = plain(rows), slots = sources(linear, rows).map(([i])=>i);
      const generators = cols.map(blade), mapped = cols.map((_,c)=>{ const m = new options.classes[linear.name](); rows.forEach((_,r)=>m[slots[r]] = kernel[r*C+c]); return m; });
      // Every blade is the product of the generators that contain it. Its image is the product of their images.
      const images = target.layout.map(b=>{
        const B = blade(b), factors = generators.map((_,i)=>i).filter(i=>read(generators[i][product](B), basis).every(x=>x === 0));
        if (!factors.length) return read(B, basis);
        const sign = read(factors.map(i=>generators[i]).reduce((a,b)=>a[product](b)), [b])[0];
        return read(factors.map(i=>mapped[i]).reduce((a,b)=>a[product](b)), basis).map(x=>x*sign);
      });
      return collect(target, images, output !== undefined ? typeOf(output) : plain(basis.filter((_,i)=>images.some(v=>v[i] !== 0))));
    };

    return extensor;
  };

  /** Create an extensor from a function that is linear in one of its arguments.
   *  @param {Function}        func   - a function of multivectors.
   *  @param {Array|Function}  args   - one entry for each argument of the function. A constructor (e.g. Element.vector)
   *                                    is the unbound argument, the input of the extensor. Elements and numbers are
   *                                    bound, the function is evaluated with those values.
   *  @param {Function|Object} output - the output type, as constructor. (default : the type the function returns, or
   *                                    the smallest type that holds all images if that is smaller)
   *  @returns {Function} the extensor. Call it to apply it, see also compose, inverse, lift, matrix and kernel.
   */
  const build = function extensor(func, args, output) {
    args = args instanceof Array ? args : [args];
    const unbound = args.map((a,i)=>typeof a === 'function' ? i : -1).filter(i=>i >= 0);
    if (unbound.length !== 1) throw new Error('An extensor needs exactly one unbound argument, given as constructor. (e.g. Element.vector)');
    const input = typeOf(args[unbound[0]]);
    if (!input) throw new Error('Unknown extensor input type '+args[unbound[0]]);

    // Evaluate the function on elements of the input type, remember the types it returns.
    const returned = new Set();
    const evaluate = x=>{ const y = func(...args.map((a,i)=>i === unbound[0] ? x : a)); returned.add(typeof y === 'number' || y instanceof Number ? scalarType : y.tp); return read(y, basis); };
    const element  = k=>{ if (input.name === 'scalar') return options.Element.scalar(1); const e = new options.classes[input.name](); if (k >= 0) e[k] = 1; return e; };
    const slots    = sources(input, input.layout), fixed = slots.filter(([i])=>i < 0);

    // The images of the basis blades of the input type, on the full basis. With fixed coefficients the
    // elements of the input type are not blades : the fixed part is evaluated on its own and subtracted.
    const rest   = fixed.length ? evaluate(element(-1)) : undefined;
    const images = slots.map(([i,value],c)=>i >= 0            ? evaluate(element(i)).map((x,j)=>rest ? x - rest[j] : x) :
                                           fixed.length === 1 ? rest.map(x=>x/value) : read(func(...args.map((a,j)=>j === unbound[0] ? blade(input.layout[c]) : a)), basis));

    // The output type is the smallest type that holds all images, or the type that the function
    // returned if that only adds fixed coefficients or conditions to it. (e.g. point for trivector)
    if (output === undefined) {
      const smallest = plain(basis.filter((_,i)=>images.some(v=>v[i] !== 0))), type = returned.size === 1 ? options.types[[...returned][0]] : undefined;
      output = type && type.layout.length === smallest.layout.length && type.layout.every(b=>smallest.layout.includes(b)) ? type : smallest;
    }
    const outputType = typeOf(output);
    if (!outputType) throw new Error('Unknown extensor output type '+output);
    return collect(input, images, outputType);
  };
  return build;
}
