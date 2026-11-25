// @ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// This file implements the core symbolic geometric algebra operations. It in turn drives
// the code generation that powers GAmphetamine. 
//
// It implements various GA operations, making sure that all coefficient manipulations
// can happen with any object that implements the required (minimal) interface. See
// rationalPolynomial.js for an example. 
//
///////////////////////////////////////////////////////////////////////////////////////////

export default function symbolicOperators(coefficient, options, contract, symElement = Array) {

  // Create a flat symbolic multivector of a given type
  /** @type {(type: string|any, name: string|any) => Array} */
  var create = (type, name)=>{
    var res    = options.symClasses?.multivector?new options.symClasses.multivector().fill(0):new symElement(2**options.n).fill(0);
    res.tp     = options.types.length;
    var type   = options.types[type] || options.types.find(x=>x.name === type);
    var layout = type.layout.map(x=>options.nbHash[x] || options.basis.indexOf(x));
    var fixed  = type.fixed||layout.map(x=>0);
         if (typeof name === "number") res[0] = name;
    else if (!(name instanceof Array)) layout.forEach((x,i)=>res[x]=fixed[i]!=0?fixed[i]:name+((type.name=='scalar')?'':'['+i+']'));
                                  else layout.forEach((x,i)=>res[x]=name[i]);
    return res;
  }
  
  // Identify the type of a multivector. (the smallest matching type that can contain all coefficients)
  /** @type {(x: Array) => Object} */
  var type = x=>options.types.filter(y=>x.find((z,i)=>z!==0 && (y.layout.indexOf(options.basis[i]) === -1))===undefined && ( y.fixed==undefined || y.fixed.filter((z,i)=>z==0||z==coefficient.format(x[options.basis.indexOf(y.layout[i])])).length==y.fixed.length )).sort((a,b)=>(a.layout.length-(a?.fixed?.filter(x=>x)?.length??0))-(b.layout.length-(b?.fixed?.filter(x=>x)?.length??0)))[0];
 
  // Geometric Product.
  /** @type {(a: Array, b: Array, res?: Array) => Array} */
  var gp = (a,b,res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) {
      if (a[i] == 0) continue;
      for (var j=0, lj=b.length; j<lj; ++j) {
        if (b[j] == 0) continue;
        var [metric, idx] = i==0?[1,j]:j==0?[1,i]:options.Cayley instanceof Array?options.Cayley[i][j]:contract(options.basis[i].slice(1)+options.basis[j].slice(1)); 
             if (metric === 1) res[idx] = coefficient.add(res[idx]||0, coefficient.mul( a[i], b[j] ));
        else if (metric ===-1) res[idx] = coefficient.add(res[idx]||0, coefficient.neg(coefficient.mul( a[i], b[j] )));
        else if (metric !== 0) res[idx] = coefficient.add(res[idx]||0, coefficient.mul( metric, coefficient.mul( a[i], b[j] )));
      }
    }
    return res;
  }

  // Symmetric Inner Product.
  /** @type {(a: Array, b: Array, res?: Array) => Array} */
  var ip = (a,b,res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) {
      if (a[i] == 0) continue;
      for (var j=0, lj=b.length; j<lj; ++j) {
        if (b[j] == 0) continue;
        var [metric, idx] = i==0?[1,j]:j==0?[1,i]:options.Cayley instanceof Array?options.Cayley[i][j]:contract(options.basis[i].slice(1)+options.basis[j].slice(1));
        if (Math.abs(options.grades[i]-options.grades[j]) != options.grades[idx]) continue;
             if (metric === 1) res[idx] = coefficient.add(res[idx]||0, coefficient.mul( a[i], b[j] ));
        else if (metric ===-1) res[idx] = coefficient.add(res[idx]||0, coefficient.neg(coefficient.mul( a[i], b[j] )));
        else if (metric !== 0) res[idx] = coefficient.add(res[idx]||0, coefficient.mul(metric, coefficient.mul( a[i], b[j] )));
      }
    }  
    return res;
  }

  // Left Contraction
  /** @type {(a: Array, b: Array, res?: Array) => Array} */
  var lip = (a,b,res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) {
      if (a[i] == 0) continue;
      for (var j=0, lj=b.length; j<lj; ++j) {
        if (b[j] == 0) continue;
        var [metric, idx] = i==0?[1,j]:j==0?[1,i]:options.Cayley instanceof Array?options.Cayley[i][j]:contract(options.basis[i].slice(1)+options.basis[j].slice(1));
        if (options.grades[j]-options.grades[i] != options.grades[idx]) continue;
             if (metric === 1) res[idx] = coefficient.add(res[idx]||0, coefficient.mul( a[i], b[j] ));
        else if (metric ===-1) res[idx] = coefficient.add(res[idx]||0, coefficient.neg(coefficient.mul( a[i], b[j] )));
        else if (metric !== 0) res[idx] = coefficient.add(res[idx]||0, coefficient.mul(metric, coefficient.mul( a[i], b[j] )));
      }
    }  
    return res;
  }

  // Right Contraction
  /** @type {(a: Array, b: Array, res?: Array) => Array} */
  var rip = (a,b,res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) {
      if (a[i] == 0) continue;
      for (var j=0, lj=b.length; j<lj; ++j) {
        if (b[j] == 0) continue;
        var [metric, idx] = i==0?[1,j]:j==0?[1,i]:options.Cayley instanceof Array?options.Cayley[i][j]:contract(options.basis[i].slice(1)+options.basis[j].slice(1));
        if (options.grades[i]-options.grades[j] != options.grades[idx]) continue;
             if (metric === 1) res[idx] = coefficient.add(res[idx]||0, coefficient.mul( a[i], b[j] ));
        else if (metric ===-1) res[idx] = coefficient.add(res[idx]||0, coefficient.neg(coefficient.mul( a[i], b[j] )));
        else if (metric !== 0) res[idx] = coefficient.add(res[idx]||0, coefficient.mul(metric, coefficient.mul( a[i], b[j] )));
      }
    }  
    return res;
  }

  // Outer Product.
  /** @type {(a: Array, b: Array, res?: Array) => Array} */
  var op = (a,b,res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) {
      if (a[i] == 0) continue;
      for (var j=0, lj=b.length; j<lj; ++j) {
        if (b[j] == 0) continue;
        var [metric, idx] = i==0?[1,j]:j==0?[1,i]:options.Cayley instanceof Array?options.Cayley[i][j]:contract(options.basis[i].slice(1)+options.basis[j].slice(1));
        if (options.grades[i]+options.grades[j] != options.grades[idx]) continue;
             if (metric === 1) res[idx] = coefficient.add(res[idx]||0, coefficient.mul( a[i], b[j] ));
        else if (metric ===-1) res[idx] = coefficient.add(res[idx]||0, coefficient.neg(coefficient.mul( a[i], b[j] )));
        else if (metric !== 0) res[idx] = coefficient.add(res[idx]||0, coefficient.mul(metric, coefficient.mul( a[i], b[j] )));
      }
    }  
    return res;
  }
  
  // dual
  /** @type {(a: Array, res?: Array) => Array} */
  var dual = (a, res = new symElement(2**options.n).fill(0))=>{
    //@ts-ignore
    if (!(a instanceof symElement)) a = new options.symClasses[a.__proto__.constructor.name](...a.map(x=>1*x==x?1*x:x));
    for (var i=0, li=2**options.n; i<li; ++i) {
      var d = options.dualBasis[i];
      res[i] = d[0] < 0 ? coefficient.neg(a[d[1]]) : a[d[1]];
    }
    return res;
  }
  
  // undual
  /** @type {(a: Array, res?: Array) => Array} */
  var undual = (a, res = new symElement(2**options.n).fill(0))=>{
    //@ts-ignore
    if (!(a instanceof symElement)) a = new options.symClasses[a.__proto__.constructor.name](...a.map(x=>1*x==x?1*x:x));
    for (var i=0, li=2**options.n; i<li; ++i) {
      var d = options.dualBasis[i];
      res[i] = options.dualBasis[d[1]][0] < 0 ? coefficient.neg(a[d[1]]) : a[d[1]];
    }
    return res;
  }

  // Reversion 0 0 1 1  
  /** @type {(a: Array, res?: Array) => Array} */
  var reverse = (a, res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) res[i] = options.grades[i] & 2 ? coefficient.neg(a[i]) : a[i];
    return res;
  }

  // Involution 0 1 0 1 
  /** @type {(a: Array, res?: Array) => Array} */
  var involute = (a, res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) res[i] = options.grades[i] & 1 ? coefficient.neg(a[i]) : a[i];
    return res;
  }

  // custom Involute, reverse all grades listed in grades
  /** @type {(a: Array, grade: number, res?: Array) => Array} */
  var gradeInvolute = (a, grade, res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) res[i] = grade == options.grades[i] ? coefficient.neg(a[i]) : a[i];
    return res;
  }

  // Conjugation 0 1 1 0
  /** @type {(a: Array, res?: Array) => Array} */
  var conjugate = (a, res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) res[i] = options.grades[i] % 4 % 3 ? coefficient.neg(a[i]) : a[i];
    return res;
  }
  
  // Addition
  /** @type {(a: Array, b: Array, res?: Array) => Array} */
  var add = (a,b,res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) res[i] = coefficient.add(a[i]??0, b[i]??0);
    return res;
  }
  
  // Subtraction
  /** @type {(a: Array, b: Array, res?: Array) => Array} */
  var sub = (a,b,res = new symElement(2**options.n).fill(0))=>{
    for (var i=0, li=a.length; i<li; ++i) res[i] = coefficient.add(a[i]??0, coefficient.neg(b[i]??0));
    return res;
  }

  // invert (scalar + study only)
  /** @type {(a: Array, res?: Array) => Array} */
  var inv = (a, res = new symElement(2**options.n).fill(0))=>{
    const n = res.length-1;
    // Generalized study number a + B (B grade 4, B*B scalar, see studySquare) : (a+B)^-1 = (a-B)/(a*a-B*B)
    const beta = studySquare(a = groupStudy(a));
    if (beta !== undefined) {
      const den = beta == 0 ? coefficient.inv(coefficient.mul(a[0],a[0])) : coefficient.inv(coefficient.add(coefficient.mul(a[0],a[0]),coefficient.mul(-1,beta)));
      res[0] = beta == 0 ? coefficient.inv(a[0]) : coefficient.mul(a[0],den);
      a.forEach((x,i)=>{ if (i && x != 0) res[i] = coefficient.neg(coefficient.mul(x,den)); });
      return res;
    }
    if (options.n >= 5 && a.some((x,i)=>x != 0 && i && i != n)) return undefined;
    if (options.n < 4 || a[n] == 0) {
      res[0] = coefficient.inv(a[0]);
    } else {
      // Handle the 4D Algebras. Here the study number grade 4 part is a
      // single scalar coefficient and its square determines the result.
      if (options.Cayley[n][n][0] == 0) {
        res[0] = coefficient.inv(a[0]);
        res[n] = coefficient.neg( coefficient.mul(a[n],coefficient.mul(res[0],res[0])) );
      } else { // (a + bI)^-1 = (a - bI)/(a*a - b*b*I*I)
        const den = coefficient.inv(coefficient.add(coefficient.mul(a[0],a[0]),coefficient.mul(-options.Cayley[n][n][0],coefficient.mul(a[n],a[n]))));
        res[0] = coefficient.mul(a[0],den);
        res[n] = coefficient.neg(coefficient.mul(a[n],den));
      }
    }  
    return res;
  }
  
  // abs (scalar)
  /** @type {(a: Array, res?: Array) => Array} */
  var abs = (a, res = new symElement(2**options.n).fill(0))=>{
    const scalar = coefficient.format(a[0]);
    res[0] = scalar === '0' || scalar === '1' ? a[0] : 'Math.abs('+scalar+')';
    return res;
  }
  
  // For a = scalar + grade 4 part B (and n >= 5, below that grade 4 is the pseudoscalar or absent),
  // return B*B if it is a scalar (always the case below 6D), otherwise undefined.
  var studySquare = a=>{
    if (options.n < 5 || a.every((x,i)=>x == 0 || i == 0) || a.some((x,i)=>x != 0 && i && options.grades[i] != 4)) return undefined;
    const B = a.map((x,i)=>i ? x : 0), BB = gp(B,B);
    return BB.every((x,i)=>i == 0 || x == 0) ? BB[0] : undefined;
  }

  // Keep compound coefficients of a generalized study number as single groups, so a*a - B*B stays
  // compact instead of expanding into a high order polynomial. (only for n >= 5, see studySquare)
  var groupStudy = a=>options.n < 5 || !coefficient.group ? a : a.map(x=>Array.isArray(x) && x[0]?.length > 1 ? coefficient.group(x) : x);

  // sqrt (scalar/study fast path, otherwise (1+x).Normalized)
  /** @type {(a: Array, res?: Array, normalizeFallback?: boolean) => Array} */
  var sqrt = (a, res = new symElement(2**options.n).fill(0), normalizeFallback = true)=>{
    const n = res.length-1;
    const study = a.find((x,i)=>x!==0 && i!==0 && i!==n) === undefined;
    if (!study) {
      // Generalized study number a + B (B grade 4, B*B = b scalar, below 6D) has a closed form root
      // sqrt(a + B) = c + B/2c, with c = sqrt((a + sqrt(a*a - b))/2), (c = sqrt(a) if b = 0).
      const ga = groupStudy(a), beta = studySquare(ga);
      if (beta !== undefined) {
        a = ga;
        const csqrt = x=>coefficient.sqrt ? coefficient.sqrt(x) : '('+coefficient.format(x)+')**.5';
        res[0] = beta == 0 ? csqrt(a[0])
               : csqrt(coefficient.mul(0.5,coefficient.add(a[0],csqrt(coefficient.add(coefficient.mul(a[0],a[0]),coefficient.mul(-1,beta))))));
        const half = coefficient.inv(coefficient.mul(2,res[0]));
        a.forEach((x,i)=>{ if (i && x != 0) res[i] = coefficient.mul(x,half); });
        return res;
      }
      if (!normalizeFallback) return undefined;
      var onePlus = new symElement(2**options.n).fill(0);
      for (var i=0; i<a.length; ++i) onePlus[i] = a[i];
      onePlus[0] = coefficient.add(onePlus[0]||0,1);
      // Reduce the study square by active type conditions (e.g. normalized motors:
      // (1+M)(1+~M) collapses to 2+2a0+2a7*e0123) before its root is frozen into an atom.
      var sq = gp(onePlus,reverse(onePlus));
      if (options._constraintRules?.length && coefficient.reduceByRules) sq = coefficient.reduceByRules(sq, options._constraintRules);
      /**@type any*/
      var root = sqrt(sq, new symElement(2**options.n).fill(0), false);
      var iroot = root && inv(root);
      const scale = iroot ? iroot.map(coefficient.group) : iroot;
      return scale && gp(scale,onePlus,res);
    }
    if (a[n] == 0) {
      res[0] = coefficient.sqrt ? coefficient.sqrt(a[0]) : '('+coefficient.format(a[0])+')**.5';
    } else {
      if (options.Cayley[n][n][0] == 0) { // its easier in PGA
        res[0] = coefficient.sqrt ? coefficient.sqrt(a[0]) : '('+coefficient.format(a[0])+')**.5';
        res[n] = coefficient.mul(0.5,coefficient.mul(a[n],coefficient.inv(res[0]))); 
      } else { // Handle general case
        var nSS = coefficient.add(coefficient.mul(a[0],a[0]),coefficient.mul(coefficient.mul(a[n],a[n]),-1*options.Cayley[n][n][0])) ;   // squared norm of S*S.studyConjugate
        var root = coefficient.sqrt ? coefficient.sqrt(nSS) : '('+coefficient.format(nSS)+')**0.5';
        res[0]  = coefficient.sqrt ? coefficient.sqrt(coefficient.mul(0.5,coefficient.add(a[0],root))) : '('+coefficient.format(coefficient.mul(0.5,coefficient.add(a[0],root)))+')**0.5';   // a = sqrt( (s.s + nss)/2 )
        res[n]  = coefficient.mul(a[n],coefficient.inv(coefficient.mul(2,res[0])));  // a[n]/2a
        return res;
      }  
    }
    return res;
  }

  // Grade selection
  /** @type {(a: Array, g: number) => Array} */
  var grade   = (a,g)=>a.map((x,i)=>options.grades[i]==g?x:0);

  /** @type {(a: Array) => number} */
  var gradeOf = a=>a.reduce((s,x,i)=>x?options.grades[i]:s,0); 


  return {gp, ip, lip, rip, op, dual, undual, reverse, involute, gradeInvolute, conjugate, add, sub, inv, abs, sqrt, grade, gradeOf, create, type};
}
