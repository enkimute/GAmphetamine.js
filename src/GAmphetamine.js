//@ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// GAmphetamine - Main Algebra Generator.
//
// arguments
//
// p,q,r      -> positive, negative, zero basis vectors.
// string     -> named algebra templates. ("2DPGA", "3DPGA", ...) or metric string ("0+++-")
// {options}  -> options object(s).
// func       -> function to execute with the generated algebra.
// 
// options
//
// p,q,r           -> metric signature in p,q,r format
// metric          -> metric as string with -+0 ("-+++") or array ([0,1,1,1])
// basis           -> custom basis to use (["1","e1","e2","e21"])
// types           -> an array of types of multivectors to support, and their layout. ([{name:'vector',layout:["e1","e2"]}])
// extraTypes      -> additional types to append. Types may define condition:x=>... identities used by symbolic simplification.
// methods         -> an array of methods to add.
// printPrecision  -> number of significant digits to print behind the decimal separator
// printFormat     -> ["console"||"","latex"]
// startIndex      -> starting index for the first basis vector. (default is 1, or zero if q != 0)
// cayley          -> full custom cayley table.
// precompile      -> precompile all functions. (gets slow for big algebras, defaults to false)
// flat            -> use flat storage model. (full 2^n sized multivectors)
// CSE             -> perform extra CSE. (defaults to true) 
// CSEAlternatives -> also try compiling without each speculative CSE transform, keep what needs fewer operations. (defaults to true)
// prefetch        -> prefetch mv coefficients. 
// joinDirection   -> operand order of the regressive product: -1 (default, ganja.js compatible) a&b = J⁻¹(Jb∧Ja), +1 a&b = J⁻¹(Ja∧Jb).
// reciprocalHoist -> replace repeated divisions by the same denominator with one reciprocal helper. (defaults to true)
// floatMode       -> numeric output mode. "f32-store" wraps final stores/returns in Math.fround.
// debug           -> store debug information (code generated, etc ..)
//
///////////////////////////////////////////////////////////////////////////////////////////

import rationalPolynomial from './rationalPolynomial.js';
import emitCoefficients from './coefficientEmitter.js';
import { CoefficientNode } from './coefficientNodes.js';
import getInterpreters from './renderInterpreters.js';
import {updateCamera,worldToView} from './renderCamera.js';
import { renderSVG } from './renderSVG.js';
import { renderGL }  from './renderGL.js';
import symbolicOperators from './symbolicOperators.js';
import linkTranspiler from './transpile.js';
import createExtensor from './extensor.js';

// Miniature symbolic geometric algebra implementation.
export default function Algebra(...args) {

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Setup, Option Parsing, Precalculations.
  ///////////////////////////////////////////////////////////////////////////////////////////
  
  // Default options.
  var options = { p:0, q:0, r:0, CSE:true, prefetch:true, precompile:false, printPrecision:3, writeZeroOutputs:true, floatMode:'f32', reciprocalHoist:true, joinDirection:-1, CSEAlternatives:true };
  
  // Argument processing - single string algebra shortcuts - if not recognized use it as metric string.
  if (typeof args[0] == "string") args = ({
    "2DPGA":[2,0,1,{basis:["1","e1","e2","e0","e20","e01","e12","e012"], CSE:true }],
    "3DPGA":[3,0,1,{basis:["1","e1","e2","e3","e0","e01","e02","e03","e12","e31","e23","e032","e013","e021","e123","e0123"], CSE:true, types: [
      // Grade types.
      { name:'scalar',      layout: ["1"] },
      { name:'vector',      layout: ["e1","e2","e3","e0"] },
      { name:'bivector',    layout: ["e23","e31","e12","e01","e02","e03"] },
      { name:'trivector',   layout: ["e032","e013","e021","e123"] },
      { name:'quadvector',  layout: ["e0123"] },
      // Special types.
      { name:'horizon',     layout: ["e0"], fixed: [1] },
      { name:'origin',      layout: ["e123"], fixed : [1] },
      { name:'direction',   layout: ["e032","e013","e021"] },
      { name:'point',       layout: ["e032","e013","e021","e123"], fixed:[0,0,0,1] },
      { name:'ebivector',   layout: ["e23","e31","e12"] },
      { name:'ibivector',   layout: ["e01","e02","e03"] },
      { name:'evector',     layout: ["e1","e2","e3"] },
      { name:'dpoint',      layout: ["e1","e2","e3","e0"], fixed:[0,0,0,1] },
      { name:'study',       layout: ["1","e0123"] },
      // Special motors.
      { name:'rotation',    layout: ["1","e23","e31","e12"] },
      { name:'translation', layout: ["e01","e02","e03","1"], fixed:[0,0,0,1] },
      // General Even, General Odd.
      { name:'even',        layout: ["1","e23","e31","e12","e01","e02","e03","e0123"] },
      { name:'odd',         layout: ["e1","e2","e3","e0","e032","e013","e021","e123"] },
      // Normalized elements.
      { name:'motor',       layout: ["1","e23","e31","e12","e01","e02","e03","e0123"], condition:m=>m*~m - 1 },
      { name:'rotor',       layout: ["1","e23","e31","e12"], condition:r=>r*~r - 1 },
      { name:'line',        layout: ["e23","e31","e12","e01","e02","e03"], condition:l=>l*~l - 1 },
      { name:'plane',       layout: ["e1","e2","e3","e0"], condition:p=>p*~p - 1 },
    ]}],
    "2DVGA":[2,0,0,{basis:["1","e1","e2","e12"], CSE:true }],
    "3DVGA":[3,0,0,{basis:["1","e1","e2","e3","e12","e31","e23","e123"], CSE:true }],
    "STA"  :[1,3,{startIndex:0, CSE:true}],
    "STAP" :[3,1,1,{basis:["1","e0","e1","e2","e3","e4","e01","e02","e03","e40","e12","e31","e23","e41","e42","e43","e234","e314","e124","e123","e014","e024","e034","e032","e013","e021","e0324","e0134","e0214","e0123","e1234","e01234"], CSE:true }],
    "2DCGA":[3,1],
    "3DCGA":[4,1],
  }[args[0]]||[{metric:args[0]}]).concat(args.slice(1));
  
  // Argument processing (overload pqr passed in as numbers and other options passed in as object)
  Object.assign(options, Object.fromEntries( args.filter(x => typeof x === "number").map((x,i)=>['pqr'[i],x]) ));
  Object.assign(options, ...args.filter(x => typeof x === "object"));
  
  // if metric is given in options, overload p,q,r. If given as string (with +, -, 0) first convert it to an array (with +1, -1, 0).
  if (typeof options.metric === 'string') options.metric = options.metric.split('').map(x=>(['0','+'].indexOf(x)));
  if (options.metric) [options.p, options.q, options.r] = [1,-1,0].map(x=>options.metric.filter(y=>Math.sign(x)==Math.sign(y)).length);

  // Derived options.
  options.n = options.p + options.q + options.r;
  if (!options.metric) options.metric = [...Array(options.n)].map((x,i)=>i<options.r?0:i<options.r+options.p?1:-1);

  // Default startindex is 0 if the first basis vector squares to 0, 1 otherwise.
  if (options.startIndex === undefined) options.startIndex = options.metric[0]==0?0:1;
  
  // Create basis if it was not given. (always natural/lexical ordering)
  if (!options.basis) options.basis = [...Array(2**options.n).keys()]
                                      .map((x,i)=>(i?'e':'1')+x.toString(2).split('').map((x,i,a)=>x==="1"?('0'+(a.length-i-1+options.startIndex)).slice(options.n>(10-(options.startIndex??1))?-2:-1):'').reverse().join(''))
                                      .sort((a,b)=>a.length-b.length||(a<b?-1:1));

  // Natural basis is always used in our contract function (we use sorting).
  options.naturalBasis     = options.basis.map(x=>x[0]+(x.slice(1).match(options.n>(10-(options.startIndex??1))?/../g:/./g)||[]).sort().join(''));
  
  // Looking up via a hash-object is a substantial speedup compared to indexOf.
  options.nbHash           = Object.fromEntries(Object.entries(options.naturalBasis).map(x=>[x[1],Number(x[0])]))
  
  // Figure out the permutation from the given basis to the natural one.
  options.basisPermutation = options.basis.map(x=>x==="1"?1:contract(x.slice(1))[0]);
  
  // Figure out the Hodge Dual basis. (e_a ^ e_b = pss)
  options.dualBasis = options.basis.map(x=>{
    var el  = contract(x.slice(1)+options.basis[options.basis.length-1].slice(1));
    var sgn = contract(options.basis[el[1]].slice(1)+x.slice(1));
    return [sgn[0],el[1]]
  });
  
  // The contraction axiom. (eiei = [+1,-1,0], eiej = -ejei)
  function contract (args) {
    if (args==='') return [1,0];
    
    // input is expected to be '1223' for e12 * e23. Split into array of basis blades.
    if (options.n <= (10-(options.startIndex??1))) args = args.split(''); else {
      var nargs = []; for (var i=0, j=0, l=args.length; i<l; i+=2) nargs[j++] = args.slice(i,i+2); args = nargs;
    }
    
    // contraction axiom - removes equal basis vectors and sorts the others .
    for (var metric=1, i=0; i<args.length; ++i) for (var j=i+1; j<args.length; ++j) if (args[i] == args[j]) { 
      metric *= ((j-i-1)%2?-1:1) * (options.metric[args[i]-options.startIndex]??1);        
      args.splice(j,1); args.splice(i,1); --i; break;
    } else if (args[i] > args[j]) { metric *= ((j-i)*2-1)%2?-1:1; [args[i],args[j]] = [args[j],args[i]]; };
    
    // returns an array [metric, blade_idx] [ 0 or 1 or -1,  0->2**n-1 ] 
    var blade = !args.length?'1':'e'+args.join('');
    var idx   = options.nbHash[blade]; // options.naturalBasis.indexOf(blade);
    if (options.basisPermutation) metric *= options.basisPermutation[idx];
    return [metric||0, idx]; // changes "-0" into "0" .. aesthetic
  }
  
  // Cayley table is constructed to accelerate applying the contraction axiom.
  // we can because it is linear, distributive, associative.
  if (!options.Cayley && options.n<=8) options.Cayley = options.basis.map((a,ai)=>options.basis.map((b,bi)=>{
    return ai==0?[1,bi]:bi==0?[1,ai]:contract(a.slice(1)+b.slice(1));
  })); 

  // Grade helper variables - for involutions and grade selection. (we expect grades to be grouped!)
  options.grades     = options.basis.map(x=>(x.length-1)/(options.n>(10-(options.startIndex??1))?2:1));
  options.gradeStart = [...[...Array(options.n+1).keys()].map(n=>options.grades.findIndex(x=>x==n)),2**options.n]; 
  
  // Default types. A class will be created for each type, with the given
  // name and layout. (e.g. : [{name: 'vector', layout: ["e1","e2"]}, ...])
  // For each k-vector, the rotors, study numbers and full multivectors
  // types are automatically created. 
  if (options.types === undefined) {
    if (options.flat) {
      options.types = [{name:'scalar',layout:["1"]},{name:'multivector',layout:options.basis.slice()}];
    } else {
      options.types = [...Array(options.n+1)].map((x,i)=>{
        var name   = ['scalar','vector','bivector','trivector','quadvector','pentavector','hexavector'][i]||('vector'+i);
        var layout = options.basis.slice(options.gradeStart[i],options.gradeStart[i+1]);
        return {name, layout}
      });
      if (options.p===3 && options.r === 1) options.types.push({name:'direction',layout:[...options.basis.slice(options.gradeStart[3],options.gradeStart[3+1]-1)]});
      if (options.n >= 2) options.types.push({name:'study',layout:[options.basis[0],...options.basis.filter(x=>x.length==5)]});
      if (options.n >= 2) options.types.push({name:'even',layout:options.basis.filter(x=>x.length%2===1)});
      if (options.n >= 2) options.types.push({name:'odd',layout:options.basis.filter(x=>x.length%2===0)});
      options.types.push({name:'multivector',layout:options.basis.slice()});
    }
  }
  if (options.extraTypes) {
    const extraTypes = options.extraTypes instanceof Function ? options.extraTypes(options.types, options) : options.extraTypes;
    options.types = [...options.types, ...extraTypes];
  }
  
  // Setup coefficient operations. The GA implemented below uses the coefficient type for each of its
  // coefficients and expects .add, .mul, .neg, .inv, .format methods to be available on the coefficients.
  var coefficient = rationalPolynomial;
  class symElement extends Array { constructor (...vals) { super(...vals); this.tp = options.types.length; } }; 
 
  // Get the symbolic implementation on multivectors.
  // Note that some of these (most notable inv and sqrt) are limited to Study numbers only!
  // @ts-ignore
  const allOperators = symbolicOperators(coefficient, options, contract, /**@type ArrayConstructor */(symElement));
  const {gp: gpRaw, ip, lip, rip, op, dual, undual, reverse: reverseRaw, involute, gradeInvolute, conjugate, add: addRaw, sub: subRaw, inv, abs, sqrt, grade, gradeOf, create, type} = allOperators;

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Symbolic stages. When a product combines operands that depend on different inputs, a
  // compound operand is kept together as a group (a 'stage') instead of being expanded.
  // (e.g. in (a*b)*c the coefficients of a*b stay grouped, they are computed only once)
  // A stage is opened again when it meets an operand that uses the same inputs, so that
  // cancellations between them are still found.
  ///////////////////////////////////////////////////////////////////////////////////////////

  // The names of all inputs a symbolic value depends on.
  const inputsOf = value=>{
    const inputs = new Set(), seen = new Set();
    const visit  = x=>{
      if (typeof x === 'string') inputs.add(x);
      else if (x && typeof x === 'object' && !seen.has(x)) {
        seen.add(x);
             if (x instanceof CoefficientNode) visit(x.base);
        else if (Array.isArray(x))             x.forEach(visit);
      }
    };
    visit(value);
    return inputs;
  };
  const overlaps    = (a,b)=>[...a].some(x=>b.has(x));

  // The stages that were created, and the inputs they depend on.
  const stageInputs = new WeakMap();
  var   hasStages   = false;

  // Expand the stages in a coefficient that share inputs with the given set.
  const expandStage = (value, inputs)=>{
    if (!Array.isArray(value)) return value;
    const selected   = v=>v instanceof CoefficientNode && stageInputs.has(v) && overlaps(stageInputs.get(v),inputs);
    const contains   = p=>p.some(t=>t.slice(1).some(selected));
    if (!contains(value[0]) && !value[1].some(([p])=>contains(p))) return value;
    const polynomial = p=>p.reduce((sum,t)=>coefficient.add(sum, t.slice(1).reduce((product,v)=>coefficient.mul(product, selected(v)?expandStage(v.base,inputs):v), t[0])), 0);
    return value[1].reduce((result,[p,n])=>coefficient.mul(result, coefficient.pow(polynomial(p),-n)), polynomial(value[0]));
  };

  // Turn the compound coefficients of a multivector into stages.
  const groupStage = (value, inputs)=>reduceConstraints(value).map(c=>{
    const grouped = coefficient.group(c), atom = Array.isArray(grouped) && grouped[0][0]?.[1];
    if (atom instanceof CoefficientNode && atom.kind === 'group' && grouped !== c) { stageInputs.set(atom,inputs); hasStages = true; }
    return grouped;
  });

  // Add staging to a binary operator. Only operators with group set create new stages.
  const stageBinary = (operation, group)=>(a,b)=>{
    if (!a || !b) return operation(a,b);
    const compound = x=>x.some(c=>Array.isArray(c) && c[0].length > 1);
    const ac = group && compound(a), bc = group && compound(b);
    if (ac || bc || hasStages) {
      const ai = inputsOf(a), bi = inputsOf(b);
      if (hasStages) { a = a.map(c=>expandStage(c,bi)); b = b.map(c=>expandStage(c,ai)); }
      if ((ac || bc) && ai.size && bi.size && !overlaps(ai,bi)) {
        if (ac) a = groupStage(a,ai);
        if (bc) b = groupStage(b,bi);
      }
    }
    return operation(a,b);
  };
  const stagedGP = stageBinary(gpRaw,true), add = stageBinary(addRaw,false), sub = stageBinary(subRaw,false);

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Value facts. Algebraic facts belong to symbolic values, independently of a named type.
  // We remember which values are unit (x*~x = 1) and which are the inverse of another value.
  // A fact holds a snapshot of its value, it is void as soon as that value was modified.
  ///////////////////////////////////////////////////////////////////////////////////////////

  const unitValues   = new WeakMap(), inverseValues = new WeakMap();
  const sameValue    = (a,b)=>a===b || (a instanceof CoefficientNode && b instanceof CoefficientNode && a.key===b.key)
                                    || (Array.isArray(a) && Array.isArray(b) && a.length===b.length && a.every((x,i)=>sameValue(x,b[i])));
  const isUnit       = value=>unitValues.has(value) && sameValue(value,unitValues.get(value));
  const rememberUnit = value=>{ if (value && value.some(x=>x!==0)) unitValues.set(value,coefficient.clone(value)); return value; };
  const inverseOf    = value=>{ const fact = inverseValues.get(value); return fact && sameValue(value,fact.value) ? fact.source : undefined; };
  const copyFacts    = (source, target)=>{
    if (isUnit(source)) rememberUnit(target);
    const inverse = inverseOf(source);
    if (inverse) inverseValues.set(target,{value:coefficient.clone(target),source:inverse});
    return target;
  };

  // The reverse of a unit value is unit, and a value times its known inverse (or a unit value times its reverse) is one.
  const reverse = a=>{ const r = reverseRaw(a); return isUnit(a)?rememberUnit(r):r; };
  const gp      = (a,b)=>(isUnit(a) && isUnit(b) && sameValue(reverseRaw(a),b)) || (inverseOf(a) && sameValue(inverseOf(a),b)) || (inverseOf(b) && sameValue(inverseOf(b),a)) ? [1] : stagedGP(a,b);

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Conditioned types. Types can declare an identity that holds for their elements. 
  // (e.g. motor : m=>m*~m - 1). These are used as assumptions by the symbolic simplification.
  ///////////////////////////////////////////////////////////////////////////////////////////

  // The condition of a type, as a function on symbolic multivectors.
  const conditionCache    = new WeakMap();
  const conditionFunction = t=>{
    var f = conditionCache.get(t);
    if (!f) conditionCache.set(t, f = Element.inline(t.condition));
    return f;
  };

  // A normalized value only satisfies x*~x = 1. A conditioned type may be adopted for it only if its
  // condition follows from that identity. (e.g. m*~m - 1 does, v*v + 1 does not). This is proven once
  // per type, on a generic element and without any of the assumptions of the running compilation.
  const unitProofs  = new WeakMap();
  const unitImplies = t=>{
    if (unitProofs.has(t)) return unitProofs.get(t);
    const prevEvaluation = options._evaluation, prevConstraintRules = options._constraintRules;
    options._evaluation = undefined; options._constraintRules = [];
    try {
      const X     = new options.symClasses[t.name]('a');                             // generic element of this type.
      const unit  = subRaw(gpRaw(X, reverseRaw(X)), [1]).filter(x=>x!==0);           // x*~x - 1
      const rules = coefficient.constraintRules(unit);
      const C     = conditionFunction(t)(X);                                         // the condition of the type.
      var proven  = rules.length > 0 && coefficient.reduceByRules(C?.filter ? Array.from(C) : [C], rules).every(c=>c===0);
    } catch (e) { proven = false; } finally {
      options._evaluation = prevEvaluation; options._constraintRules = prevConstraintRules;
    }
    unitProofs.set(t, proven);
    return proven;
  };

  // Give a normalized value the conditioned type with the same layout, if there is one. Its coefficients are
  // grouped, and the condition of the type becomes an assumption for the rest of this symbolic evaluation.
  const refineNormalized = (value, source)=>{
    if (!options._evaluation) return value;
    const baseType    = type(value);
    const refinedType = options.types.find(t=>t.condition && baseType && t.layout.length === baseType.layout.length && t.layout.every(b=>baseType.layout.includes(b)) && unitImplies(t));
    if (!refinedType) return value;
    // The same source always refines to the same value.
    const key = refinedType.name + ':' + coefficient.key(source);
    if (options._evaluation.cache.has(key)) return options._evaluation.cache.get(key);
    var res = new options.symClasses[refinedType.name]();
    refinedType.layout.forEach(b=>{ const i = options.basis.indexOf(b), v = value[i] || 0; res[i] = v === 0 ? 0 : coefficient.group(v); });
    const C = conditionFunction(refinedType)(res), conditions = C?.filter ? Array.from(C).filter(x=>x) : [C];
    options._evaluation.conditions.push(...conditions);
    // The condition is an assumption for all following operators. (including another
    // normalization of the same intermediate)
    options._constraintRules = options._constraintRules.concat(coefficient.constraintRules(conditions));
    options._evaluation.cache.set(key, res);
    return res;
  };
  
  // For each type GAmphetamine will generate a class, with a list of methods defined on each class element.
  // The default list of methods is given below, and it extends the simple operators defined in allOperators to
  // include e.g. the sandwich commutator and other operations.
  //
  // Subtle .. for symbolic integration, names 'a' and 'b' below must represent multivectors, while other
  // names must not. GAmphetamine will only 'upcast' arguments called 'b', and always upcasts 'this'.
  //
  if (options.methods instanceof Function) options.methods = options.methods(allOperators);

  // Apply the assumptions of the running compilation. / Is a multivector the scalar one ?
  const reduceConstraints = x=>options._constraintRules && coefficient.reduceByRules ? coefficient.reduceByRules(x, options._constraintRules) : x;
  const isOneScalar       = x=>x && x.find((z,i)=>i && z!==0) === undefined && coefficient.format(x[0])+'' === '1';

  // Group the compound coefficients of the input of a nonlinear operator. (not for study numbers,
  // and not when constraints are active or roots and quotients are involved, those must stay visible)
  const groupCompound = a=>!options._constraintRules?.length
                        && a.some((x,i)=>i && i!==options.basis.length-1 && x !== 0)
                        && a.some(x=>Array.isArray(x) && x[0].length > 1)
                        && a.every(x=>!Array.isArray(x) || (!x[1].length && x[0].every(t=>t.every(f=>typeof f !== 'object' || f instanceof CoefficientNode && stageInputs.has(f)))))
                        ? a.map(coefficient.group) : a;

  // Normalization. a / sqrt(a*~a)
  const normalized = a=>{
    if (isUnit(a)) return a;
    a = groupCompound(a);
    const sq = reduceConstraints(gp(a,reverse(a)));
    if (isOneScalar(sq)) return rememberUnit(a);
    const root  = sqrt(sq);
    const iroot = root && inv(root);
    const scale = iroot && a.some((x,i)=>x!==0 && i!==0 && i!==options.basis.length-1) ? iroot.map(coefficient.group) : iroot;
    // Below 6D a normalized k-vector is still a k-vector (odd function of it), the other grades
    // vanish but can not cancel through the root. (n >= 5, lower dimensions never produce them)
    const g = gradeOf(a), homogeneous = options.n >= 5 && a.every((x,i)=>x==0 || options.grades[i]==g);
    const result = scale && refineNormalized(homogeneous ? grade(gp(scale,a),g) : gp(scale,a),a);
    // Only the exact scalar/study root gives a unit fact. (not the general sqrt fallback)
    return sq.every((x,i)=>x===0 || i===0 || i===options.basis.length-1) ? rememberUnit(result) : result;
  };

  options.methods = Object.assign((options.methods == undefined)?{}:options.methods,{
    // these basic methods are implemented fully symbolically and forwarded to all classes.
    // see symbolicOperators.js for their implementation.
    add, sub, gp, op, ip, lip, rip, reverse, involute, conjugate, dual, undual,
    // some extra methods are really just combinations of basic ones, but we create optimised versions.
    // these are executed symbolically, but can return undefined to rely on numerical fallbacks below.
    prj            : (a,b)=>gp(ip(a,b),reverse(b)),
    rp             : (a,b)=>options.joinDirection < 0 ? undual(op(dual(b),dual(a))) : undual(op(dual(a),dual(b))),
    cp             : (a,b)=>gp([0.5],sub(gp(a,b),gp(b,a))),
    norm           : a=>{ if (isUnit(a)) return [1]; const sq = reduceConstraints(gp(a,reverse(a))); return isOneScalar(sq) ? [1] : sqrt(abs(sq)); },
    normalized,
    sqrt           : a=>{ const r = sqrt(groupCompound(a)); return isUnit(a)?rememberUnit(r):r; },
    // The sandwich product with correct signs. (assumes a is either odd or even! - no spinors)
    //sw             : (a,b)=>sub(add(grade(gp(gp(a,gradeOf(a)%2==1?involute(b):b), reverse(a)),gradeOf(b)),b),ip(b,grade(ip( a, reverse(a) ),0))),
    //sw : (a,b)=>add(grade(gp(gp(a,gradeOf(a)%2==1?involute(b):b), reverse(a)),gradeOf(b)),gp(b,sub([1],grade(gp( a, reverse(a) ),0)))),
    sw : function sw(a,b) {
      // Mixed grade b (e.g. an 'even' holding a line), sandwich each grade separately.
      const gs = [...new Set(b.map((x,i)=>x?options.grades[i]:-1))].filter(g=>g>=0);
      if (gs.length > 1) return gs.map(g=>sw(a,grade(b,g))).reduce((s,x)=>add(s,x));
      if (gradeOf(a)%2 == 1) return grade( gp(gp(a,involute(b)),reverse(a)) , gradeOf(b));
      return grade(add((gp(gp(a,gradeOf(a)%2==1?involute(b):b), reverse(a))),gp(b,sub([1],grade(gp( a, reverse(a) ),0)))),gradeOf(b));
    },
    //sw             : (a,b)=>grade(gp(gp(a,gradeOf(a)%2==1?involute(b):b), reverse(a)),gradeOf(b)),
    // For PGA's, we provide a default camera projection.
    cprj           : (a,b)=>{ 
       // no need to do this in 2D.
       if (options.n <= 3 || options.flat) return b;        
       // Bigger than 6DPGA, doing it in steps is actually more efficient.
       if (options.n >= 8) return undefined;
       // set a camera to !(1e0 + 5e3 + 5e4 + ...).Normalized, and a camera plane to (1e3 + 1e4 + ...).
       const camera = create("vector", Array(options.n).fill( -(options.perspective??5) ));
       const plane  = create("vector", Array(options.n).fill( 1 ));
       // We keep the camera as vector here instead of dualizing extra for the regressive product we need next
       // so we just set the !e0 coefficient to 1, and make sure !e1 and !e2 are zero.
       camera[options.basis.indexOf('e0')] = 1; camera[options.basis.indexOf('e1')] = camera[options.basis.indexOf('e2')] = 0;
       // For the camera hyperplane, we have e0=e1=e2=0. 
       plane[options.basis.indexOf('e0')] = plane[options.basis.indexOf('e1')] = plane[options.basis.indexOf('e2')] = 0;
       // Now join and wedge with the camera and plane to be left with an mv in the e012 subspace
       var a2 = grade(gp(gp(a,gradeOf(b)%2==1?involute(b):b), reverse(a)),gradeOf(b)) 
       // From 4DPGA on the transformed element is kept grouped, the projection is linear in its coefficients.
       if (options.n >= 5) a2 = a2.map(x=>Array.isArray(x) && x[0].length > 1 ? coefficient.group(x) : x);
       return op(undual(op(camera, dual(a2))),plane);                            // (camera v a) ^ plane
    },
    // Some inverses are worked out symbolically (others are calculated numerically)
    inverse        : a=>{
      if (isUnit(a)) return reverse(a);
      // Scalar + nilpotent pseudoscalar has a direct inverse.
      if (options.n===4 && options.r===1 && a.every((x,i)=>x===0 || i===0 || i===a.length-1)) return inv(a);
      a = groupCompound(a);
      const sq = reduceConstraints(gp(a,reverse(a))), gsq = gradeOf(sq), t=type(sq);
      // If multiplying with the reverse produces a scalar, the inverse is trivial. (e.g. all blades)
      if (gsq == 0) return gp( reverse(a), inv(sq) ); 
      // Below 6D, a*~a of an even or odd element is a generalized study number with a closed form inverse.
      // (a homogeneous element keeps its grade, as in normalized, other grades vanish but do not cancel)
      if (options.n >= 5) { const isq = inv(sq), g = gradeOf(a); if (isq) return a.every((x,i)=>x==0 || options.grades[i]==g) ? grade(gp( reverse(a), isq ),g) : gp( reverse(a), isq ); }
      // In 3D, a*rev(a)*inv(a) is always scalar, with again a trivial inverse.
      if (options.n <= 3) { var adjugate = gp(reverse(a),involute(sq)); return gp(adjugate, inv(gp(a, adjugate))); }
      // In 4D, a similar construction is possible, but often only needed for general mv's
      if (options.n === 4) { 
        // in many cases, the product a*rev(a) will be a study number, still easy to invert.
        if (t.name == 'study' && options.r==1) {
          return gp(reverse(a), inv(sq).map(coefficient.group));
        }
        // else, use a custom involution to find the adjugate.
        var adjugate = gp(conjugate(a), gradeInvolute(gradeInvolute( gp(a,conjugate(a)), 3), 4) ); 
        return gp(adjugate, inv(gp(a, adjugate))); 
      }
      return undefined; // will be resolved numerically.
    },
  });

  // Remember inverses, also through symbolic casts. Both sides are snapshots, so the
  // fact is void as soon as either value is modified.
  const inverse = options.methods.inverse;
  options.methods.inverse = a=>{
    const result = inverse(a);
    if (result?.some(x=>x!==0) && a.some(x=>x!==0)) inverseValues.set(result,{value:coefficient.clone(result),source:coefficient.clone(a)});
    return result;
  };

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Symbolic Classes Setup
  ///////////////////////////////////////////////////////////////////////////////////////////
  
  // Helper for formatting basis names.
  const formatBasis = x=>options.printFormat != "latex" ?x.replace(/e(\d+)/g,a=>" e"+a.slice(1).split('').map(x=>String.fromCharCode(0x2080+(x*1))).join('')) 
                                                        :x.replace(/e(\d+)/g,a=>"\\mathbf e_{"+a.slice(1)+"}");

  const formattedBasis = options.basis.map(x=>formatBasis(x));

  // For interaction between numeric and symbolic implementations, numerical multivectors need to be casted to symbolic ones.
  // This is what toSym does. upSym converts also plain numbers and strings while downsym looks up the propper type.
  const toSym   = (a)=>{
    const name = a?.__proto__?.constructor?.name;
    if (name=='scalar'||typeof a==='number') return new options.symClasses.scalar(1*a);
    const t = options.types.find(x=>x.name === name);
    return new options.symClasses[name](...(t?.layout??[]).map((_,i)=>{
      const v = a[i] ?? t?.fixed?.[i] ?? 0;
      return 1*v==v ? 1*v : v;
    }));
  };
  const upSym   = b=>{ if (typeof b == 'number' || typeof b == 'string') b=[b,...Array(2**options.n-1).fill(0)]; if (!(b instanceof Array)) b=toSym(b); return b;  }
  const downSym = r=>{ if (r===undefined) return r; var t = type(r); var res = new options.symClasses[t.name](); res.splice(0,r.length, ...r); return copyFacts(r,res); }

  // Symbolic classes. A matching symbolic class is made for each type. When numeric and symbolic multivectors are combined,
  // the result will always be symbolic, and stored flat. (although it will retain valid typing).
  options.symClasses = Object.fromEntries(options.types.concat( options.types.find(x=>x.name=='multivector')?[]:[{name:'multivector', layout:options.basis}] ).map((x,i)=>{
    // Create a named class. The only way to do this is with new Function. The constructor must also be implemented there for access to the 'super' keyword.
    // Other functions are added below.
      var c = new Function(`symElement`,`return class ${x.name} extends symElement {
        constructor (...vals) { 
          super(${2**options.n}); this.fill(0); 
          if (vals.length === 1 && ${x.layout.length} !== 1) vals = [...Array(${x.layout.length})].map((y,i)=>[${x.fixed??''}][i]||(vals[0]+(i+(${options.startIndex||0}))+({"{":"}","[":"]","(":")"}[vals[0][vals[0].length-1]]||''))); 
          ${x.layout.map(x=>options.nbHash[x]||options.basis.indexOf(x)).map((x,i)=>'this['+x+'] = vals['+i+']').join('\n')}
        }       
      }`)(symElement);
    // Add all basic binary and unary operators to work on the symbolic (flat, but types are recognized!) versions.
    // fallback to static functions if symbolic support is limited or slow. This happens when you ask things like complex inverses where the
    // default strategy is to fall back to numerical methods.   
      Object.entries(options.methods).forEach(([m,f])=>{
        const vars = f.toString().match(/^[^(=]*\((.*?)\)[={ ]|(.*?)=/).filter(x=>x).pop().split(',').map(x=>x.trim());
        c.prototype[m] = f.length == 2 && vars[1] == 'b' ? function(b) { var r = f( this, upSym(b) ); if (r===undefined) r=Element[m]( this, upSym(b) ); return downSym(r);  }:
                                          f.length == 2  ? function(b) { var r = f( this, b ); if (r===undefined) r=Element[m]( this, b ); return downSym(r);  }
                                                         : function()  { var r = f( this ); if (r===undefined) r=Element[m]( this ); return downSym(r);  }
      });
    // Grade selection is seperate
      c.prototype.grade = function(g) { var r = [...this.map((x,i)=>g==options.grades[i]?x:0)]; return downSym(r);}
      c.prototype.gradeInvolute = function(g) { var r = [...this.map((x,i)=>g==options.grades[i]?coefficient.neg(x):x)]; return downSym(r);}
    // Formatting multivectors as pretty strings.
      c.prototype.toString = function() { 
        return [...this].map(x=>x===0?'':coefficient.format(x)).map((x,i)=>x==0?0:((''+x).match(/^-?.+[-+*].*/)?'('+(options.printFormat=="latex"?x.replace(/\*/g,''):x)+')':x)+(i==0?'':formattedBasis[i])).filter(x=>x).join(' + ').replace(/[+] -/g,'- ')||'0'; 
      }  
    // Add type indexes for the lookup tables.
      c.prototype.tp = options.types.length;
    return [x.name,c];
  }))

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Numerical Classes Setup
  ///////////////////////////////////////////////////////////////////////////////////////////
  
  // The master base classes, for multivector and number types.
  class Element  extends (options.baseType||Float32Array) { constructor (...vals) { super(...vals); } };
  class ElementN extends Number                           { constructor(val=0){ super(val); } };
  
  // A static link allows e.g. fallback implementations for operators to access algebra options.
  Element.options = options; options.Element = Element;

  // Inline syntax and transpiler support.
  linkTranspiler(Element, symElement, options);

  // Now generate a named class for each type, using Element as baseclasss and ElementN for the scalars.
  // All other methods are generated later by the jit function, and are added to these classes dynamically.
  options.classes = Object.fromEntries(options.types.map((x,i)=>{
    // Create a named class.
    if (x.name=='scalar') 
      var c = new Function('ElementN',`return class ${x.name} extends ElementN { constructor (val) { super(val); } }`)(ElementN);
    else 
      var c = new Function('Element',`return class ${x.name} extends Element {
        constructor (...vals) { super(${x.layout.length - (x.fixed??[]).filter(x=>x!=0).length}); if (vals[0] instanceof Array) this.set(vals[0]); else if (vals?.length <= this.length) this.set(vals); }
        toString () {
          const fixed = ${JSON.stringify(x.fixed || [])};
          let storageIndex = 0;
          return ${JSON.stringify(x.layout.map(x=>x=='1'?'':formatBasis(x)))}.reduce((s,blade,i)=>{
            const value = fixed[i] || this[storageIndex++];
            if (Math.abs(value) > ${10**-options.printPrecision}) s += (s&&' + ') + +value.toFixed(${options.printPrecision}) + blade;
            return s;
          }, '').replace(/\\.000e|0+e/g,'e').replace(/[+] -/g,'- ')||0;
        }
      }`)(Element);
    // Add type indexes for the lookup tables. 
    c.prototype.tp = i;
    // Custom grade involution
    const stored = x.layout.filter((_,j)=>!x.fixed?.[j]);
    c.prototype.gradeInvolute = function (g) { return this.map((c,i)=> stored[i].length-1 == g ? -c : c); }
    // Add getters/setters for basis blades. Types with fixed coefficients do not store those, so map
    // layout positions to storage positions, and return the constant for fixed blades.
    options.basis.forEach((blade, bi)=>{
      if (options.n > 5 && bi > 6) return;
      const basis_in_layout = x.layout.indexOf(blade);
      if (basis_in_layout >= 0) {
        const fixedValue = x.fixed?.[basis_in_layout];
        const si = stored.indexOf(blade);
        if (blade == "1" && i == 0)  Object.defineProperty(c.prototype, "s", {
          get: function() { return this; },
          set: function(value) { throw(new Error('Cannot write scalar value of scalar like this.')); }
        });
        else if (fixedValue) {
          const fixedSet = sign=>function(value) { if (value != sign * fixedValue) throw(new Error(`[${blade}] blade is fixed to ${fixedValue} in type [${x.name}]`)); };
          Object.defineProperty(c.prototype, blade==="1"?"s":blade, { get: function() { return fixedValue; }, set: fixedSet(1) });
          if (blade != options.naturalBasis[bi]) Object.defineProperty(c.prototype, blade==="1"?"s":options.naturalBasis[bi], {
            get: function() { return options.basisPermutation[bi] * fixedValue; },
            set: fixedSet(options.basisPermutation[bi])
          });
        } else {
          Object.defineProperty(c.prototype, blade==="1"?"s":blade, {
            get: function() { return this[si]; },
            set: function(value) { this[si] = value; }
          });
          if (blade != options.naturalBasis[bi]) Object.defineProperty(c.prototype, blade==="1"?"s":options.naturalBasis[bi], {
            get: function() { return options.basisPermutation[bi] * this[si]; },
            set: function(value) { this[si] = options.basisPermutation[bi] * value; }
          });
        }
      } else Object.defineProperty(c.prototype, blade == "1"?"s":blade, {
          get: function() { return 0; },
          set: function(value) { throw(new Error( `[${blade}] blade does not exist in type [${x.name}]`)); }
        });  
    })
    return [x.name,c];
  }))

///////////////////////////////////////////////////////////////////////////////////////////
  // Numerical Fallback. Everything that does not get compiled down to efficient coefficient
  // expressions can still be resolved - often with iterative or conditional numerical 
  // algorithms. 
  ///////////////////////////////////////////////////////////////////////////////////////////

  // Fallback functions are implemented in GA lingo. They are used if the symbolics return undefined.
  ElementN.inverse = x=>1/x;
  Element.inverse = function(x) {
    if (x === undefined) return x;
    if (options.n <= 5) {
      const [c,i,r] = [x.conjugate(), x.involute(), x.reverse()];
      const cir = c.gp(i).gp(r); 
      const adjugate = cir.gp( x.gp(cir).gradeInvolute(1).gradeInvolute(4) );
      return adjugate.gp(1/x.gp(adjugate)[0]);
    }  
    // Shirokov inverse.
    for (var N=2**(((options.n+1)/2)|0), Uk=x, k=1; k<N; ++k) {
      var adjU = Uk.sub( Uk.grade(0).gp(N/k) );
      Uk = x.gp(adjU);
    }
    Uk[0] = 1/Uk[0];
    return adjU.gp(Uk);
  };

  // Normalization fallback, used when x*~x is not a study number. Returns (x*~x)^(-1/2) * x, with
  // x*~x = s0 t. t^(-1/2) is found with the coupled (stable) Newton-Schulz iteration
  // T = (3 - ZY)/2, Y = YT, Z = TZ, starting from Y = t, Z = 1. It only multiplies, and is exact
  // after a few steps for nilpotent parts (PGA ideal parts). The residual need not drop every step, so we
  // keep the iterate with the smallest residual.
  Element.normalized = function(x) {
    if (x === undefined) return x;
    const s = x.gp(x.reverse()), s0 = typeof s === 'number' ? s : s.s;
    if (typeof s === 'number' || s.every((c,i)=>i===0 || Math.abs(c) <= 1e-7 * Math.abs(s0))) return x.gp(1/Math.sqrt(Math.abs(s0)));
    // Below 6D, x*~x = a + B with B*B = b a scalar (a generalized study number), with closed form
    // sqrt(a + B) = c + B/2c, c = sqrt((a + sqrt(a*a - b))/2), and (c + D)^-1 = (c - D)/(c*c - D*D).
    const sg = Math.sign(s0), a = Math.abs(s0), B = s.gp(sg).sub(a), BB = B.gp(B), b = typeof BB === 'number' ? BB : BB.s;
    if (typeof BB === 'number' || BB.every((c,i)=>i===0 || Math.abs(c) <= 1e-6 * Math.max(a*a, Math.abs(b)))) {
      const c = Math.sqrt((a + Math.sqrt(a*a - b))/2), D = B.gp(1/(2*c));
      return D.gp(-1).add(c).gp(1/(c*c - b/(4*c*c))).gp(x);
    }
    const t = s.gp(1/s0), residual = Z=>Z.gp(t).gp(Z).sub(1).reduce((m,c)=>Math.max(m,Math.abs(c)),0);
    let Y = t, Z = t.sub(t).add(1), best = Z, bestRes = residual(Z);
    for (let k=0; k<50 && bestRes > 1e-6; ++k) {
      const T = Z.gp(Y).gp(-0.5).add(1.5);
      Y = Y.gp(T); Z = T.gp(Z);
      const res = residual(Z);
      if (!(res < 1e6)) break;            // diverging (or NaN), x is not normalizable this way.
      if (res < bestRes) { best = Z; bestRes = res; }
    }
    return best.gp(1/Math.sqrt(Math.abs(s0))).gp(x);
  };

  // Grade selection
  // (layout positions of fixed coefficients are not stored, read their constant value instead)
  options.layoutValue = (x,blade)=>{
    const t = options.types[x.tp], i = t.layout.indexOf(blade);
    if (i < 0) return 0;
    if (t.fixed?.[i]) return t.fixed[i];
    let slot = i;
    if (t.fixed) for (let j=0; j<i; ++j) if (t.fixed[j]) --slot;
    return x[slot] ?? 0;
  }
  Element.prototype.grade = function(n) {
    const t = options.types[n];
    return new options.classes[t.name](...t.layout.filter((_, i)=>!t.fixed?.[i]).map(x=>options.layoutValue(this, x)));
  }

  // Camera projection fallback (faster in high-d spaces)
  if (options.n >= 8) {
    const camera = new options.classes[options.types[1].name]().fill( -(options.perspective??5) );   // (same camera as the symbolic cprj)
    const plane  = new options.classes[options.types[1].name]().fill( 1 );
    const vecTmp = new options.classes[options.types[1].name]();
    const bivTmp = new options.classes[options.types[2].name]();
    const dbivTmp = new options.classes[options.types[options.n-2].name]();
    camera[options.types[1].layout.indexOf('e0')] = 1; camera[options.types[1].layout.indexOf('e1')] = camera[options.types[1].layout.indexOf('e2')] = 0;
    plane[options.types[1].layout.indexOf('e0')] = plane[options.types[1].layout.indexOf('e1')] = plane[options.types[1].layout.indexOf('e2')] = 0;
    Element.cprj = (a,b,r)=>camera.op(a.sw(b,r).dual(vecTmp), bivTmp).undual(dbivTmp).op(plane,r);
  }
  
  // Invariant Split
  Element.prototype.split = function() {
    if (options.n < 4) return [this];
  // We single out small PGA style algebras.
    if (options.n < 6 && options.r == 1 && options.q == 0) {
      const B = this, BB = B.ip(B);
      // If we square to zero, we are a pure translation bivector.
      if (BB==0) return [B]
      // If not, the bivector that corresponds to the translation is easy to find:
      var b2 = Element.div(B.op(B),B.gp(2));
      // And the remainder corresponds to the rotation.
      var b1 = B.sub(b2);
      return [b1,b2];
    }
  // Now solve the general case. (see https://www.researchgate.net/publication/353116859_Graded_Symmetry_Groups_Plane_and_Simple)
    var k = Math.floor(options.n / 2), B = this, m = 1;
    var Wi = [...Array(k)].map((r,i)=>{ m = m*(i+1); var Wi = B.gp(1/m); B = B.op(this); return Wi; });
    if (k<3) { // The quadratic case is easy to solve. (for spaces <6D)
      var TDT    = this.ip(this), TWT = this.op(this);
      if (TWT.norm() < 1E-5) return [this]; // bivector was simple.
      var D      = 0.5*Math.sqrt( TDT**2 - TWT.ip(TWT) );
      var eigen  = [0.5*TDT + D, 0.5*TDT - D].sort((a,b)=>Math.abs(a)<Math.abs(b)?-1:1); 
    } else { // For >=6D, closed form solutions of the characteristic polyn. are impossible.
      eigen = [];
    }  
    Wi = [Element.scalar(1),...Wi,Element.scalar(0)];
    var sum = Element.scalar(0), res = eigen.slice(1).map(v=>{
      var r = Math.floor(k/2), N = Element.scalar(0), DN = Element.scalar(0);
      for (var i=0; i<=r; ++i) { N=Element.add(N, Wi[2*i+1].gp(v**(r-i))); DN=Element.add(DN, Wi[2*i].gp(v**(r-i))); }
      if (DN.norm() == 0) return Element.scalar(0);
      var ret = Element.div(N,DN); sum = Element.add(ret, sum); return ret;
    });
    return [this.sub(sum),...res]; // Smallest eigvalue becomes B-rest
  }
  
  // Invariant Decomposition
  Element.prototype.factorize = function() {
    // PGA style algebras (n,0,1) < 6D are easy and fast ..
    if (options.n < 6 && options.r == 1 && options.q == 0) {
      var x = this;
      // If it is simple, we have just one factor.
      if (x[x.length-1] == 0) return [x];
      // Else decompose into translation and rotation.
      var translation = Element.div(x.grade(4),x.grade(2)).add(1);
      var rotation    = x.gp(translation.reverse());
      return [rotation, translation]
    }
    // Solve the general case.
    var S = this.grade(2).split(), P = this;
    var R = S.slice(0,S.length-1).map((Si,i)=>{
      var Mi    = Si.add(P[0]); 
      var scale = Math.sqrt(Mi.reverse().gp(Mi)[0]);
      return Mi.gp(1/scale); 
    });
    R.push( R.reduce((tot,fact)=>tot.gp(fact.reverse()), Element.scalar(1)).gp(P) );
    return R;
  }
  
  // Exp
  //@ts-ignore
  ElementN.prototype.exp = function() { return Math.E**Number(this); }
  Element.prototype.exp = function() {
    var w = this.grade(2).op(this.grade(2));
    if (w instanceof Array) w = Math.hypot(...w);
    if (w == 0) {
      var simple = this.grade(2);
      var square = simple.ip(simple), len = Math.sqrt(Math.abs(square));
      if (len <= 1E-5) return Element.scalar(1).add(simple);
      if (square <  0) return Element.scalar(Math.cos(len)).add(simple.gp(Math.sin(len)/len));
      return Element.scalar(Math.cosh(len)).add(simple.gp(Math.sinh(len)/len));
    }
    return this.grade(2).split().reduce((total,simple)=>{
      var square = simple.ip(simple), len = Math.sqrt(Math.abs(square));
      if (len <= 1E-5) return total.gp(Element.scalar(1).add(simple));
      if (square <  0) return total.gp(Element.scalar(Math.cos(len)).add(simple.gp(Math.sin(len)/len)) );
      return total.gp(Element.scalar(Math.cosh(len)).add(simple.gp(Math.sinh(len)/len)) );
    },Element.even(1));
  }
  
  // Log
  Element.prototype.log = function() {
    if (options.n < 6 && options.r == 1) {
      return this.factorize().reduce((B,ri)=>{
        var [ci,si] = [ri[0], ri.grade(2)];
        var square = si.gp(si)[0];
        var len = Math.sqrt(Math.abs(square));
        if (Math.abs(square) < 1E-5) return B.add(si);
        if (square < 0) return B.add(si.gp(Math.acos(ci)/len));
        return B.add(si.gp(Math.acosh(ci)/len));
      },new options.classes.bivector());
    }
  }
  
  // Compiler helpers - symbolic multivectors for arguments a and b of any type.
  var symvars = [...Array(10).keys()]
                .map(i=>String.fromCharCode(97+i))
                .map(varname=>options.types.map(a=>create(a.name, varname)));

  // Create a compile method for this function
  Element.compile = (func, tp, name=func.name??'', table, ...rest) => {
    
    var comment = ''; //func.toString().replace(/Element.|\n/g,'');
    //if (comment.length>150) comment=''; /else comment = '  //'+comment.match(/return(.*)\}/)[1] + '\n';

    const count = func.length;
    tp = tp.map( tp => (tp instanceof symElement)?tp : tp.tp??tp );
    if (tp[1] === undefined) tp[1] = 0;
    const symArgs = symvars.slice(0, count).map((x,i)=>tp[i] instanceof symElement?tp[i]:x[tp[i]]).map(arg=>{
      // Symbolic callbacks may mutate their arguments, so they get a copy.
      const copy = new arg.constructor();
      copy.splice(0,copy.length,...coefficient.clone(arg));
      return copyFacts(arg,copy);
    });
    // Tell the coefficient compiler which input, and which basis blade of it, every symbol stands for.
    // (collected up front, the symbolic callback may mutate its arguments)
    const inputs = new Map();
    symArgs.forEach((arg,k)=>arg.forEach((x,i)=>{ if (typeof x === 'string' && !inputs.has(x)) inputs.set(x, [k,i]); }));
    const inputTypes = symArgs.map((arg,i)=>tp[i] instanceof symElement ? options.types.find(t=>t.name === arg.constructor.name) : options.types[tp[i]]);
    symArgs.forEach((x,i)=>comment+='  // '+inputTypes[i]?.layout?.map?.((b,i)=>(x[ options.basis.indexOf(b) ]+'')?.replace?.(/[\[\]]/g,'')+(b==1?'':formattedBasis[options.basis.indexOf(b)])).join(' + ')+'\n');

    // The conditions of the input types are assumptions of the symbolic evaluation.
    let conditions = symArgs.flatMap((arg,i)=>{
      const t = inputTypes[i];
      if (!t?.condition) return [];
      const C = conditionFunction(t)(arg);
      return C?.filter ? C.filter(x=>x) : [C];
    });
    let constraintRules = coefficient.constraintRules ? coefficient.constraintRules(conditions) : [];

    // perform symbolic operation.
    const prevEvaluation = options._evaluation, prevConstraintRules = options._constraintRules;
    options._evaluation = { conditions:[], cache:new Map() };
    options._constraintRules = constraintRules;
    try {
      var AB = coefficient.withContext(()=>func(...symArgs));
    } finally {
      var evaluation = options._evaluation;
      options._evaluation = prevEvaluation;
      options._constraintRules = prevConstraintRules;
    }
    if (evaluation.conditions.length && coefficient.constraintRules) constraintRules = constraintRules.concat(coefficient.constraintRules(evaluation.conditions));
    const proofRules = coefficient.proofRules ? coefficient.proofRules(conditions.concat(evaluation.conditions)) : [];

    // Support fallback. If the symbolic function above yielded undefined, fallback
    // to numerical methods where available and link the fallback.
    if (AB === undefined) {
      /** @type {Function} */
      var f = (count == 1) ? (A,R)=>Element[name](A,R)
                            : (A,B,R)=>Element[name](A,B,R);
      if (table) table[tp[0]][tp[1]] = f;
      return rest.length===0?f:f(...rest);
    }
    if (constraintRules.length && coefficient.reduceByRules) AB = coefficient.reduceByRules(AB, constraintRules);

    const fitsType = (t, X) => X && X.find((z,i)=>z!==0 && (t.layout.indexOf(options.basis[i]) === -1)) === undefined &&
      (t.fixed == undefined || t.fixed.filter((z,i)=>z==0 || z==coefficient.format(X[options.basis.indexOf(t.layout[i])])).length == t.fixed.length);
    const asType = (t, X) => {
      var r = new options.symClasses[t.name]();
      t.layout.forEach((b,i)=>r[options.basis.indexOf(b)] = X[options.basis.indexOf(b)] || 0);
      return r;
    };
    const conditionProves = (t, X) => {
      if (!t?.condition || !fitsType(t, X)) return false;
      var C = conditionFunction(t)(asType(t, X));
      if (constraintRules.length && coefficient.reduceByRules) C = coefficient.reduceByRules(C, constraintRules);
      C = C?.filter ? Array.from(C) : [C];
      return C.every(c=>c===0) || proofRules.length > 0 && coefficient.vanishes(C, proofRules);
    };
    
    // figure out outuput type
    var outputType = type(AB)||{name:'undefined', layout:[]};
    outputType = options.types.find(t=>t.condition && t.layout.length === outputType.layout.length && conditionProves(t, AB)) || outputType;
    comment += '  // -> ' + outputType.layout.map( (x,i) => {
      var v = symvars[0]?.[options.types.indexOf(outputType)]?.[options.basis.indexOf(x)]??'';
      return (typeof v === 'string' ? v.replace('a','r').replace(/\[|\]/g,'') : v) + (x=='1'?'': formattedBasis[options.basis.indexOf(x)]);
    }).join(' + ')+'\n';
    if (!options.precompile && options.debug) console.log('compile',name,'for',(options.types[tp[0]]||tp[0]).name,count==1?'':(options.types[tp[1]]||tp[1]).name, '->', outputType.name);
    
    // reduce expression to output type
    var expr = outputType.layout.filter((x,i)=>outputType.fixed==undefined || outputType.fixed[i]==0).map(x=>AB[options.basis.indexOf(x)] ?? 0);
    
    // Optimize, order and print the coefficients.
    var {prelude, expr: emitted} = emitCoefficients(expr, options, inputs);
    expr = emitted;

    tp = tp.map(x => typeof x == "number" ? x:options.types.indexOf(type(x)));
    const args = ['a','b','c','d','e','f','g','h'].slice(0, func.length).filter((x,i)=>(options.types[tp[i]].layout.length - (options.types[tp[i]].fixed??[]).filter(x=>x).length )>=0).join(',');
    // Create the function and apply the requested output storage precision.
    /** @type {(s: string) => string} */
    const storeValue = (s) => options.floatMode === 'f32-store' ? 'Math.fround('+s+')' : s;
    const opCountComment = (src) => `  // ${src.match(/(?<!\*)\*(?!\*)/g)?.length||0} muls / ${src.match(/[/]/g)?.length||0} divs / ${src.match(/[+-]/g)?.length||0} adds\n`;
    prelude = /**@type any*/(prelude.length==0?'':'  const '+prelude.join(',')+';\n');
    if (outputType.name == 'undefined') {
      f = new Function(`return function ${name}_${tp.slice(0,count).map(x=>options.types[x].name).join('_')} (){ console.warn('Unsupported operation!'); }`)();
    } else if (outputType.name == 'scalar') {
      var src = prelude + (expr.map((x,i)=>x==0?undefined:'  return '+storeValue(x)+';\n').join('')||"  return 0;\n") + '';
      src = comment + opCountComment(src) + src;
      /** @type {Function} */
      var f = new Function('classes',`return function ${name}_${tp.slice(0,count).map(x=>options.types[x].name).join('_')} (${args}) {\n${src}} `)(options.classes);
    } else {
      const wz = options.writeZeroOutputs;
      var src = prelude + expr.map((x,i)=>x==0?(wz?`  res[${i}]=0.0;\n`:''):'  res['+i+']='+storeValue(x)+';\n').join('')+"  return res;"
      src = comment + opCountComment(src) + src;
      /** @type {Function} */  
      var f = new Function('classes',`return function ${name}_${tp.slice(0,count).map(x=>options.types[x].name).join('_')} (${args+(args!=''?',':'')+'res=new classes.'+outputType.name+'()'/*+', ofs=0'*/}) {\n${src}\n} `)(options.classes);
    }  
    
    // Store for next time..
    if (table) table[tp[0]][tp[1]] = f;
    //if (name=='cprj') options.classes[options.types[tp[0]].name].prototype[name] = new Function( 'return ' + f.toString().replace(/a\[/g,'this[').replace('(a,','(') )();
    
    // statistics.
    if (options.debug) {
      options.generated_loc = (options.generated_loc || 0) + f.toString().split('\n').length;
      options.generated_functions = (options.generated_functions || 0) + 1;
      options.all = (options.all||'') + `/*******************************************************************************\n * ${name}_${tp.slice(0,count).map(x=>options.types[x].name).join('_')}\n * ${tp.slice(0,count).map((x,i)=>(options.types[x].layout.length - (options.types[x].fixed??[]).filter(x=>x).length <= 0)?``:`@argument {${options.types[x].name}} ${['a','b'][i]}`).filter(x=>x).join('\n * ')}\n * @returns {${outputType.name}}\n ******************************************************************************/\n` + f.toString()+'\n\n';
      options.generatedFuncs = (options.generatedFuncs??[]);
      options.generatedFuncs.push({
        // @ts-ignore
        name, arga:options.types[tp[0]]?.name, argb:options.types[tp[1]]?.name, ret:outputType.name, count, src
      });
    }
    
    // return the function or its result.
    rest = rest.filter(x=>((x instanceof Element)&&x.length)||1);
    return rest.length===0?f:f(...rest);
  }
  
  // Add a method dispatcher to a set of classes.
  Element.addMethod = function(func, name=func.name) {

    // Create a lookup table for each method
    var table = [...Array(options.types.length+1)].map(x=>Array(options.types.length+1).fill(()=>{}));
    if (options.methods[name] !== undefined) options.methods[name].table = table;
    
    // Fill in the lookup table.
    for (var i=0, l=options.types.length; i<l; ++i) for (var j=0; j<l; ++j) {
      table[i][j] = options.precompile?Element.compile.bind(Element, func,[i,j],name,table)():Element.compile.bind(Element,func,[i,j],name,table);
      if (func.length==1) break;
    }
    
    // Support symclasses interaction. They take up the extra spot in each table.
    for (var i=0, l=options.types.length; i<l; ++i) {
      table[i][options.types.length] = function(a,b) { return toSym(a)[name](b); }
      table[options.types.length][i] = function(a,b) { return a[name](toSym(b)); }
    }  
    
    // Add the method to all classes
    for (let j in options.classes) {
      let tpA = options.classes[j].prototype.tp|0;
      let ta = table[tpA];
      if ((name === 'dual' || name === 'undual') && func.length == 1) {
        // Scalar results are normally returned as primitive numbers. The dual (or undual) of a
        // pseudoscalar is a scalar, so return it as a scalar object instead; otherwise dualizing it
        // again fails because a primitive number has no .dual()/.undual().
        options.classes[j].prototype[name] = function(R) { var r = ta[0](this,R); return typeof r === 'number' ? Element.scalar(r) : r; }
      } else
      options.classes[j].prototype[name] =  (func.length==1) ? function(R)  { return ta[0](this,R); }
                                                             : function(B,R){ return ta[B.tp??0](this,B,R); }
    }                                                         

  }


  // Add functions to classes. For each function on each class, we hold a jumptable that contains
  // precompiled versions for each possible type combination. At startup these tables are initialised
  // with the proper compilation calls.
  Object.entries(options.methods).forEach(([name, func])=>{
    if (options.debug && options.precompile && name) options.all = (options.all??'') + `////////////////////////////////////////////////////////////////////////////////\n// Operator : ${name}\n////////////////////////////////////////////////////////////////////////////////\n\n`;
    Element.addMethod(func, name)
  });
   
  // Constructing elements of various types can be done using static functions on the Element
  // base class.
  
  /** Create a multivector from a given coefficient. It will return a multivector of the smallest
   *  type that contains the given blade. 
   *  @param {String} blade - e.g. 'e12' 
   *  @param {Number} coeff - the coefficient 
   *  @returns {Object} multivector of the correct class type.
   */
  Element.coeff = function (blade, coeff) {
    var perm = contract(blade.slice(1));
    blade = options.basis[perm[1]];
    // Types with fixed coefficients only qualify if those match. (e.g. 1e123 is an origin, 2e123 is not)
    var type = options.types.filter(x=>{ const i = x.layout.indexOf(blade); return i!=-1 && (x.fixed??[]).every((f,j)=>j==i ? !f || f==perm[0]*coeff : !f); }).sort((a,b)=>a.layout.length-b.layout.length)[0];
    if (type) {
      var name = type.name;
      var idx  = type.layout.indexOf(blade);
      var val  = new options.classes[name]();
      if (name !== 'scalar') val[idx] = perm[0]*coeff; else val = perm[0]*coeff;
      return val;
    };
    return 0; 
  }

  /** Create an typed multivector given a set of coefficients. 
   *  @param {Number} n - the index of the type to create, (i.e. grade of the vector to create.) 
   *  @param {...Number|String} vals - the coefficients as number or string. (strings will result in symbolic multivectors) 
   *  @returns {Object} multivector of the correct class type.
   */
  Element.nVector = function(n, ...vals) {
    var type    = options.types[n].name;
    var classes = vals.find(x=>typeof x === "string") ? options.symClasses:options.classes;
    return new classes[type](...vals.map(x=>Number(x)==x?Number(x):x));
  }

  // For each type, we create the appropriate constructor. It also stands for its type. (e.g. in Element.compile)
  options.types.forEach((x,i)=>{ Element[x.name] = (...v)=>Element.nVector(i,...v); Element[x.name].tp = i; });

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Graph handling.
  ///////////////////////////////////////////////////////////////////////////////////////////

  const {interpretePGA,moveGL,moveSVG} = getInterpreters(options);
  options.interprete = {interpretePGA}[options.interpreter] ?? interpretePGA;

  /**
   * @typedef {Object} GraphOptions
   * @property {'svg'|'gl'} [renderer='svg'] Renderer to use.
   * @property {boolean|number} [gl] Select WebGL when renderer is omitted.
   * @property {boolean|number} [animate] Redraw on each animation frame.
   * @property {Object} [camera] Camera pose as a unit motor.
   * @property {number} [h] Horizontal orbit angle (rotor parameter).
   * @property {number} [p] Vertical orbit angle (rotor parameter).
   * @property {number} [h2] Orbit parameter in the e14 plane.
   * @property {number} [p2] Orbit parameter in the e24 plane.
   * @property {number} [z] WebGL viewing distance.
   * @property {number} [scale=1] Zoom factor.
   * @property {boolean|number} [grid] Draw a reference grid.
   * @property {number} [gridSize=1] WebGL grid half extent.
   * @property {string} [width] WebGL canvas CSS width.
   * @property {string} [height] WebGL canvas CSS height.
   * @property {boolean|number} [alpha=true] Enable WebGL background transparency.
   * @property {number} [lineWidth=1] Line width multiplier.
   * @property {number} [pointRadius=1] Point size multiplier.
   * @property {number} [fontSize=1] Label size multiplier.
   * @property {Object} [style] CSS properties applied on creation.
   */

  /**
   * @param {Array|Function} list Scene items or a function returning them.
   * @param {GraphOptions} [Goptions]
   * @returns A canvas or SVG element with update(scene) to replace or redraw the scene.
   */
  Element.graph = function(list, Goptions = {}) {
    if (Goptions.gl && !Goptions.renderer) Goptions.renderer = 'gl';
    const render = Goptions.renderer == 'gl' ? renderGL : renderSVG;
    let result, items, pending = false;

    function orbit(e) {
      const [h,p] = e.buttons == 1 ? ['h','p'] : ['h2','p2'];
      Goptions[h] = (Goptions[h]??0) - e.movementX/200;
      Goptions[p] = (Goptions[p]??0) + e.movementY/200;
      if (!Goptions.animate) update();
    }

    function movePoint(idx,x,y,z) {
      const point = items[idx];
      if (!(point instanceof Element)) return;
      if (z !== undefined) moveGL(point,[x,y,z],Goptions);
      else {
        const scale = Goptions.scale??1;
        moveSVG(point,[x/scale,y/scale],Goptions);
      }
      if (!Goptions.animate) update();
    }

    function zoom(e) {
      e.preventDefault();
      Goptions.scale = Math.max(0.001,(Goptions.scale??1)*(1-e.deltaY/5000));
      if (!Goptions.animate) update();
    }

    // Manual redraws can satisfy WebGL's initial draw before the frame runs.
    function frame() {
      pending = false;
      if (Goptions.animate || result.latedraw) update();
    }

    function update(scene = list) {
      if (result && !result.parentElement) return;
      const next = typeof scene == 'function' ? scene() : scene;
      if (!Array.isArray(next)) throw Error('Graph expects a list of elements to render.');
      list = scene;
      items = next;
      updateCamera(options,Goptions);
      const drawitems = options.interprete(items, options, Goptions);
      // GA level grid for 3D.
      if (render == renderSVG && options.n >= 4 && Goptions.grid) {
        // (set by name, the vector layout is not always e0,e1,e2,e3)
        const [e0,e1,e2,e3] = ['e0','e1','e2','e3'].map(b=>{ const v = options.Element.vector(); v[b] = 1; return v; });
        const c = worldToView(Goptions) ?? Element.even(1,0,0,0,0,0,0,0);
        const vis = [e1,e2,e3].map( x=>c.sw(x).ip(e3.gp(4)));
        const L = 20, grid = Array.from({length:3},(_,d)=>{
            const [a,b,c] = [e1,e2,e3,e1,e2].slice(d);
            return [1,-1].map(s=>[`<G stroke-opacity=${s*vis[(d+2)%3]+1}>`,
            Array.from({length:L+1},(_,i)=>[`<G stroke-width=${i%10?i%5?0.0007:0.002:0.006}>`,[(e0.add(a.gp(1-i/L*2)).sub(b).add(c.gp(s))).dual(),(e0.add(a.gp(1-i/L*2)).add(b).add(c.gp(s))).dual()],'</G>']),  
            Array.from({length:L+1},(_,i)=>[`<G stroke-width=${i%10?i%5?0.0007:0.002:0.006}>`,[(e0.add(b.gp(1-i/L*2)).sub(a).add(c.gp(s))).dual(),(e0.add(b.gp(1-i/L*2)).add(a).add(c.gp(s))).dual()],'</G>']),  
            '</G>']);
        }).flat(4);
        drawitems.splice(drawitems.findIndex(x=>typeof x != 'string'),0,...options.interprete(grid, options, Goptions));
      }
      if (result) result.latedraw = false;
      result = render(drawitems, options, Goptions, result);
      if (!pending && (Goptions.animate || result.latedraw)) {
        pending = true;
        requestAnimationFrame(frame);
      }
      return result;
    }

    return Object.assign(update(),{update,orbit,movePoint,onwheel:zoom});
  }

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Some common utilities. Consider isolating these.
  ///////////////////////////////////////////////////////////////////////////////////////////
  if (options.r == 1) Element.hypercube = Element.inline(options=>(opts={})=>{
      if (typeof opts==='number') opts = {size:opts, colors:true};
      const size = opts.size??0.5;
      const d = opts.d??options.p;
      // Create a hypercube (square in 2D, cube in 3D, ...)
      // Start by defining its vertices. We have 2**d of them 
      const p = [...Array(2**d)]                         
              .map((x,i)=>i.toString(2))                                          // [0, 1, 10, 11, 100, ...]
              .map(x=>(Array(options.n).fill('0').join('')+x).slice(-d))          // [000, 001, 010, 011, ...]
              .map(x=>x.split('').map(x=>Number(x)-0.5))                          // [[-0.5, -0.5, -0.5], [-0.5, -0.5, 0.5], ...]
              .map(x=>!(1e0 + size*/**@type any*/(x)*/**@type any*/([1e1,1e2,1e3,1e4,1e5,1e6,1e7,1e8,1e9].slice(0,d))))  // PGA points are dual vectors.
      
      // Now consider all vertex pairs and create edges for those
      // pairs that differ only in one coordinate. We'll find d * 2**(d-1) edges.
      const e = p.map((a,i)=>p.map((b,j)=>
                  i<=j||(i^j)&(i^j-1)?0:[i,j]             // note that &,^ here are bitwise ops since i,j are integer
                )).flat().filter(x=>x)
                .sort((a,b)=> (a[0]^a[1])-(b[0]^b[1]) );  // now sort all those that are in the same principal axis together.
      
      // For the faces, we'll just loop and collect.
      // The total number of faces is 2**(d-3) per combination of 2 basis vectors. i.e. (d * (d-1))/2 * 2**(d-2) = d * (d-1) * 2**(d-3)
      const cols = [...Array(8).keys()].map(x=>(255-parseInt(('00000000'+(x).toString(2)).slice(-8).split('').reverse().join(''),2)))
                                       .map(x=>[x*0x010000, x*0x0100, x, x*0x0101, x*0x010001, x*0x010100]).flat();
      //@ts-ignore
      var f = e.map(([x1,y1],i)=>e.map(([x2,y2],j)=>{
        var b1 = x1^y1, b2 = x2^y2, b3 = (x1|b1)^(x2|b2), b4 = b3&(b3-1);
        if (i>j && b1==b2 && y1<x2 && b4==0) return opts.indices?[x1,y1,y2,x2]:[p[x1],p[y1],p[y2],p[x2]];
      })).flat().filter(x=>x).map((x,i)=>opts.colors?[cols[i%cols.length],x]:[x]).flat();
    
      return [p,e.map((q)=>opts.indices?q:[p[q[0]],p[q[1]]]), f];
  })(options);

  // Extensors : linear maps between multivector types, stored as a kernel. (see extensor.js)
  Element.extensor = createExtensor(options);

  // Freeze a symbolic multivector : its coefficients are kept together as groups from here on.
  Element.freeze = x=>copyFacts(x, x.map(v=>typeof v === 'number' ? v : coefficient.group(v)));

  if (args[args.length-1] instanceof Function) return Element.inline(args[args.length-1]).apply(Element);
  
      
  return Element;  
}
