// @ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// Simple (and fast!) symbolic polynomials. For symbolic computations in 
// GA, we use symbolic rational polynomials as coefficients. 
// 
// We provide a procedural API that is capable of dealing with three types
// - number                            Work with standard floats
// - single string                     Single variables e.g. "x" .. "-x" also supported.
// - [ [ a * ... ] + ... ]             Polynomials as double arrays.
//
// Example
//
//   x² + xy + 3  = [ [1, 'x', 'x'], [1, 'x', 'y'], [3] ] 
//
///////////////////////////////////////////////////////////////////////////////////////////

import { CoefficientNode, sameFactor, compareFactors } from './coefficientNodes.js';

var polynomial = function(coeff) {
  return coeff===0?0:                                  // Keep zero flat.
         (typeof coeff === 'number')?[[coeff]]:        // Handle numerical values
         (typeof coeff === 'bigint')?[[coeff]]:        // Handle numerical values
         (coeff instanceof Array)?coeff:               // Was already converted
         (typeof coeff === 'string' && coeff[0] === '-')?[[-1,coeff.slice(1)]]:     // support '-x' as name.
         [[1,coeff]];                                  // all other cases, variable name.
}

// Greatest common divisor (positive integers).

var gcd = (a,b)=>{ while (b) { var t=b; b=a%b; a=t; } return a; };
polynomial.gcd = gcd;

// Compare two polynomials
// returns -1 if a<b, 0 if a=b and +1 if a>b

polynomial.compare = function(a,b) {
  // bit of assumption on alphabetical sorting here, undefined is biggest.
  if (a===undefined) return 1; if (b===undefined) return -1;
  // start comparing both strings up to the length of the shortest one.
  // (i.e. alphabetical order takes precedence over length, 'aaa' before 'ba')
  var la = a.length, lb = b.length;
  for (var i=1, l=Math.min(la,lb); i<l; ++i) {
    if (a[i] === b[i]) continue;
    if (typeof a[i] === 'object' || typeof b[i] === 'object') {
      var order = compareFactors(a[i], b[i]);
      if (order) return order;
    } else if (a[i] < b[i]) return -1;
    else if (a[i] > b[i]) return 1;
  }
  // If one is a substring of the other return the difference in length  
  return la - lb;    
}

// Add two polynomials, keep both sorted.

polynomial.add = function(a,b,res=[]) {
  // If either input is zero, return the other.
  if (a===0) return b; if (b===0) return a;
  // Make sure both inputs are polynomials.
  a = polynomial(a); b = polynomial(b);
  // start with two indices and empty result.
  var ai=0, bi=0, al=a.length, bl=b.length, ri=0, ea=a[0], eb=b[0];
  // Now consume from both lists in order. (this keeps the result sorted)
  while (true) {
    // Grab the two elements under consideration.
    var diff = polynomial.compare(ea, eb);
    // See which one is smallest.
         if (diff < 0) { res[ri++]=ea; ++ai; ea=a[ai]; } 
    else if (diff > 0) { res[ri++]=eb; ++bi; eb=b[bi]; } 
    // If they are the same, add their scalar factors, store only one and continue
    else { ea = ea.slice(); ea[0] += eb[0]; if (ea[0]!==0) res[ri++]=ea; ++ai; ++bi; ea=a[ai]; eb=b[bi]; }
    // Done when at the end of both lists.
    if (ai === al && bi === bl) break;
  }
  // Detect zero, return result.
  return res.length==0?0:res;
}

// Multiply two polynomials, keep them sorted and simplify along the way.

polynomial.mul = function(a,b){
  // Quick bail zero.
  if (a===0 || b===0) return 0;
  // Convert inputs to polynomial format
  a = polynomial(a); b = polynomial(b);
  // Multiply all terms
  var res = [], al=a.length, bl=b.length;
  // Inserting each product into the accumulated sum is quadratic in the number
  // of products. Collect larger products and combine equal terms in one pass.
  // Stable sorting preserves the original order of coefficient additions.
  var bulk = al * bl > 16;
  for (var ai=0; ai<al; ++ai) for (var bi=0; bi<bl; ++bi) {
    var A=a[ai], B=b[bi], t=[A[0]*B[0]], i=1, j=1;
    // collect factors
    while (true) {
      var ea=A[i], eb=B[j];
      if (ea === undefined && eb === undefined) break;
      //@ts-ignore
      if (eb === undefined || (typeof ea === 'object' || typeof eb === 'object' ? compareFactors(ea, eb) < 0 : ea < eb)) { t.push(ea); ++i }
                                  else { t.push(eb); ++j }
    }
    // accumulate
    if (bulk) res.push(t);
    else if (res.length===0) res[0] = t; else res = polynomial.add(res,[t]);
  }
  if (bulk) {
    res.sort(polynomial.compare);
    var out = [], term = res[0];
    for (var k = 1; k < res.length; k++) {
      if (polynomial.compare(term, res[k]) === 0) term[0] += res[k][0];
      else { if (term[0] !== 0 && term[0] !== 0n) out.push(term); term = res[k]; }
    }
    if (term[0] !== 0 && term[0] !== 0n) out.push(term);
    return out.length ? out : 0;
  }
  return res;
}

// Negate a polynomial.
//@ts-ignore
polynomial.neg = a => a===0?0:polynomial(a).map(x=>[-x[0],...x.slice(1)]);

// Format a polynomial.

var formatRaw = a=>a.map(t=>t.length==1?t:t.filter(x=>x!==1).map(x=>x.join?'('+formatRaw(x)+')':x instanceof CoefficientNode?(t[0]<0?'('+x.render()+')':x.render()):x).join('*')).sort((a,b)=>a[0]=="-"?1:b[0]=="-"?-1:0).join('+').replace(/\+\-/g,'-').replace(/\b1\*/g,'');

// The greatest common divisor of the (integer) coefficients of a polynomial, 1 if there is none.

var coefficientGCD = function(poly) {
  if (!Array.isArray(poly) || poly.length<2) return 1;
  for (var g=0, i=0; i<poly.length; ++i) {
    var c = poly[i][0];
    // Only integers have a common divisor.
    if (typeof c !== 'number' || !Number.isInteger(c)) return 1;
    // Zero divides nothing, skip it.
    if (c === 0) continue;
    g = g===0 ? Math.abs(c) : gcd(g, Math.abs(c));
    if (g === 1) return 1;
  }
  return g || 1;
}

// A common integer factor of all terms is printed once, in front.

polynomial.format = (...args)=>args.map(a=>{
  if (!a || !a.join) return a;
  var cg = coefficientGCD(a);
  return cg===1 ? formatRaw(a) : cg+'*('+formatRaw(a.map(x=>[x[0]/cg,...x.slice(1)]))+')';
}).join('')

// The common monomial factor of the terms of a polynomial.
// returns { factors, residual } where factors is a sorted list of variable names (can be empty)
// and residual is the polynomial with those factors removed from every term.

polynomial.monomialGCD = function(poly) {
  // Single terms share nothing, and neither do terms with structured factors.
  var none = ()=>({ factors:[], residual:poly });
  if (!Array.isArray(poly) || poly.length<2) return none();
  // Count how often each variable occurs in a term. (undefined if it has a structured factor)
  var countOf = t=>{ var c = new Map(); for (var i=1; i<t.length; ++i) { if (typeof t[i] !== 'string') return; c.set(t[i], (c.get(t[i])||0)+1); } return c; };
  // Start from the first term and keep the smallest count over all other terms.
  var counts = countOf(poly[0]);
  if (!counts) return none();
  for (var ti=1; ti<poly.length; ++ti) {
    var other = countOf(poly[ti]);
    if (!other) return none();
    for (var [k,v] of counts) { var tv = other.get(k)||0; if (tv===0) counts.delete(k); else if (tv<v) counts.set(k,tv); }
    if (counts.size===0) return none();
  }
  // The shared factors, sorted.
  var factors = [];
  for (var [k,v] of counts) for (var i=0; i<v; ++i) factors.push(k);
  factors.sort();
  // Remove them from every term.
  var residual = poly.map(t=>{
    var r = [t[0]], remaining = new Map(counts);
    for (var i=1; i<t.length; ++i) { var avail = remaining.get(t[i])||0; if (avail>0) remaining.set(t[i],avail-1); else r.push(t[i]); }
    return r;
  });
  return { factors, residual };
}

// Exact polynomial division.
// returns R such that P = Q*R, or null if Q does not divide P.

polynomial.divide = function(P,Q) {
  // Zero divided by anything is zero.
  if (P===0) return 0;
  if (!Array.isArray(P) || !Array.isArray(Q) || Q.length===0) return null;
  // Divide by the leading (last) term of Q.
  var qLead = Q[Q.length-1];
  if (typeof qLead[0] !== 'number') return null;
  var quot = 0, /**@type any*/ work = P;
  while (Array.isArray(work) && work.length) {
    // The leading term of what is left must be divisible, coefficient and factors.
    var lead = work[work.length-1], fs = lead.slice(1);
    if (typeof lead[0] !== 'number' || lead[0]%qLead[0] !== 0) return null;
    for (var fi=1; fi<qLead.length; ++fi) {
      var idx = fs.indexOf(qLead[fi]);
      if (idx<0 && qLead[fi] instanceof CoefficientNode) idx = fs.findIndex(f=>sameFactor(f,qLead[fi]));
      if (idx===-1) return null;
      fs.splice(idx,1);
    }
    // Add the quotient term, subtract its product with Q and continue.
    var q = [lead[0]/qLead[0],...fs];
    quot = polynomial.add(quot,[q]);
    work = polynomial.add(work, polynomial.neg(polynomial.mul([q],Q)));
  }
  return quot!==0 ? quot : null;
}

export default polynomial;
