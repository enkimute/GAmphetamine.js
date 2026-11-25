//@ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// A Rational Polynomial maintains a numerator polynomial and a *factored* denominator.
// These are used as the coefficients for a symbolic geometric algebra module.
//
// A rationalPolynomial element is [numerator, factors] where factors is a list of
// [polynomial, exponent] pairs (empty list = denominator 1). Keeping the denominator
// factored means powers like (a0²+a1²+a2²)³ are never expanded to multinomials and
// never need to be re-factored during emission.
//
// e.g.
//  (3x^2 + 2y) / (2x^3 + 2)²
//  ==> [[[3,x,x],[2,y]], [[[[2,x,x,x],[2]], 2]]]
//
///////////////////////////////////////////////////////////////////////////////////////////

import polynomial from './polynomial.js';
import { CoefficientNode, node, sameFactor, compareFactors, coefficientKey, cloneCoefficients, withCoefficientNodes,
         coefficientForm, recordingCoefficientForms, rememberCoefficientForm, copyCoefficientForm } from './coefficientNodes.js';

var rationalPolynomial = function(coeff) {
  return (coeff === 0)            ? 0:                     // keep zero scalar
         (coeff === 0n)           ? 0n:                    // keep 0n bigint
         (coeff instanceof Array) ? coeff:                 // Already rationalPolynomial
         [polynomial(coeff), []]                           // [poly, factor list]
}

///////////////////////////////////////////////////////////////////////////////////////////
// Helpers on plain polynomials.
///////////////////////////////////////////////////////////////////////////////////////////

var gcd                = polynomial.gcd;
var isOnePoly          = p=>Array.isArray(p) && p.length === 1 && p[0].length === 1 && (p[0][0] === 1 || p[0][0] === 1n);
var constPoly          = p=>Array.isArray(p) && p.length === 1 && p[0].length === 1 ? p[0][0] : undefined;
var samePoly           = (a,b)=>a === b || (Array.isArray(a) && Array.isArray(b) && a.length === b.length && a+'' === b+'');
var scalePoly          = (p,s)=>p === 0 ? 0 : p.map(t=>[t[0]*s,...t.slice(1)]);
var divideCoefficients = (p,c)=>c === 1 || !Array.isArray(p) ? p : p.map(t=>[t[0]/c,...t.slice(1)]);

// The exact integer square root of a constant, undefined if there is none.
var sqrtConst = c=>{
  if (typeof c !== 'number' || c < 0 || !Number.isFinite(c)) return undefined;
  var r = Math.sqrt(c);
  return Number.isInteger(r) ? r : undefined;
}

// The gcd of the (integer) coefficients of a polynomial, 1 if there is none.
var coefficientContent = poly=>{
  if (!Array.isArray(poly)) return 1;
  var g = 0;
  for (var t of poly) { var c = Math.abs(t[0]); if (!Number.isInteger(c)) return 1; g = g ? gcd(g,c) : c; if (g === 1) return 1; }
  return g || 1;
}

// Divide a polynomial by the gcd of its (integer) coefficients and make its first term positive.
var normalizePolyScalar = p=>{
  if (!Array.isArray(p)) return p;
  var g = 0;
  for (var t of p) { var c = Math.abs(t[0]); if (!Number.isInteger(c)) { g = 1; break; } g = g ? gcd(g,c) : c; }
  if (g > 1) p = p.map(t=>[t[0]/g,...t.slice(1)]);
  return p[0][0] < 0 ? polynomial.neg(p) : p;
}

// The variables that all terms of a polynomial have in common. (sorted)
var commonFactors = poly=>{
  if (!Array.isArray(poly)) return [];
  if (poly.length === 1) return poly[0].slice(1).filter(f=>typeof f === 'string');
  return polynomial.monomialGCD(poly).factors;
}

// The elements that two sorted lists have in common.
var intersectSorted = (a,b)=>{
  var r = [], i = 0, j = 0;
  while (i < a.length && j < b.length) {
         if (a[i] === b[j]) { r.push(a[i]); ++i; ++j; }
    else if (a[i] <   b[j]) ++i;
    else                    ++j;
  }
  return r;
}

// Remove a sorted list of variables from every term of a polynomial.
var divideMonomial = (poly,factors)=>{
  if (!factors.length || !Array.isArray(poly)) return poly;
  return poly.map(term=>{
    var out = [term[0]], fi = 0;
    for (var i=1; i<term.length; ++i) if (fi < factors.length && term[i] === factors[fi]) ++fi; else out.push(term[i]);
    return out;
  });
}

///////////////////////////////////////////////////////////////////////////////////////////
// Square roots and groups. These are kept as structured atoms. (see coefficientNodes.js)
///////////////////////////////////////////////////////////////////////////////////////////

// The radicand of a square root atom (a rational polynomial), and that radicand if it is a plain polynomial.
var rootOf           = atom=>atom instanceof CoefficientNode && atom.kind === 'sqrt' ? atom.base : undefined;
var polynomialRootOf = atom=>{ var root = rootOf(atom); return root && !root[1].length ? root[0] : undefined; };

// Deep copy, structural key and compilation context are shared with the coefficient nodes.
rationalPolynomial.clone       = cloneCoefficients;
rationalPolynomial.key         = coefficientKey;
rationalPolynomial.withContext = withCoefficientNodes;

// A coefficient group keeps a compound coefficient together as a single atom.
// (its definition stays available, see coefficientNodes.js)

rationalPolynomial.group = a=>{
  a = rationalPolynomial(a);
  // Zero, constants and single (scaled) variables need no group.
  if (!a || (!a[1].length && a[0].length === 1 && a[0][0].length <= 2)) return a;
  // A numeric scale must stay visible to fixed-coefficient/type inference.
  if (constPoly(a[0]) !== undefined && a[1].every(([q])=>constPoly(q) !== undefined)) return a;
  return [[[1, node('group', a, 1, rationalPolynomial.formatGrouped)]], []];
}

// Does a polynomial contain the square of a square root ? (equal factors are adjacent)
var hasSqrtPair = poly=>Array.isArray(poly) && poly.some(term=>{
  for (var i=1; i<term.length-1; ++i) if (sameFactor(term[i], term[i+1]) && rootOf(term[i])) return true;
  return false;
});

// Reduce pairs of equal roots to their (rational) radicand, also inside nested roots.
// Higher powers become grouped powers of the radicand.
var reduceSqrtPairs = poly=>{
  var res = 0;
  for (var term of poly) {
    var out = [term[0]], factor = 1;
    for (var i=1; i<term.length; ++i) {
      var root = rootOf(term[i]), end = i+1;
      // Everything that is not a root is kept.
      if (!root) { out.push(term[i]); continue; }
      // Count the run of equal roots. Every pair becomes the radicand, an odd one is left over.
      while (end < term.length && sameFactor(term[i], term[end])) ++end;
      var count = end-i;
      if (count >= 2) factor = rationalPolynomial.mul(factor, rationalPolynomial.pow(root, Math.floor(count/2)));
      if (count % 2)  out.push(term[i]);
      i = end-1;
    }
    res = rationalPolynomial.add(res, rationalPolynomial.mul([[out], []], factor));
  }
  return res;
}

///////////////////////////////////////////////////////////////////////////////////////////
// Factored denominators.
// A factor list F is [[Q, n], ...] with Q an expanded sorted polynomial and n >= 1.
///////////////////////////////////////////////////////////////////////////////////////////

var sortF = F=>F.sort((a,b)=>a[0]+'' < b[0]+'' ? -1 : 1);
var sameF = (a,b)=>a === b || (a.length === b.length && a.every(([q,n],i)=>n === b[i][1] && samePoly(q,b[i][0])));

// Multiply two factor lists: merge by polynomial identity, summing exponents.
var mulF = (Fa,Fb)=>{
  var res = Fa.map(f=>f.slice()), i;
  for (var [q,n] of Fb) {
    for (i=0; i<res.length; ++i) if (samePoly(res[i][0], q)) { res[i][1] += n; break; }
    if (i === res.length) res.push([q,n]);
  }
  return sortF(res);
}

// Split factor lists into [common, restA, restB] (gcd by factor identity, min exponents).
var splitF = (Fa,Fb)=>{
  var g = [], ra = [], rb = Fb.map(f=>f.slice());
  for (var [q,n] of Fa) {
    var hit = rb.find(f=>f[1] > 0 && samePoly(f[0], q));
    if (!hit) { ra.push([q,n]); continue; }
    var c = Math.min(n, hit[1]);
    g.push([q,c]);
    if (n-c) ra.push([q,n-c]);
    hit[1] -= c;
  }
  return [g, ra, rb.filter(f=>f[1] > 0)];
}

// Expand a factor list to a single polynomial (inv, add cross-multiplies, formatting).
// Sqrt atom powers stay unexpanded atom products, mirroring the numerator side where
// later multiplications reduce the pairs.
var expandF = F=>F.reduce((r,[q,n])=>{ for (var i=0; i<n; ++i) r = polynomial.mul(r,q); return r; }, [[1]]);

// Squared sqrt atoms reduce to their radicand: (√R)^2n -> R^n. Applied by mul only —
// additions keep the raw factor product, like the numerator side.
var reduceSqrtF = F=>{
  var isRoot = q=>q.length === 1 && q[0].length === 2 && q[0][0] === 1 && rootOf(q[0][1]);
  if (!F.some(([q,n])=>n >= 2 && isRoot(q))) return [null, F];
  var /**@type any*/ numerator = [[1]], factors = [];
  for (var [q,n] of F) {
    var root = n >= 2 && isRoot(q);
    if (!root) { factors = mulF(factors, [[q,n]]); continue; }
    var pairs = Math.floor(n/2);
    // A remembered form (e.g. a square) lives on the [numerator, factors] pair of the
    // root, carry it over to the numerator.
    var rootNumerator = recordingCoefficientForms() ? copyCoefficientForm(root, root[0]) : root[0];
    factors = mulF(factors, [[rootNumerator, pairs]]);
    // The denominator of the radicand moves to the numerator.
    for (var [base,exponent] of root[1]) numerator = polynomial.mul(numerator, rationalPolynomial(rationalPolynomial.pow([base, []], exponent*pairs))[0]);
    if (n % 2) factors = mulF(factors, [[q,1]]);
  }
  return [numerator, factors];
}

// Cancel a numerator against a factor list: sqrt-atom squares cancel against their
// radicand, whole factors by exact division, then shared numeric content and shared
// monomial factors for simple (n=1) factors.
var cancelF = (N,F)=>{
  var out = [];
  for (var [q,n] of F) {
    // Squares of a root cancel against its radicand.
    var root = q.length === 1 && q[0].length === 2 && q[0][0] === 1 ? polynomialRootOf(q[0][1]) : undefined;
    while (n > 1 && root) { var dr = polynomial.divide(N, root); if (!dr) break; N = dr; n -= 2; }
    // Whole factors cancel by exact division.
    while (n > 0)         { var d  = polynomial.divide(N, q);    if (!d)  break; N = d;  n--;    }
    if (n === 0 || isOnePoly(q)) continue;
    // Simple factors also cancel shared numeric content and shared variables.
    if (n === 1) {
      var cg = gcd(coefficientContent(N), coefficientContent(q));
      if (cg > 1) { N = divideCoefficients(N, cg); q = divideCoefficients(q, cg); }
      var common = intersectSorted(commonFactors(N), commonFactors(q));
      if (common.length) { N = divideMonomial(N, common); q = divideMonomial(q, common); }
      if (isOnePoly(q)) continue;
    }
    out.push([q,n]);
  }
  return [N, out];
}

// Cancel, normalize and detect the constant 1 result.
var finishR = (N,F)=>{
  [N,F] = cancelF(N,F);
  return !F.length && isOnePoly(N) ? 1 : [N, sortF(F)];
}

///////////////////////////////////////////////////////////////////////////////////////////
// Constraints. A condition is a polynomial that is known to be zero, it is used as a set
// of rewrite rules { match, replace } on the polynomials it occurs in.
//
// e.g.
//  x² + y² - 1 = 0
//  ==> x² -> 1 - y² ,  y² -> 1 - x² ,  x² + y² -> 1
//
///////////////////////////////////////////////////////////////////////////////////////////

// The plain polynomial of a rational polynomial, null if it has a denominator.
var polyFromRational = a=>{
  a = rationalPolynomial(a);
  if (a === 0 || a === 0n) return 0;
  if (!Array.isArray(a))   return polynomial(a);
  return a[1].length ? null : a[0];
}

// The term q for which t = q*m, null if m does not divide t. (factors are sorted)
var termQuotient = (t,m)=>{
  var q = [t[0]/m[0]], i = 1, j = 1;
  if (!Number.isFinite(q[0]) || q[0] === 0) return null;
  while (true) {
    var tf = t[i], mf = m[j];
    // All factors of m were found, the rest of t goes to the quotient.
    if (mf === undefined) { while (tf !== undefined) { q.push(tf); tf = t[++i]; } return q; }
    if (tf === undefined || compareFactors(tf,mf) > 0) return null;
    if (sameFactor(tf,mf)) { ++i; ++j; } else { q.push(tf); ++i; }
  }
}

// Index of a term (with that same coefficient) in a polynomial, -1 if it is not there.
var findTerm = (poly,term)=>{
  for (var i=0; i<poly.length; ++i) if (poly[i][0] === term[0] && polynomial.compare(poly[i], term) === 0) return i;
  return -1;
}

// Apply a rule once: find a multiple of the match that is completely present, and replace it.
var applyConstraintRule = (poly,rule)=>{
  if (!Array.isArray(poly)) return poly;
  for (var mt of rule.match) for (var pt of poly) {
    var factor = termQuotient(pt, mt);
    if (!factor) continue;
    // All terms of factor*match must be in the polynomial.
    var sub = polynomial.mul([factor], rule.match);
    if (!Array.isArray(sub) || sub.some(t=>findTerm(poly,t) < 0)) continue;
    var add  = rule.replace === 0 ? 0 : polynomial.mul([factor], rule.replace);
    var next = polynomial.add(polynomial.add(poly, polynomial.neg(sub)), add);
    if (!samePoly(next, poly)) return next;
  }
  return poly;
}

// Apply all rules until nothing changes. (at most 32 rounds)
var reducePolynomialByRules = (poly,rules)=>{
  if (!Array.isArray(poly) || !rules?.length) return poly;
  for (var cur=poly, guard=0; guard<32; ++guard) {
    var next = cur;
    for (var rule of rules) next = applyConstraintRule(next, rule);
    if (samePoly(next, cur)) return cur;
    cur = next;
  }
  return cur;
}

// Create the rewrite rules for a list of conditions. (rational polynomials that are zero)

rationalPolynomial.constraintRules = conditions=>(conditions || []).map(polyFromRational).filter(Boolean).flatMap(P=>{
  P = normalizePolyScalar(P);
  if (!Array.isArray(P)) return [];
  // Split the condition in its constant and the rest.
  var constant = P.find(t=>t.length === 1), rest = P.filter(t=>t.length !== 1);
  if (!rest.length) return [];
  // Without constant, the rest is zero.
  if (!constant) return [{ match:normalizePolyScalar(rest), replace:0 }];
  // The sum is made primitive, so its constant is divided by the same content. (2x² + 2y² - 1 = 0 gives x² + y² -> 1/2)
  var matchSum     = rest[0][0] < 0 ? normalizePolyScalar(polynomial.neg(rest)) : normalizePolyScalar(rest);
  var replaceConst = (rest[0][0] < 0 ? constant[0] : -constant[0]) / coefficientContent(rest);
  // The first term is replaced by all others ..
  var chosen = rest[0], other = rest.slice(1), rules = [];
  rules.push({ match:[[1,...chosen.slice(1)]], replace:scalePoly(polynomial.neg(polynomial.add([[constant[0]]], other)), 1/chosen[0]) });
  // .. all but one term are replaced by the constant minus that one ..
  for (var term of matchSum) {
    var complement = matchSum.filter(t=>t !== term);
    if (complement.length > 1) rules.push({ match:complement, replace:polynomial.add([[replaceConst]], [[-term[0],...term.slice(1)]]) });
  }
  // .. and the complete sum is replaced by the constant.
  rules.push({ match:matchSum, replace:[[replaceConst]] });
  return rules;
}).filter(r=>r && Array.isArray(r.match) && !isOnePoly(r.match));

// Reduce a coefficient, or an array of coefficients, using a list of rewrite rules.

rationalPolynomial.reduceByRules = (expr,rules)=>{
  if (!rules?.length) return expr;
  var reduceOne = a=>{
    a = rationalPolynomial(a);
    if (a === 0 || a === 0n || !Array.isArray(a)) return a;
    // Numerator and all denominator factors are reduced.
    var N = reducePolynomialByRules(a[0], rules);
    if (N === 0 || N === 0n) return 0;
    return finishR(N, a[1].map(([q,n])=>[reducePolynomialByRules(q, rules), n]));
  };
  return Array.isArray(expr) ? expr.map(reduceOne) : reduceOne(expr);
}

// Create the proof rules for a list of conditions. Every condition gives one rule that replaces a
// leading monomial by the rest of the condition. The leading monomials share no variables.
//
// e.g.
//  x² + y² - 1 = 0 , xw - yz = 0
//  ==> x² -> 1 - y² ,  yz -> xw

rationalPolynomial.proofRules = conditions=>{
  var used = new Set(), rules = [];
  for (var P of (conditions || []).map(polyFromRational)) {
    if (!Array.isArray(P)) continue;
    // The first term that shares no variable with the leading monomials so far.
    var lead = P.find(t=>t.length > 1 && t.slice(1).every(v=>!used.has(v instanceof CoefficientNode ? v.key : v)));
    if (!lead) continue;
    lead.slice(1).forEach(v=>used.add(v instanceof CoefficientNode ? v.key : v));
    rules.push({ match:[1,...lead.slice(1)], replace:scalePoly(polynomial.neg(P.filter(t=>t !== lead)), 1/lead[0]) });
  }
  return rules;
}

// Do the coefficients vanish under the conditions of a list of proof rules ?
// Every multiple of a leading monomial is replaced until none is left. (gives up after 4096 replacements)

rationalPolynomial.vanishes = (expr,rules)=>{
  var vanishesOne = a=>{
    a = rationalPolynomial(a);
    if (a === 0 || a === 0n) return true;
    if (!Array.isArray(a) || !rules?.length) return false;
    for (var cur=a[0], guard=0; guard<4096; ++guard) {
      // Find a term that is a multiple of a leading monomial.
      for (var q=null, ti=0; !q && ti<cur.length; ++ti) for (var rule of rules) if (q = termQuotient(cur[ti], rule.match)) break;
      if (!q) return false;
      // Replace it.
      cur = polynomial.add(cur.filter((_,i)=>i !== ti-1), rule.replace === 0 ? 0 : polynomial.mul([q], rule.replace));
      if (cur === 0 || cur.length === 0) return true;
    }
    return false;
  };
  return Array.isArray(expr) ? Array.from(expr).every(vanishesOne) : vanishesOne(expr);
}

// Square root of a rational polynomial. Exact numeric roots are evaluated,
// everything else becomes a square root atom.

rationalPolynomial.sqrt = (a)=>{
  a = rationalPolynomial(a);
  if (a === 0 || a === 0n) return 0;
  if (a === 1 || a === 1n) return 1;
  var [n,f] = a;
  if (isOnePoly(n) && !f.length) return 1;
  // Exact numeric roots: numerator and (constant) denominator factors.
  var nRoot = sqrtConst(constPoly(n)), dConst = 1;
  for (var [q,e] of f) {
    var c = constPoly(q);
    if (c === undefined) { dConst = undefined; break; }
    dConst *= Math.pow(c,e);
  }
  var dRoot = dConst === undefined ? undefined : sqrtConst(dConst);
  if (nRoot !== undefined && dRoot !== undefined) return dRoot === 1 ? nRoot : [polynomial(nRoot), [[polynomial(dRoot), 1]]];
  return [[[1, node('sqrt', a, 1, rationalPolynomial.formatGrouped)]], []];
}

// Integer power of a rational polynomial. The result is a power atom, numerator and
// denominator are never expanded.

rationalPolynomial.pow = (a,exponent)=>{
  if (!Number.isSafeInteger(exponent)) throw new RangeError('Coefficient powers require a safe integer exponent');
  // Trivial and negative exponents.
  if (exponent === 0) return 1;
  if (exponent === 1) return a;
  if (exponent < 0)   return rationalPolynomial.inv(rationalPolynomial.pow(a, -exponent));
  a = rationalPolynomial(a);
  if (a === 0 || a === 0n) return a;
  var [N,F] = a;
  // Powers of a square root reduce to powers of its radicand. (√R)^(2n+1) = R^n * √R
  if (!F.length && N.length === 1 && N[0].length === 2 && N[0][0] === 1 && rootOf(N[0][1])) {
    var atom = N[0][1], reduced = rationalPolynomial.pow(atom.base, Math.floor(exponent/2));
    return exponent % 2 ? rationalPolynomial.mul(reduced, [[[1, atom]], []]) : reduced;
  }
  // Powers of a number are evaluated.
  var numeric = constPoly(N);
  if (numeric !== undefined && !F.length) return finishR(polynomial(numeric ** (typeof numeric === 'bigint' ? BigInt(exponent) : exponent)), []);
  return [[[1, node('power', a, exponent, rationalPolynomial.formatGrouped)]], []];
}

///////////////////////////////////////////////////////////////////////////////////////////
// Arithmetic.
///////////////////////////////////////////////////////////////////////////////////////////

// Add two rational polynomials.
// general formula (a/b) + (c/d) = (a*(d/g) + c*(b/g)) / (g*(b/g)*(d/g)), g = gcd(b,d)
// exception for same denominator (a/b) + (c/b) = (a+c)/b

rationalPolynomial.add = (a,b)=>{
  // Convert potential number, bigint and string inputs to rationalPolynomial format.
  a = rationalPolynomial(a); b = rationalPolynomial(b);
  // If either one is zero, return the other.
  if (a===0) return b; if (b===0) return a;
  if (a===0n) return b; if (b===0n) return a;
  // split numerator and denominator factors.
  var [na,fa] = a, [nb,fb] = b;
  // Fast path without denominators. (the common case)
  if (!fa.length && !fb.length) {
    var sum = polynomial.add(na,nb), result = sum === 0 ? 0 : isOnePoly(sum) ? 1 : [sum,fa];
    // Remember sums of known squares. (only if no terms merged or cancelled)
    return recordingCoefficientForms() && Array.isArray(result) && sum.length === na.length+nb.length && (coefficientForm(a) || coefficientForm(b))
           ? rememberCoefficientForm(result,'sum',[a,b]) : result;
  }
  // Handle same denominator
  if (sameF(fa,fb)) {
    var nn = polynomial.add(na,nb);
    if (nn===0 || nn[0][0]===0) return 0;
    if (nn===0n || nn[0][0]===0n) return 0n;
    return finishR(nn, fa);
  }
  // General addition: cross-multiply only the non-shared factors.
  var [g, ra, rb] = splitF(fa, fb);
  var nn = polynomial.add(polynomial.mul(na, expandF(rb)), polynomial.mul(nb, expandF(ra)));
  // Return zero if the numerator is zero.
  if (nn===0 || nn[0][0]===0) return 0;
  if (nn===0n || nn[0][0]===0n) return 0n;
  return finishR(nn, mulF(g, mulF(ra, rb)));
}

// Multiply two rational polynomials. (a/b) * (c/d) = (a*c)/(b*d)

rationalPolynomial.mul = (a,b)=>{
  // Convert number, bigint, string inputs to rationalPolynomial format.
  a = rationalPolynomial(a); b = rationalPolynomial(b);
  // If either is zero, return zero.
  if (a===0 || b===0) return 0;
  if (a===0n|| b===0n) return 0n;
  // If either is one, return the other
  if (a===1 || a===1n) return b;
  if (b===1 || b===1n) return a;
  // split and perform the multiplication; denominators merge factor-wise.
  var [na,fa] = a, [nb,fb] = b;
  var nn = polynomial.mul(na,nb);
  // If the numerator ends up zero, return zero.
  if (nn===0 || nn[0][0]===0) return 0;
  if (!fa.length && !fb.length) {
    var result = hasSqrtPair(nn) ? reduceSqrtPairs(nn) : isOnePoly(nn) ? 1 : [nn,fa];
    // Remember a product of proportional polynomials as a (scaled) square.
    if (recordingCoefficientForms() && na.length > 1 && na.length === nb.length) {
      var scale = nb[0][0]/na[0][0];
      if (Number.isFinite(scale) && na.every((t,i)=>t.length === nb[i].length && t[0]*scale === nb[i][0] && t.slice(1).every((v,j)=>sameFactor(v,nb[i][j+1]))))
        return rememberCoefficientForm(result,'square',[a,scale]);
    }
    return result;
  }
  var [extra, factors] = reduceSqrtF(mulF(fa, fb));
  if (extra && !isOnePoly(extra)) nn = polynomial.mul(nn, extra);
  if (hasSqrtPair(nn)) return rationalPolynomial.mul(reduceSqrtPairs(nn), [[[1]], factors]);
  return finishR(nn, factors);
}

// Invert a rational polynomial. 1/(a/b) = (b/a)

rationalPolynomial.inv = (a)=>{
  a = rationalPolynomial(a);
  if (a===0 || a===0n) return 0;
  return finishR(expandF(a[1]), [[a[0], 1]]);
}

// Negate a rational polynmial. -(a/b) = (-a/b)

rationalPolynomial.neg = (a)=>{
  a = rationalPolynomial(a);
  if (a===0 || a===0n) return 0;
  var result = [polynomial.neg(a[0]),a[1]];
  return recordingCoefficientForms() && coefficientForm(a) ? rememberCoefficientForm(result,'neg',[a]) : result;
}

// Format a rational polynomial. The denominator is emitted as a product of its
// (parenthesized) factors, never expanded.

rationalPolynomial.format = (a)=>{
  if (a===0) return 0;
  if (!(a instanceof Array)) return a;
  var [N,F] = a;
  if (F === undefined || !F.length) return polynomial.format(N);
  var fn = polynomial.format(N);
  if (fn == '0') return 0;
  if (fn === '') fn = '1';
  var dn = polynomial.format(F.length === 1 && F[0][1] === 1 ? F[0][0] : expandF(F));
  if (fn==dn) return 1;
  if (dn=='1' || dn=='') return fn;
  return '('+fn+')/('+dn+')';
}

// Human-readable definitions preserve denominator factors and powers.

rationalPolynomial.formatGrouped = (a)=>{
  if (!Array.isArray(a) || !a[1]?.length) return rationalPolynomial.format(a);
  var [N,F] = a;
  return '('+polynomial.format(N)+')/('+F.map(([q,n])=>'('+polynomial.format(q)+')'+(n === 1 ? '' : '**'+n)).join('*')+')';
}

export default rationalPolynomial;
