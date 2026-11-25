//@ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// Coefficient emitter. Turns the symbolic coefficients of a multivector into code.
//
// The coefficients are rational polynomials (see rationalPolynomial.js). They are
// restructured with exact sparse identities (coefficientTransforms.js), built into an
// interned arithmetic graph, optimized (coefficientGraph.js) and printed
// (coefficientPrinter.js).
//
// Example
//
//   emitCoefficients([ a0*a0 + b0, a0*a0*a0 ])
//   ==> { prelude: ['a0=a[0]', '_s0=(a0*a0)'], expr: ['(_s0+b[0])', '(_s0*a0)'] }
//
// Roots, powers, denominators and groups arrive here with their definitions.
//
///////////////////////////////////////////////////////////////////////////////////////////

import { optimizeCoefficientGraph } from './coefficientGraph.js';
import { printCoefficientGraph }    from './coefficientPrinter.js';
import { CoefficientNode, coefficientForm } from './coefficientNodes.js';
import { proportionalKey, extractSharedCofactors, SharedCoefficientSum, sharedSquareSums, translatePolynomial } from './coefficientTransforms.js';

// Operations in emitted code [muls, divs, adds], counted like the op count comment of the generated functions.
const opCount = ({prelude, expr})=>{
  const src = prelude.concat(expr).join(';');
  return [/(?<!\*)\*(?!\*)/g, /[/]/g, /[+-]/g].map(op=>src.match(op)?.length||0);
};

// An alternative is cheaper if it needs fewer operations in total, and not more divisions.
// (a division counts as four, so multiplications can be traded for additions and back)
const cost    = ([muls, divs, adds])=>muls + 4*divs + adds;
const cheaper = (a,b)=>cost(a) < cost(b) && a[1] <= b[1];

/** Emit optimized code for a list of coefficient expressions.
 *
 *  The sparse transforms (shared cofactors, square sums, coordinate translation) are exact, but
 *  none is guaranteed to pay off. With options.CSEAlternatives (default true), every one that was
 *  applied is also tried switched off. An alternative replaces the result when it needs fewer
 *  operations in total and not more divisions. Without the option the full pipeline is always used.
 *
 *  @param {Array}  expressions - the rational polynomial coefficients to emit.
 *  @param {Object} options     - compiler options. (CSE, CSEAlternatives, prefetch, reciprocalHoist)
 *  @param {Map}    inputs      - symbol -> [input, blade]. Which input multivector, and which basis blade
 *                                of it, a symbol stands for. Symbols that are not listed belong to no input.
 *  @returns {{prelude: string[], expr: string[]}} shared definitions and one expression per coefficient.
 */
export default function emitCoefficients(expressions, options = {}, inputs = new Map()) {
  const used = new Set();
  var best = emitVariant(expressions, options, inputs, new Set(), used);
  if (options.CSE === false || options.CSEAlternatives === false) return best;
  for (const skip of used) {
    const variant = emitVariant(expressions, options, inputs, new Set([skip]), new Set());
    if (cheaper(opCount(variant), opCount(best))) best = variant;
  }
  return best;
}

// Emit one variant. The transforms named in skip are left out, those that are applied are
// added to used. (the arithmetic graph is local to this call)
function emitVariant(expressions, options, inputs, skip, used) {
  const optimize    = options.CSE !== false;
  const reciprocals = options.reciprocalHoist !== false;

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Graph construction. Nodes are interned, so equal expressions are the same node.
  ///////////////////////////////////////////////////////////////////////////////////////////

  const intern = new Map(), coefficients = new WeakMap(), atoms = new Map(), reserved = new Set();

  // The sorted names of all inputs below a node.
  const inputOrders = new Map();
  const inputOrder  = n=>{
    if (inputOrders.has(n)) return inputOrders.get(n);
    const atoms = new Set(), seen = new Set();
    const visit = x=>{
      if (seen.has(x)) return;
      seen.add(x);
      if (x.kind === 'atom') atoms.add(x.value); else x.args.forEach(visit);
    };
    visit(n);
    const result = [...atoms].sort().join('\0');
    inputOrders.set(n, result);
    return result;
  };

  // Interning node constructor. The value is a name, a constant, an exponent or a sign.
  /** @type {(kind: string, args?: Array, value?: any) => any} */
  const make = (kind, args = [], value = '')=>{
    const key = kind + ':' + value + ':' + args.map(a=>a.id).join(',');
    if (!intern.has(key)) intern.set(key, { id:intern.size, kind, args, value });
    return intern.get(key);
  };
  const constant = value=>{
    if (typeof value === 'bigint') throw new TypeError('Coefficient emission requires Number coefficients');
    return make('constant', [], String(value));
  };
  const zero = constant(0), one = constant(1);

  // Integer power of a node. Constants and signs are pulled out, nested powers are merged.
  const power = (base, exponent)=>{
    if (!exponent)                return one;
    if (exponent === 1)           return base;
    if (base === one)             return one;
    if (base.kind === 'constant') return constant(Number(base.value) ** exponent);
    if (base.kind === 'product' && base.args[0].kind === 'constant' && Number(base.args[0].value) < 0) {
      const positive = product([constant(-Number(base.args[0].value)), ...base.args.slice(1)]);
      return product([constant(exponent % 2 === 0 ? 1 : -1), power(positive, exponent)]);
    }
    if (base.kind === 'product' && base.args[0].kind === 'constant' && Number(base.args[0].value) !== 1) {
      const c    = Number(base.args[0].value);
      const rest = base.args.length === 2 ? base.args[1] : make('product', base.args.slice(1));
      return product([constant(c ** exponent), power(rest, exponent)]);
    }
    if (base.kind === 'power' && Number.isSafeInteger(base.value * exponent)) return power(base.args[0], base.value * exponent);
    // x^-n (n>1) is a power of the shared x^-1. (only with reciprocalHoist, otherwise
    // every use would cost a division)
    if (reciprocals && exponent <= -2) return make('power', [power(base, -1)], -exponent);
    return make('power', [base], exponent);
  };

  // Product of a list of nodes. Constants are multiplied, equal factors become powers.
  const product = factors=>{
    const powers = new Map(), overflow = [];
    var scalar = 1;
    const collect = factor=>{
           if (factor.kind === 'constant') scalar *= Number(factor.value);
      else if (factor.kind === 'product')  factor.args.forEach(collect);
      else {
        const base     = factor.kind === 'power' ? factor.args[0] : factor;
        const exponent = (powers.get(base) || 0) + (factor.kind === 'power' ? factor.value : 1);
        // Powers stay separate if merging them would lose integer parity.
        if (!Number.isSafeInteger(exponent)) overflow.push(factor); else powers.set(base, exponent);
      }
    };
    factors.forEach(collect);
    if (scalar === 0) return zero;
    const args = [...powers].filter(([, n])=>n).sort(([a], [b])=>a.id - b.id)
                            .map(([a, n])=>a.kind === 'sqrt' && n % 2 === 0 ? power(a.args[0], n / 2) : power(a, n)).concat(overflow);
    if (scalar !== 1 || !args.length) args.unshift(constant(scalar));
    return args.length === 1 ? args[0] : make('product', args);
  };

  // Sum of a list of nodes. Equal terms are collected, the integer content is factored out.
  const sum = terms=>{
    const collected = new Map();
    const collect = (term, sign = 1)=>{
      if (term === zero) return;
      if (term.kind === 'sum') { term.args.forEach(t=>collect(t, sign)); return; }
      if (term.kind === 'product' && term.args.length === 2 && term.args[0].kind === 'constant' && term.args[0].value === '-1' && term.args[1].kind === 'sum') {
        term.args[1].args.forEach(t=>collect(t, -sign));
        return;
      }
      const scaled = term.kind === 'product' && term.args[0].kind === 'constant';
      const scale  = sign * (term.kind === 'constant' ? Number(term.value) : scaled ? Number(term.args[0].value) : 1);
      const base   = term.kind === 'constant' ? one : scaled ? product(term.args.slice(1)) : term;
      collected.set(base, (collected.get(base) ?? 0) + scale);
    };
    terms.forEach(t=>collect(t));
    const entries = [...collected].filter(([, c])=>c !== 0).sort(([a], [b])=>a.id - b.id);
    if (!entries.length) return zero;
    // Independent squares are kept in input order. (so a norm does not depend on the
    // order in which its nodes were created)
    if (entries.every(([n, c])=>n.kind === 'power' && n.value === 2 && Math.sign(c) === Math.sign(entries[0][1])))
      entries.sort(([a], [b])=>inputOrder(a) < inputOrder(b) ? -1 : inputOrder(a) > inputOrder(b) ? 1 : a.id - b.id);
    var content = 0;
    for (const [, c] of entries) {
      if (!Number.isSafeInteger(c)) { content = 1; break; }
      for (var n = Math.abs(c); n; ) { const r = content % n; content = n; n = r; }
    }
    content = (content || 1) * (entries[0][1] < 0 ? -1 : 1);
    const args = entries.map(([base, c])=>product([constant(c / content), base]));
    return product([constant(content), args.length === 1 ? args[0] : make('sum', args)]);
  };

  // A variable. Coefficient nodes are built from their definitions, names become inputs.
  const atom = value=>{
    if (formalAtoms.has(value)) value = formalAtoms.get(value);
    if (value instanceof CoefficientNode) {
      if (!atoms.has(value.key)) {
        const base     = coefficient(value.base);
        const scaled   = base.kind === 'product' && base.args[0].kind === 'constant';
        const monomial = n=>n.kind === 'atom' || n.kind === 'constant' || n.kind === 'sqrt' || (n.kind === 'power' || n.kind === 'product') && n.args.every(monomial);
        const group    = ()=>monomial(base) ? base : scaled ? product([base.args[0], make('group', [product(base.args.slice(1))])]) : make('group', [base]);
        atoms.set(value.key, value.kind === 'group' ? group() : value.kind === 'sqrt' ? make('sqrt', [base]) : power(base, value.exponent));
      }
      return atoms.get(value.key);
    }
    const text = String(value);
    for (const name of text.match(/[_A-Za-z]\w*/g) || []) reserved.add(name);
    return make('atom', [], text);
  };

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Sparse transforms. Find shared structure in the polynomials before they are factored.
  ///////////////////////////////////////////////////////////////////////////////////////////

  // Structured coefficients are variables in the sparse identities too. They get a
  // compact private name, so their definitions stay grouped.
  const formalAtoms = new Map(), formalNames = new Map(), encoded = new WeakMap();
  const encode = poly=>{
    if (encoded.has(poly)) return encoded.get(poly);
    if (poly.every(t=>t.slice(1).every(v=>!(v instanceof CoefficientNode)))) { encoded.set(poly, poly); return poly; }
    const result = poly.map(t=>[t[0], ...t.slice(1).map(v=>{
      if (!(v instanceof CoefficientNode)) return v;
      if (!formalNames.has(v.key)) {
        const name = '\0coefficient' + formalNames.size;
        formalNames.set(v.key, name);
        formalAtoms.set(name, v);
      }
      return formalNames.get(v.key);
    })]);
    encoded.set(poly, result);
    return result;
  };
  const polynomials = expressions.filter(Array.isArray).map(x=>encode(x[0]));

  // The polynomials that define the groups below the expressions. (transformed as a set of their own)
  const groupPolynomials = [], groups = new Set();
  const collectGroups    = poly=>poly.forEach(t=>t.slice(1).forEach(v=>{
    if (!(v instanceof CoefficientNode) || v.kind !== 'group' || groups.has(v.key) || !Array.isArray(v.base) || v.base[1].length) return;
    groups.add(v.key);
    groupPolynomials.push(encode(v.base[0]));
    collectGroups(v.base[0]);
  }));
  expressions.filter(Array.isArray).forEach(x=>collectGroups(x[0]));

  // In how many terms does a variable occur squared (or higher) ?
  const squareUses = new Map();
  for (const p of polynomials.concat(groupPolynomials)) for (const t of p) {
    const multiplicities = new Map();
    t.slice(1).forEach(v=>multiplicities.set(v, (multiplicities.get(v) || 0) + 1));
    for (const [v, n] of multiplicities) if (n > 1) squareUses.set(v, (squareUses.get(v) || 0) + 1);
  }

  // Shared square sums first, shared cofactors on what remains.
  const squareSums = new Map(), extracted = new Map();
  for (const set of [polynomials, groupPolynomials]) {
    if (optimize && !skip.has('squares'))   sharedSquareSums(set).forEach((v,k)=>squareSums.set(k,v));
    if (optimize && !skip.has('cofactors')) extractSharedCofactors(set.map(p=>squareSums.get(p)?.remainder ?? p), inputs).forEach((v,k)=>extracted.set(k,v));
  }
  if (squareSums.size) used.add('squares');
  if ([...extracted.values()].some(p=>p?.some(t=>t[t.length-1] instanceof SharedCoefficientSum))) used.add('cofactors');

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Factoring. Turn the polynomials into nested sums and products.
  ///////////////////////////////////////////////////////////////////////////////////////////

  // Factor a list of terms (each a list of nodes) by isolating the most frequent
  // factor, then recursing on the two smaller term lists.
  const factorTerms = terms=>{
    if (!terms.length) return zero;
    if (!optimize) return sum(terms.map(product));
    if (terms.length === 1) return product(terms[0]);
    const counts = new Map();
    terms.forEach(t=>new Set(t.filter(x=>x.kind !== 'constant' || Math.abs(Number(x.value)) > 1)).forEach(x=>counts.set(x, (counts.get(x) || 0) + 1)));
    var best, count = 1;
    counts.forEach((n, x)=>{
      if (n > count || n === count && n > 1 && x.kind === 'atom' && best?.kind === 'atom' && x.value > best.value) { best = x; count = n; }
    });
    if (!best) return sum(terms.map(product));
    const yes = [], no = [];
    for (const term of terms) {
      const i = term.indexOf(best);
      if (i < 0) no.push(term); else yes.push(term.filter((_,j)=>j !== i));
    }
    return sum([product([best, factorTerms(yes)]), factorTerms(no)]);
  };

  // The output components that are plain polynomials. (as proportional keys)
  const available = new Set(expressions.filter(x=>Array.isArray(x) && !x[1].length && x[0].every(t=>t.slice(1).every(v=>typeof v === 'string'))).map(x=>proportionalKey(x[0])));

  // Build the node for a polynomial, applying the transforms that were found for it.
  const buildPolynomial = poly=>{
    if (!poly) return zero;

    // A shared square sum : coefficient * outer * squares + remainder.
    const squares = squareSums.get(poly);
    if (squares) {
      const prefix = product([constant(squares.coefficient), ...(squares.outer ? [atom(squares.outer)] : []), polynomial(squares.squares)]);
      const terms  = [];
      const expose = (n, scale = 1)=>{
        if (n.kind === 'sum') { n.args.forEach(t=>expose(t, scale)); return; }
        if (n.kind === 'product' && n.args.length === 2 && n.args[0].kind === 'constant' && n.args[1].kind === 'sum') {
          n.args[1].args.forEach(t=>expose(t, scale * Number(n.args[0].value)));
          return;
        }
        const term = product([constant(scale), n]), args = term.kind === 'product' ? term.args : [term];
        terms.push(args[0].kind === 'constant' && Number(args[0].value) < -1 ? [constant(-1), constant(-Number(args[0].value)), ...args.slice(1)] : args);
      };
      expose(prefix);
      expose(polynomial(squares.remainder));
      return factorTerms(terms);
    }

    // A translation to differences, or the shared cofactors.
    const translated = optimize && !skip.has('translation') ? translatePolynomial(poly, available, inputs) : undefined;
    if (translated) used.add('translation');
    const variable = v=>v instanceof SharedCoefficientSum     ? polynomial(v.terms)
                      : translated?.differences.has(v)        ? make('add', [atom(v), product([constant(-1), atom(translated.differences.get(v))])])
                                                              : atom(v);
    const build = p=>factorTerms(p.map(t=>{
      const factors = [], multiplicities = new Map();
      for (const v of t.slice(1)) if (squareUses.get(v) > 1) multiplicities.set(v, (multiplicities.get(v) || 0) + 1); else factors.push(variable(v));
      for (const [v, n] of multiplicities) factors.push(power(variable(v), n));
      return [...(t[0] < -1 ? [constant(-1), constant(-t[0])] : [constant(t[0])]), ...factors];
    }));
    return translated ? sum([build(translated.terms), ...translated.corrections.map(([v, p])=>product([atom(v), build(p)]))]) : build(extracted.get(poly) ?? poly);
  };

  // A remembered form is built from its arguments, not from its expansion.
  const fromForm = form=>{
    const args = form.args.map(coefficient);
    return form.kind === 'sum' ? sum(args) : form.kind === 'neg' ? product([constant(-1), args[0]]) : product([power(args[0], 2), args[1]]);
  };

  // The node for a polynomial.
  const polynomialCache = new WeakMap();
  const polynomial = poly=>{
    if (!poly) return zero;
    if (polynomialCache.has(poly)) return polynomialCache.get(poly);
    // A bare numerator can carry a remembered form too. (e.g. the square it was expanded from)
    const form   = coefficientForm(poly);
    const result = form ? fromForm(form) : buildPolynomial(encoded.get(poly) ?? poly);
    polynomialCache.set(poly, result);
    return result;
  };

  // The node for a coefficient. (a number, a name or a rational polynomial)
  const coefficient = value=>{
    if (!Array.isArray(value)) return typeof value === 'string' ? atom(value) : constant(value);
    if (coefficients.has(value)) return coefficients.get(value);
    const form = coefficientForm(value);
    if (form) {
      const result = fromForm(form);
      coefficients.set(value, result);
      return result;
    }
    const numerator = polynomial(value[0]);
    // sqrt(S)*S^n is kept as a power of that root.
    const denominator = value[1].map(([p, n])=>[polynomial(p), n]);
    const roots       = new Map(denominator.filter(([p])=>p.kind === 'sqrt').map(([p])=>[p.args[0], p]));
    const result      = product([numerator, ...denominator.map(([p, n])=>roots.has(p) ? power(roots.get(p), -2 * n) : power(p, -n))]);
    coefficients.set(value, result);
    return result;
  };

  ///////////////////////////////////////////////////////////////////////////////////////////
  // Build, optimize and print.
  ///////////////////////////////////////////////////////////////////////////////////////////

  const outputs = optimizeCoefficientGraph(expressions.map(coefficient), { make, constant, one, reciprocals, optimize });
  return printCoefficientGraph(outputs, { constant, reciprocals, reserved, options });
}
