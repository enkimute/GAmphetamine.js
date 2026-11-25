//@ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// Coefficient graph optimizer. Lowers integer powers and shares arithmetic between the
// nodes of an arithmetic graph, without expanding groups.
//
// A graph node is { id, kind, args, value }, interned within one compilation.
//
// - atom      value = name                    an input.
// - constant  value = number as string        a number.
// - sum       value = -1 if negated           n-ary sum that can still be regrouped.
// - add       value = -1 if negated           sum that is shared as a whole.
// - product   args[0] may be a constant       n-ary product that can still be regrouped.
// - multiply  value = -1 if negated           product that is shared as a whole.
// - power     value = integer exponent        only before lowering.
// - inverse   value = -1 if negated           reciprocal.
// - sqrt, group                               square root, compound that is kept together.
//
// The identity of a node never changes in place. Every pass returns new roots that
// evaluate to the same values. Signs belong to nodes.
//
///////////////////////////////////////////////////////////////////////////////////////////

/** Optimize an arithmetic graph.
 *  @param {Array}  rawOutputs - the root nodes, one for each expression.
 *  @param {Object} context    - { make, constant, one, reciprocals, optimize }
 *                               make        : interning node constructor (kind, args, value).
 *                               constant    : interning constant constructor.
 *                               one         : the constant 1.
 *                               reciprocals : share reciprocals of repeated denominators ?
 *                               optimize    : false only lowers the powers. (CSE:false)
 *  @returns {Array} the new root nodes.
 */
export function optimizeCoefficientGraph(rawOutputs, context) {
  var outputs = lowerPowers(rawOutputs, context);
  if (!context.optimize) return outputs;
  outputs = openProducts(outputs, context);
  // Orient shared sums and reciprocals, so that a common negative sign is evaluated
  // once, in the definition.
  outputs = orientSigns(outputs, context);
  // Share products between different factored sums. (e.g. x*y that is also part of
  // x*y*z in another component)
  outputs = splitNegativeScales(outputs, context);
  outputs = shareProductPairs(outputs, context);
  // Sharing products can create new common signed scales. Remove the sign wrappers
  // and orient those shared definitions as well.
  outputs = flattenProducts(outputs, context);
  outputs = orientSigns(outputs, context, true);
  // Share signed pairs between different sums, including opposite orientations
  // such as x-y and y-x.
  return shareSignedPairs(outputs, context.make, context.constant);
}

// Lower integer powers to multiplications, using repeated squaring.
function lowerPowers(rawOutputs, {make, reciprocals}) {
  const integerPower = (base, n)=>{
    if (n === 1) return base;
    const half   = integerPower(base, Math.floor(n / 2));
    const square = make('multiply', [half, half]);
    return n % 2 ? make('multiply', [square, base]) : square;
  };

  // Is a node, or any of its ancestors, used more than once ? (use counts are only collected when needed)
  var rawUses, rawParents;
  const sharedAncestors = new Map();
  const shared = n=>{
    if (!rawUses) {
      rawUses = new Map(); rawParents = new Map();
      const seen = new Set();
      const visit = n=>{
        rawUses.set(n, (rawUses.get(n) || 0) + 1);
        if (seen.has(n)) return;
        seen.add(n);
        for (const a of n.args) {
          if (!rawParents.has(a)) rawParents.set(a, new Set());
          rawParents.get(a).add(n);
          visit(a);
        }
      };
      rawOutputs.forEach(visit);
    }
    if (sharedAncestors.has(n)) return sharedAncestors.get(n);
    const result = rawUses.get(n) > 1 || [...(rawParents.get(n) || [])].some(shared);
    sharedAncestors.set(n, result);
    return result;
  };

  // The radicand S of a power node (1/sqrt(S))^n, if that reciprocal root has no other uses.
  const onlyUse        = (n, parent)=>shared(n) !== undefined && rawUses.get(n) === 1 && rawParents.get(n).size === 1 && rawParents.get(n).has(parent);
  const reciprocalRoot = n=>{
    for (var parent=n, x=n.args[0]; x.kind === 'group' && onlyUse(x, parent); parent=x, x=x.args[0]);
    return x.kind === 'power' && x.value === -1 && x.args[0].kind === 'sqrt' && onlyUse(x, parent) ? x.args[0].args[0] : undefined;
  };

  const lowering = new Map();
  const lower = n=>{
    if (lowering.has(n)) return lowering.get(n);
    // An even power of a reciprocal root needs no root. (1/sqrt(S))^2 = 1/S
    const radicand = n.kind === 'power' && n.value > 0 && n.value % 2 === 0 && reciprocalRoot(n);
    if (radicand) {
      const reduced = integerPower(make('inverse', [lower(radicand)]), n.value / 2);
      lowering.set(n, reduced);
      return reduced;
    }
    const args = n.args.map(lower);
    // An unshared denominator power is raised before the division. (raising the
    // reciprocal would put a chain of multiplications after it)
    var result;
    if (n.kind !== 'power') result = make(n.kind, args, n.value);
    else if (n.value < 0 && (!reciprocals || n.value < -1 && !shared(n))) {
      result = make('inverse', [integerPower(args[0], -n.value)]);
    } else {
      const base = n.value < 0 ? make('inverse', args) : args[0];
      result = integerPower(base, Math.abs(n.value));
    }
    lowering.set(n, result);
    return result;
  };
  return rawOutputs.map(lower);
}

// Open the squares that are used only once, so that their product can be shared with
// other outputs. (powers that are reused stay as they are)
function openProducts(outputs, {make, constant}) {
  const incoming = new Map(), counted = new Set();
  const countIncoming = n=>{
    incoming.set(n, (incoming.get(n) || 0) + 1);
    if (counted.has(n)) return;
    counted.add(n);
    n.args.forEach(countIncoming);
  };
  outputs.forEach(countIncoming);

  const negateNode = n=>{
    if (n.kind === 'constant') return constant(-Number(n.value));
    if (n.kind === 'product' && n.args[0].kind === 'constant') {
      if (n.args[0].value === '-1') return n.args.length === 2 ? n.args[1] : make('product', n.args.slice(1));
      return make('product', [constant(-Number(n.args[0].value)), ...n.args.slice(1)]);
    }
    return make('product', [constant(-1), ...(n.kind === 'product' ? n.args : [n])]);
  };

  const opened = new Map();
  const open = n=>{
    if (opened.has(n)) return opened.get(n);
    var args = n.args.map(open);
    if (n.kind === 'product') args = args.flatMap(a=>a.kind === 'multiply' && incoming.get(a) === 1 ? a.args : [a]);
    // Expose the subtraction signs of a single-use sum to its consumers.
    const result = n.kind === 'product' && args.length === 2 && args[0] === constant(-1) && args[1].kind === 'sum' && incoming.get(n.args[1]) === 1
                 ? make('sum', args[1].args.map(negateNode), args[1].value)
                 : make(n.kind, args, n.value);
    opened.set(n, result);
    return result;
  };
  return outputs.map(open);
}

// Flip the sign of shared sums, products and reciprocals when their consumers get cheaper.
// With productsOnly, only shared products (multiply nodes) are considered.
function orientSigns(outputs, {make, constant, one, reciprocals}, productsOnly = false) {
  if (!reciprocals) return outputs;

  // Collect all nodes and their parents.
  const signs = new Map(), seen = new Set(), roots = new Set(outputs), parents = new Map();
  const register = n=>{
    if (seen.has(n)) return;
    seen.add(n);
    for (const a of n.args) {
      if (!parents.has(a)) parents.set(a, new Set());
      parents.get(a).add(n);
      register(a);
    }
  };
  outputs.forEach(register);

  // Nothing to orient if no definition is shared. (the common case for plain geometric products)
  if (![...seen].some(n=>n.kind === 'inverse' || n.kind === 'multiply' || n.kind === 'group' || n.kind === 'sum' && (parents.get(n)?.size ?? 0) > 0)) return outputs;

  const negativeTerm  = n=>n.kind === 'constant' ? Number(n.value) < 0
                         : n.kind === 'product'  ? n.args[0].kind === 'constant' && Number(n.args[0].value) < 0
                                                 : (n.kind === 'multiply' || n.kind === 'sum' || n.kind === 'inverse') && n.value === -1;
  const positiveTerms = new Map([...seen].filter(n=>n.kind === 'sum').map(n=>[n, n.args.filter(a=>negativeTerm(a) === (n.value === -1)).length]));

  // Estimate for every candidate what a flip would save in its consumers.
  const use = (n, cost)=>{
    if (n.kind === 'group') return use(n.args[0], cost);
    if (productsOnly ? n.kind !== 'multiply' : n.kind !== 'inverse' && n.kind !== 'sum' && n.kind !== 'multiply') return;
    signs.set(n, (signs.get(n) || 0) + cost);
  };
  for (const n of seen) {
    if (roots.has(n)) use(n, -1);
    if (n.kind === 'product') {
      // A sign in a sum is a subtraction, only the sign of a standalone product
      // costs an operation.
      const exposed  = roots.has(n) || [...(parents.get(n) || [])].some(p=>p.kind !== 'sum');
      const negative = n.args[0].kind === 'constant' && Number(n.args[0].value) < 0;
      const odd      = new Set();
      n.args.forEach(a=>odd.has(a) ? odd.delete(a) : odd.add(a));
      const sumCost  = [...(parents.get(n) || [])].reduce((cost, p)=>{
        if (p.kind !== 'sum') return cost;
        const neg = negative !== (p.value === -1), positives = positiveTerms.get(p);
        return cost + (neg && positives === 0 ? 1 : !neg && positives === 1 ? -1 : 0);
      }, 0);
      odd.forEach(a=>use(a, (exposed ? negative ? 1 : -1 : 0) + sumCost));
    } else if (n.kind === 'multiply' && n.args[0] === n.args[1]) {
      // Flipping the base of an existing square leaves the square unchanged.
    } else if (n.kind !== 'group') n.args.forEach(a=>use(a, n.kind === 'sum' ? 0 : -1));
  }

  // Keep those that save more than the flip costs in their own definition.
  const candidates = [...signs].map(([n, saving])=>{
    const cost = n.kind === 'sum' ? positiveTerms.get(n) === 0 ? -1 : positiveTerms.get(n) === n.args.length ? 1 : 0 : 1;
    return { n, saving:saving - cost };
  }).filter(c=>c.saving > 0).sort((a,b)=>b.saving - a.saving);

  const flipped = new Set(), affected = new Set(), changed = new Map();
  for (const {n} of candidates) {
    const sums = new Set();
    for (const p of parents.get(n) || []) {
      if (p.kind === 'sum') sums.add(p);
      if (p.kind === 'product') for (const s of parents.get(p) || []) if (s.kind === 'sum') sums.add(s);
    }
    // Two candidates can claim the same leading negation, so only one orientation
    // change per affected sum in a pass.
    if ([...sums].some(s=>affected.has(s))) continue;
    flipped.add(n);
    sums.forEach(s=>affected.add(s));
  }

  // A group counts as its argument when signs are counted. (its arithmetic stays intact)
  const markGroup = n=>{
    if (n.kind === 'group' && markGroup(n.args[0])) flipped.add(n);
    return flipped.has(n);
  };
  seen.forEach(markGroup);

  // Rebuild the graph with the flipped definitions, and compensate in their consumers.
  const rewrite = n=>{
    if (changed.has(n)) return changed.get(n);
    var args = n.args.map(a=>{
      const r = rewrite(a);
      return flipped.has(a) && n.kind !== 'product' && n.kind !== 'multiply' && n.kind !== 'group' ? make('product', [constant(-1), r]) : r;
    });
    if (n.kind === 'product' && n.args.filter(a=>flipped.has(a)).length % 2) {
      if (args[0].kind === 'constant') args[0] = constant(-Number(args[0].value));
      else args.unshift(constant(-1));
      if (args[0] === one) args = args.slice(1);
    }
    const negative = flipped.has(n) !== (n.kind === 'multiply' && n.args.filter(a=>flipped.has(a)).length % 2 === 1);
    const result   = n.kind === 'product' && args.length === 1 ? args[0] : make(n.kind, args, negative ? n.value === -1 ? '' : -1 : n.value);
    changed.set(n, result);
    return result;
  };
  if (flipped.size) outputs = outputs.map(n=>flipped.has(n) ? make('product', [constant(-1), rewrite(n)]) : rewrite(n));
  return outputs;
}

// Split negative scales other than -1 into a sign and a positive scale, so that products
// with opposite signs can share their factors. (-2*x*y becomes -1*(2*x*y))
function splitNegativeScales(outputs, {make, constant}) {
  const done  = new Map();
  const split = n=>{
    if (done.has(n)) return done.get(n);
    const args   = n.args.map(split);
    const result = n.kind === 'product' && args[0].kind === 'constant' && Number(args[0].value) < -1
                 ? make('product', [constant(-1), make('product', [constant(-Number(args[0].value)), ...args.slice(1)])])
                 : make(n.kind, args, n.value);
    done.set(n, result);
    return result;
  };
  return outputs.map(split);
}

// Share pairs of factors that occur in more than one product, most frequent first.
function shareProductPairs(outputs, {make, constant}) {
  while (true) {
    // Count the occurrences of each pair of factors.
    const pairs = new Map(), seen = new Set();
    const scan  = n=>{
      if (seen.has(n)) return;
      seen.add(n);
      n.args.forEach(scan);
      if (n.kind !== 'product') return;
      for (var i=0; i<n.args.length; ++i) for (var j=i+1; j<n.args.length; ++j) {
        const a = n.args[i], b = n.args[j];
        if (a === constant(-1) || b === constant(-1)) continue;
        const args = a.id < b.id ? [a, b] : [b, a], k = args.map(x=>x.id).join(',');
        if (!pairs.has(k)) pairs.set(k, { args, count:0 });
        pairs.get(k).count++;
      }
    };
    outputs.forEach(scan);
    const sharedPairs = [...pairs.values()].filter(p=>p.count > 1).sort((a,b)=>b.count - a.count);
    if (!sharedPairs.length) break;

    // Replace them with one shared multiplication.
    const replaced = new Map();
    var changes = 0;
    const replace = n=>{
      if (replaced.has(n)) return replaced.get(n);
      var args = n.args.slice();
      if (n.kind === 'product') for (const pair of sharedPairs) {
        const i = args.indexOf(pair.args[0]), j = args.indexOf(pair.args[1]);
        if (i < 0 || j < 0 || i === j) continue;
        args = args.filter((_,k)=>k !== i && k !== j).concat(make('multiply', pair.args));
        changes++;
      }
      args = args.map(replace);
      const result = n.kind === 'product' && args.length === 1 ? args[0] : make(n.kind, args, n.value);
      replaced.set(n, result);
      return result;
    };
    outputs = outputs.map(replace);
    if (!changes) break;
  }
  return outputs;
}

// Merge nested products and their numeric scales. (sums and groups are kept as factors)
function flattenProducts(outputs, {make, constant}) {
  const flattened = new Map();
  const flatten   = n=>{
    if (flattened.has(n)) return flattened.get(n);
    var args = n.args.map(flatten);
    if (n.kind === 'product') {
      const factors = [];
      var scalar = 1;
      const collect = a=>{
        if (a.kind === 'product' && !a.args.some(x=>x.kind === 'sum' || x.kind === 'add' || x.kind === 'group')) a.args.forEach(collect);
        else if (a.kind === 'constant') scalar *= Number(a.value);
        else factors.push(a);
      };
      args.forEach(collect);
      args = scalar === 1 && factors.length ? factors : [constant(scalar), ...factors];
    }
    const result = n.kind === 'product' && args.length === 1 ? args[0] : make(n.kind, args, n.value);
    flattened.set(n, result);
    return result;
  };
  return outputs.map(flatten);
}

/** Share signed pairs of terms between different sums, including opposite orientations
 *  such as x-y and y-x. This works on node identities, so no node is ever changed in place.
 *
 *  Every round counts all pairs, ranks those that occur more than once (most frequent first)
 *  and then rewrites each sum, using the best ranked pairs among its own terms.
 *
 *  @param {Array}    outputs  - the root nodes of the graph.
 *  @param {Function} make     - interning node constructor (kind, args, value).
 *  @param {Function} constant - interning constant constructor.
 *  @param {Number}   maxWidth - sums with more terms are left untouched.
 *  @returns {Array} the new root nodes.
 */
function shareSignedPairs(outputs, make, constant, maxWidth = 16) {
  const minusOne = constant(-1), signs = new Map();

  // Split a term into its positive base and its sign. (nodes are immutable, so this is cached)
  const signed = n => {
    var s = signs.get(n);
    if (s) return s;
         if (n.kind === 'constant' && Number(n.value) < 0)   s = { base: constant(-Number(n.value)), sign: -1 };
    else if (n.kind === 'product' && n.args[0] === minusOne) s = { base: n.args.length === 2 ? n.args[1] : make('product', n.args.slice(1)), sign: -1 };
    else                                                     s = { base: n, sign: 1 };
    signs.set(n, s);
    return s;
  };

  // A pair is identified by its two bases (ordered by id) and their relative sign.
  const signedPair = (a, b) => {
    var x = signed(a), y = signed(b);
    if (x.base.id > y.base.id) [x, y] = [y, x];
    return { key: x.base.id + ',' + y.base.id + ',' + x.sign * y.sign, left: x.base, right: y.base, negative: x.sign !== y.sign, sign: x.sign, count: 1, rank: -1 };
  };

  while (true) {
    // Count the occurrences of each pair.
    const pairs = new Map(), seen = new Set();
    const scan  = n => {
      if (seen.has(n)) return;
      seen.add(n);
      n.args.forEach(scan);
      if (n.kind !== 'sum' || n.args.length > maxWidth) return;
      for (var i=0; i<n.args.length; ++i) for (var j=i+1; j<n.args.length; ++j) {
        var p = signedPair(n.args[i], n.args[j]), q = pairs.get(p.key);
        if (q) q.count++; else pairs.set(p.key, p);
      }
    };
    outputs.forEach(scan);

    // Keep those that are shared, most frequent first.
    const shared = [...pairs.values()].filter(p=>p.count > 1).sort((a,b)=>b.count - a.count);
    if (!shared.length) break;
    shared.forEach((p,i)=>p.rank = i);

    // Rewrite all sums. Pairs are claimed in rank order, each rank at most once per sum. Claiming
    // a pair changes the terms, so the next best ranked pair is looked up again afterwards.
    const replaced = new Map();
    var changes = 0;
    const replace = n => {
      if (replaced.has(n)) return replaced.get(n);
      var args = n.args.slice();
      if (n.kind === 'sum' && args.length <= maxWidth) for (var last = -1, best; ; last = best.rank) {
        best = undefined;
        for (var i=0; i<args.length; ++i) for (var j=i+1; j<args.length; ++j) {
          var p = signedPair(args[i], args[j]), rank = pairs.get(p.key)?.rank ?? -1;
          if (rank > last && (!best || rank < best.rank)) best = { i, j, rank, sign: p.sign };
        }
        if (!best) break;
        const pair  = shared[best.rank], {i: pi, j: pj} = best;
        const value = make('add', [pair.left, pair.negative ? make('product', [minusOne, pair.right]) : pair.right]);
        args = args.filter((_,k)=>k !== pi && k !== pj).concat(best.sign === 1 ? value : make('product', [minusOne, value]));
        changes++;
      }
      args = args.map(replace);
      const result = n.kind !== 'sum' || args.length !== 1 ? make(n.kind, args, n.value)
                   : n.value === -1                        ? make('product', [minusOne, args[0]])
                                                           : args[0];
      replaced.set(n, result);
      return result;
    };
    outputs = outputs.map(replace);
    if (!changes) break;
  }
  return outputs;
}
