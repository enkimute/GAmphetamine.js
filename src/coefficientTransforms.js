//@ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// Coefficient transforms. Exact identities on sparse polynomials, used to restructure
// the coefficients of a multivector before they are turned into an arithmetic graph.
//
// - shared cofactors         a*(x+y) + b*(x+y)        -> one shared sum (x+y).
// - shared square sums       a*x² + a*y² - a*z² ...   -> a*(x²+y²+z²) plus a repair.
// - coordinate translation   P(a,b,c)                 -> P(0,b-a,c-a) for invariant P.
//
// Polynomials use the format of polynomial.js : [ [coefficient, ...variables], ... ]
// Every identity is proven before it is applied. The routines only return the
// coefficients and substitutions that are needed to build the graph.
//
///////////////////////////////////////////////////////////////////////////////////////////

// Key for the variables of a term.
const key = factors=>JSON.stringify(factors);

// Key that is equal for polynomials that are equal up to a scalar factor.
// The terms are sorted, and divided by their signed integer content.
export const proportionalKey = poly=>{
  if (!poly?.length) return '0';
  const terms = poly.map(t=>{ const factors = t.slice(1).sort(); return { term:[t[0], ...factors], key:key(factors) }; })
                    .sort((a,b)=>a.key.localeCompare(b.key)).map(t=>t.term);
  var content = 0;
  if (terms.every(t=>Number.isSafeInteger(t[0]))) {
    for (const t of terms) for (var n = Math.abs(t[0]); n; ) { const r = content % n; content = n; n = r; }
  } else content = Math.min(...terms.map(t=>Math.abs(t[0])));
  content = (content || 1) * (terms[0][0] < 0 ? -1 : 1);
  return JSON.stringify(terms.map(t=>[t[0] / content, ...t.slice(1)]));
};

/** Find sums that occur, up to a scalar, as a cofactor in more than one polynomial.
 *
 *  A cofactor is what remains of the terms that contain a given variable after dividing that
 *  variable out (the whole polynomial is its own cofactor). Candidates are the small cofactors
 *  themselves, their equal-magnitude parts and the proportional overlap of any two cofactors of
 *  different polynomials. An inverted index (term -> cofactors that contain it) finds those
 *  overlaps without comparing all cofactors pairwise.
 *
 *  @param {Array} polynomials - sparse polynomials. (entries that are not arrays are skipped)
 *  @param {Map}   inputs      - symbol -> [input, blade], the input multivector a symbol belongs to.
 *  @returns {Array} candidates {terms, polynomial, score, reuse}, most valuable first.
 */
export function sharedCofactors(polynomials, inputs = new Map()) {
  const candidates = new Map(), cofactors = [], variableUses = new Map();
  const maxTerms   = 8;                                                             // Widest sum that is considered.
  const addCandidate  = terms => { const k = proportionalKey(terms); if (!candidates.has(k)) candidates.set(k, JSON.parse(k)); };
  const addCandidates = terms => {
    // A form in one input (e.g. a scalar or study norm) is kept as a whole, with its integer
    // content. So is a constant plus several squares. (an affine norm)
    // (symbols that belong to no input, e.g. those created inside the compiled function, never qualify)
    const families = new Set(terms.flatMap(t=>t.slice(1).map(v=>inputs.get(v)?.[0])));
    const oneInput = families.size === 1 && ( terms.every(t=>t.length > 1) || terms.every(t=>t.length <= 2) ||
                                              terms.length >= 3 && terms.every(t=>t.length === 1 || t.length === 3 && t[1] === t[2]) );
    const twoInput = families.size === 2 && terms.every(t=>t.length === 3);
    if (terms.length >= 2 && terms.length <= maxTerms && !families.has(undefined) && (oneInput || twoInput)) addCandidate(terms);
    // The parts with equal coefficient magnitude.
    const content = new Map();
    for (const t of terms) {
      const magnitude = Math.abs(t[0]);
      if (!content.has(magnitude)) content.set(magnitude, []);
      content.get(magnitude).push(t);
    }
    for (const poly of content.values())
      if (poly.length >= 2 && poly.length <= maxTerms && (poly.every(t=>t.length > 1) || poly.every(t=>t[0] === poly[0][0]))) addCandidate(poly);
  };

  // Collect the cofactors of all polynomials.
  polynomials.forEach((poly, index)=>{
    if (!poly || poly.some(t=>t.slice(1).some(v=>typeof v !== 'string'))) return;
    const variables = new Set(poly.flatMap(t=>t.slice(1)));
    variables.forEach(v=>variableUses.set(v, (variableUses.get(v) || 0) + 1));
    if (poly.length >= 2 && poly.length <= maxTerms) { addCandidates(poly); cofactors.push({terms: poly, index}); }
    for (const v of variables) {
      const terms = poly.filter(t=>t.includes(v)).map(t=>{ const i = t.indexOf(v); return t.slice(0, i).concat(t.slice(i + 1)); });
      if (terms.length < 2) continue;
      addCandidates(terms);
      cofactors.push({terms, index});
    }
  });

  // Index them. maps[i].terms : term -> coefficient, postings : term -> [[i, coefficient], ...]
  const postings = new Map();
  const maps     = cofactors.map(({terms, index})=>({index, terms: new Map(terms.map(t=>[key(t.slice(1)), t[0]]))}));
  maps.forEach((m,i)=>m.terms.forEach((c,k)=>{ if (!postings.has(k)) postings.set(k, []); postings.get(k).push([i, c]); }));

  // The proportional overlap of two cofactors of different polynomials is a candidate too.
  maps.forEach((a,i)=>{
    const overlaps = new Map();                                                     // j -> scale -> shared terms
    for (const [k, c] of a.terms) for (const [j, cb] of postings.get(k)) {
      if (j <= i || maps[j].index === a.index) continue;
      if (!overlaps.has(j)) overlaps.set(j, new Map());
      const scales = overlaps.get(j), scale = c / cb;
      if (!scales.has(scale)) scales.set(scale, []);
      scales.get(scale).push([k, c]);
    }
    for (const j of [...overlaps.keys()].sort((x,y)=>x-y)) for (const entries of overlaps.get(j).values())
      if (entries.length >= 2 && entries.length <= maxTerms) addCandidates(entries.map(([k, c])=>[c, ...JSON.parse(k)]));
  });

  // Keep the candidates that are used by more than one polynomial.
  // A squared variable counts once when breaking ties. (its repeated factor already shares a power)
  const result = [];
  for (const poly of candidates.values()) {
    const terms = poly.map(t=>[key(t.slice(1)), t[0]]), outputs = new Set();
    for (const [j, c] of postings.get(terms[0][0]) || []) {
      const target = maps[j], scale = c / terms[0][1];
      if (scale && terms.every(([k, c])=>target.terms.get(k) === c * scale)) outputs.add(target.index);
    }
    if (outputs.size > 1) result.push({
      terms,
      polynomial : poly,
      score      : (poly.length - 1) * (outputs.size - 1),
      reuse      : poly.reduce((s, t)=>s + [...new Set(t.slice(1))].reduce((n, v)=>n + variableUses.get(v), 0), 0)
    });
  }
  return result.sort((a, b)=>b.score - a.score || b.terms.length - a.terms.length || b.reuse - a.reuse);
}

// A shared sum that replaced its terms in a polynomial. (used as a factor, like a variable)
export class SharedCoefficientSum {
  constructor(terms) {
    this.terms = terms;
  }
}

/** Claim shared cofactors jointly across components. After a larger cofactor has consumed some
 *  terms, a smaller candidate is only claimed if it still occurs in more than one component.
 *
 *  @param {Array} polynomials - sparse polynomials.
 *  @param {Map}   inputs      - symbol -> [input, blade], the input multivector a symbol belongs to.
 *  @returns {Map} polynomial -> the same polynomial with shared sums factored out.
 */
export function extractSharedCofactors(polynomials, inputs = new Map()) {
  const candidates = sharedCofactors(polynomials, inputs), current = polynomials.map(p=>p?.slice());

  // Most candidates leave a component unchanged, so each version of a component is indexed only
  // once. For every variable v (undefined = none) entries maps the cofactor terms of v to their
  // position and coefficient, byTerm lists the variables whose cofactor contains a given term.
  // Terms survive from one version to the next, so what they contribute is remembered per term.
  const indexed   = new WeakMap(), termKeys = new WeakMap();
  const keysOf    = t => {
    var keys = termKeys.get(t);
    if (keys) return keys;
    keys = t.slice(1).some(x=>typeof x !== 'string') ? [] : [...new Set([undefined, ...t.slice(1)])].map(v=>{
      const j = v === undefined ? 0 : t.indexOf(v);
      return [v, key((j ? t.slice(1, j).concat(t.slice(j + 1)) : t.slice(1)).sort())];
    });
    termKeys.set(t, keys);
    return keys;
  };
  const cofactors = poly => {
    if (indexed.has(poly)) return indexed.get(poly);
    const variables = new Map([undefined, ...poly.flatMap(t=>t.slice(1).filter(v=>typeof v === 'string'))].map(v=>[v, {v, entries: new Map()}]));
    const byTerm    = new Map();
    poly.forEach((t, index)=>{ for (const [v, k] of keysOf(t)) variables.get(v).entries.set(k, {index, coefficient: t[0]}); });
    for (const cofactor of variables.values()) for (const k of cofactor.entries.keys()) {
      if (!byTerm.has(k)) byTerm.set(k, []);
      byTerm.get(k).push(cofactor);
    }
    indexed.set(poly, byTerm);
    return byTerm;
  };

  for (const candidate of candidates) {
    // Find where this candidate occurs. Every term can be claimed once per component.
    const matches = [], [first, c0] = candidate.terms[0];
    current.forEach((poly, index)=>{
      if (!poly) return;
      const claimed = new Set();
      for (const {v, entries} of cofactors(poly).get(first) || []) {
        const scale = entries.get(first).coefficient / c0;
        if (!scale || !candidate.terms.every(([k, c])=>entries.get(k)?.coefficient === scale * c && !claimed.has(entries.get(k).index))) continue;
        const indices = candidate.terms.map(([k])=>entries.get(k).index);
        indices.forEach(i=>claimed.add(i));
        matches.push({index, v, scale, indices});
      }
    });
    if (new Set(matches.map(m=>m.index)).size < 2) continue;
    // Replace its terms with one scaled reference to the shared sum.
    const group = new SharedCoefficientSum(candidate.polynomial);
    for (var i=0; i<current.length; ++i) {
      const local = matches.filter(m=>m.index === i);
      if (!local.length) continue;
      const removed = new Set(local.flatMap(m=>m.indices));
      current[i] = current[i].filter((_, j)=>!removed.has(j)).concat(local.map(m=>[m.scale, ...(m.v === undefined ? [] : [m.v]), group]));
    }
  }
  return new Map(polynomials.map((p, i)=>[p, current[i]]));
}

/** Find square sums that are shared by more than one polynomial.
 *
 *  Signed diagonal pieces of a quadratic form can share the same square sum. That sum is
 *  subtracted exactly, entries with the opposite sign stay in the remainder. Only sums that
 *  are shared by more than one output qualify.
 *
 *  @param {Array} polynomials - sparse polynomials.
 *  @returns {Map} polynomial -> { outer, coefficient, squares, remainder, ... } so that
 *                 polynomial = coefficient*outer*squares + remainder.
 */
export function sharedSquareSums(polynomials) {
  const candidates = [], uses = new Map(), diagonalUses = new Map();
  for (const poly of polynomials) {
    if (!poly || poly.length < 4) continue;

    // Group the terms o*x*x by their outer variable o. ('' for a bare square)
    const groups = new Map();
    for (const t of poly) {
      if (typeof t[0] !== 'number' || t.slice(1).some(v=>typeof v !== 'string')) continue;
      var outer, square;
           if (t.length === 3 && t[1] === t[2])                 { outer = '';   square = t[1]; }
      else if (t.length === 4 && t[1] === t[2] && t[2] !== t[3]) { outer = t[3]; square = t[1]; }
      else if (t.length === 4 && t[2] === t[3] && t[1] !== t[2]) { outer = t[1]; square = t[2]; }
      else continue;
      if (!groups.has(outer)) groups.set(outer, []);
      groups.get(outer).push({ square, coefficient:t[0], term:t });
    }

    // Every group with equal magnitudes is a candidate.
    for (const [outer, group] of groups) {
      if (group.length < 2 || !group.every(t=>Math.abs(t.coefficient) === Math.abs(group[0].coefficient))) continue;
      const diagonal = proportionalKey(group.map(t=>[t.coefficient, t.square, t.square]));
      if (!diagonalUses.has(diagonal)) diagonalUses.set(diagonal, new Set());
      diagonalUses.get(diagonal).add(poly);
      const coefficient = (group.filter(t=>t.coefficient > 0).length * 2 >= group.length ? 1 : -1) * Math.abs(group[0].coefficient);
      const rankOne     = group.filter(t=>t.coefficient !== coefficient).length === 1;
      const selected    = new Map(group.map(t=>[t.term, t.coefficient - coefficient]));
      const remainder   = poly.map(t=>selected.has(t) ? [selected.get(t), ...t.slice(1)] : t).filter(t=>t[0] !== 0);
      if (remainder.length + 2 > poly.length) continue;
      // Unrelated scalar blocks stay separate. (the remainder must have one uniform scale)
      if (!rankOne && !remainder.every(t=>Math.abs(t[0]) === 2 * Math.abs(coefficient))) continue;
      const squares = group.map(t=>[1, t.square, t.square]), k = proportionalKey(squares);
      candidates.push({ poly, outer, coefficient, squares, remainder, key:k, diagonal, rankOne, group, saving:poly.length - remainder.length });
    }
  }

  // A signed diagonal that is shared as it is, is not completed. (that would split one
  // reusable form into a norm and repairs)
  const result = new Map(), eligible = candidates.filter(c=>c.rankOne || diagonalUses.get(c.diagonal).size === 1);

  // A coordinate that has the opposite sign in every occurrence belongs to the common
  // quadratic form itself.
  const families = new Map();
  for (const c of eligible) {
    if (!families.has(c.key)) families.set(c.key, []);
    families.get(c.key).push(c);
  }
  for (const family of families.values()) {
    if (new Set(family.map(c=>c.poly)).size < 2) continue;
    const negative = new Set(family[0].group.filter(t=>family.every(c=>c.group.some(s=>s.square === t.square && s.coefficient === -c.coefficient))).map(t=>t.square));
    if (!negative.size) continue;
    for (const c of family) {
      c.squares   = c.squares.map(t=>[negative.has(t[1]) ? -1 : 1, ...t.slice(1)]);
      const selected = new Map(c.group.map(t=>[t.term, t.coefficient - (negative.has(t.square) ? -c.coefficient : c.coefficient)]));
      c.remainder = c.poly.map(t=>selected.has(t) ? [selected.get(t), ...t.slice(1)] : t).filter(t=>t[0] !== 0);
      c.saving    = c.poly.length - c.remainder.length;
    }
  }

  // Keep, for every polynomial, the best candidate that is shared.
  for (const c of eligible) {
    if (!uses.has(c.key)) uses.set(c.key, new Set());
    uses.get(c.key).add(c.poly);
  }
  eligible.sort((a,b)=>b.saving - a.saving);
  for (const c of eligible) if (!result.has(c.poly) && uses.get(c.key).size > 1) result.set(c.poly, c);
  return result;
}

// The derivative of a polynomial for a simultaneous shift of a set of variables. (sum of d/dv)
const derivative = (poly, variables)=>{
  const terms = new Map();
  for (const term of poly) for (var i=1; i<term.length; ++i) if (variables.has(term[i])) {
    const factors = term.slice(1, i).concat(term.slice(i + 1)), k = key(factors);
    if (!terms.has(k)) terms.set(k, [0, ...factors]);
    terms.get(k)[0] += term[0];
  }
  return [...terms.values()].filter(t=>t[0] !== 0).sort((a,b)=>key(a.slice(1)).localeCompare(key(b.slice(1))));
};

/** Evaluate a polynomial that is invariant under a common translation of all its inputs on differences.
 *
 *  A simultaneous shift of all coordinate families has generator D_i=sum d/dx_i.
 *  If D_i(P)=0, P can be evaluated after setting one family to zero and replacing
 *  the others by differences. If all second shift derivatives vanish, the same
 *  identity has one linear correction. Keep that correction only when its
 *  coefficients are already output components, so their work can be shared.
 *
 *  A family is the set of symbols of one input multivector, an axis the basis blade they sit on.
 *  Both are given by the inputs map.
 *
 *  @param {Array} poly      - sparse polynomial.
 *  @param {Set}   available - proportional keys of the output components.
 *  @param {Map}   inputs    - symbol -> [input, blade].
 *  @returns {{terms: Array, corrections: Array, differences: Map}|undefined} undefined if not applicable.
 */
export function translatePolynomial(poly, available = new Set(), inputs = new Map()) {
  if (!Array.isArray(poly) || poly.length < 6) return;

  // Sort the variables by family and by axis. Every family must have every axis.
  const families = new Map(), axes = new Map();
  for (const term of poly) for (const variable of term.slice(1)) {
    if (typeof variable !== 'string' || !inputs.has(variable)) return;
    const [family, axis] = inputs.get(variable);
    if (!families.has(family)) families.set(family, new Map());
    families.get(family).set(axis, variable);
    if (!axes.has(axis)) axes.set(axis, new Set());
    axes.get(axis).add(variable);
  }
  if (families.size < 3 || [...axes.values()].some(v=>v.size !== families.size)) return;

  // The first family is moved to the origin.
  const anchor = families.get([...families.keys()].sort((a,b)=>a-b)[0]), anchors = new Set(anchor.values());
  const atZero = p=>p.filter(t=>!t.slice(1).some(v=>anchors.has(v)));

  // Prove the invariance for each axis, or collect its linear correction.
  const corrections = [];
  for (const [axis, variables] of axes) {
    const d = derivative(poly, variables);
    if (!d.length) continue;
    if (!available.has(proportionalKey(d))) return;
    if ([...axes.values()].some(v=>derivative(d, v).length)) return;
    corrections.push([anchor.get(axis), atZero(d)]);
  }

  // Only worth it if there is less to evaluate.
  const terms = atZero(poly);
  if (terms.length + corrections.reduce((n, [, p])=>n + p.length, 0) > poly.length) return;
  const differences = new Map();
  for (const coordinates of families.values()) for (const [axis, v] of coordinates) if (!anchors.has(v)) differences.set(v, anchor.get(axis));
  return { terms, corrections, differences };
}
