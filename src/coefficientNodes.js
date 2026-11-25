//@ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// Coefficient nodes. Structured atoms that can be used as a variable in a polynomial.
//
// A node keeps the definition of a root, an integer power or a group, so that it
// survives symbolic arithmetic and is still known when code is generated.
//
// - sqrt    (base)**.5              square root of a rational polynomial.
// - power   (base)**exponent        integer power of a rational polynomial.
// - group   (base)                  a compound coefficient that is kept together.
//
// Example
//
//   sqrt(x² + 1) * y  = [ [1, node('sqrt', [[[1,'x','x'],[1]], []], 1, format), 'y'] ]
//
// Nodes are immutable and are interned per compilation. Besides nodes, this module also
// remembers the 'form' of coefficient arrays (e.g. that an expanded polynomial is a square).
//
///////////////////////////////////////////////////////////////////////////////////////////

// Compilation state. The arena interns the nodes of the running compilation.
var arena;                                             // key -> node, undefined outside a compilation.
var preserveForms    = false;                          // remember forms of coefficient arrays ?
var textCache        = new WeakMap();                  // node -> rendered text.
var coefficientForms = new WeakMap();                  // array -> { snapshot, form }

// Deep equality of (nested) arrays.
var equalArrays = (a,b)=>a === b || Array.isArray(a) && Array.isArray(b) && a.length === b.length && a.every((v,i)=>equalArrays(v,b[i]));

// Are forms being recorded ?
export const recordingCoefficientForms = ()=>preserveForms;

// The remembered form of a coefficient array. A form is only valid while the array
// still equals the snapshot that was taken when the form was recorded.
export const coefficientForm = value=>{
  const saved = coefficientForms.get(value);
  return saved && equalArrays(value, saved.snapshot) ? saved.form : undefined;
};

// Transfer a remembered form from one array to another. (used when a formed
// [numerator, factors] pair is unwrapped to its bare numerator)
export const copyCoefficientForm = (from, to)=>{
  const saved = coefficientForms.get(from);
  if (saved && equalArrays(from, saved.snapshot) && Array.isArray(to)) coefficientForms.set(to, { snapshot:snapshot(to), form:saved.form });
  return to;
};

// Remember how a coefficient array was formed. (kind is 'sum', 'neg' or 'square')
export const rememberCoefficientForm = (value, kind, args)=>{
  if (preserveForms && Array.isArray(value)) coefficientForms.set(value, {
    snapshot : snapshot(value),
    form     : Object.freeze({ kind, args:Object.freeze(args.map(snapshot)) })
  });
  return value;
};

// A frozen deep copy. Forms of the copied arrays are carried over.
var snapshot = value=>{
  if (!Array.isArray(value)) return value;
  const copy = Object.freeze(value.map(snapshot)), form = coefficientForm(value);
  if (form) coefficientForms.set(copy, { snapshot:copy, form });
  return copy;
};

// Structural key of a coefficient. Equal coefficients have equal keys.
var keyOf = value=>{
  if (value instanceof CoefficientNode) return value.key;
  if (Array.isArray(value))             return '[' + value.map(keyOf).join(',') + ']';
  if (typeof value === 'string')        return JSON.stringify(value);
  return typeof value === 'bigint' ? value + 'n' : String(value);
};
export const coefficientKey = keyOf;

// Compact fingerprint of a key. (FNV-1a)
var hashKey = key=>{
  for (var hash=2166136261, i=0; i<key.length; ++i) hash = Math.imul(hash ^ key.charCodeAt(i), 16777619);
  return hash >>> 0;
};

// Does a coefficient contain a group ?
var containsGroup = value=>value instanceof CoefficientNode ? value.hasGroups : Array.isArray(value) && value.some(containsGroup);

// The node class. Use node() below to create (interned) nodes.
export class CoefficientNode {
  constructor (kind, base, exponent, format, key) {
    this.kind      = kind;                             // 'sqrt', 'power' or 'group'
    this.base      = snapshot(base);                   // the rational polynomial it is defined on.
    this.exponent  = exponent;
    this.key       = key;                              // structural identity.
    this.orderKey  = hashKey(key);                     // fingerprint, used for ordering.
    this.hasGroups = kind === 'group' || containsGroup(base);
    this.sortKey   = '(' + key + ')';
    this.format    = format;                           // formatter for the base.
    Object.freeze(this);
  }

  // Array keys and polynomial comparisons use the symbolic key. (use render() for text)
  toString () { return this.sortKey; }

  // Human readable text.
  render () {
    var text = textCache.get(this);
    if (text === undefined) {
      text = '(' + this.format(this.base) + ')' + (this.kind === 'group' ? '' : '**' + (this.kind === 'sqrt' ? '.5' : this.exponent));
      textCache.set(this, text);
    }
    return text;
  }
}

/** Create a coefficient node. Inside a compilation equal nodes are the same object.
 *  @param {String}   kind     - 'sqrt', 'power' or 'group'
 *  @param {any}      base     - the rational polynomial the node is defined on.
 *  @param {Number}   exponent - the exponent, only used for 'power'.
 *  @param {Function} format   - formatter for the base, used when rendering.
 *  @returns {CoefficientNode} the (interned) node.
 */
export const node = (kind, base, exponent, format)=>{
  const key    = (kind === 'sqrt' ? 'r' : kind === 'group' ? 'g' : 'p' + exponent) + '(' + keyOf(base) + ')';
  const cached = arena?.get(key);
  if (cached) return cached;
  const result = new CoefficientNode(kind, base, exponent, format, key);
  arena?.set(key, result);
  return result;
};

// Run a function with its own node arena. Nested compilations restore the arena of their caller.
// (outside of a compilation nodes are not interned, equivalent nodes still have equal keys)
export const withCoefficientNodes = (fn, preserve = true)=>{
  const previous = arena, previousPreserve = preserveForms;
  arena = new Map(); preserveForms = preserve;
  try     { return fn(); }
  finally { arena = previous; preserveForms = previousPreserve; }
};

// Are two factors the same variable ?
export const sameFactor = (a,b)=>a === b || a instanceof CoefficientNode && b instanceof CoefficientNode && a.key === b.key;

// Compare two factors. returns <0 if a<b, 0 if a=b and >0 if a>b
// Nodes are compared by fingerprint first, and by their full key if those collide.
// All nodes sort before plain variable names.
export const compareFactors = (a,b)=>{
  if (a === b) return 0;
  if (a === undefined) return 1; if (b === undefined) return -1;
  if (a instanceof CoefficientNode) {
    if (!(b instanceof CoefficientNode)) return -1;
    return a.orderKey - b.orderKey || (a.key < b.key ? -1 : a.key > b.key ? 1 : 0);
  }
  if (b instanceof CoefficientNode) return 1;
  return a < b ? -1 : a > b ? 1 : 0;
};

// Deep copy of a coefficient. (nodes are immutable and shared)
export const cloneCoefficients = value=>Array.isArray(value) ? value.map(cloneCoefficients) : value;
