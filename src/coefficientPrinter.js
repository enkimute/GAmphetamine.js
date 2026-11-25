//@ts-check
///////////////////////////////////////////////////////////////////////////////////////////
//
// Coefficient printer. Schedules the nodes of an arithmetic graph and prints them
// as Number arithmetic.
//
// Every node that is used more than once is emitted once, as a named definition that
// precedes its consumers. Inputs that are used more than once are prefetched.
//
// Example
//
//   prelude : [ 'a0=a[0]', '_s0=(a0*a0)' ]
//   expr    : [ '(_s0+b[0])', '(_s0*a0)' ]
//
///////////////////////////////////////////////////////////////////////////////////////////

/** Print an arithmetic graph.
 *  @param {Array}  outputs - the root nodes, one for each expression.
 *  @param {Object} context - { constant, reciprocals, reserved, options }
 *                            constant    : interning constant constructor of the graph.
 *                            reciprocals : share reciprocals of repeated denominators ?
 *                            reserved    : names that are already in use.
 *                            options     : the algebra options. (prefetch)
 *  @returns {{prelude: string[], expr: string[]}} definitions in dependency order, and one expression per output.
 */
export function printCoefficientGraph(outputs, {constant, reciprocals, reserved, options}) {

  // Count the uses of all nodes. A plain negation is never named, so its argument
  // counts once for each use. The same goes for inverses that are not shared.
  const uses = new Map(), visited = new Set();
  const signOnly = n=>n.kind === 'product' && n.args.length === 2 && n.args[0] === constant(-1);
  const count    = n=>{
    uses.set(n, (uses.get(n) || 0) + 1);
    if (visited.has(n)) {
      if (n.kind === 'inverse' && !reciprocals || signOnly(n)) n.args.forEach(count);
      return;
    }
    visited.add(n);
    n.args.forEach(count);
  };
  outputs.forEach(count);

  // Definitions, input loads and the names they were given.
  const prelude = [], inputPrelude = [], names = new Map();
  var next = 0;
  const fresh = ()=>{ do var name = '_s' + next++; while (reserved.has(name)); return name; };

  // Print signed sums in one place. A leading negation of an unshared sum
  // changes its term signs; it does not need an extra runtime negation.
  const emitSum = (args, negative = false)=>{
    const terms = args.map(emit).map(text=>({ negative:(text[0] === '-') !== negative, text:text[0] === '-' ? text.slice(1) : text }));
    terms.sort((a,b)=>Number(a.negative) - Number(b.negative));
    return '(' + terms.map((t,i)=>(t.negative ? '-' : i ? '+' : '') + t.text).join('') + ')';
  };

  // Print a node, returns its name if it was already scheduled.
  const emit = n=>{
    if (names.has(n)) return names.get(n);
    var text;

    // Inputs. Array accesses that are used more than once get an alias. (a[0] -> a0)
    if (n.kind === 'atom') {
      text = /^[A-Za-z_$][\w$]*(?:\[\d+\])?$/.test(n.value) ? n.value : '(' + n.value + ')';
      const input = /^([a-h])\[(\d+)\]$/.exec(n.value), alias = input && input[1] + input[2];
      if (options.prefetch !== false && uses.get(n) > 1 && alias && !reserved.has(alias)) {
        reserved.add(alias);
        inputPrelude.push({ argument:input[1], index:Number(input[2]), text:alias + '=' + text });
        names.set(n, alias);
        return alias;
      }
    }

    // Constants, roots and reciprocals.
    else if (n.kind === 'constant') text = n.value;
    else if (n.kind === 'sqrt')     text = '(' + emit(n.args[0]) + ')**.5';
    else if (n.kind === 'inverse')  text = '(' + (n.value === -1 ? '-1' : '1') + '/(' + emit(n.args[0]) + '))';

    // Shared products. An unshared reciprocal is printed as a division.
    else if (n.kind === 'multiply') {
      const unwrap = a=>a.kind === 'group' ? unwrap(a.args[0]) : a;
      const single = a=>uses.get(a) === 1 && (a.kind !== 'group' || single(a.args[0]));                 // used once, also through its groups ?
      const idx    = n.args.findIndex(a=>unwrap(a).kind === 'inverse' && (!reciprocals || single(a)));
      if (idx >= 0) {
        const inv = unwrap(n.args[idx]), numeratorArgs = n.args.filter((_,i)=>i !== idx);
        const negative = (n.value === -1) !== (inv.value === -1);
        text = (negative ? '-' : '') + '(' + (numeratorArgs.map(emit).join('*') || '1') + '/(' + emit(inv.args[0]) + '))';
      } else {
        text = (n.value === -1 ? '-' : '') + '(' + n.args.map(emit).join('*') + ')';
      }
    }

    // Groups and sums.
    else if (n.kind === 'group')                    text = emit(n.args[0]);
    else if (n.kind === 'sum' || n.kind === 'add')  text = emitSum(n.args, n.value === -1);

    // Products. Collect the sign, the numerator and the divisors.
    else if (n.kind === 'product') {
      const negative = n.args[0].kind === 'constant' && Number(n.args[0].value) < 0;
      const factors  = negative ? [...(n.args[0].value === '-1' ? [] : [constant(-Number(n.args[0].value))]), ...n.args.slice(1)] : n.args;
      const divisors = [], numerator = [];
      var finalNegative = negative;
      for (var factor of factors) {
        while (signOnly(factor)) { finalNegative = !finalNegative; factor = factor.args[1]; }
        if (factor.kind === 'inverse' && (!reciprocals || uses.get(factor) === 1)) {
          divisors.push(factor.args[0]);
          if (factor.value === -1) finalNegative = !finalNegative;
        } else numerator.push(factor);
      }
      // A negative sign can be absorbed by an unshared sum with mixed signs.
      const mixedSigns = f=>{
        const signs = f.args.map(a=>a.kind === 'constant' ? Number(a.value) < 0 : a.kind === 'product' && a.args[0].kind === 'constant' && Number(a.args[0].value) < 0);
        return signs.some(Boolean) && signs.some(s=>!s);
      };
      const negateSum = finalNegative && numerator.find(f=>(f.kind === 'sum' || f.kind === 'add') && uses.get(f) === 1 && (numerator.length === 1 || mixedSigns(f)));
      text = (finalNegative && !negateSum ? '-' : '') + '(' + (numerator.map(f=>f === negateSum ? emitSum(f.args, f.value !== -1) : emit(f)).join('*') || '1')
           + (divisors.length ? '/(' + divisors.map(emit).join('*') + ')' : '') + ')';
    } else throw new Error('Unsupported coefficient graph node: ' + n.kind);

    // A group can resolve to an already scheduled definition. Reuse it directly.
    if (n.kind === 'group' && names.has(n.args[0])) return names.get(n.args[0]);

    // Everything that is used more than once gets a name.
    if (uses.get(n) > 1 && n.kind !== 'atom' && n.kind !== 'constant' && !signOnly(n) && (reciprocals || n.kind !== 'inverse')) {
      const name = fresh();
      prelude.push(name + '=' + text);
      names.set(n, name);
      return name;
    }
    return text;
  };
  const expr = outputs.map(emit);

  // Input loads depend on nothing. They are scheduled first, in coordinate order.
  inputPrelude.sort((a,b)=>a.argument < b.argument ? -1 : a.argument > b.argument ? 1 : a.index - b.index);
  return { prelude:inputPrelude.map(x=>x.text).concat(prelude), expr };
}
