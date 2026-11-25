// Import the module
import polynomial from '../src/polynomial';
import emit from '../src/coefficientEmitter';

const clone = (x) => JSON.parse(JSON.stringify(x));

const collectVars = (expr, vars = new Set()) => {
  const visitPoly = (poly) => {
    if (!(poly instanceof Array)) return;
    for (const term of poly) for (let i = 1; i < term.length; i++) {
      if (term[i] instanceof Array) visitPoly(term[i]);
      else if (typeof term[i] === 'string') vars.add(term[i]);
    }
  };
  expr.forEach(visitPoly);
  return [...vars];
};

const makeEnv = (vars, seed) => Object.fromEntries(vars.map((v, i) => {
  const n = ((seed + 3) * (i + 5) * 37) % 23;
  return [v, (n - 11) / 3 || 0.5];
}));

const evalPoly = (poly, env) => {
  if (poly === 0) return 0;
  return poly.reduce((sum, term) => {
    let value = term[0];
    for (let i = 1; i < term.length; i++) value *= term[i] instanceof Array ? evalPoly(term[i], env) : env[term[i]];
    return sum + value;
  }, 0);
};

const opCounts = code => ({muls:(code.match(/(?<!\*)\*(?!\*)/g)||[]).length,adds:(code.match(/[+-]/g)||[]).length});
const expectEquivalentCSE = ({expr,seeds=[0,1,2,3]}) => {
  const original = clone(expr), {prelude,expr:out} = emit(expr.map(p=>[p,[]]));
  const vars = collectVars(original);
  for (const seed of seeds) {
    const env = makeEnv(vars,seed);
    const actual = Function(...vars,(prelude.length?'const '+prelude.join(',')+';':'')+'return ['+out.join(',')+'];')(...vars.map(v=>env[v]));
    actual.forEach((value,i)=>expect(value).toBeCloseTo(evalPoly(original[i],env),10));
  }
  expect(expr).toEqual(original);
  return {originalCounts:opCounts(original.map(p=>polynomial.format(p)).join(';')),optimizedCounts:opCounts(prelude.join(';')+';'+out.join(';'))};
};

// Tests
describe('polynomial', () => {

  /////////////////////////////////////////////////////////////////////////////
  // COMPARE
  /////////////////////////////////////////////////////////////////////////////
  
  describe('comparison', ()=>{
    test('compare: equal polynomials', () => {
      const a = [[1, 'x'], [2, 'y'], [3, 'z']];
      const b = [[1, 'x'], [2, 'y'], [3, 'z']];
      const result = polynomial.compare(a, b);
      expect(result).toEqual(0);
    });

    test('compare: a < b', () => {
      const a = [[1, 'x'], [2, 'y'], [3, 'z']];
      const b = [[1, 'x'], [2, 'y'], [4, 'z']];
      const result = polynomial.compare(a, b);
      expect(result).toEqual(-1);
    });

    test('compare: a > b', () => {
      const a = [[1, 'x'], [2, 'y'], [4, 'z']];
      const b = [[1, 'x'], [2, 'y'], [3, 'z']];
      const result = polynomial.compare(a, b);
      expect(result).toEqual(1);
    });

    test('compare: with undefined b', () => {
      const a = [[1, 'x'], [2, 'y'], [3, 'z']];
      const b = undefined;
      const result = polynomial.compare(a, b);
      expect(result).toEqual(-1);
    });

    test('compare: with undefined a', () => {
      const a = undefined;
      const b = [[1, 'x'], [2, 'y'], [3, 'z']];
      const result = polynomial.compare(a, b);
      expect(result).toEqual(1);
    });

    test('compare: with both undefined', () => {
      const a = undefined;
      const b = undefined;
      const result = polynomial.compare(a, b);
      expect(result).toEqual(1);
    });
  });

  /////////////////////////////////////////////////////////////////////////////
  // ADD
  /////////////////////////////////////////////////////////////////////////////
  
  describe('addition', ()=>{
    test('add: single variable polynomials', () => {
      const a = [[1, 'x']];
      const b = [[2, 'x']];
      const result = polynomial.add(a, b);
      expect(result).toEqual([[3, 'x']]);
    });

    test('add: multi-variable polynomials', () => {
      const a = [[1, 'x', 'y'], [2, 'z']];
      const b = [[3, 'x', 'y'], [4, 'z']];
      const result = polynomial.add(a, b);
      expect(result).toEqual([[4, 'x', 'y'], [6, 'z']]);
    });

    test('add: maintaining sort order', () => {
      const a = [[1, 'x'], [2, 'y'], [3, 'z']];
      const b = [[4, 'x'], [5, 'y'], [6, 'z']];
      const result = polynomial.add(a, b);
      expect(result).toEqual([[5, 'x'], [7, 'y'], [9, 'z']]);
    });

    test('add: with zero polynomials', () => {
      const a = [[1, 'x'], [2, 'y'], [3, 'z']];
      const b = 0;
      const result = polynomial.add(a, b);
      expect(result).toEqual(a);
    });

    test('add: with negative coefficients', () => {
      const a = [[1, 'x'], [-2, 'y'], [3, 'z']];
      const b = [[-1, 'x'], [2, 'y'], [-3, 'z']];
      const result = polynomial.add(a, b);
      expect(result).toEqual(0);
    });
  });

  /////////////////////////////////////////////////////////////////////////////
  // MUL
  /////////////////////////////////////////////////////////////////////////////

  describe('multiply', ()=>{
    test('mul: single variable polynomials', () => {
      const a = [[1, 'x']];
      const b = [[2, 'x']];
      const result = polynomial.mul(a, b);
      expect(result).toEqual([[2, 'x', 'x']]);
    });

    test('mul: multi-variable polynomials', () => {
      const a = [[1, 'x', 'y'], [2, 'z']];
      const b = [[3, 'x', 'y'], [4, 'z']];
      const result = polynomial.mul(a, b);
      expect(result).toEqual([[3, 'x', 'x', 'y', 'y'], [10, 'x', 'y', 'z'], [8, 'z', 'z']]);
    });

    test('mul: with zero polynomials', () => {
      const a = [[1, 'x'], [2, 'y'], [3, 'z']];
      const b = 0;
      const result = polynomial.mul(a, b);
      expect(result).toEqual(0);
    });

    test('mul: with negative coefficients', () => {
      const a = [[1, 'x'], [-2, 'y'], [3, 'z']];
      const b = [[-1, 'x'], [2, 'y'], [-3, 'z']];
      const result = polynomial.mul(a, b);
      expect(result).toEqual([[-1, 'x', 'x'], [4, 'x', 'y'], [-6, 'x', 'z'],[-4, 'y', 'y'], [12, 'y', 'z'], [-9, 'z', 'z']]);
    });
  });

  /////////////////////////////////////////////////////////////////////////////
  // NEG
  /////////////////////////////////////////////////////////////////////////////

  describe('negation', ()=>{
    test('neg: single variable polynomial', () => {
      const a = [[1, 'x']];
      const result = polynomial.neg(a);
      expect(result).toEqual([[-1, 'x']]);
    });

    test('neg: multi-variable polynomial', () => {
      const a = [[1, 'x', 'y'], [2, 'z']];
      const result = polynomial.neg(a);
      expect(result).toEqual([[-1, 'x', 'y'], [-2, 'z']]);
    });

    test('neg: with zero polynomial', () => {
      const a = 0;
      const result = polynomial.neg(a);
      expect(result).toEqual(0);
    });

    test('neg: with negative coefficients', () => {
      const a = [[-1, 'x'], [2, 'y'], [-3, 'z']];
      const result = polynomial.neg(a);
      expect(result).toEqual([[1, 'x'], [-2, 'y'], [3, 'z']]);
    });
  });

  /////////////////////////////////////////////////////////////////////////////
  // CSE
  /////////////////////////////////////////////////////////////////////////////

  describe('common subexpression elimination', ()=>{
    test('cse harness: validates equivalence and non-regression for representative fixtures', () => {
      const fixtures = [
        {
          expr: [[[2, 'x', 'x'], [3, 'x', 'x', 'y']], [[3, 'x', 'x'], [2, 'y', 'y']]],
          max: { muls: 7, adds: 2 }
        },
        {
          expr: [[[2, 'x', 'x', 'y'], [1, 'x', 'x', 'y', 'y']], [[3, 'x', 'x', 'y', 'y']]],
          max: { muls: 6, adds: 1 }
        },
        {
          expr: [[
            [ 1, 'b0', 'c1', 'd2'], [-1, 'b0', 'c2', 'd1'],
            [-1, 'b1', 'c0', 'd2'], [ 1, 'b1', 'c2', 'd0'],
            [ 1, 'b2', 'c0', 'd1'], [-1, 'b2', 'c1', 'd0'],
            [-1, 'a0', 'c1', 'd2'], [ 1, 'a0', 'c2', 'd1'],
            [ 1, 'a1', 'c0', 'd2'], [-1, 'a1', 'c2', 'd0'],
            [-1, 'a2', 'c0', 'd1'], [ 1, 'a2', 'c1', 'd0'],
            [ 1, 'a0', 'b1', 'd2'], [-1, 'a0', 'b2', 'd1'],
            [-1, 'a1', 'b0', 'd2'], [ 1, 'a1', 'b2', 'd0'],
            [ 1, 'a2', 'b0', 'd1'], [-1, 'a2', 'b1', 'd0'],
            [-1, 'a0', 'b1', 'c2'], [ 1, 'a0', 'b2', 'c1'],
            [ 1, 'a1', 'b0', 'c2'], [-1, 'a1', 'b2', 'c0'],
            [-1, 'a2', 'b0', 'c1'], [ 1, 'a2', 'b1', 'c0'],
          ]],
          max: { muls: 21, adds: 20 }
        }
      ];

      for (const fixture of fixtures) {
        const { originalCounts, optimizedCounts } = expectEquivalentCSE(fixture);
        expect(optimizedCounts.muls).toBeLessThanOrEqual(fixture.max.muls);
        expect(optimizedCounts.adds).toBeLessThanOrEqual(fixture.max.adds);
        expect(optimizedCounts.muls).toBeLessThanOrEqual(originalCounts.muls);
      }
    });
  });
});
