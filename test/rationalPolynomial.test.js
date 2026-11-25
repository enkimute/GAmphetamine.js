import emit from '../src/coefficientEmitter';
// Import the module
import rationalPolynomial from '../src/rationalPolynomial';

// Tests
describe('rationalPolynomial', () => {

  /////////////////////////////////////////////////////////////////////////////
  // ADD
  /////////////////////////////////////////////////////////////////////////////

  describe('add', ()=>{
    test('add: same denominator', () => {
      const a = [[[1, 'x'], [2, 'y']], [[[[1, 'z']], 1]]];
      const b = [[[3, 'x'], [4, 'y']], [[[[1, 'z']], 1]]];
      const result = rationalPolynomial.add(a, b);
      expect(result).toEqual([[[4, 'x'], [6, 'y']], [[[[1, 'z']], 1]]]);
    });

    test('add: different denominators', () => {
      const a = [[[1, 'x'], [2, 'y']], [[[[1, 'z']], 1]]];
      const b = [[[3, 'x'], [4, 'y']], [[[[2, 'z']], 1]]];
      const result = rationalPolynomial.add(a, b);
      expect(result).toEqual([[[5, 'x'], [8, 'y']], [[[[2, 'z']], 1]]]);
    });

    test('add: with zero', () => {
      const a = [[[1, 'x'], [2, 'y']], [[[[1, 'z']], 1]]];
      const b = 0;
      const result = rationalPolynomial.add(a, b);
      expect(result).toEqual(a);
    });

    test('add: with negative coefficients', () => {
      const a = [[[-1, 'x'], [2, 'y']], [[[[1, 'z']], 1]]];
      const b = [[[1, 'x'], [-2, 'y']], [[[[1, 'z']], 1]]];
      const result = rationalPolynomial.add(a, b);
      expect(result).toEqual(0);
    });
  });

  /////////////////////////////////////////////////////////////////////////////
  // MUL
  /////////////////////////////////////////////////////////////////////////////

  describe('multiply', () => {
    test('mul: single variable polynomials', () => {
      const a = [[[1, 'x']], []];
      const b = [[[2, 'x']], []];
      const result = rationalPolynomial.mul(a, b);
      expect(result).toEqual([[[2, 'x', 'x']], []]);
    });

    test('mul: multi-variable polynomials', () => {
      const a = [[[1, 'x', 'y'], [2, 'z']], []];
      const b = [[[3, 'x', 'y'], [4, 'z']], []];
      const result = rationalPolynomial.mul(a, b);
      expect(result).toEqual([[[3, 'x', 'x', 'y', 'y'], [10, 'x', 'y', 'z'], [8, 'z', 'z']], []]);
    });

    test('mul: with zero polynomials', () => {
      const a = [[[1, 'x'], [2, 'y'], [3, 'z']], []];
      const b = 0;
      const result = rationalPolynomial.mul(a, b);
      expect(result).toEqual(0);
    });

    test('mul: with negative coefficients', () => {
      const a = [[[-1, 'x'], [2, 'y'], [-3, 'z']], []];
      const b = [[[1, 'x'], [-2, 'y'], [3, 'z']], []];
      const result = rationalPolynomial.mul(a, b);
      expect(result).toEqual([[[-1, 'x', 'x'], [4, 'x', 'y'], [-6, 'x', 'z'], [-4, 'y', 'y'], [12, 'y', 'z'], [-9, 'z', 'z']], []]);
    });

    test('mul: cancels matching sqrt atoms', () => {
      const s = rationalPolynomial.add(rationalPolynomial.mul('x','x'), rationalPolynomial.mul('y','y'));
      const root = rationalPolynomial.sqrt(s);
      expect(rationalPolynomial.mul(root, root)).toEqual(s);
    });

    test('mul: cancels common monomial factors from numerator and denominator sums', () => {
      const a = [[[1, 'x', 'y'], [1, 'x', 'z']], [[[[1, 'w', 'x']], 1]]];
      const result = rationalPolynomial.mul(a, 'k');
      expect(result).toEqual([[[1, 'k', 'y'], [1, 'k', 'z']], [[[[1, 'w']], 1]]]);
    });
  });

  describe('structured roots and powers', () => {
    const R = rationalPolynomial;
    const evaluate = (value, x, y, z) => new Function('x','y','z', 'return ' + R.format(value))(x,y,z);
    const radicand = () => R.mul(R.add(R.mul('x','x'), R.mul('y','y')), R.inv('z'));

    test('root squares and inverse squares recover a rational radicand', () => {
      const q = radicand(), r = R.sqrt(q);
      expect(R.mul(r,r)).toEqual(q);
      expect(R.mul(R.inv(r),R.inv(r))).toEqual(R.inv(q));
    });

    test('separately constructed equivalent roots cancel', () => {
      expect(R.mul(R.sqrt(radicand()), R.inv(R.sqrt(radicand())))).toEqual(1);
      expect(R.mul(R.sqrt(radicand()), R.sqrt(radicand()))).toEqual(radicand());
    });

    test('nested roots retain their definitions', () => {
      const q = radicand(), r = R.sqrt(R.sqrt(q));
      expect(R.format(R.pow(r,4))).toEqual(R.format(q));
    });

    test('root definitions are independent of subsequent input mutation', () => {
      const q = radicand(), expected = R.clone(q), r = R.sqrt(q);
      q[0][0][0] = 99;
      q[1][0][0][0][1] = 'other';
      expect(R.mul(r,r)).toEqual(expected);
    });

    test('root pairs in sums retain their rational denominators', () => {
      const r = R.sqrt(radicand());
      const value = R.mul(R.add(r,'x'), R.add(r,'y'));
      for (const [x,y,z] of [[2,3,4],[-2,3,5],[0,4,2]]) {
        const root = Math.sqrt((x*x+y*y)/z);
        expect(evaluate(value,x,y,z)).toBeCloseTo((root+x)*(root+y), 12);
      }
    });

    test('roots of quotients retain the principal real branch', () => {
      const root = R.sqrt(R.mul('x',R.inv('y')));
      expect(evaluate(root,-8,-2)).toEqual(2);
      expect(evaluate(root,-8,2)).toBeNaN();
      expect(evaluate(R.sqrt(R.pow('x',2)),-3)).toEqual(3);
    });

    test('negated powers render correctly inside nested expressions', () => {
      expect(evaluate(R.neg(R.sqrt('x')),4)).toEqual(-2);
      expect(evaluate(R.sqrt(R.neg(R.sqrt('x'))),4)).toBeNaN();
      expect(evaluate(R.pow(R.neg(R.sqrt('x')),2),4)).toEqual(4);
    });

    test.each([-5,-2,0,1,2,5,12])('integer root power %s evaluates correctly', exponent => {
      const q = radicand(), value = R.pow(R.sqrt(q),exponent);
      expect(evaluate(value,3,4,4)).toBeCloseTo(Math.sqrt(25/4) ** exponent, 9);
    });

    test('large polynomial powers remain grouped', () => {
      const q = R.add(R.add('x','y'),'z');
      const value = R.pow(q,64);
      expect(R.format(value)).toContain('(x+y+z)**64');
      expect(R.mul(value,R.inv(R.pow(q,64)))).toEqual(1);
    });

    test('large powers of rational expressions do not expand either side', () => {
      const q = R.mul(R.add('x','y'), R.inv(R.add('y','z')));
      const value = R.pow(q,64), text = R.format(value);
      expect(text.length).toBeLessThan(80);
      expect(text).toContain('**64');
      expect(R.mul(value,R.inv(R.pow(q,64)))).toEqual(1);
      expect(evaluate(value,1,2,1)).toEqual(1);
    });

    test('integer powers validate exponents and support bigint constants', () => {
      expect(()=>R.pow('x',0.5)).toThrow(RangeError);
      expect(()=>R.pow('x',Infinity)).toThrow(RangeError);
      expect(R.pow(2n,4)).toEqual([[[16n]], []]);
    });

    test('CSE lowers roots without mutating reusable coefficient expressions', () => {
      const q = R.add(R.sqrt(radicand()), R.sqrt(R.add('x','z')));
      const before = R.clone(q);
      const first = emit([q]);
      expect(q).toEqual(before);
      expect(emit([q])).toEqual(first);
    });

    test('mixed rational roots agree numerically across signed inputs', () => {
      const x2 = R.mul('x','x'), y2 = R.mul('y','y');
      const a = R.sqrt(R.mul(R.add(x2,1), R.inv(R.add(y2,2))));
      const b = R.sqrt(R.mul(R.add(y2,3), R.inv(R.add(x2,4))));
      const expressions = [R.mul(R.add(a,b),R.add(a,b)), R.inv(R.mul(a,b)), R.mul(R.pow(a,3),R.pow(b,-2))];
      for (let x = -3; x <= 3; x++) for (let y = -2; y <= 2; y++) {
        const av = Math.sqrt((x*x+1)/(y*y+2)), bv = Math.sqrt((y*y+3)/(x*x+4));
        const expected = [(av+bv)**2, 1/(av*bv), av**3/bv**2];
        expressions.forEach((e,i)=>expect(evaluate(e,x,y)).toBeCloseTo(expected[i],10));
      }
    });

    test('roots with more than eight radicand terms still cancel', () => {
      const q = Array.from({length:12}, (_,i)=>'x'+i).reduce((s,x)=>R.add(s,R.mul(x,x)),0);
      expect(R.mul(R.sqrt(q),R.sqrt(q))).toEqual(q);
    });

    test('coefficient contexts restore correctly after nested calls and exceptions', () => {
      R.withContext(()=>{
        const q = radicand(), first = R.sqrt(q);
        expect(()=>R.withContext(()=>{ R.sqrt(q); throw new Error('test'); })).toThrow('test');
        expect(R.sqrt(q)[0][0][1]).toBe(first[0][0][1]);
      });
    });
  });

  /////////////////////////////////////////////////////////////////////////////
  // INV
  /////////////////////////////////////////////////////////////////////////////

  describe('inverse', () => {
    test('inv: single variable polynomial', () => {
      const a = [[[1, 'x']], []];
      const result = rationalPolynomial.inv(a);
      expect(result).toEqual([[[1]], [[[[1, 'x']], 1]]]);
    });

    test('inv: multi-variable polynomial', () => {
      const a = [[[1, 'x', 'y'], [2, 'z']], []];
      const result = rationalPolynomial.inv(a);
      expect(result).toEqual([[[1]], [[[[1, 'x', 'y'], [2, 'z']], 1]]]);
    });

    test('inv: with negative coefficients', () => {
      const a = [[[-1, 'x'], [2, 'y'], [-3, 'z']], []];
      const result = rationalPolynomial.inv(a);
      expect(result).toEqual([[[1]], [[[[-1, 'x'], [2, 'y'], [-3, 'z']], 1]]]);
    });

    test('inv: polynomial times its own inverse equals one A', () => {
      const a = [[[1, 'x']], []];
      const invA = rationalPolynomial.inv(a);
      const result = rationalPolynomial.mul(a, invA);
      expect(result).toEqual(1);
    });

    test('inv: polynomial times its own inverse equals one B', () => {
      const a = [[[1, 'x','x'],[2, 'x', 'y'], [3, 'y', 'y', 'y']], []];
      const invA = rationalPolynomial.inv(a);
      const result = rationalPolynomial.mul(a, invA);
      expect(result).toEqual(1);
    });

    for (var batch=0; batch<30; batch++) {
      let sum = 0;
      for (var i=0, l=Math.random()*8|0+1; i<l; ++i) {
          const factor = ['a','b','c','d','e'][Math.random()*5|0];
          sum = rationalPolynomial.mul( rationalPolynomial.mul(Math.random()*4|0+1,factor), rationalPolynomial.add(sum, factor));
      }
      test('inv: polynomial times its own inverse - random batch ['+rationalPolynomial.format(sum, false)+']', () => {
          const invSum = rationalPolynomial.inv(sum);
          const result = rationalPolynomial.mul(sum, invSum);
          expect(result).toEqual(1);
      })
    }
  });  

  /////////////////////////////////////////////////////////////////////////////
  // CONSTRAINTS
  /////////////////////////////////////////////////////////////////////////////

  describe('constraints', ()=>{

    const R = rationalPolynomial, sq = v=>R.mul(v,v);
    const reduce = (x,condition)=>R.format(R.reduceByRules([x], R.constraintRules([condition]))[0]);

    test('a unit condition replaces partial and complete sums of squares.', ()=>{
      const condition = R.add(R.add(R.add(sq('x'), sq('y')), sq('z')), -1);
      expect(reduce(R.add(R.add(sq('x'), sq('y')), sq('z')), condition)).toEqual(1);
      expect(reduce(R.add(sq('y'), sq('z')), condition)).toEqual('1-x*x');
    });

    test('a common factor of the sum also divides its constant.', ()=>{
      // 2x² + 2y² + 2z² - 1 = 0, so x² + y² + z² = 1/2
      const condition = R.add(R.add(R.add(R.mul(2,sq('x')), R.mul(2,sq('y'))), R.mul(2,sq('z'))), -1);
      expect(reduce(R.add(R.add(sq('x'), sq('y')), sq('z')), condition)).toEqual('0.5');
      expect(reduce(R.add(sq('y'), sq('z')), condition)).toEqual('0.5-x*x');
      // also when the condition is written with the opposite sign.
      expect(reduce(R.add(sq('y'), sq('z')), R.neg(condition))).toEqual('0.5-x*x');
    });

    test('proof rules decide if a coefficient follows from the conditions.', ()=>{
      // x² + y² - 1 = 0 and xw - yz = 0
      const unit  = R.add(R.add(sq('x'), sq('y')), -1), study = R.add(R.mul('x','w'), R.neg(R.mul('y','z')));
      const rules = R.proofRules([unit, study]);
      expect(rules.length).toEqual(2);
      // (x² + y²)² - 1 and w*unit + x*study follow, x² - y² does not.
      expect(R.vanishes([R.add(R.mul(R.add(sq('x'), sq('y')), R.add(sq('x'), sq('y'))), -1)], rules)).toBe(true);
      expect(R.vanishes([R.add(R.mul('w',unit), R.mul('x',study)), 0], rules)).toBe(true);
      expect(R.vanishes([R.add(sq('x'), R.neg(sq('y')))], rules)).toBe(false);
      expect(R.vanishes([1], rules)).toBe(false);
      expect(R.vanishes([unit], [])).toBe(false);
    });
  });
});
