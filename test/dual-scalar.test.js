import GAmphetamine from '../src/GAmphetamine';

// https://github.com/enkimute/GAmphetamine.js/issues/2
// Scalar results are returned as primitive numbers, but the dual of a pseudoscalar is a scalar.
// Returning it as a primitive made a third dual() throw, because numbers have no .dual().
describe('dual of a pseudoscalar stays a scalar element', () => {

  for (const sig of ['+++', '3DPGA', '2DPGA']) {
    test(`${sig}: dual can be applied repeatedly`, () => {
      const A = GAmphetamine(sig);
      const first = A.scalar(1).dual();
      const second = first.dual();
      expect(second).toBeInstanceOf(A.scalar(0).constructor);
      expect(+second).toBe(1);
      const third = second.dual();
      expect([...third]).toEqual([...first]);
      expect(+third.dual()).toBe(1);
    });

    test(`${sig}: undual can be applied repeatedly`, () => {
      const A = GAmphetamine(sig);
      const second = A.scalar(1).undual().undual();
      expect(second).toBeInstanceOf(A.scalar(0).constructor);
      expect(+second).toBe(1);
      expect(() => second.undual()).not.toThrow();
    });
  }

  test('dual results that are not scalars are unchanged', () => {
    const A = GAmphetamine('+++');
    const t = A.scalar(3).dual();
    expect(t.constructor.name).toBe('trivector');
    expect([...t]).toEqual([3]);
    expect(A.vector(1, 0, 0).dual().constructor.name).toBe('bivector');
  });

});
