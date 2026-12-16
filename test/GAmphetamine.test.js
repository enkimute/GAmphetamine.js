// Import the module
import GAmphetamine from '../src/GAmphetamine';

// Tests
describe('GAmphetamine', () => {

  test('numeric shifts select the eight corners and joins broadcast over planes', ()=>{
    const distances = GAmphetamine('3DPGA', ()=>{
      const points = Array.from({length:8},(_,i)=>!(1e0 + [1e1,1e2,1e3]*([i&1,(i>>1)&1,(i>>2)&1]-0.5)));
      return points & [1e1,1e2,1e3];
    });
    expect(distances).toEqual(Array.from({length:8},(_,i)=>[0,1,2].map(j=>(i & (1<<j)) ? 0.5 : -0.5)));
    expect(GAmphetamine('3DPGA', ()=>[3<<2,-8>>1])).toEqual([12,-4]);
  });

  test('extensor inversion compares pivots to their original row scales', () => {
    const E = GAmphetamine(2, {baseType: Float64Array});
    const map = fn => E.extensor(fn, E.vector, E.vector);
    const swapped = map(v => E.vector(1e-13 * v[1], v[0]));
    expect(swapped.inverse().matrix()).toEqual([[0, 1], [1e13, 0]]);
    const nearDependent = map(v => E.vector(v[0] + v[1], v[0] + (1 + 1e-14) * v[1]));
    expect(() => nearDependent.inverse()).toThrow(/singular/);
  });

  const opCounts = src => {
    const m = src.match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:(\d+)\s*divs\s*\/\s*)?(\d+)\s*adds/);
    return [Number(m[1]), Number(m[2]||0), Number(m[3])];
  };

  const expectBudget = (actual, budget) => actual.forEach((count,i)=>expect(count).toBeLessThanOrEqual(budget[i]));
  const sourceFunction = source => Function('classes', 'return ('+source+')')(new Proxy({}, {get:()=>Array}));
  // Reference formulas specify arithmetic and output ordering, independently of
  // the compiler's choice of temporary names and instruction order.
  const expectEquivalentSource = (source, reference) => {
    expectBudget(opCounts(source), opCounts(reference));
    const actual = sourceFunction(source), expected = sourceFunction(reference);
    for (let seed=1; seed<=12; ++seed) {
      const args = Array.from({length:actual.length},(_,i)=>Array.from({length:8},(_,j)=>Math.sin(seed*7+i*3+j)*3));
      const result = actual(...args), target = expected(...args);
      expect(result.length).toBe(target.length);
      result.forEach((value,i)=>expect(value).toBeCloseTo(target[i],10));
    }
  };

  /////////////////////////////////////////////////////////////////////////////
  // CONSTRUCTING - NATURAL BASIS
  /////////////////////////////////////////////////////////////////////////////
  describe('natural basis.', ()=>{ 

    test('ℝ₀', ()=>{
       const R0 = GAmphetamine();
       expect(R0.options.basis).toEqual(["1"]);
     });  

     test('ℝ₁', ()=>{
        const R1 = GAmphetamine(1);
        expect(R1.options.basis).toEqual(["1","e1"]);
      });  

      test('ℝ₂', ()=>{
        const R2 = GAmphetamine(2);
        expect(R2.options.basis).toEqual(["1","e1","e2","e12"]);
      });  

      test('ℝ₃', ()=>{
        const R3 = GAmphetamine(3);
        expect(R3.options.basis).toEqual(['1', 'e1', 'e2', 'e3', 'e12', 'e13', 'e23', 'e123']);
      });  

      test('ℝ₄', ()=>{
        const R4 = GAmphetamine(4);
        expect(R4.options.basis).toEqual(['1', 'e1', 'e2', 'e3', 'e4', 'e12', 'e13', 'e14', 'e23', 'e24', 'e34', 'e123', 'e124', 'e134', 'e234', 'e1234']);
      });  

      test('ℝ₅', ()=>{
        const R5 = GAmphetamine(5);
        expect(R5.options.basis).toEqual(['1', 'e1', 'e2', 'e3', 'e4', 'e5', 'e12', 'e13', 'e14', 'e15', 'e23', 'e24', 'e25', 'e34', 'e35', 'e45', 'e123', 'e124', 'e125', 'e134', 'e135', 'e145', 'e234', 'e235', 'e245', 'e345', 'e1234', 'e1235', 'e1245', 'e1345', 'e2345', 'e12345']);
      });  

      test('ℝ₆', ()=>{
        const R6 = GAmphetamine(6);
        expect(R6.options.basis).toEqual(['1', 'e1', 'e2', 'e3', 'e4', 'e5', 'e6', 'e12', 'e13', 'e14', 'e15', 'e16', 'e23', 'e24', 'e25', 'e26', 'e34', 'e35', 'e36', 'e45', 'e46', 'e56', 'e123', 'e124', 'e125', 'e126', 'e134', 'e135', 'e136', 'e145', 'e146', 'e156', 'e234', 'e235', 'e236', 'e245', 'e246', 'e256', 'e345', 'e346', 'e356', 'e456', 'e1234', 'e1235', 'e1236', 'e1245', 'e1246', 'e1256', 'e1345', 'e1346', 'e1356', 'e1456', 'e2345', 'e2346', 'e2356', 'e2456', 'e3456', 'e12345', 'e12346', 'e12356', 'e12456', 'e13456', 'e23456', 'e123456']);
      });  
      
  });

  /////////////////////////////////////////////////////////////////////////////
  // CONSTRUCTING - ALGEBRA SPECIFIC BASIS
  /////////////////////////////////////////////////////////////////////////////

  describe('algebra specific basis.', ()=>{ 

    test('2DPGA', ()=>{
       const R = GAmphetamine("2DPGA");
       expect(R.options.basis).toEqual(['1', 'e1', 'e2', 'e0', 'e20', 'e01', 'e12', 'e012']);
    });  

    test('3DPGA', ()=>{
      const R = GAmphetamine("3DPGA");
      expect(R.options.basis).toEqual(['1', 'e1', 'e2', 'e3', 'e0', 'e01', 'e02', 'e03', 'e12', 'e31', 'e23', 'e032', 'e013', 'e021', 'e123', 'e0123']);
    });  

    test('STAP', ()=>{
      const R = GAmphetamine("STAP");
      expect(R.options.basis).toEqual(['1', 'e0', 'e1', 'e2', 'e3', 'e4', 'e01', 'e02', 'e03', 'e40', 'e12', 'e31', 'e23', 'e41', 'e42', 'e43', 'e234', 'e314', 'e124', 'e123', 'e014', 'e024', 'e034', 'e032', 'e013', 'e021', 'e0324', 'e0134', 'e0214', 'e0123', 'e1234', 'e01234']);
    });  
      
  });

  /////////////////////////////////////////////////////////////////////////////
  // DEGENERATE DUALS
  /////////////////////////////////////////////////////////////////////////////

  describe('degenerate duals', ()=>{ 

    test('2DPGA', ()=>{
      const R = GAmphetamine("2DPGA");
      expect(R.options.basis).toEqual(['1', 'e1', 'e2', 'e0', 'e20', 'e01', 'e12', 'e012']);
      expect(R.options.dualBasis).toEqual([[1,7],[1,4],[1,5],[1,6],[1,1],[1,2],[1,3],[1,0]]);
    });  

    test('ℝ₃₀₁', ()=>{
      const R = GAmphetamine(3,0,1);
      expect(R.options.basis).toEqual(["1","e0","e1","e2","e3","e01","e02","e03","e12","e13","e23","e012","e013","e023","e123","e0123"]);
      expect(R.options.dualBasis).toEqual([[1,15],[-1,14],[1,13],[-1,12],[1,11],[1,10],[-1,9],[1,8],[1,7],[-1,6],[1,5],[-1,4],[1,3],[-1,2],[1,1],[1,0]]);
    });  

    test('3DPGA', ()=>{
      const R = GAmphetamine("3DPGA");
      expect(R.options.basis).toEqual(['1', 'e1', 'e2', 'e3', 'e0', 'e01', 'e02', 'e03', 'e12', 'e31', 'e23', 'e032', 'e013', 'e021', 'e123', 'e0123']);
      expect(R.options.dualBasis).toEqual([[1,15],[-1,11],[-1,12],[-1,13],[-1,14],[1,10],[1,9],[1,8],[1,7],[1,6],[1,5],[1,1],[1,2],[1,3],[1,4],[1,0]]);
    });  

  });

  /////////////////////////////////////////////////////////////////////////////
  // startIndex
  /////////////////////////////////////////////////////////////////////////////

  describe('Construction - startIndex.', ()=>{ 
    
    test('index 1',()=>{
       const sig = GAmphetamine(1,()=>Element.options.basis);
       expect(sig).toEqual(["1","e1"]); 
    })

    test('index 0',()=>{
        const sig = GAmphetamine(1,{startIndex:0},()=>Element.options.basis);
        expect(sig).toEqual(["1","e0"]); 
     })

  })

  /////////////////////////////////////////////////////////////////////////////
  // METRIC SIGNATURES, STRINGS, OPTIONS
  /////////////////////////////////////////////////////////////////////////////

  describe('Construction - metrics.', ()=>{ 
    
    test('signature 1,1,1',()=>{
       const sig = GAmphetamine(1,1,1,()=>Element.options.metric);
       expect(sig).toEqual([0,1,-1]) 
    })

    test('signature "0+-"',()=>{
        const sig = GAmphetamine("0+-",()=>Element.options.metric);
        expect(sig).toEqual([0,1,-1]) 
     })

     test('signature "-+0"',()=>{
        const sig = GAmphetamine("-+0",()=>Element.options.metric);
        expect(sig).toEqual([-1,1,0]) 
     })

     test('signature interleaved 1,{},1,{},1',()=>{
      const sig = GAmphetamine(1,{},1,{},1,()=>Element.options.metric);
      expect(sig).toEqual([0,1,-1]) 
     })

     test('metric [0.5,-0.5,0]',()=>{
        const sig = GAmphetamine({metric:[0.5,-0.5,0]},()=>Element.options.metric);
        expect(sig).toEqual([0.5,-0.5,0]) 
     })

     test('{p:1, q:1, r:1}',()=>{
        const sig = GAmphetamine({p:1, q:1, r:1},()=>Element.options.metric);
        expect(sig).toEqual([0,1,-1]) 
     })
     
  });

  /////////////////////////////////////////////////////////////////////////////
  // CUSTOM BASIS ORDER AND PERMUTATIONS
  /////////////////////////////////////////////////////////////////////////////

  describe('Custom basis order.', ()=>{ 

    test('swap in grade', ()=>{
       const A = GAmphetamine(2, {basis:["1", "e2", "e1", "e12"]});
       const R = A.inline(()=>1 + 2e1 + 3e2 + 4e12)();
       expect(R).toEqual(A.multivector(1, 3, 2, 4));
    })

    test('swap in grade + blade permutation', ()=>{
      const A = GAmphetamine(2, {basis:["1", "e2", "e1", "e21"]});
      const R = A.inline(()=>1 + 2e1 + 3e2 + 4e12)();
      expect(R).toEqual(A.multivector(1, 3, 2, -4));
    })
   
    test('full custom layout via types', ()=>{
      const A = GAmphetamine(2, {types:[{name:'scalar',layout:["1"]}, {name:'multivector', layout:["1","e12","e2","e1"]}]});
      const R = A.inline(()=>1 + 2e1 + 3e2 + 4e12)();
      expect(R).toEqual(A.multivector(1, 4, 3, 2));
    })

  });

  /////////////////////////////////////////////////////////////////////////////
  // COMPILING ALL DEFAULT FUNCTIONS
  /////////////////////////////////////////////////////////////////////////////

  describe('Precompile all functions.', ()=>{ 

    test('ℝ₀', ()=>{
      const R0 = GAmphetamine({precompile:true});
      expect(R0.options.basis).toEqual(["1"]);
    });  

    test('ℝ₁', ()=>{
      const R1 = GAmphetamine(1,{precompile:true});
      expect(R1.options.basis).toEqual(["1","e1"]);
    });  

    test('ℝ₂', ()=>{
      const R2 = GAmphetamine(2,{precompile:true});
      expect(R2.options.basis).toEqual(["1","e1","e2","e12"]);
    });  

    test('ℝ₃', ()=>{
      const R3 = GAmphetamine(3,{precompile:true});
      expect(R3.options.basis.length).toEqual(2**3);
    });  

    test('ℝ₄', ()=>{
      const R4 = GAmphetamine(4,{precompile:true});
      expect(R4.options.basis.length).toEqual(2**4);
    });  

    test('ℝ₃₀₁', ()=>{
      const R301 = GAmphetamine(3,0,1,{precompile:true});
      expect(R301.options.basis.length).toEqual(2**4);
    });  

    test('3DPGA', ()=>{
      const R301 = GAmphetamine("3DPGA",{precompile:true});
      expect(R301.options.basis.length).toEqual(2**4);
    });  
      
  });

  /////////////////////////////////////////////////////////////////////////////
  // FORMATTED OUTPUTS
  /////////////////////////////////////////////////////////////////////////////

  describe('toString', ()=>{ 
    
    test('supports printPrecision',()=>{
      const result = GAmphetamine("3DPGA", {printPrecision:5}, ()=>1.12345678e1 + '');      
      expect(result).toEqual("1.12346 e₁");
    });

    test('supports printFormat latex',()=>{
      const result = GAmphetamine("3DPGA", {printFormat:"latex"}, ()=>1.12345678e1 + '');      
      expect(result).toEqual("1.123\\mathbf e_{1}");
    });

    test.each([
      ['first', ['1','e2','e1'], [1,0,0], '1 + 2 e₂ + 3 e₁', '1 + 2\\mathbf e_{2} + 3\\mathbf e_{1}'],
      ['middle', ['e2','1','e1'], [0,-1,0], '2 e₂ - 1 + 3 e₁', '2\\mathbf e_{2} - 1 + 3\\mathbf e_{1}'],
      ['last', ['e2','e1','1'], [0,0,1], '2 e₂ + 3 e₁ + 1', '2\\mathbf e_{2} + 3\\mathbf e_{1} + 1'],
    ])('prints fixed coefficients in the %s layout position', (_, layout, fixed, plain, latex)=>{
      for (const [printFormat, expected] of [['console', plain], ['latex', latex]]) {
        const A = GAmphetamine(2, {printFormat, extraTypes:[{name:'custom', layout, fixed}]});
        expect(String(A.custom(2,3))).toEqual(expected);
      }
    });

    test('prints implicit coefficients of PGA points, translations, and origins', ()=>{
      const A = GAmphetamine("3DPGA");
      expect(String(A.point(2,3,4))).toEqual('2 e₀₃₂ + 3 e₀₁₃ + 4 e₀₂₁ + 1 e₁₂₃');
      expect(String(A.translation(2,3,4))).toEqual('2 e₀₁ + 3 e₀₂ + 4 e₀₃ + 1');
      expect(String(A.origin())).toEqual('1 e₁₂₃');
    });

  });

  /////////////////////////////////////////////////////////////////////////////
  // CUSTOM OPERATORS
  /////////////////////////////////////////////////////////////////////////////

  describe('custom operators', ()=>{

    test('custom operators at construction', ()=>{
      const A = GAmphetamine( "3DPGA", { methods : ({add,gp})=>({ dcp:(a,b)=>gp(add(a,b),[2])} )});
      const R = A.inline(()=>1e1.dcp(1e2))();
      expect(R).toEqual(A.evector(2, 2, 0));
    })

    test('runtime adding of operators', ()=>{
      const A = GAmphetamine("3DPGA");
      const R = A.inline(()=>{
        Element.addMethod( (a,b)=>(a+b)*2, 'dcp' );
        return 1e1.dcp(1e2);
      })();
      expect(R).toEqual(A.evector(2, 2, 0));
    });

    test('runtime binary operator', ()=>{
      const R = GAmphetamine( "3DPGA", ()=>{
        const commutator = (a,b)=> 0.5 * (a*b - b*a);
        const func = Element.compile(commutator, [Element.bivector(), Element.bivector()]);
        return func.toString();
      });
      expectEquivalentSource(R, 'function commutator_bivector_bivector (a,b,res=new classes.bivector()) {\n  // a0 e₂₃ + a1 e₃₁ + a2 e₁₂ + a3 e₀₁ + a4 e₀₂ + a5 e₀₃\n  // b0 e₂₃ + b1 e₃₁ + b2 e₁₂ + b3 e₀₁ + b4 e₀₂ + b5 e₀₃\n  // -> r0 e₂₃ + r1 e₃₁ + r2 e₁₂ + r3 e₀₁ + r4 e₀₂ + r5 e₀₃\n  // 18 muls / 0 divs / 12 adds\n  const a3=a[3],a4=a[4],a5=a[5],a2=a[2],a1=a[1],a0=a[0],b3=b[3],b4=b[4],b5=b[5],b2=b[2],b1=b[1],b0=b[0];\n  res[0]=a2*b1-a1*b2;\n  res[1]=a0*b2-a2*b0;\n  res[2]=a1*b0-a0*b1;\n  res[3]=a2*b4+a5*b1-a1*b5-a4*b2;\n  res[4]=a0*b5+a3*b2-a2*b3-a5*b0;\n  res[5]=a1*b3+a4*b0-a0*b4-a3*b1;\n  return res;\n}')
    })

    test('runtime unary operator', ()=>{
      const R = GAmphetamine( "3DPGA", ()=>{
        const commutator = (a)=> 0.5 * (a*a.dual() - a.dual()*a);
        const func = Element.compile(commutator, [Element.bivector()]);
        return func.toString();
      });
      expectEquivalentSource(R, 'function commutator_bivector (a,res=new classes.ebivector()) {\n  // a0 e₂₃ + a1 e₃₁ + a2 e₁₂ + a3 e₀₁ + a4 e₀₂ + a5 e₀₃\n  // -> r0 e₂₃ + r1 e₃₁ + r2 e₁₂\n  // 6 muls / 0 divs / 3 adds\n  const a3=a[3],a4=a[4],a5=a[5],a2=a[2],a1=a[1],a0=a[0];\n  res[0]=a2*a4-a1*a5;\n  res[1]=a0*a5-a2*a3;\n  res[2]=a1*a3-a0*a4;\n  return res;\n}')
    })

    test('runtime n-ary operator', ()=>{
      const R = GAmphetamine( "3DPGA", ()=>{
        const join = (a,b,c)=> a & b & c;
        const func = Element.compile(join, [3,3,3]);
        return func.toString();
      });
      expectEquivalentSource(R, 'function join_trivector_trivector_trivector (a,b,c,res=new classes.vector()) {\n  // a0 e₀₃₂ + a1 e₀₁₃ + a2 e₀₂₁ + a3 e₁₂₃\n  // b0 e₀₃₂ + b1 e₀₁₃ + b2 e₀₂₁ + b3 e₁₂₃\n  // c0 e₀₃₂ + c1 e₀₁₃ + c2 e₀₂₁ + c3 e₁₂₃\n  // -> r0 e₁ + r1 e₂ + r2 e₃ + r3 e₀\n  // 24 muls / 0 divs / 14 adds\n  const a0=a[0],a1=a[1],a2=a[2],a3=a[3],b0=b[0],b1=b[1],b2=b[2],b3=b[3],c0=c[0],c1=c[1],c2=c[2],c3=c[3],t0=b2*c3-b3*c2,t1=b1*c3-b3*c1,t2=b1*c2-b2*c1,t3=b0*c3-b3*c0,t4=b0*c2-b2*c0,t5=b0*c1-b1*c0;\n  res[0]=a1*t0+a3*t2-a2*t1;\n  res[1]=a2*t3-a0*t0-a3*t4;\n  res[2]=a0*t1+a3*t5-a1*t3;\n  res[3]=a1*t4-a0*t2-a2*t5;\n  return res;\n}')
    })

    test('precompile pins down scope vars', ()=>{
      const R = GAmphetamine( "3DPGA", ()=>{
        const orig = Element.trivector(0,0,0,1);
        const join = (a)=> a & orig;
        const func = Element.compile(join, [3]);
        return func.toString();
      });
      expectEquivalentSource(R, 'function join_trivector (a,res=new classes.ebivector()) {\n  // a0 e₀₃₂ + a1 e₀₁₃ + a2 e₀₂₁ + a3 e₁₂₃\n  // -> r0 e₂₃ + r1 e₃₁ + r2 e₁₂\n  // 0 muls / 0 divs / 0 adds\n  res[0]=a[0];\n  res[1]=a[1];\n  res[2]=a[2];\n  return res;\n}');
    })

  }); 

  /////////////////////////////////////////////////////////////////////////////
  // SYMBOLIC CALCULATIONS
  /////////////////////////////////////////////////////////////////////////////

  describe('internal symbolic operations', ()=>{

    test('internal symbolic operations - gp_vec_vec',()=>{
      const R = GAmphetamine(3,()=>Element.vector('a') * Element.vector('b') + '');
      expect(R).toEqual("(a1*b1+a2*b2+a3*b3) + (a1*b2-a2*b1) e₁₂ + (a1*b3-a3*b1) e₁₃ + (a2*b3-a3*b2) e₂₃")
    })

    test('internal symbolic operations - dot_vec_biv',()=>{
      const R = GAmphetamine(3,()=>Element.vector('a') | Element.bivector('b') + '');
      expect(R).toEqual("(-a2*b1-a3*b2) e₁ + (a1*b1-a3*b3) e₂ + (a1*b2+a2*b3) e₃")
    })

  })

  var PGA = GAmphetamine("3DPGA",{CSE:false});  
 
  /////////////////////////////////////////////////////////////////////////////
  // SANDWICH
  /////////////////////////////////////////////////////////////////////////////
  
  describe('Sandwich product signs.', ()=>{
    
    test('reflecting vector-self', () => {
      const result = PGA.inline(()=>1e1>>>1e1)();
      expect(result).toEqual(PGA.evector(-1, 0, 0));
    });

    test('reflecting vector-vector', () => {
        const result = PGA.inline(()=>1e2>>>1e1)();
        expect(result).toEqual(PGA.evector(1, 0, 0));
    });

    test('reflecting vector-bivector', () => {
        const result = PGA.inline(()=>1e1>>>1e12)();
        expect(result).toEqual(PGA.ebivector(0, 0, -1));
    });

    test('reflecting vector-trivector', () => {
        const result = PGA.inline(()=>1e1>>>1e123)();
        expect(result).toEqual(PGA.trivector(0, 0, 0, -1));
    });
    
  });

  /////////////////////////////////////////////////////////////////////////////
  // INVERSES
  /////////////////////////////////////////////////////////////////////////////

  describe('Inverses - 3DPGA', ()=>{

    test('symbolic - vector', ()=>{
      const R = GAmphetamine("3DPGA", ()=>Element.vector("b")*(Element.vector("b")).inverse() + '');
      expect(R).toEqual("1")
    });

    test('symbolic - bivector', ()=>{
      const R = GAmphetamine("3DPGA", ()=>Element.bivector("b")*(Element.bivector("b")).inverse() + '');
      expect(R).toEqual("1")
    });

    test('symbolic - trivector', ()=>{
      const R = GAmphetamine("3DPGA", ()=>Element.trivector("b")*(Element.trivector("b")).inverse() + '');
      expect(R).toEqual("1")
    });

    test('numerical - vector', ()=>{
      const R = GAmphetamine("3DPGA", ()=>Element.vector(1,2,3,4)*(Element.vector(1,2,3,4)).inverse() + '');
      expect(R).toEqual("1")
    });

    test('numerical - bivector', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:false}, ()=>Element.bivector(1,2,3,4,5,6)*(Element.bivector(1,2,3,4,5,6)).inverse() + '');
      expect(R).toEqual("1")
    });

    test('numerical - bivector - CSE', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:true}, ()=>Element.bivector(1,2,3,4,5,6)*(Element.bivector(1,2,3,4,5,6)).inverse() + '');
      expect(R).toEqual("1")
    });

    test('numerical - trivector', ()=>{
      const R = GAmphetamine("3DPGA", ()=>Element.trivector(1,2,3,4)*(Element.trivector(1,2,3,4)).inverse() + '');
      expect(R).toEqual("1")
    });

    test('numerical - even', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:false}, ()=>Element.even(1,2,3,4,5,6,7,8)*(Element.even(1,2,3,4,5,6,7,8)).inverse() + '');
      expect(R).toEqual("1")
    });

  });

  /////////////////////////////////////////////////////////////////////////////
  // INVARIANT FACTORISATION
  /////////////////////////////////////////////////////////////////////////////

  describe('Invariant Factorisation', ()=>{

    test ('3DPGA - bivector split', ()=>{
      const PGA = GAmphetamine("3DPGA");
      const R = PGA.inline(()=>(1e12+1e03).split())();
      expect(R[0]).toEqual(PGA.bivector([0,0,1,0,0,0]));
      expect(R[1]).toEqual(PGA.ibivector([0,0,1]));
    });

    test ('3DPGA - invariant factorisation', ()=>{
      const PGA = GAmphetamine("3DPGA");
      const R = PGA.inline(()=>((1e12)*(1+1e03)).factorize())();
      expect(R[0]).toEqual(PGA.even([0,0,0,1,0,0,0,0]));
      expect(R[1]).toEqual(PGA.even([1,0,0,0,0,0,1,0]));
    });

  });

  /////////////////////////////////////////////////////////////////////////////
  // CSE Equivalence.
  /////////////////////////////////////////////////////////////////////////////
  
  describe('CSE Equivalence', ()=>{

    function testAlg(alg) {
      var CSE       = GAmphetamine(...alg,{precompile:true, CSE:true, debug:true, reciprocalHoist:true});
      var noCSE     = GAmphetamine(...alg,{precompile:true, CSE:false, debug:true, reciprocalHoist:false});
      CSE.funcs     = CSE.options.all.match(/function[\s\S]*?}/gm).filter(x=>!x.match(/unsupported/i));
      noCSE.funcs   = noCSE.options.all.match(/function[\s\S]*?}/gm).filter(x=>!x.match(/unsupported/i));
      const counts = funcs => funcs.map(opCounts).reduce((s,[a,b,c])=>[s[0]+a,s[1]+b,s[2]+c],[0,0,0]);
      CSE.counts    = counts(CSE.funcs);
      noCSE.counts  = counts(noCSE.funcs);
      // Evaluate all functions on the same pseudo random inputs in [-1,1]. (scalar arguments get a single number)
      var seed = 1;
      const random  = ()=>{ seed = (seed*1103515245 + 12345) & 0x7fffffff; return seed/0x40000000 - 1; };
      const inputs  = [...Array(3)].map(()=>[[...Array(32)].map(random), [...Array(32)].map(random)]);
      const outputs = funcs=>funcs.map(x=>{
        const f = new Function('return '+x)();
        return inputs.map(([a,b])=>f(...[x.match(/\/ a\n/)?a[0]:a.slice(), x.match(/\/ b\n/)?b[0]:b.slice()].slice(0,f.length),[]));
      });
      CSE.output    = outputs(CSE.funcs);
      noCSE.output  = outputs(noCSE.funcs);
      // Results must agree up to a relative error. (NaN and infinities must match exactly)
      const flat  = r=>r.flatMap(x=>x instanceof Array || x?.length !== undefined ? [...x] : [x]);
      const close = (a,b) => {
        a = flat(a); b = flat(b);
        return a.length === b.length && a.every((x,i)=>Object.is(x,b[i]) || Math.abs(x-b[i]) <= 1e-9*Math.max(1,Math.abs(x),Math.abs(b[i])));
      };
      const different = CSE.output.findIndex((x,i)=>!close(x, noCSE.output[i]));

      test (`${alg} - Full CSE check. ${CSE.counts[0]} (${(100*CSE.counts[0]/noCSE.counts[0]).toFixed(2)}%) MULS / ${CSE.counts[1]} (${(100*CSE.counts[1]/noCSE.counts[1]).toFixed(2)}%) DIVS / ${CSE.counts[2]} (${(100*CSE.counts[2]/noCSE.counts[2]).toFixed(2)}%) ADDS`, ()=>{
        expect(different).toEqual(-1);
        expect(CSE.counts[0]).toBeLessThanOrEqual(noCSE.counts[0]);
        expect(CSE.counts[1]).toBeLessThanOrEqual(noCSE.counts[1]);
        expect(CSE.counts[2]).toBeLessThanOrEqual(noCSE.counts[2]);
      });
    };
    testAlg(["2DPGA"]);
    testAlg(["3DPGA"]);
    testAlg([4,0,1]);
    testAlg([1,3]);
  });
  
  /////////////////////////////////////////////////////////////////////////////
  // OPERATION COUNT (CSE BENCHMARK)
  /////////////////////////////////////////////////////////////////////////////

  describe('CSE operation count', ()=>{

    describe('graphics operation budgets', () => {
    test('3DPGA normalized even >>> normalized point must be 21 muls, 18 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a>>>b, [Element.even(), Element.trivector("b0","b1","b2",1)]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(21);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(18);
    });

    test('3DPGA normalized even >>> direction must be 18 muls, 12 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a>>>b, [Element.even(), Element.trivector("b0","b1","b2",0)]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(18);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(12);
    });

    test('3DPGA normalized even >>> origin must be 15 muls, 9 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a>>>b, [Element.even(), Element.trivector("0","0","0",1)]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(15);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(9);
    });

    test('3DPGA normalized even * even must be 48 muls, 40 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a*b, [Element.even("a"), Element.even("b")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(48);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(40);
    });

    test('3DPGA normalized (even >>> e032) / 2 must be 6 muls, 4 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {});
      const R = PGA.inline(()=>Element.compile((a,b)=>(a>>>b)*0.5, [Element.even("a"), Element.trivector("1","0","0","0")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(6);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(4);
    });

    test('3DPGA compose even, translation must be 12 muls, 12 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a*b, [Element.even("a"), Element.even("1","0","0","0","b0","b1","b2","0")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(12);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(12);
    });

    test('3DPGA compose translation, translation must be 0 muls, 3 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a*b, [Element.even("1","0","0","0","a0","a1","a2","0"), Element.even("1","0","0","0","b0","b1","b2","0")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(3);
    });

    test('3DPGA compose rotation, rotation must be 9 muls, 12 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a*b, [Element.even("1","a0","a1","a2","0","0","0","0"), Element.even("1","b0","b1","b2","0","0","0","0")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(9);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(12);
    });

    test('3DPGA join two points must be 6 muls, 6 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a&b, [Element.trivector("a0","a1","a2",1),Element.trivector("b0","b1","b2",1)]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(6);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(6);
    });

    test('3DPGA join point and line must be 9 muls, 9 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>a&b, [Element.trivector("a0","a1","a2",1),Element.bivector("b0","b1","b2","b3","b4","b5")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(9);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(9);
    });

    test('3DPGA join three points must be 9 muls, 12 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b,c)=>a&b&c, [Element.trivector("a0","a1","a2",1),Element.trivector("b0","b1","b2",1),Element.trivector("c0","c1","c2",1)]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(9);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(12);
    });

    test('3DPGA join four normalized points must be 9 muls, 14 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b,c,d)=>a&b&c&d, [Element.point("a"), Element.point("b"), Element.point("c"), Element.point("d")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(9);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(14);
    });

    test('3DPGA joins do not depend on the names of the symbols.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R3 = PGA.inline(()=>Element.compile((a,b,c)=>a&b&c, [Element.trivector("px","py","pz",1),Element.trivector("qx","qy","qz",1),Element.trivector("rx","ry","rz",1)]).toString())();
      expect(opCounts(R3)).toEqual([9,0,12]);
      const R4 = PGA.inline(()=>Element.compile((a,b,c,d)=>a&b&c&d, [Element.trivector("px","py","pz",1),Element.trivector("qx","qy","qz",1),Element.trivector("rx","ry","rz",1),Element.trivector("sx","sy","sz",1)]).toString())();
      expect(opCounts(R4)).toEqual([9,0,14]);
    });

    test('3DPGA squared volume of four normalized points must be 10 muls, 14 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b,c,d)=>(a&b&c&d)*~(a&b&c&d), [Element.point("a"), Element.point("b"), Element.point("c"), Element.point("d")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(10);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(14);
    });

    test('3DPGA project point on plane must be 15 muls, 1 div, 12 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>(a|b)/b, [Element.trivector("a[0]","a[1]","a[2]",1),Element.vector("b[")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(1);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(15);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(12);
    });

    test('3DPGA project point on normalized plane must be 6 muls, 6 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>(a|b)*b + (a*(1-b*~b)).grade(3), [Element.trivector("a[0]","a[1]","a[2]",1),Element.vector("b[")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(6);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(6);
    });

    test('3DPGA project point on normalized line must be 15 muls, 15 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>(a|b)*-b + (a*(1-b*~b)).grade(3) , [Element.trivector("a[0]","a[1]","a[2]",1),Element.bivector("b[")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(15);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(15);
    });

    test('3DPGA squared distance between normalized points must be 3 muls, 5 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>(a&b)*~(a&b), [Element.point("a"), Element.point("b")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(3);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(5);
    });

    test('3DPGA squared distance between unnormalized points must be 9 muls, 5 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b)=>(a&b)*~(a&b), [Element.trivector("a"), Element.trivector("b")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(9);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(5);
    });

    test('3DPGA squared area of three normalized points must be 9 muls, 11 adds.', ()=>{
      const PGA = GAmphetamine("3DPGA", {CSE : true});
      const R = PGA.inline(()=>Element.compile((a,b,c)=>(a&b&c)*~(a&b&c), [Element.point("a"), Element.point("b"), Element.point("c")]).toString())();
      expect(opCounts(R)[1]).toBeLessThanOrEqual(0);
      expect(opCounts(R)[0]).toBeLessThanOrEqual(9);
      expect(opCounts(R)[2]).toBeLessThanOrEqual(11);
    });

    });

    test('3DPGA CSE meets the target counts.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE : true}, ()=>[
        Element.compile((a,b)=>a>>>b, [Element.even(), Element.trivector("b0","b1","b2",1)]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>a>>>b, [Element.even(), Element.trivector("b0","b1","b2",0)]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>a>>>b, [Element.even(), Element.trivector("0","0","0",1)]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>a*b, [Element.even("a"), Element.even("b")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>a*b, [Element.even("a"), Element.even("1","0","0","0","b0","b1","b2","0")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>a*b, [Element.even("1","0","0","0","a0","a1","a2","0"), Element.even("1","0","0","0","b0","b1","b2","0")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>a*b, [Element.even("1","a0","a1","a2","0","0","0","0"), Element.even("1","b0","b1","b2","0","0","0","0")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>a&b, [Element.trivector("a0","a1","a2",1),Element.trivector("b0","b1","b2",1)]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>a&b, [Element.trivector("a0","a1","a2",1),Element.bivector("b0","b1","b2","b3","b4","b5")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b,c)=>a&b&c, [Element.trivector("a0","a1","a2",1),Element.trivector("b0","b1","b2",1),Element.trivector("c0","c1","c2",1)]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b,c,d)=>a&b&c&d, [Element.point("a"), Element.point("b"), Element.point("c"), Element.point("d")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>(a|b)/b, [Element.trivector("a[0]","a[1]","a[2]",1),Element.vector("b[")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>(a|b)*b + (a*(1-b*~b)).grade(3), [Element.trivector("a[0]","a[1]","a[2]",1),Element.vector("b[")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>(a|b)*-b + (a*(1-b*~b)).grade(3), [Element.trivector("a[0]","a[1]","a[2]",1),Element.bivector("b[")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>(a&b)*~(a&b), [Element.point("a"), Element.point("b")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b)=>(a&b)*~(a&b), [Element.trivector("a"), Element.trivector("b")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number),
        Element.compile((a,b,c)=>(a&b&c)*~(a&b&c), [Element.point("a"), Element.point("b"), Element.point("c")]).toString().match(/\/\/\s*(\d+)\s*muls\s*\/\s*(?:\d+\s*divs\s*\/\s*)?(\d+)\s*adds/).slice(1).map(Number)
      ]);
      expect(R).toEqual([[21,18],[18,12],[15,9],[48,40],[12,12],[0,3],[9,12],[6,6],[9,9],[9,12],[9,14],[15,12],[6,6],[15,15],[3,5],[9,5],[9,11]]);
    });

    test('CSE precompile totals include multivector outputs.', ()=>{
      const counts = A => A.options.all.match(/function[\s\S]*?}/gm).filter(x=>!x.match(/unsupported/i))
        .map(opCounts)
        .reduce((s,[a,b,c])=>[s[0]+a,s[1]+b,s[2]+c],[0,0,0]);
      expectBudget(counts(GAmphetamine("2DPGA", {precompile:true, CSE:true, debug:true})), [3087,15,1639]);
      expectBudget(counts(GAmphetamine("3DPGA", {precompile:true, CSE:true, debug:true})), [33010,30,21495]);
      expectBudget(counts(GAmphetamine(4,0,1, {precompile:true, CSE:true, debug:true})), [51003,29,44466]);
      expectBudget(counts(GAmphetamine(1,3, {precompile:true, CSE:true, debug:true})), [18143,28,14929]);
      expectBudget(counts(GAmphetamine(4,1, {precompile:true, CSE:true, debug:true})), [74399,32,74009]);
    });

    test('operation counts do not count exponentiation as multiplication.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:true}, ()=>Element.compile(a=>a.sqrt(), [Element.scalar("a")]).toString());
      expect(R).toContain('return (a)**.5');
      expect(opCounts(R)).toEqual([0,0,0]);
    });

    test('sign normalization compiles and evaluates negated shared square roots', ()=>{
      const A = GAmphetamine(4, {CSE:true});
      const f = A.compile(a=>a.sqrt().gp(A.vector(-1,-2,-3,-4)), [A.scalar()]);
      expect(Array.from(f(4))).toEqual([-2,-4,-6,-8]);
      expect(Array.from(f(9))).toEqual([-3,-6,-9,-12]);
    });

    test.each([false,true])('rational root squares compile to the radicand with CSE=%s', CSE=>{
      const A = GAmphetamine('3DPGA', {CSE});
      const f = A.compile((a,b)=>a.gp(b.inverse()).sqrt().gp(a.gp(b.inverse()).sqrt()), [A.scalar(),A.scalar()]);
      expect(f(18,2)).toEqual(9);
      expect(f(-18,-2)).toEqual(9);
      expect(f.toString()).not.toContain('**.5');
    });

    test('structured roots survive CSE and repeated compilation', ()=>{
      const A = GAmphetamine('3DPGA', {CSE:true});
      const compile = ()=>A.compile((a,b)=>a.gp(b.inverse()).sqrt().gp(a), [A.scalar(),A.scalar()]);
      const first = compile(), second = compile();
      expect(first(18,2)).toEqual(54);
      expect(second.toString()).toEqual(first.toString());
    });

    test.each([false,true])('nested rational roots compile with CSE=%s', CSE=>{
      const A = GAmphetamine('3DPGA', {CSE});
      const f = A.compile((a,b)=>a.gp(b.inverse()).sqrt().sqrt(), [A.scalar(),A.scalar()]);
      expect(f(162,2)).toEqual(3);
      expect(f(-162,-2)).toEqual(3);
    });

    test.each([false, true])('reciprocal powers can precede their root with CSE=%s', CSE=>{
      const A = GAmphetamine(4, {CSE});
      const f = A.compile(a=>a.gp(a).inverse().gp(A.vector(1,2,0,0))
        .add(a.inverse().gp(A.vector(0,0,1,2))), [A.scalar()]);
      expect(Array.from(f(4))).toEqual([0.0625,0.125,0.25,0.5]);
      expect(Array.from(f(-2))).toEqual([0.25,0.5,-0.5,-1]);
    });

    test('symbolic sqrt falls back to normalized one-plus input for non-study elements.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:true}, ()=>Element.compile(a=>a.sqrt(), [Element.even()]).toString());
      expect(R).toContain('res=new classes.even()');
    });

    test('symbolic sqrt folds exact numeric roots before reciprocal hoisting.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:true, reciprocalHoist:true}, ()=>Element.compile(a=>a.sqrt(), [Element.translation()]).toString());
      expect(opCounts(R)).toEqual([3,0,0]);
      expect(R).not.toContain('**.5');
    });

    test('3DPGA CSE cancels rational denominator factors in bivector inverse.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE : true}, ()=>Element.compile(a=>a.inverse(), [Element.bivector("a")]).toString());
      expect(opCounts(R)).toEqual([18,1,8]);
    });

    test('3DPGA CSE completes rational dot sums in even inverse.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE : true}, ()=>Element.compile(a=>a.inverse(), [Element.even("a")]).toString());
      expectBudget(opCounts(R), [23,1,12]);
    });

    test('3DPGA CSE completes triple-square dot sums in odd inverse.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE : true}, ()=>Element.compile(a=>a.inverse(), [Element.odd("a")]).toString());
      expectBudget(opCounts(R), [23,1,11]);
    });

    test('rational CSE emits denominator roots before powers independent of basis order.', ()=>{
      const R = GAmphetamine(3,0,1, {CSE : true}, ()=>Element.compile(a=>a.inverse(), [Element.bivector("a")]).toString());
      expect(opCounts(R)).toEqual([18,1,8]);
    });

    test('type conditions simplify normalized motor sandwiches.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile((a,b)=>a*b*~a, [Element.motor(), Element.point()]).toString());
      expect(opCounts(R)).toEqual([21,0,18]);
      expect(R).toContain('res=new classes.point()');
    });

    test('type conditions simplify normalized motor inverse.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile(a=>a.inverse(), [Element.motor()]).toString());
      expect(opCounts(R)).toEqual([0,0,6]);
      expect(R).toContain('res=new classes.motor()');
      expect(R).not.toContain('/(');
    });

    test('type conditions keep motor norm product scalar.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile(a=>a*~a, [Element.motor()]).toString());
      expect(opCounts(R)).toEqual([0,0,0]);
      expect(R).toContain('return 1');
      expect(R).not.toContain('classes.translation');
    });

    test('type conditions make normalized motor a no-op.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile(a=>a.normalized(), [Element.motor()]).toString());
      expect(opCounts(R)).toEqual([0,0,0]);
      expect(R).toContain('res=new classes.motor()');
      expect(R).toContain('res[7]=a[7]');
      expect(R).not.toContain('/(');
    });

    test('type conditions apply to explicit symbolic conditioned inputs.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>{
        const e0 = Element.vector(1,0,0,0).dual();
        return Element.compile(a=>a*e0*~a, [Element.motor("a")]).toString();
      });
      expect(opCounts(R)).toEqual([9,0,4]);
    });

    test('symbolic dispatch preserves fixed numeric arguments.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile(Element.inline(a=>a>>>1e123), [Element.motor()]).toString());
      expect(opCounts(R)).toEqual([15,0,9]);
      expect(R).toContain('res=new classes.point()');
    });

    test('type conditions simplify normalized vector denominators.', ()=>{
      const plane = {name:'plane', layout:["e1","e2","e3","e0"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[plane]}, ()=>Element.compile((a,b)=>(a|b)/b, [Element.point(), Element.plane()]).toString());
      expect(opCounts(R)).toEqual([6,0,6]);
      expect(R).not.toContain('/(');
    });

    test('reciprocal hoisting is enabled by default and can be disabled.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:true}, ()=>Element.compile((a,b)=>(a|b)/b, [Element.trivector("a[0]","a[1]","a[2]",1),Element.vector("b[")]).toString());
      expect(opCounts(R)).toEqual([15,1,12]);
      const O = GAmphetamine("3DPGA", {CSE:true, reciprocalHoist:false}, ()=>Element.compile((a,b)=>(a|b)/b, [Element.trivector("a[0]","a[1]","a[2]",1),Element.vector("b[")]).toString());
      expect(opCounts(O)).toEqual([12,3,12]);
    });

    test('reciprocal hoisting exposes normalized motor schedule.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, reciprocalHoist:true, extraTypes:[motor]}, ()=>Element.compile(a=>a.normalized(), [Element.even()]).toString());
      expect(opCounts(R)).toEqual([23,1,10]);
    });

    test('reciprocal hoisting optimizes plain even normalization.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:true, reciprocalHoist:true}, ()=>Element.compile(a=>a.normalized(), [Element.even()]).toString());
      expect(opCounts(R)).toEqual([23,1,10]);
      expect(R).toContain('res=new classes.motor()');
    });

    test('precompile supports normalized motor refinement.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, reciprocalHoist:true, extraTypes:[motor], precompile:true, debug:true}).options.all.match(/function normalized_even[\s\S]*?\n}/)[0];
      expect(opCounts(R)).toEqual([23,1,10]);
      expect(R).toContain('res=new classes.motor()');
    });

    test('type conditions collapse the sqrt of a normalized motor.', ()=>{
      // sqrt(M) = normalized(1+M); with M·~M = 1 the study square is 2(1+a0) + 2a7·e0123.
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, reciprocalHoist:true, extraTypes:[motor]}, ()=>Element.compile(a=>a.sqrt(), [Element.motor()]).toString());
      expectBudget(opCounts(R), [15,1,5]);
    });

    test('sqrt atoms cancel in norms of normalized even elements.', ()=>{
      const R = GAmphetamine("3DPGA", {CSE:true}, ()=>Element.compile(a=>1-a.normalized()*~a.normalized(), [Element.even()]).toString());
      expect(opCounts(R)).toEqual([0,0,0]);
      expect(R).toContain('return 0');
    });

    test('normalized outputs refine to matching conditioned types.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile(a=>a.normalized(), [Element.even()]).toString());
      expect(R).toContain('res=new classes.motor()');
    });

    test('conditioned type descriptors can be reused across algebras.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile((a,b)=>a*b*~a, [Element.motor(), Element.point()]).toString());
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile(a=>a/((a*~a)**.5), [Element.even()]).toString());
      expect(R).toContain('res=new classes.motor()');
    });

    test('frozen normalized intermediates use conditioned type assumptions.', ()=>{
      const motor = {name:'motor', layout:["1","e23","e31","e12","e01","e02","e03","e0123"], condition:b=>1-b*~b};
      const R = GAmphetamine("3DPGA", {CSE:true, extraTypes:[motor]}, ()=>Element.compile((a,b)=>a.normalized()*b*~a.normalized(), [Element.even(), Element.point()]).toString());
      expectBudget(opCounts(R), [44,1,28]);
      expect(R).toContain('res=new classes.point()');
    });



  });

});
