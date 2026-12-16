// Import the module
import GAmphetamine from '../src/GAmphetamine';
import {viewMatrix} from '../src/renderGL.js';
import getInterpreters from '../src/renderInterpreters.js';

describe('renderInterpreters', () => { 

    describe('2DPGA points', () => {

        it("translates Euclidean points", ()=>{
            const GA = GAmphetamine("2DPGA");
            const options  = GA.options;
            const Goptions = {};

            const point = GA.bivector(3,2,1);

            const {interpretePGA} = getInterpreters(options);

            const res = interpretePGA([point], options, Goptions);
            expect(res).toEqual([[0.02,3,2,0]]);
        });

        it('applies the inverse camera translation and maps dragging back to world space', ()=>{
            const GA = GAmphetamine('2DPGA');
            const {interpretePGA,moveSVG} = getInterpreters(GA.options);
            const camera = GA.scalar(1).add(GA.coeff('e01',-0.5));
            const p = GA.bivector(1,2,1);
            expect(interpretePGA([p],GA.options,{camera})[0].slice(1,3)).toEqual([0,2]);
            moveSVG(p,[3,4],{camera});
            expect(Array.from(p)).toEqual([4,4,1]);
        });

        it("translates Ideal points", ()=>{
            const GA = GAmphetamine("2DPGA");
            const options  = GA.options;
            const Goptions = {};

            const point = GA.bivector(3,2,0);

            const {interpretePGA} = getInterpreters(options);

            const res = interpretePGA([point], options, Goptions);
            expect(res).toEqual([[3,2,0]]);
        });

        it("Handles point radius", ()=>{
            const GA = GAmphetamine("2DPGA");
            const options  = GA.options;
            const Goptions = { pointRadius:2 };

            const point = GA.bivector(3,2,1);

            const {interpretePGA} = getInterpreters(options);

            const res = interpretePGA([point], options, Goptions);
            expect(res).toEqual([[0.04,3,2,0]]);
        });

    });

    describe('2DPGA lines', () => {

        it("translates Euclidean lines", ()=>{
            const GA = GAmphetamine("2DPGA");
            const options  = GA.options;
            const Goptions = {};

            const line = GA.vector(1,1,0);

            const {interpretePGA} = getInterpreters(options);

            const res = interpretePGA([line], options, Goptions);
            expect(res).toEqual([[[0,5,-5],[0,-5,5]]]);
        });

        it("translates the Ideal line", ()=>{
            const GA = GAmphetamine("2DPGA");
            const options  = GA.options;
            const Goptions = {};

            const line = GA.vector(0,0,1);

            const {interpretePGA} = getInterpreters(options);

            const res = interpretePGA([line], options, Goptions);
            expect(res).toEqual([[[0,NaN,NaN],[0,NaN,NaN]]]);
        });


    });


});

describe('3DPGA WebGL', ()=>{
    const GA = GAmphetamine('3DPGA');
    const {point,vector,even} = GA;
    const interpret = (items,opts={})=>GA.options.interprete(items,GA.options,{renderer:'gl',...opts});
    const xyz = p=>p.slice(1);

    const camera = GA.scalar(1).add(GA.coeff('e01',-0.5)).gp(GA.scalar(0.8).add(GA.coeff('e13',0.6)));

    it('uses the reverse camera pose before the GL perspective offset', ()=>{
        const m = viewMatrix(GA.options,{camera,z:7});
        const expected = camera.reverse().sw(point(1,2,3)).undual();
        [expected.e1,expected.e2,expected.e3+7].forEach((value,i)=>{
            expect(m[i]+2*m[i+4]+3*m[i+8]+m[i+12]).toBeCloseTo(value);
        });
    });

    it('projects and drags SVG points in the inverse camera frame', ()=>{
        const {interpretePGA,moveSVG} = getInterpreters(GA.options);
        const p = point(1,2,3);
        const project = (p,opts)=>interpretePGA([p],GA.options,opts)[0].slice(1,3);
        project(camera.reverse().sw(p),{}).forEach((v,i)=>expect(project(p,{camera})[i]).toBeCloseTo(v));
        const depth = camera.reverse().sw(p).undual().e3;
        moveSVG(p,[1,-1],{camera});
        expect(camera.reverse().sw(p).undual().e3).toBeCloseTo(depth);
        project(p,{camera}).forEach((v,i)=>expect(v).toBeCloseTo([1,-1][i]));
    });

    it('keeps world coordinates across the near plane', ()=>{
        const a = point(1,2,-6), b = point(1,2,0);
        const [p,segment] = interpret([a,[a,b]],{scale:2});
        expect(xyz(p)).toEqual([1,2,-6]);
        expect(segment.map(xyz)).toEqual([[1,2,-6],[1,2,0]]);
    });

    it('bounds a line about its nearest point', ()=>{
        const line = point(1,2,3).rp(point(1,2,4));
        const [segment] = interpret([line],{clip:2});
        expect(segment.map(xyz)).toEqual(expect.arrayContaining([[1,2,-2],[1,2,2]]));
    });

    it('handles either orientation of an offset plane', ()=>{
        for (const sign of [-1,1]) {
            const [patch] = interpret([vector(0,0,sign,-sign)]);
            expect(patch.map(xyz)).toEqual(expect.arrayContaining([[1,1,1],[1,-1,1],[-1,1,1],[-1,-1,1]]));
        }
    });

    it('samples points and motors on the same interval', ()=>{
        const curve = Object.assign(t=>point(t,0,0),{dx:3});
        const orbit = Object.assign(t=>even(1,0,0,0,-t/2),{dx:3});
        const [a,b] = interpret([curve,orbit]);
        expect(a.rawdata).toEqual(b.rawdata);
        expect(a.rawdata.map(s=>s.map(xyz))).toEqual([[[0,0,0],[0.5,0,0]],[[0.5,0,0],[1,0,0]]]);
    });

    it('shares adjacent surface vertices and resamples on update', ()=>{
        const f = Object.assign((u,v)=>point(u,v,0),{dx:2,dy:2});
        const [surface] = interpret([()=>f]);
        expect(surface.rawdata.map(xyz)).toEqual([[0,0,0],[0,1,0],[1,0,0],[1,1,0]]);
        expect(surface.idx).toEqual([0,2,3,0,3,1]);
        expect(interpret([f])[0].rawdata).toBe(surface.rawdata);
        f.update = true;
        expect(interpret([f])[0].rawdata).not.toBe(surface.rawdata);
    });

    it('updates mesh vertices independently of the object transform', ()=>{
        const mesh = {data:[point(0,0,0),point(1,0,0),point(0,1,0)],idx:[0,1,2]};
        const [a] = interpret([mesh]);
        mesh.transform = even(1,0,0,0,-1);
        const [b] = interpret([mesh]);
        expect(b.rawdata).toBe(a.rawdata);
        expect(b.transform).toBe(mesh.transform);
        mesh.data[0][0] = 2;
        mesh.update = true;
        expect(xyz(interpret([mesh])[0].rawdata[0])).toEqual([2,0,0]);
        expect(mesh.update).toBe(false);
    });
});

describe('Higher dimensional PGA projection', ()=>{
    const GA = GAmphetamine(4,0,1);
    const {interpretePGA,moveGL} = getInterpreters(GA.options);
    const point = (x,y,z,w)=>GA.vector(1,x,y,z,w).dual();
    const gl = {renderer:'gl'};
    const project = (items,opts={})=>interpretePGA(items,GA.options,{...gl,...opts});
    const camera = GA.scalar(Math.SQRT1_2).add(GA.coeff('e14',Math.SQRT1_2));

    it('samples a motor curve even when a later motor is a pure grade-four element', ()=>{
        const translation = GA.scalar(1).add(GA.coeff('e01',-0.5));
        const rotation = GA.scalar(0.8).add(GA.coeff('e23',0.6));
        const motor = translation.gp(rotation);
        const inversion = GA.even().add(point(1,0,0,0));
        const calls = [];
        const curve = Object.assign(t=>{
            calls.push(t);
            return t == 0 ? motor : inversion;
        },{dx:2});
        const [a,b] = project([curve])[0].rawdata[0];
        expect(calls).toEqual([0,1]);
        expect(a[1]).toBeCloseTo(1);
        expect(b[1]).toBeCloseTo(2);
    });

    it('treats a generic pure grade-four surface as points', ()=>{
        const surface = Object.assign((u,v)=>GA.even().add(point(1+u,v,0,0)),{dx:2,dy:2});
        expect(project([surface])[0].rawdata.map(p=>p.slice(1,3))).toEqual([[1,0],[1,1],[2,0],[2,1]]);
    });

    it('respects a declared motor type even when its first value is a point', ()=>{
        const G = GAmphetamine(4,0,1,{extraTypes:types=>[
            {name:'motor',layout:types.find(t=>t.name == 'even').layout}
        ]});
        const motor = G.motor();
        motor.e1234 = 1;
        motor.e0234 = -1;
        const curve = Object.assign(t=>motor,{dx:2});
        const [result] = G.options.interprete([curve],G.options,gl);
        expect(result.rawdata[0][0][1]).toBeCloseTo(2);
    });

    it('preserves the first three axes and keeps SVG projection independent', ()=>{
        const p = point(2,4,10,0);
        expect(project([p])[0].slice(1)).toEqual([2,4,10]);
        expect(interpretePGA([p],GA.options,{})[0].slice(1,3)).toEqual([1,2]);
        expect(project([point(2,4,10,5)])[0].slice(1)).toEqual([1,2,5]);
    });

    it('clips against the fourth axis before the GL view', ()=>{
        const a = point(1,2,3,-6), b = point(1,2,-10,0);
        const [hidden,visible,segment] = project([a,b,[a,b]]);
        expect(hidden).toBeUndefined();
        expect(visible.slice(1)).toEqual([1,2,-10]);
        expect(segment[0][1]).toBeCloseTo(50);
        expect(segment[1]).toEqual(visible);
    });

    it('uses the mean depth of the remaining axes for 5DPGA', ()=>{
        const G = GAmphetamine(5,0,1,{perspective:4});
        const p = G.vector(2,4,8,12,4,12).dual();
        expect(G.options.interprete([p],G.options,gl)[0].slice(1)).toEqual([1,2,3]);
    });

    it('reprojects cached vertices with the model and camera', ()=>{
        const mesh = {data:[point(1,2,3,4),point(1,0,0,0),point(0,1,0,0)],idx:[0,1,2]};
        project([mesh]);
        const [rotated] = project([mesh],{camera});
        expect(rotated.rawdata[0][1]).toBeCloseTo(-4/1.2);
        mesh.transform = camera;
        const [original] = project([mesh],{camera});
        expect(original.rawdata[0][1]).toBeCloseTo(1/1.8);
        expect(original.transform).toBeUndefined();
    });

    it('clips indexed faces and their colors without changing the source', ()=>{
        const mesh = {data:[point(0,0,0,-5),point(1,0,0,0),point(0,1,0,0)],
                      idx:[0,1,2],color:[1,0,0,0,1,0,0,0,1]};
        const [result] = project([mesh]);
        expect(result.idx.length).toBe(6);
        expect(result.color.length).toBe(3*result.rawdata.length);
        expect(result.rawdata.flat().every(Number.isFinite)).toBe(true);
        expect(mesh.data.length).toBe(3);
        expect(mesh.color.length).toBe(9);
    });

    it('holds camera depth fixed when dragging a rotated point', ()=>{
        const p = point(1,2,3,4);
        moveGL(p,[2,3,4],{camera});
        expect(camera.reverse().sw(p).undual().e4).toBeCloseTo(1);
        project([p],{camera})[0].slice(1).forEach((x,i)=>expect(x).toBeCloseTo(i+2));
    });
});
