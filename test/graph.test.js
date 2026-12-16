import Algebra from '../src/GAmphetamine.js';

// Exercise the graph lifecycle independently of the browser and GPU.
jest.mock('../src/renderGL.js',()=>({
    renderGL:(items,options,graph,canvas)=>canvas ? Object.assign(canvas,{items}) : {latedraw:true}
}));
jest.mock('../src/renderSVG.js',()=>({
    renderSVG:(items,options,graph,svg={})=>Object.assign(svg,{items})
}));

describe('graph.update', ()=>{
    const GA = Algebra('3DPGA');
    const original = global.requestAnimationFrame;
    let frames;
    beforeEach(()=>{
        frames = [];
        global.requestAnimationFrame = callback=>frames.push(callback);
    });
    afterEach(()=>{
        if (original) global.requestAnimationFrame = original;
        else delete global.requestAnimationFrame;
    });

    it.each(['svg','gl'])('redraws and replaces a %s scene in place', renderer=>{
        const scene = jest.fn(()=>['first']);
        const graph = GA.graph(scene,{renderer});
        graph.parentElement = {};
        expect(graph.update()).toBe(graph);
        expect(graph.items).toEqual(['first']);
        expect(scene).toHaveBeenCalledTimes(2);
        graph.update(['second']);
        expect(graph.items).toEqual(['second']);
        let label = 'third';
        graph.update(()=>[label]);
        expect(graph.items).toEqual(['third']);
        label = 'fourth';
        graph.update();
        expect(graph.items).toEqual(['fourth']);
        expect(frames.length).toBe(renderer == 'gl' ? 1 : 0);
        if (frames.length) frames.shift()(42);
        expect(frames).toHaveLength(0);
    });

    it('does not repeat a manual redraw on the first WebGL frame', ()=>{
        const scene = jest.fn(()=>[]);
        const graph = GA.graph(scene,{gl:1});
        graph.parentElement = {};
        graph.update();
        frames.shift()(42);
        expect(scene).toHaveBeenCalledTimes(2);
        expect(frames).toHaveLength(0);
    });

    it('keeps one animation loop and stops when detached', ()=>{
        const scene = jest.fn(()=>[]);
        const graph = GA.graph(scene,{gl:1,animate:1});
        graph.parentElement = {};
        frames.shift()(42);
        graph.update();
        graph.update();
        expect(frames).toHaveLength(1);
        frames.shift()(58);
        expect(scene).toHaveBeenCalledTimes(5);
        expect(frames).toHaveLength(1);
        graph.parentElement = null;
        frames.shift()(74);
        expect(frames).toHaveLength(0);
        graph.parentElement = {};
        graph.update();
        expect(frames).toHaveLength(1);
    });
});
