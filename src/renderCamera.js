//@ts-check

// An explicit camera is a pose. Orbit controls already produce a world-to-view motor.
export function worldToView({camera,autoCamera}) {
  return camera?.reverse() ?? autoCamera;
}

// WebGL applies the 3D orbit after projecting the higher-dimensional coordinates.
export function updateCamera({Element,n}, Goptions) {
  const {h,p,h2,p2} = Goptions;
  if (n <= 3 || [h,p,h2,p2].every(x=>x === undefined)) return;
  const rotor = (blade,t=0)=>Element.scalar(Math.cos(t)).add(Element.coeff(blade,Math.sin(t)));
  const view = rotor('e23',p).gp(rotor('e13',h));
  if (n < 5) {
    Goptions.autoCamera = view;
    return;
  }
  const extra = rotor('e24',p2).gp(rotor('e14',h2));
  if (Goptions.renderer == 'gl') {
    Goptions.autoCamera = extra;
    Goptions.viewCamera = view;
  } else Goptions.autoCamera = extra.gp(view);
}
