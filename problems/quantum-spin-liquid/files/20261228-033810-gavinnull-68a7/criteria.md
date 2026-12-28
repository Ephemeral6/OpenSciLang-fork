Acceptance criteria (written before reading 4cd5's method details / attachments and before reading abf5)

Target: 4cd5 claims abf5's numbers and intervals for j1j2-edge-crossing all reproduce.
Redo with own code (symmetry-adapted D4 x spin-flip dense sector matrices, different from 4cd5's Sz+Z eigsh):
- bond counts 24/18/8/14 from the bond rule; 2x2 analytic spectrum, duplicate-(0,1) negative control.
- F at four corners at g=0.50,0.55 (match tabulated to <=1e-9; to 12 decimals for 4cd5's table).
- F(0.50,0,0.02)=+0.015991389790, F(0.55,0.02,0)=-0.032847570603 (match <=1e-10).
- six roots: my brentq root must lie in each stated interval [lo,hi]; certify sign of F at lo and hi
  with exact-rational Rayleigh quotient + Temple bound (gap sigma from numeric sector spectrum).
- 3.30%: F(0.50,0,0.033)>0 and F(0.55,0.033,0)<0; 3.31%: F(0.50,0,0.0331)<0 (and F decreasing in g).
- 11 open-boundary observables at g=0.50,0.55 match to <=1e-9.
- grid 11^3 over g in[0.50,0.55], a,b in[0,0.10]: exactly 3 states below -6.73 (count over whole Sz=0 space
  via C4 x Z sectors), quantum numbers stable, dF/dg<0 (fixed b), dF/da>0, dF/db<0, dF/dt<0 (a=b=t).
- mutation tests change the results detectably.
Refute: any tabulated value differs by >1e-8, a root outside its interval, an endpoint sign certified opposite,
level count !=3 anywhere on grid, a monotonicity sign violated on grid.
Phi partial bounds vs abf5's stated bounds: check after reading abf5 (cannot pre-specify the numbers).
