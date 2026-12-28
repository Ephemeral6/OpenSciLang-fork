# Independent check: ideal-thermal-contact TEG energy balance (constant alpha, R, K; no Thomson term)
import sympy as sp
a,R,K,I,Th,Tc,RL,Kh,Kc = sp.symbols('alpha R K I T_h T_c R_L K_h K_c', positive=True)
Qh = I*Th*a + K*(Th-Tc) - R*I**2/2          # Entropy 2022, 24, 1812, Eq.(1) with T_eh=T_h
Qc = I*Tc*a + K*(Th-Tc) + R*I**2/2          # Eq.(2) with T_ec=T_c
P  = I*a*(Th-Tc) - R*I**2                   # Eq.(5)
print("Qh-Qc-P =", sp.simplify(Qh-Qc-P))
Iload = a*(Th-Tc)/(R+RL)
print("P - I^2 R_L at I=alpha dT/(R+R_L):", sp.simplify((P - I**2*RL).subs(I,Iload)))
print("dP/dI=0 -> I* =", sp.solve(sp.diff(P,I),I), " (equals R_L=R)", sp.simplify(Iload.subs(RL,R)-sp.solve(sp.diff(P,I),I)[0]))
# Joule split check: wrong split (full I^2R to cold side) breaks nothing in balance but changes Qh; show balance is identity regardless of split x
x=sp.symbols('x'); print("balance w/ general split x:", sp.simplify((I*Th*a+K*(Th-Tc)-x*R*I**2)-(I*Tc*a+K*(Th-Tc)+(1-x)*R*I**2)-P))
# Finite contact (Eqs. 3,4) -> ideal limit
Teh,Tec = sp.symbols('T_eh T_ec')
Qh_f = I*Teh*a + K*(Teh-Tec) - R*I**2/2
Qc_f = I*Tec*a + K*(Teh-Tec) + R*I**2/2
sol = sp.solve([sp.Eq(Qh_f, Kh*(Th-Teh)), sp.Eq(Qc_f, Kc*(Tec-Tc))],[Teh,Tec],dict=True)[0]
print("lim Kh,Kc->inf T_eh:", sp.limit(sp.limit(sol[Teh],Kh,sp.oo),Kc,sp.oo), " T_ec:", sp.limit(sp.limit(sol[Tec],Kh,sp.oo),Kc,sp.oo))
# Numeric example (Bi2Te3-like module, illustrative inputs)
import mpmath as mp
mp.mp.dps=30
vals = dict(alpha=mp.mpf('0.05'), R=mp.mpf('1.0'), K=mp.mpf('0.5'), T_h=mp.mpf(500), T_c=mp.mpf(300), R_L=mp.mpf('1.5'))
f=lambda e: sp.lambdify((a,R,K,Th,Tc,RL),e,'mpmath')(*[vals[k] for k in ['alpha','R','K','T_h','T_c','R_L']])
In=f(Iload); sub={I:Iload}
qh,qc,p=f(Qh.subs(sub)),f(Qc.subs(sub)),f(P.subs(sub))
print("numeric: I=%s A Qh=%s W Qc=%s W P=%s W I^2RL=%s eta=%s residual=%s"%tuple(mp.nstr(v,12) for v in (In,qh,qc,p,In**2*vals['R_L'],p/qh,qh-qc-p)))
# Negative control: Peltier term on hot side evaluated at T_c -> balance fails
Qh_bad = I*Tc*a + K*(Th-Tc) - R*I**2/2
print("neg control residual (Peltier at wrong T):", sp.simplify(Qh_bad-Qc-P))
