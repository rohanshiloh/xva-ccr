"""xva_check.py — xva.q's numbers against Python, through PyKX: NumPy, QuantLib and mirror.py.
Every line ends PASS or FAIL. Needs: pykx (licensed, so q runs embedded), numpy, QuantLib.
Run from the project folder, where xva.q, ad.q, var.q and mirror.py live."""
import numpy as np, pykx as kx, QuantLib as ql, math
import mirror as M

kx.q('system "l xva.q"')
kx.q('th:.xva.theta[.xva.ZR;.xva.S0;.xva.CDS]; L:.ad.lg[.xva.f;th]')
def q(e): return kx.q(e).py()
def report(name, a, b, tol):
    d = float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))
    print(f'{name:<48} {d:10.3g}  {"PASS" if d <= tol else "FAIL"}')
th = M.theta()

# 1 · the paths: q's generator and exact Hull–White step against the mirror's, digit for digit
for k, A in (('X', M.X), ('I', M.I), ('W', M.W)): report(f'paths {k}: q = mirror', np.array(q(f'.xva.{k}')), A, 1e-12)
report('discount factors DI: q = mirror', np.array(q('.xva.DI')), M.DI, 1e-12)

# 2 · Hull–White bond prices against QuantLib, on a flat 3.3% curve where the short rate is x + phi(t)
r0 = .033; ts = ql.YieldTermStructureHandle(ql.FlatForward(0, ql.NullCalendar(), r0, ql.Actual365Fixed(), ql.Continuous))
hw = ql.HullWhite(ts, M.A, M.SIG)
phi = lambda t: r0 + M.SIG**2/(2*M.A**2)*(1 - math.exp(-M.A*t))**2
for j in (1, 9, 19, 29):
    u = M.U[j]; x = np.array(q(f'.xva.X {j}'))[:50]
    mine = [math.exp(-r0*(5. - u))*g for g in np.array(q(f'.xva.Gc[{j};5f]'))[:50]]
    ref = [hw.discountBond(u, 5., xi + phi(u)) for xi in x]
    report(f'P(t,5y) at t = {u:.2f}: q vs QuantLib', mine, ref, 1e-10)

# 3 · credit: hazards against the mirror
for c in M.NS: report(f'{c} hazards: q = mirror', q(f'th .xva.HIX`{c}'), th[M.HIX[c]], 1e-12)

# 4 · exposure: EE, and PFE against numpy.quantile
for c in M.NS:
    cs = 'CSA' if M.CSA[c] else 'unc'
    p = M.profiles(th, c, M.CSA[c])
    report(f'{c} EE profile: q = mirror', q(f'.xva.prof[th;`{c};.xva.CSA`{c}]`EE'), p['EE'], 1e-6)
    report(f'{c} PFE: q = numpy inverted_cdf', q(f'.xva.prof[th;`{c};.xva.CSA`{c}]`PFE'),
           [np.quantile(e, .975, method='inverted_cdf') for e in p['E']], 1e-6)

# 5 · CVA and its gradient: q's tape against the mirror's tape, and against bumps
report('book CVA: q = mirror', [q('first L')], [M.cvaval(th)], 1e-6)
report('gradient: q tape = mirror tape', q('L 1'), M.cvagrad(th)[1], 1e-4)
fd = np.array(q('.xva.fd[.xva.f;th;1e-6]')); g = np.array(q('L 1'))
print(f'{"gradient: tape vs central bumps, relative":<48} {np.max(np.abs(fd - g)/(1 + np.abs(fd))):10.3g}')

# 6 · capital and oversight: q against the mirror
kx.q('J:.xva.NS!.xva.jac[.xva.ZR] each .xva.CDS .xva.NS; SA:.xva.sacva[L 1;J]')
R = __import__('json').load(open('res.json'))['R']
report('SA-CVA IR, FX, CCS: q = mirror', [q('SA`IR'), q('SA`FX'), q('SA`CCS')], [R['sacva'][k] for k in ('IR', 'FX', 'CCS')], 1e-3)
report('wrong-way CVA, CORVO, b = 1: q = mirror', [q('.xva.wwr[th;`CORVO;1f]')], [R['wwr']['CORVO'][5]], 1e-4)
report('stress, spreads doubled: q = mirror', [q('.xva.sc[0;1;2]')], [R['stress'][4][1]], 1e-4)
