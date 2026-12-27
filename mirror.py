"""xva.q in NumPy, line for line: the figures quoted in the paper. Needs no q.
The tape here is ad.q's tape in Python: the same verbs, the same rules, the same backward pass."""
import numpy as np, json, math

# ======================= the tape: ad.q's verbs and rules =======================
class Tape:
    def __init__(s): s.O, s.A, s.P, s.V = [None], [[]], [None], [None]
    def push(s, o, a, p, v): s.O.append(o); s.A.append(list(a)); s.P.append(p); s.V.append(v); return len(s.V) - 1
    def L(s, x): return x if isinstance(x, Node) else Node(s.push('k', [], None, np.asarray(x, float)))
    def leaf(s, x): return Node(s.push('leaf', [], None, np.asarray(x, float)))
    def v(s, n): return s.V[n.i]
    def op1(s, o, f, x, p=None): x = s.L(x); return Node(s.push(o, [x.i], p, f(s.V[x.i])))
    def op2(s, o, f, x, y): x = s.L(x); y = s.L(y); return Node(s.push(o, [x.i, y.i], None, f(s.V[x.i], s.V[y.i])))
    def ad(s, x, y): return s.op2('ad', np.add, x, y)
    def sb(s, x, y): return s.op2('sb', np.subtract, x, y)
    def ml(s, x, y): return s.op2('ml', np.multiply, x, y)
    def dv(s, x, y): return s.op2('dv', np.divide, x, y)
    def mm(s, x, y): return s.op2('mm', np.dot, x, y)
    def ng(s, x): return s.op1('ng', np.negative, x)
    def ex(s, x): return s.op1('ex', np.exp, x)
    def sm(s, x): return s.op1('sm', np.sum, x)
    def rl(s, x): return s.op1('rl', lambda a: a*(a > 0), x)
    def ix(s, x, i): return s.op1('ix', lambda a: a[i], x, i)
    R = dict(ad=lambda g, v, x, p: (g, g), sb=lambda g, v, x, p: (g, -g),
             ml=lambda g, v, x, p: (g*x[1], g*x[0]), dv=lambda g, v, x, p: (g/x[1], -g*v/x[1]),
             ng=lambda g, v, x, p: (-g,), ex=lambda g, v, x, p: (g*v,), sm=lambda g, v, x, p: (g + 0*x[0],),
             rl=lambda g, v, x, p: (g*(x[0] > 0),))
    def rule(s, o, g, v, x, p):
        if o == 'ix': z = np.zeros_like(x[0]); np.add.at(z, p, g); return (z,)
        if o == 'mm':                                                             # macOS Accelerate flags spurious FP warnings in matmul
            X, Y = x
            with np.errstate(all='ignore'): return s.mmr(g, X, Y)
        return s.R[o](g, v, x, p)
    @staticmethod
    def mmr(g, X, Y):
            if X.ndim == 2 and Y.ndim == 1: return (np.outer(g, Y), g @ X)
            if X.ndim == 1 and Y.ndim == 2: return (Y @ g, np.outer(X, g))
            return (g*Y, g*X)
    @staticmethod
    def unb(g, x): return np.sum(g) if np.ndim(x) == 0 else g          # an atom broadcast forward is summed back
    def grad(s, y):
        G = [0.]*len(s.V); G[y.i] = 1.
        for i in range(y.i, 0, -1):
            if s.O[i] in ('k', 'leaf') or (np.ndim(G[i]) == 0 and G[i] == 0): continue
            x = [s.V[a] for a in s.A[i]]
            for a, d, xx in zip(s.A[i], s.rule(s.O[i], G[i], s.V[i], x, s.P[i]), x): G[a] = G[a] + s.unb(d, xx)
        return G
class Node:
    def __init__(s, i): s.i = i

# ======================= lab data: the VaR paper's generator =======================
def u(s, n):
    o = []
    for _ in range(n): s = 16807*s % 2147483647; o.append(s)
    return np.array(o)/2147483647
def z(s, n): v = u(s, 2*n); return np.sqrt(-2*np.log(v[:n]))*np.cos(2*np.pi*v[n:])

# ======================= market: one curve, one FX rate, Hull–White =======================
ZT = np.array([1., 2., 5., 10.]); ZR = np.array([.036, .034, .033, .034])     # zero-rate pillars, linear, flat ends
S0 = 1.10; RF = .022; SIGS = .09; RHO = -.25                                  # EURUSD, EUR rate, FX vol, FX–rates corr
A = .05; SIG = .01                                                            # Hull–White mean reversion and vol
N = 2000; K = 20; TAU = .25; DEL = 10/250                                     # paths, quarters, accrual, MPoR (10 days)
DAYS = [10, 20, 30, 40]                                                       # margin periods simulated, business days
GRID = TAU*np.arange(1, K+1); U = np.sort(np.concatenate([GRID] + [GRID - d/250 for d in DAYS]))   # t_k and its lags
JG = np.searchsorted(U, GRID); JL = {d: np.searchsorted(U, GRID - d/250) for d in DAYS}           # where they sit in U

def wz(t):                                                                    # interpolation weights on the pillars
    t = np.atleast_1d(np.asarray(t, float)); tt = np.clip(t, ZT[0], ZT[-1]); W = np.zeros((len(t), 4))
    j = np.clip(np.searchsorted(ZT, tt, 'right') - 1, 0, 2); f = (tt - ZT[j])/(ZT[j+1] - ZT[j])
    W[np.arange(len(t)), j] = 1 - f; W[np.arange(len(t)), j+1] = f; return W
def lnP0(zp, t): t = np.atleast_1d(np.asarray(t, float)); return -(t[:, None]*wz(t)) @ zp
Bf = lambda t, T: (1 - np.exp(-A*(T - t)))/A
Vf = lambda t, T: SIG**2/A**2*((T - t) + 2/A*np.exp(-A*(T - t)) - np.exp(-2*A*(T - t))/(2*A) - 1.5/A)   # Var of ∫_t^T x
VI = lambda t: SIG**2/A**2*(t - 2*(1 - np.exp(-A*t))/A + (1 - np.exp(-2*A*t))/(2*A))

def sim(seed=17):
    Z = z(seed, 3*len(U)*N).reshape(3, len(U), N); x = np.zeros(N); I = np.zeros(N); W = np.zeros(N); t0 = 0.
    X, II, WW = [], [], []
    for j, t in enumerate(U):
        d = t - t0; e = np.exp(-A*d); B = (1 - e)/A
        v1 = SIG**2/(2*A)*(1 - e*e); v2 = SIG**2/A**2*(d - 2*B + (1 - e*e)/(2*A)); c = SIG**2/(2*A**2)*(1 - e)**2
        e1 = np.sqrt(v1)*Z[0, j]; e2 = c/np.sqrt(v1)*Z[0, j] + np.sqrt(v2 - c*c/v1)*Z[1, j]
        I = I + x*B + e2; x = x*e + e1; W = W + np.sqrt(d)*(RHO*Z[0, j] + np.sqrt(1 - RHO**2)*Z[2, j]); t0 = t
        X.append(x); II.append(I); WW.append(W)
    return np.array(X), np.array(II), np.array(WW)
X, I, W = sim()
def Gc(j, T): u_ = U[j]; return np.exp(.5*(Vf(u_, T) - Vf(0, T) + Vf(0, u_)) - Bf(u_, T)*X[j])   # P(u,T) = P0(T)/P0(u) · G (Brigo–Mercurio)
DI = np.exp(-I - .5*VI(U)[:, None])                                            # D(0,u) = P0(u) · DI(u)
FXF = np.exp(I + .5*VI(U)[:, None] + SIGS*W - .5*SIGS**2*U[:, None])          # S(u) = S0 e^-rf u / P0(u) · FXF(u)

# ======================= the book: netting sets and CSAs =======================
TR = [  # id netting-set type side notional strike maturity        side: +1 pay fixed / buy EUR
 ('SW1', 'ACME', 'swp',  1, 5e7, .0330, 5.), ('FX1', 'ACME', 'fxf', 1, 2e7, 1.125, 2.), ('SW2', 'ACME', 'swp', -1, 2e7, .0335, 3.),
 ('SW3', 'BOREAL', 'swp', -1, 1e8, .0325, 5.), ('SW4', 'BOREAL', 'swp', 1, 6e7, .0340, 4.), ('FX2', 'BOREAL', 'fxf', -1, 4e7, 1.12, 1.),
 ('SW5', 'CORVO', 'swp', 1, 4e7, .0320, 5.), ('FX3', 'CORVO', 'fxf', 1, 3e7, 1.14, 3.)]
TR = [dict(zip('id ns typ side nt k T'.split(), r)) for r in TR]
NS = ['ACME', 'BOREAL', 'CORVO']
CSA = dict(ACME=None, BOREAL=dict(H=2e6, M=5e5, D=10), CORVO=dict(H=0., M=2.5e5, D=10))  # threshold, MTA, MPoR in days
CDS = dict(ACME=[.0080, .0110, .0140], BOREAL=[.0060, .0075, .0090], CORVO=[.0250, .0300, .0350], BANK=[.0050, .0065, .0080])
REC = .4; SEG = np.array([0., 1., 3., 5.]); SF = .006                         # recovery, hazard segments, funding spread

# ======================= credit: hazards stripped from CDS spreads =======================
QT = TAU*np.arange(0, K+1)
def Hm():                                                                      # time spent in each segment by t_k
    return np.array([[max(0., min(t, SEG[j+1]) - SEG[j]) for j in range(3)] for t in QT])
HM = Hm()
def cdsv(zp, h, s, T):                                                         # protection − premium, per unit notional
    n = int(round(T/TAU)); q = np.exp(-HM[:n+1] @ h); p = np.exp(lnP0(zp, QT[1:n+1]))
    return (1 - REC)*np.sum(p*(q[:-1] - q[1:])) - s*TAU*np.sum(p*q[1:])
def strip(zp, sp):
    h = np.zeros(3)
    for j in range(3):
        lo, hi = 0., 1.
        for _ in range(60):
            h[j] = (lo + hi)/2
            if cdsv(zp, h, sp[j], SEG[j+1]) > 0: hi = h[j]
            else: lo = h[j]
        h[j] = (lo + hi)/2
    return h
def rpv01(zp, h, T): n = int(round(T/TAU)); return TAU*np.sum(np.exp(lnP0(zp, QT[1:n+1]))*np.exp(-HM[1:n+1] @ h))

# ======================= revaluation on the tape: one netting set's value at each sim time =======================
def lnp0(tp, zn, t): return tp.mm(-(np.atleast_1d(t)[:, None]*wz(t)), zn)                 # ln P0(t), a node
def value(tp, th, tr, j, t):                                                    # cash flows after t, valued at u = U[j] <= t
    u_, T = U[j], tr['T']
    if T <= t + 1e-9: return None
    zn = tp.ix(th, [0, 1, 2, 3])
    if tr['typ'] == 'fxf':
        l = lnp0(tp, zn, [u_, T]); lu = tp.ix(l, 0)
        a = tp.ex(tp.sb(tp.ix(l, 1), lu))                                               # P0(T)/P0(u)
        s = tp.ml(tp.ml(tp.ix(th, 4), tp.ex(tp.ng(lu))), math.exp(-RF*T))               # S0 e^-rf T / P0(u)
        f = tp.sb(tp.ml(s, FXF[j]), tp.ml(tp.ml(a, tr['k']), Gc(j, T)))
        return tp.ml(f, tr['side']*tr['nt'])
    Ti = TAU*np.arange(1, int(round(T/TAU)) + 1); Tk = Ti[Ti > t + 1e-9]
    l = lnp0(tp, zn, np.concatenate([[u_, t], Tk]))
    r = tp.ex(tp.sb(tp.ix(l, list(range(1, len(Tk) + 2))), tp.ix(l, [0]*(len(Tk) + 1))))  # P0(t)/P0(u), P0(T_i)/P0(u)
    wc = tr['k']*TAU + (Tk == Tk[-1])
    G = np.array([Gc(j, x) for x in Tk])
    fl = tp.ml(tp.ix(r, 0), Gc(j, t))                                               # P(u,t): the float leg starts at t
    fx = tp.mm(tp.ml(tp.ix(r, list(range(1, len(Tk) + 1))), wc), G)                 # Σ (Kτ + 1 at T_n) P(u,T_i)
    return tp.ml(tp.sb(fl, fx), tr['side']*tr['nt'])
WON = [False]                                                                  # on: theta carries a notional multiplier per trade
def nsv(tp, th, ns, j, t):
    v = [(i, value(tp, th, tr, j, t)) for i, tr in enumerate(TR) if tr['ns'] == ns]
    v = [tp.ml(x, tp.ix(th, 14 + i)) if WON[0] else x for i, x in v if x is not None]
    if not v: return tp.L(np.zeros(N))
    o = v[0]
    for x in v[1:]: o = tp.ad(o, x)
    return o
def expo(tp, th, ns, k, csa):                                                    # (E, V−C) at t_k, both nodes
    v = nsv(tp, th, ns, JG[k], GRID[k])
    if csa is None: return tp.rl(v), v
    vl = nsv(tp, th, ns, JL[csa['D']][k], GRID[k]); hm = csa['H'] + csa['M']                 # classical model: no cash flows in the MPoR
    rc = tp.rl(tp.sb(vl, hm)); hc = csa.get('HC', 0.)                              # collateral held, after any haircut stress
    c = tp.sb(tp.ml(rc, 1 - hc) if hc else rc, tp.rl(tp.sb(tp.ng(vl), hm)))
    w = tp.sb(v, c)
    if 'IMV' in csa: w = tp.sb(w, csa['IMV'][k])                                 # initial margin held, called at t - MPoR
    return tp.rl(w), w
def disc(tp, th, k): return tp.ml(tp.ex(tp.ix(lnp0(tp, tp.ix(th, [0, 1, 2, 3]), [GRID[k]]), 0)), DI[JG[k]])  # D(0,t_k) per path
def cva(tp, th, ns, hix, csa):
    q = tp.ex(tp.ng(tp.mm(HM, tp.ix(th, hix)))); dpd = tp.sb(tp.ix(q, list(range(K))), tp.ix(q, list(range(1, K+1))))
    o = None
    for k in range(K):
        e, _ = expo(tp, th, ns, k, csa); ee = tp.ml(tp.sm(tp.ml(disc(tp, th, k), e)), 1/N)
        t = tp.ml(ee, tp.ix(dpd, k)); o = t if o is None else tp.ad(o, t)
    return tp.ml(o, 1 - REC)
HIX = dict(ACME=[5, 6, 7], BOREAL=[8, 9, 10], CORVO=[11, 12, 13])
def theta(zp=ZR, s0=S0, sp=CDS):
    h = np.concatenate([strip(zp, sp[c]) for c in NS]); return np.concatenate([zp, [s0], h])
def cvaall(th, which=NS):
    tp = Tape(); t = tp.leaf(th); o = None
    for c in which:
        x = cva(tp, t, c, HIX[c], CSA[c]); o = x if o is None else tp.ad(o, x)
    return tp, t, o
def cvaval(th, which=NS): tp, t, o = cvaall(th, which); return float(tp.v(o))
def cvagrad(th, which=NS): tp, t, o = cvaall(th, which); return float(tp.v(o)), tp.grad(o)[t.i]

# ======================= exposure profiles: values off the tape =======================
def profiles(th, ns, csa):
    tp = Tape(); t = tp.leaf(th); E, NE, DE, DNE = [], [], [], []
    for k in range(K):
        e, w = expo(tp, t, ns, k, csa); d = tp.v(disc(tp, t, k)); ev = tp.v(e); wv = tp.v(w)
        E.append(ev); NE.append(np.minimum(wv, 0)); DE.append(d*ev); DNE.append(d*np.minimum(wv, 0))
    E, NE, DE, DNE = map(np.array, (E, NE, DE, DNE))
    m = math.ceil(N*.975 - 1e-9); pfe = np.sort(E, 1)[:, m - 1]
    ee = E.mean(1); eee = np.maximum.accumulate(ee)
    return dict(EE=ee, PFE=pfe, ENE=NE.mean(1), EEs=DE.mean(1), ENEs=DNE.mean(1),
                EPE=ee[:4].mean(), EEPE=eee[:4].mean(), EAD=1.4*eee[:4].mean(), E=E, W=None)
def nsvals(th, ns):
    tp = Tape(); t = tp.leaf(th); return np.array([tp.v(nsv(tp, t, ns, j, GRID[np.searchsorted(GRID, U[j] - 1e-9)])) for j in range(len(U))])

# ======================= CVA, DVA, FVA from the profiles =======================
def Q(h): return np.exp(-HM @ h)
def cva_p(p, h): q = Q(h); return (1 - REC)*np.sum(p['EEs']*(q[:-1] - q[1:]))
def dva_p(p, hb): q = Q(hb); return -(1 - REC)*np.sum(p['ENEs']*(q[:-1] - q[1:]))
def fva_p(p, h, hb):
    s = Q(h)[1:]*Q(hb)[1:]; fca = SF*TAU*np.sum(p['EEs']*s); fba = SF*TAU*np.sum(p['ENEs']*s); return fca, fba

# ======================= wrong-way risk: hazard = exp(a_k + b·V/1e7) (Hull & White, 2012) =======================
def wwr(th, ns, b):
    h = th[HIX[ns]]; q = Q(h); V = nsvals(th, ns)[JG]; p = profiles(th, ns, CSA[ns]); DE = None
    tp = Tape(); t = tp.leaf(th)
    DE = np.array([tp.v(disc(tp, t, k))*tp.v(expo(tp, t, ns, k, CSA[ns])[0]) for k in range(K)])
    S = np.ones(N); o = 0.
    for k in range(K):
        lo, hi = -30., 5.
        for _ in range(80):
            a = (lo + hi)/2; m = np.mean(S*np.exp(-np.exp(a + b*V[k]/1e7)*TAU))
            if m > q[k+1]: lo = a
            else: hi = a
        a = (lo + hi)/2; S1 = S*np.exp(-np.exp(a + b*V[k]/1e7)*TAU)
        o += np.mean(DE[k]*(S - S1)); S = S1
    return (1 - REC)*o

def field(th, ns, b, nb=40):                                                     # the CVA weather field: paths x dates
    h = th[HIX[ns]]; q = Q(h); V = nsvals(th, ns)[JG]
    tp = Tape(); t = tp.leaf(th)
    DE = np.array([tp.v(disc(tp, t, k))*tp.v(expo(tp, t, ns, k, CSA[ns])[0]) for k in range(K)])
    S = np.ones(N); W = np.zeros((K, N))
    for k in range(K):
        lo, hi = -30., 5.
        for _ in range(80):
            a = (lo + hi)/2; m = np.mean(S*np.exp(-np.exp(a + b*V[k]/1e7)*TAU))
            if m > q[k+1]: lo = a
            else: hi = a
        a = (lo + hi)/2; S1 = S*np.exp(-np.exp(a + b*V[k]/1e7)*TAU); W[k] = (1 - REC)*(S - S1); S = S1
    o = np.argsort(V.mean(axis=0), kind='stable'); g = np.array_split(o, nb)       # paths ranked by mean value, in bins
    bm = lambda A: np.array([[A[k, i].mean() for i in g] for k in range(K)])
    return dict(DE=bm(DE), W=bm(W), C=bm(DE*W), cva=float(np.mean(np.sum(DE*W, axis=0))), n=[len(i) for i in g])

# ======================= initial margin: SIMM-shaped delta IM on every path =======================
# Sensitivities of each path's netting-set value to the four zero pillars and to spot, by bumping theta:
# a pillar bump moves P0(T)/P0(t) and so shifts the time-t curve on every path at once.
IMRW = np.array([70., 61., 55., 55.]); IMFX = 7.4; IMPSI = .27                   # bp per pillar, per 1% of spot, IR-FX corr: illustrative
def nsv_at(th, ns, j, t): tp = Tape(); return tp.v(nsv(tp, tp.leaf(th), ns, j, t))
def imsens(th, ns, j, t, h=1e-4):
    d = [(nsv_at(th + h*(np.arange(len(th)) == i), ns, j, t) - nsv_at(th - h*(np.arange(len(th)) == i), ns, j, t))/(2*h)*1e-4 for i in range(4)]
    e = .01*th[4]*(np.arange(len(th)) == 4)
    return np.array(d), (nsv_at(th + e, ns, j, t) - nsv_at(th - e, ns, j, t))/2          # $ per bp by pillar; $ per 1% of spot
def im_at(th, ns, j, t):
    d, fx = imsens(th, ns, j, t); ws = IMRW[:, None]*d
    ir = np.sqrt(np.maximum(np.einsum('in,ij,jn->n', ws, IRC, ws), 0)); f = np.abs(IMFX*fx)
    return np.sqrt(ir*ir + f*f + 2*IMPSI*ir*f)
def imcube(th, ns): D = CSA[ns]['D']; return np.array([im_at(th, ns, JL[D][k], GRID[k]) for k in range(K)])   # IM at t - MPoR
def cvaval_csa(th, ns, csa):                                                     # one netting set's CVA on the tape, under given CSA terms
    tp = Tape(); return float(tp.v(cva(tp, tp.leaf(th), ns, HIX[ns], csa)))
def withim(ns, IMV): c = dict(CSA[ns]); c['IMV'] = IMV; return c
def mva(IMV, th, ns):                                                            # funding the IM we post: symmetric, so the same amount
    tp = Tape(); t = tp.leaf(th); D = np.array([tp.v(disc(tp, t, k)) for k in range(K)])
    s = Q(th[HIX[ns]])[1:]*Q(strip(ZR, CDS['BANK']))[1:]
    return SF*TAU*np.sum((D*IMV).mean(1)*s)
def imgap(th, ns, IMV):                                                          # the move over the MPoR against the IM called before it
    D = CSA[ns]['D']; V = nsvals(th, ns); dv = np.array([V[JG[k]] - lagval(th, ns, k) for k in range(K)])
    return dict(breach=float((dv > IMV).mean()), gap=float(np.where(dv > IMV, dv - IMV, 0).mean()))
def lagval(th, ns, k): return nsv_at(th, ns, JL[CSA[ns]['D']][k], GRID[k])
def contingent(th, ns, IMV, k=3):                                                # bank downgraded: threshold to 0 and IM posted
    c = CSA[ns]; V = nsvals(th, ns)[JG[k]]
    now = np.maximum(-V - c['H'] - c['M'], 0); after = np.maximum(-V - c['M'], 0) + IMV[k]
    o = after - now; m = math.ceil(N*.99 - 1e-9) - 1
    return dict(mean=float(o.mean()), p99=float(np.sort(o)[m]))
# ---- ratings: S&P's average one-year transitions, in % (CreditMetrics, 1997, table 1.8)
RT = 'AAA AA A BBB BB B CCC D'.split()
RP0 = np.array([[90.81, 8.33, .68, .06, .12, 0, 0, 0], [.7, 90.65, 7.79, .64, .06, .14, .02, 0], [.09, 2.27, 91.05, 5.52, .74, .26, .01, .06], [.02, .33, 5.95, 86.93, 5.3, 1.17, .12, .18],
                [.03, .14, .67, 7.73, 80.53, 8.84, 1, 1.06], [0, .11, .24, .43, 6.48, 83.46, 4.07, 5.2], [.22, 0, .22, 1.3, 2.38, 11.24, 64.86, 19.79], [0, 0, 0, 0, 0, 0, 0, 100.]])
RP = RP0/RP0.sum(1)[:, None]
def rlog(A):                                                                     # 2(Z + Z^3/3 + ...), Z = (A-I) inv(A+I)
    I_ = np.eye(len(A)); Z = (A - I_) @ np.linalg.inv(A + I_); W_ = Z @ Z; T_, S_, k = Z, Z, 1.
    while abs(T_).max()/k > 1e-17: T_ = T_ @ W_; k += 2; S_ = S_ + T_/k
    return 2*S_
def rexp(A):                                                                     # halve, add up the series, square back
    n = max(0, 1 + math.ceil(math.log2(max(1e-300, abs(A).sum(1).max())))); B_ = A/2**n; T_ = S_ = np.eye(len(A))
    for k in range(1, 19): T_ = T_ @ B_/k; S_ = S_ + T_
    for _ in range(n): S_ = S_ @ S_
    return S_
def rrow(a, i):                                                                  # the nearest row with sum 0 and no negative rate
    f = lambda l: np.where(np.arange(len(a)) == i, a - l, np.maximum(0, a - l)); lo, hi = -abs(a).max(), abs(a).max()
    for _ in range(60):
        mm = (lo + hi)/2
        if f(mm).sum() > 0: lo = mm
        else: hi = mm
    return f((lo + hi)/2)
def rgen(P_): L_ = rlog(P_); return np.array([rrow(L_[i], i) for i in range(len(L_))])
def rat(G, t): return rexp(G*t)                                                  # transitions over t years, any t
def rtrig(G, i, j, t): H_ = G.copy(); H_[j:] = 0; return 1 - rat(H_, t)[i, :j].sum()   # touched rating j or worse by t
def rclock(G, i, pd, T):                                                         # how much faster than history time must run
    lo, hi = 0., 100.
    for _ in range(50):
        mm = (lo + hi)/2
        if pd > rat(G, mm*T)[i, -1]: lo = mm
        else: hi = mm
    return (lo + hi)/2
RG = rgen(RP)
def contall(th, ns, IMV): c = CSA[ns]; V = nsvals(th, ns)[JG]; return np.maximum(-V - c['M'], 0) + IMV - np.maximum(-V - c['H'] - c['M'], 0)
def trigcost(th, ns, IMV, G, i, j):                                              # funding the extra collateral once downgraded
    o = contall(th, ns, IMV); tp = Tape(); t = tp.leaf(th); D = np.array([tp.v(disc(tp, t, k)) for k in range(K)])
    p = np.array([rtrig(G, i, j, t_) - rat(G, t_)[i, -1] for t_ in GRID]); return SF*TAU*np.sum(p*Q(th[HIX[ns]])[1:]*(D*o).mean(1))
def trigcall(th, ns, IMV, G, i, j): o = contall(th, ns, IMV)[:4].mean(1); return np.sum(o*np.diff([0] + [rtrig(G, i, j, t) for t in GRID[:4]]))
def collbal(th, ns):                                                             # E[D(0,t) C(t)]: the collateral we hold, discounted
    tp = Tape(); t = tp.leaf(th); out = []
    for k in range(K):
        e, w = expo(tp, t, ns, k, CSA[ns]); v = tp.v(nsv(tp, t, ns, JG[k], GRID[k])); out.append(float((tp.v(disc(tp, t, k))*(v - tp.v(w))).mean()))
    return np.array(out)

# ======================= SA-CVA: MAR50, delta only, no hedges =======================
IRW = np.array([.0111, .0093, .0074, .0074]); IRC = np.array([[1, .91, .72, .55], [.91, 1, .87, .72], [.72, .87, 1, .91], [.55, .72, .91, 1]])
FXW = .11
CSB = dict(ACME=(3, 'IG', .03), BOREAL=(2, 'IG', .05), CORVO=(7, 'HY', .12))
GAM = {(2, 3): .05, (2, 7): 0., (3, 7): 0.}
def sacva(g, J):
    ws = IRW*g[:4]; kir = math.sqrt(ws @ IRC @ ws)
    kfx = abs(FXW*g[4]*S0)
    Kb, Sb, cs = {}, {}, {}
    for c in NS:
        s = J[c].T @ g[HIX[c]]; w = CSB[c][2]*s; cs[c] = s
        C = np.full((3, 3), .9); np.fill_diagonal(C, 1); Kb[c] = math.sqrt(w @ C @ w); Sb[c] = max(-Kb[c], min(Kb[c], w.sum()))
    tot = sum(Kb[c]**2 for c in NS)
    for i, a in enumerate(NS):
        for b in NS[i+1:]:
            gm = GAM[tuple(sorted((CSB[a][0], CSB[b][0])))]; tot += 2*gm*Sb[a]*Sb[b]
    kcs = math.sqrt(tot)
    return dict(IR=kir, FX=kfx, CCS=kcs, total=kir + kfx + kcs, Kb=Kb, cs=cs, irws=ws)

# ======================= the margin period, stretched =======================
# CRE52.50-52: 10 days; 20 with over 5,000 trades or illiquid collateral; doubled after more than two disputes
# in the last two quarters. Internally, aged or failed payments and concentration add their own days.
MPA = dict(BOREAL=dict(trades=3, illiq=False, disputes=0, aged=6, conc=0), CORVO=dict(trades=2, illiq=True, disputes=1, aged=0, conc=8))
def mpreg(a): return (20 if a['trades'] > 5000 or a['illiq'] else 10)*(2 if a['disputes'] > 2 else 1)
def mpint(a): return min(40, 10*math.ceil((mpreg(a) + a['aged'] + a['conc'])/10))           # up to the next simulated lag
def withd(c, d): return dict(CSA[c], D=d)

# ======================= SA-CCR (CRE52), leverage (LEV30), NSFR: what each counterparty consumes =======================
RWS = dict(ACME=.75, BOREAL=.30, CORVO=1.00)                                   # CRE20: BBB corporate, A bank, BB corporate
CASHVM = dict(ACME=False, BOREAL=True, CORVO=False)                            # variation margin in eligible cash?
def pv0(tr):
    T = tr['T']
    if tr['typ'] == 'fxf': return tr['side']*tr['nt']*(S0*math.exp(-RF*T) - tr['k']*math.exp(lnP0(ZR, [T])[0]))
    Ti = TAU*np.arange(1, int(round(T/TAU)) + 1); P = np.exp(lnP0(ZR, Ti))
    return tr['side']*tr['nt']*(1 - P[-1] - tr['k']*TAU*P.sum())
def coll(v, csa): hm = csa['H'] + csa['M']; return max(v - hm, 0) - max(-v - hm, 0)
def addon(ns, mf):
    D = np.zeros(3); fx = 0.
    for tr in TR:
        if tr['ns'] != ns: continue
        if tr['typ'] == 'swp':
            d = tr['nt']*(1 - math.exp(-.05*tr['T']))/.05; b = 0 if tr['T'] < 1 else 1 if tr['T'] <= 5 else 2
            D[b] += tr['side']*d*mf
        else: fx += tr['side']*tr['nt']*S0*mf
    en = math.sqrt(D[0]**2 + D[1]**2 + D[2]**2 + 1.4*D[0]*D[1] + 1.4*D[1]*D[2] + .6*D[0]*D[2])
    return .005*en + .04*abs(fx)
def saccr(ns, days=None):
    v = sum(pv0(tr) for tr in TR if tr['ns'] == ns); csa = CSA[ns]
    au = addon(ns, 1.); rcu = max(v, 0); mu = min(1, .05 + .95*math.exp(v/(2*.95*au))); eu = 1.4*(rcu + mu*au)
    if csa is None: return dict(V=v, C=0., RC=rcu, addon=au, mult=mu, EAD=eu, EADu=eu)
    days = days or mpreg(MPA[ns]); c = coll(v, csa); am = addon(ns, 1.5*math.sqrt(days/250))
    rc = max(v - c, csa['H'] + csa['M'], 0); m = min(1, .05 + .95*math.exp((v - c)/(2*.95*am)))
    return dict(V=v, C=c, RC=rc, addon=am, mult=m, EAD=min(1.4*(rc + m*am), eu), EADu=eu)
def lev(ns):
    v = sum(pv0(tr) for tr in TR if tr['ns'] == ns); csa = CSA[ns]
    c = coll(v, csa) if csa is not None and CASHVM[ns] else 0.
    return 1.4*(max(v - max(c, 0), 0) + addon(ns, 1.))                             # multiplier 1, unmargined add-on
def nsfr():
    vs = {c: sum(pv0(tr) for tr in TR if tr['ns'] == c) for c in NS}
    vm = {c: (coll(vs[c], CSA[c]) if CSA[c] is not None and CASHVM[c] else 0.) for c in NS}
    nd = {c: vs[c] - vm[c] for c in NS}
    A = sum(max(x, 0) for x in nd.values()); Lb = sum(max(-x, 0) for x in nd.values()); gl = sum(max(-x, 0) for x in vs.values())
    return dict(assets=A, liab=Lb, gross=gl, RSF=max(A - Lb, 0) + .05*gl, sa={c: max(nd[c], 0) + .05*max(-vs[c], 0) for c in NS})
COC = .10; LEVMIN = .03                                                       # hurdle rate on capital, minimum leverage ratio

# ======================= exposure explain: market, then trades, then collateral =======================
NEWTR = dict(id='SW6', ns='BOREAL', typ='swp', side=1, nt=3e7, k=.0338, T=3.)     # today's new trade: pay fixed 3y
def withtr(tr, f):
    TR.append(tr)
    try: return f()
    finally: TR.pop()
def pfex(th, th1, ns, tr, csa1):
    m = lambda p: dict(EEPE=p['EEPE'], PFE=float(p['PFE'].max()))
    a = m(profiles(th, ns, CSA[ns])); b = m(profiles(th1, ns, CSA[ns]))
    c = withtr(tr, lambda: m(profiles(th1, ns, CSA[ns]))); d = withtr(tr, lambda: m(profiles(th1, ns, csa1)))
    return {k: dict(yesterday=a[k], market=b[k] - a[k], trades=c[k] - b[k], collateral=d[k] - c[k], today=d[k]) for k in a}

# ======================= controls on the cube: each returns the rows that are wrong =======================
def ck_shape(cube): return [(ns, k) for ns, V in cube.items() for k, v in enumerate(V) if len(v) != N or not np.all(np.isfinite(v))]
def ck_ref(): return [t['id'] for t in TR if t['ns'] not in CSA or t['ns'] not in CDS] + [t['id'] for t in TR if [x['id'] for x in TR].count(t['id']) > 1]
def ck_recon(th, ns, k):                                                         # the netting set = the sum of its trades
    tp = Tape(); t = tp.leaf(th); v = tp.v(nsv(tp, t, ns, JG[k], GRID[k]))
    s = sum(tp.v(x) for x in (value(tp, t, tr, JG[k], GRID[k]) for tr in TR if tr['ns'] == ns) if x is not None)
    return float(np.max(np.abs(v - s)))
def ck_mart(): return [float(U[j]) for j in range(len(U)) if abs(DI[j].mean() - 1) > 3*DI[j].std()/math.sqrt(N)]

# ======================= pricing a new deal =======================
def without(tid, f):
    i = [t['id'] for t in TR].index(tid); tr = TR.pop(i)
    try: return f()
    finally: TR.insert(i, tr)
def euler(th):                                                                   # each trade's share: w_i dCVA/dw_i at w = 1
    WON[0] = True
    try: v, g = cvagrad(np.concatenate([th, np.ones(len(TR))]))
    finally: WON[0] = False
    return v, g[14:]
def annuity(T): Ti = TAU*np.arange(1, int(round(T/TAU)) + 1); return TAU*np.sum(np.exp(lnP0(ZR, Ti)))
def kfac(T): Ti = TAU*np.arange(1, int(round(T/TAU)) + 1); return TAU*np.sum(np.exp(lnP0(ZR, Ti))*(T - Ti + TAU)/T)  # capital amortising to zero
def xvans(th, ns):
    p = profiles(th, ns, CSA[ns]); hb = strip(ZR, CDS['BANK']); fc, fb = fva_p(p, th[HIX[ns]], hb)
    return dict(cva=cva_p(p, th[HIX[ns]]), fva=fc + fb, cap=.08*RWS[ns]*saccr(ns)['EAD'])
def quote(th, tr):
    a = xvans(th, tr['ns']); b = withtr(tr, lambda: xvans(th, tr['ns']))
    d = {k: b[k] - a[k] for k in a}; kva = COC*d['cap']*kfac(tr['T'])
    tot = d['cva'] + d['fva'] + kva
    return dict(cva=d['cva'], fva=d['fva'], dcap=d['cap'], kva=kva, total=tot, bp=1e4*tot/(tr['nt']*annuity(tr['T'])))

# ======================= securities financing: a repo and a securities loan with DOVER =======================
# Two master agreements (GMRA for the repo, GMSLA for the loan) are two netting sets: they do not net with each other.
# Margined daily; the margin period for repo-style SFTs is 5 business days (CRE22). Collateral prices are drawn on their own seed.
SFT = [dict(id='RP1', agr='GMRA', kind='repo', lent=5e7, coll=5.1e7, vol=.04, hsup=.02),     # lend cash, hold govt bonds
       dict(id='SL1', agr='GMSLA', kind='sec', lent=2e7, coll=2.1e7, vol=.25, hsup=.20)]      # lend equities, hold cash
SFTD = 5; SFTH = .03; SFTRW = 1.00                                                            # MPoR days, hazard, risk weight
ZS = z(23, 2*N).reshape(2, N)
def sftg(t, z_, d=SFTD): v = t['vol']*math.sqrt(d/250); return np.exp(v*z_ - .5*v*v)          # collateral or loaned-stock move
def sftE(t, z_, shock=0.):
    g = sftg(t, z_)*(1 + shock)
    return np.maximum(t['lent'] - t['coll']*g, 0) if t['kind'] == 'repo' else np.maximum(t['lent']*g - t['coll'], 0)
def sfts(shock=(0., 0.)):
    E = [sftE(t, ZS[i], shock[i]) for i, t in enumerate(SFT)]
    m99 = math.ceil(N*.99 - 1e-9) - 1
    out = {t['id']: dict(EE=float(E[i].mean()), PFE=float(np.sort(E[i])[m99]), hit=float((E[i] > 0).mean())) for i, t in enumerate(SFT)}
    tot = E[0] + E[1]; net = np.maximum(sum(np.where(t['kind'] == 'repo', t['lent'] - t['coll']*sftg(t, ZS[i])*(1 + shock[i]), t['lent']*sftg(t, ZS[i])*(1 + shock[i]) - t['coll']) for i, t in enumerate(SFT)), 0)
    out['DOVER'] = dict(EE=float(tot.mean()), PFE=float(np.sort(tot)[m99]), netEE=float(net.mean()), netPFE=float(np.sort(net)[m99]))
    return out
def suff(t):                                                                     # margin sufficiency: buffer against the 99% 5-day move
    g = sftg(t, ZS[SFT.index(t)]); m = math.ceil(N*.99 - 1e-9) - 1
    move = (1 - np.sort(g)[N - 1 - m]) if t['kind'] == 'repo' else (np.sort(g)[m] - 1)    # bonds falling, or the stock lent rising
    buf = t['coll']/t['lent'] - 1 if t['kind'] == 'sec' else 1 - t['lent']/t['coll']
    return dict(buffer=buf, move99=float(move), ratio=buf/float(move))
def cre22(t):                                                                    # CRE22 comprehensive approach, 10-day haircuts scaled to 5 days
    sc = math.sqrt(SFTD/10)
    if t['kind'] == 'repo': return max(0., t['lent'] - t['coll']*(1 - t['hsup']*sc))
    return max(0., t['lent']*(1 + t['hsup']*sc) - t['coll'])
def sftcva(ee): return (1 - REC)*ee*(1 - math.exp(-SFTH))                     # one year, rolled, EE flat

# ======================= settlement: the receivable on delivery day =======================
# Without payment-versus-payment the bank can pay its leg and not yet receive the other: the whole receivable is at risk
# for the settlement window. With PvP (CLS) only the mark-to-market is. Nominal amounts on the day, from the paths.
def settle(tr):
    if np.abs(GRID - tr["T"]).min() > 1e-9: raise ValueError("off grid")             # no interpolation: off-grid is refused
    T = tr['T']; k = int(np.searchsorted(GRID, T - 1e-9)); S = S0*math.exp(-RF*T)/math.exp(lnP0(ZR, [T])[0])*FXF[JG[k]]
    rec = tr['nt']*S if tr['side'] > 0 else np.full(N, tr['nt']*tr['k'])           # buying EUR: receive euros; selling: dollars
    mtm = np.maximum(tr['side']*tr['nt']*(S - tr['k']), 0); m = math.ceil(N*.975 - 1e-9) - 1
    return dict(T=T, EE=float(rec.mean()), PFE=float(np.sort(rec)[m]), pvpEE=float(mtm.mean()), pvpPFE=float(np.sort(mtm)[m]))

# ======================= CVA VaR: the xVA desk's own P&L, on the VaR paper's history =======================
# The VaR paper's generator, line for line: H = .var.hist 501, I = .var.isp H, the window of days 1..500.
VS = 500; ISS = ['AXL', 'BRN', 'CVO']; BETA = np.array([.8, 1.2, 1.5]); IDIO = np.array([2., 4., 6.])
def hist(n, w=range(40)):
    zz = z(7, 6*n).reshape(6, n); m = zz[0]; v = 1 + 1.5*np.isin(np.arange(n), list(w))
    return dict(eq=v*.012*(.8*m + .6*zz[1]), fx=v*.006*(.3*m + .954*zz[2]), ir=v*6*(.4*m + .917*zz[3]),
                cs=v*3*(.714*zz[4] - .7*m), vo=v*.01*(.714*zz[5] - .7*m), v=v)
def isp(Hh): n = len(Hh['cs']); e = z(11, 3*n).reshape(3, n); return {s: BETA[i]*Hh['cs'] + Hh['v']*IDIO[i]*e[i] for i, s in enumerate(ISS)}
HMAP = dict(ACME='AXL', BOREAL='BRN', CORVO='CVO')                                 # each counterparty rides one issuer series
HAX = 'hist.1d.1-500'
_H = hist(VS + 1); _I = isp(_H)
HW = {k: v[1:VS + 1] for k, v in _H.items()}; IW = {k: v[1:VS + 1] for k, v in _I.items()}
def hsp(d): sp = dict(CDS); sp.update({c: [max(1e-4, s + 1e-4*IW[HMAP[c]][d]) for s in CDS[c]] for c in NS}); return sp
def hth(d): return theta(ZR + 1e-4*HW['ir'][d], S0*(1 + HW['fx'][d]), hsp(d))     # day d's move, applied to today's theta
def hess(th, h=1e-4):
    G = np.array([(cvagrad(th + h*(np.arange(len(th)) == j))[1] - cvagrad(th - h*(np.arange(len(th)) == j))[1])/(2*h) for j in range(len(th))])
    return .5*(G + G.T)
def cvastr(th):                                                                  # desk P&L = minus the change in CVA, per day
    c0, g = cvagrad(th); Hs = hess(th); D = np.array([hth(d) for d in range(VS)]) - th
    with np.errstate(all='ignore'): return _cvastr(th, c0, g, Hs, D)        # Accelerate's matmul warns spuriously on macOS
def _cvastr(th, c0, g, Hs, D):
    fr = -(np.array([cvaval(th + D[d]) for d in range(VS)]) - c0); dl = -(D @ g)
    dg = dl - .5*np.einsum('di,ij,dj->d', D, Hs, D)
    return dict(fr=fr, dl=dl, dg=dg, ir=-(D[:, :4] @ g[:4]), fx=-(D[:, 4]*g[4]), cr=-(D[:, 5:] @ g[5:])), Hs
def vvar(a, x): return -np.sort(x)[math.ceil(len(x)*(1 - a) - 1e-9) - 1]
def ves(a, x): return -np.sort(x)[:math.ceil(len(x)*(1 - a) - 1e-9)].mean()
def reseed(seed, f):                                                            # another run: new paths, same everything else
    global X, I, W, DI, FXF
    old = X, I, W, DI, FXF; X, I, W = sim(seed)
    DI = np.exp(-I - .5*VI(U)[:, None]); FXF = np.exp(I + .5*VI(U)[:, None] + SIGS*W - .5*SIGS**2*U[:, None])
    try: return f()
    finally: X, I, W, DI, FXF = old

# ======================= the gate: a new trade against the limits, by how it moves them =======================
LIM = dict(ACME=(200., 5e6), BOREAL=(300., 5e6), CORVO=(100., 2e6))             # CS01 $/bp, peak PFE
def mkt(dz, fx, ds): return (ZR + dz, S0*fx, {c: [s + ds for s in CDS[c]] for c in CDS})
CRASH = mkt(-.0075, .95, .015)                                                   # the series' shared shock, on this book
def lim1(mk, ns):
    th = theta(*mk); g = cvagrad(th)[1]; J = {}
    for c in NS:
        Jc = np.zeros((3, 3))
        for j in range(3):
            e = 1e-6*(np.arange(3) == j); Jc[:, j] = (strip(mk[0], np.array(mk[2][c]) + e) - strip(mk[0], np.array(mk[2][c]) - e))/2e-6
        J[c] = Jc
    return dict(cs01=1e-4*float(sum(J[ns].T @ g[HIX[ns]])), pfe=float(max(profiles(th, ns, CSA[ns])['PFE'])))
def cdscs01(mk, ns, n): return n*1e-4*rpv01(mk[0], strip(mk[0], mk[2][ns]), 5.)
def gate(mk, tr):
    ns = tr['ns']; a = lim1(mk, ns)
    b = dict(cs01=a['cs01'] - cdscs01(mk, ns, tr['nt']), pfe=a['pfe']) if tr['typ'] == 'cds' else withtr(tr, lambda: lim1(mk, ns))
    rows = [dict(metric=m, before=a[m], after=b[m], limit=LIM[ns][i], ok=bool(b[m] <= LIM[ns][i] or b[m] <= a[m])) for i, m in enumerate(('cs01', 'pfe'))]
    return dict(accept=all(r['ok'] for r in rows), rows=rows)
GREC = dict(id='SW8', ns='BOREAL', typ='swp', side=-1, nt=3e7, k=.0338, T=3.)   # receive fixed 3y: adds to BOREAL
GCDS = dict(id='CD1', ns='BOREAL', typ='cds', side=1, nt=2.5e5, k=float('nan'), T=5.)   # buy 5y protection

if __name__ == '__main__':
    R = {}; th = theta()
    # the martingale checks: the simulation prices today's curve and today's FX forward
    R['mart'] = dict(D=float(np.abs(DI.mean(1) - 1).max()), DP=float(max(abs(np.mean(DI[j]*Gc(j, 5.)) - 1) for j in range(len(U)))),
                     FX=float(np.abs((DI*FXF).mean(1) - 1).max()))
    print('martingale', R['mart'])
    H = {c: strip(ZR, CDS[c]) for c in CDS}; R['haz'] = {c: list(H[c]) for c in H}
    print('hazards', H, 'reprice', max(abs(cdsv(ZR, H[c], CDS[c][j], SEG[j+1])) for c in H for j in range(3)))
    # values at t=0 (deterministic): the first lag date is close; report today's PV analytically
    def pv0(tr):
        T = tr['T']
        if tr['typ'] == 'fxf': return tr['side']*tr['nt']*(S0*math.exp(-RF*T) - tr['k']*math.exp(lnP0(ZR, [T])[0]))
        Ti = TAU*np.arange(1, int(round(T/TAU)) + 1); P = np.exp(lnP0(ZR, Ti))
        return tr['side']*tr['nt']*(1 - P[-1] - tr['k']*TAU*P.sum())
    R['pv0'] = {tr['id']: pv0(tr) for tr in TR}; print('pv0', {k: round(v) for k, v in R['pv0'].items()})
    R['par'] = {tr['id']: (1 - np.exp(lnP0(ZR, [tr['T']]))[0])/(TAU*np.exp(lnP0(ZR, TAU*np.arange(1, int(round(tr['T']/TAU)) + 1))).sum()) for tr in TR if tr['typ'] == 'swp'}
    R['fwd'] = {tr['id']: S0*math.exp(-RF*tr['T'])/math.exp(lnP0(ZR, [tr['T']])[0]) for tr in TR if tr['typ'] == 'fxf'}
    print('par', R['par'], 'fwd', R['fwd'])
    P = {}; R['prof'] = {}; R['xva'] = {}
    for c in NS:
        for lab, csa in (('unc', None), ('csa', CSA[c])):
            if lab == 'csa' and csa is None: continue
            p = profiles(th, c, csa); P[(c, lab)] = p
            R['prof'][c + '|' + lab] = dict(EE=list(p['EE']), PFE=list(p['PFE']), ENE=list(p['ENE']), EPE=p['EPE'], EEPE=p['EEPE'], EAD=p['EAD'],
                                            peakPFE=float(p['PFE'].max()), cva=cva_p(p, H[c]), dva=dva_p(p, H['BANK']), fva=fva_p(p, H[c], H['BANK']))
            print(c, lab, 'EPE', round(p['EPE']), 'EEPE', round(p['EEPE']), 'peak PFE', round(p['PFE'].max()), 'CVA', round(cva_p(p, H[c])),
                  'DVA', round(dva_p(p, H['BANK'])), 'FVA', [round(x) for x in fva_p(p, H[c], H['BANK'])])
    # the tape: CVA and its gradient in one backward pass; then bumps to check it
    cv, g = cvagrad(th); R['cva'] = cv; R['grad'] = list(g); print('CVA total', cv)
    for c in NS: R['cva_' + c] = cvaval(th, [c]); print(c, R['cva_' + c])
    fd = []
    for i in range(len(th)):
        hh = 1e-6 if i != 4 else 1e-5; e = np.zeros(len(th)); e[i] = hh
        fd.append((cvaval(th + e) - cvaval(th - e))/(2*hh))
    R['fd'] = fd; print('grad', np.round(g, 1)); print('fd  ', np.round(fd, 1)); print('max rel', max(abs(np.array(fd) - g)/(abs(np.array(fd)) + 1)))
    # dh/ds: the bootstrap's Jacobian, by central differences (it is cheap; the tape does the expensive part)
    J = {}
    for c in NS:
        Jc = np.zeros((3, 3))
        for j in range(3):
            e = 1e-6*(np.arange(3) == j); a = strip(ZR, np.array(CDS[c]) + e); b = strip(ZR, np.array(CDS[c]) - e); Jc[:, j] = (a - b)/2e-6
        J[c] = Jc
    R['J'] = {c: J[c].tolist() for c in NS}
    sa = sacva(np.array(g), J); R['sacva'] = dict(IR=sa['IR'], FX=sa['FX'], CCS=sa['CCS'], total=sa['total'], Kb=sa['Kb'], cs={c: list(sa['cs'][c]) for c in NS}, irws=list(sa['irws']))
    print('SA-CVA', {k: (round(v) if isinstance(v, float) else v) for k, v in sa.items()})
    R['cs01'] = {c: list(sa['cs'][c]*1e-4) for c in NS}; print('CS01 per bp', R['cs01'])
    # wrong-way risk
    BS = [-2, -1, -.5, 0, .5, 1, 2]; R['wwr'] = {c: [wwr(th, c, b) for b in BS] for c in NS}; R['wwrb'] = BS
    for c in NS: print('wwr', c, [round(x) for x in R['wwr'][c]])
    R['field'] = {c: {str(b): field(th, c, b) for b in (0, 1, 2)} for c in ('ACME', 'CORVO')}
    for c in R['field']:
        for b, F_ in R['field'][c].items():
            assert abs(F_['cva'] - R['wwr'][c][BS.index(float(b) if b != '0' else 0)]) < 1e-6*R['wwr'][c][3], (c, b)
            assert abs(sum(n*x for n, x in zip(F_['n'], F_['C'].sum(axis=0)))/N - F_['cva']) < 1e-6*F_['cva']
            F_['DE'], F_['W'], F_['C'] = F_['DE'].tolist(), F_['W'].tolist(), F_['C'].tolist()
    print('field', {c: {b: round(v['cva']) for b, v in R['field'][c].items()} for c in R['field']})
    # explain: a day's market move, first order from the gradient against full revaluation
    dz = np.full(4, .0008); dS = -.015*S0; dsp = dict(ACME=.0015, BOREAL=.0005, CORVO=.0040)
    sp1 = {c: [s + dsp.get(c, 0) for s in CDS[c]] for c in CDS}; th1 = theta(ZR + dz, S0 + dS, sp1); d = th1 - th
    R['explain'] = dict(rates=float(np.dot(g[:4], d[:4])), fx=float(g[4]*d[4]), credit=float(np.dot(g[5:], d[5:])), full=cvaval(th1) - cv)
    R['explain']['unexplained'] = R['explain']['full'] - R['explain']['rates'] - R['explain']['fx'] - R['explain']['credit']; print('explain', R['explain'])
    # hedge: buy 5y CDS protection on ACME sized to its CS01
    hc = th[HIX['ACME']]; cs01 = sa['cs']['ACME'].sum()*1e-4
    r5 = rpv01(ZR, hc, 5.); Nh = cs01/(r5*1e-4); R['hedge'] = dict(N=Nh, rpv01=r5); rows = []
    for sh in (-.01, .005, .01, .02, .04):
        sp = [s + sh for s in CDS['ACME']]; t2 = th.copy(); h2 = strip(ZR, sp); t2[HIX['ACME']] = h2
        dc = cvaval(t2, ['ACME']) - R['cva_ACME']; hv = Nh*cdsv(ZR, h2, CDS['ACME'][2], 5.)
        rows.append([sh, dc, hv, dc - hv])
    R['hedge']['rows'] = rows; print('hedge N', round(Nh), [[round(x, 4) if i == 0 else round(x) for i, x in enumerate(r)] for r in rows])
    # stress tests: full revaluation on the same paths
    def sc(dzz=0., fx=1., m=1.): return cvaval(theta(ZR + dzz, S0*fx, {c: [s*m for s in CDS[c]] for c in CDS}))
    R['stress'] = [['rates +100bp', sc(.01)], ['rates −100bp', sc(-.01)], ['EUR −15%', sc(0, .85)], ['EUR +15%', sc(0, 1.15)], ['spreads ×2', sc(0, 1, 2)], ['combined', sc(-.01, .85, 2)]]
    for r in R['stress']: print('stress', r[0], round(r[1]), round(r[1] - cv))
    # limits: peak PFE (after collateral) and CS01 per counterparty
    LIMP = dict(ACME=5e6, BOREAL=5e6, CORVO=2e6); LIMC = dict(ACME=200., BOREAL=300., CORVO=100.)
    R['limits'] = [[c, R['prof'][c + ('|csa' if CSA[c] else '|unc')]['peakPFE'], LIMP[c], float(sum(R['cs01'][c])), LIMC[c]] for c in NS]
    for r in R['limits']: print('limit', r)
    R['marg'] = {c: list((1 - REC)*P[(c, 'csa' if CSA[c] else 'unc')]['EEs']*(Q(H[c])[:-1] - Q(H[c])[1:])) for c in NS}
    # the margin period: a sweep, then the rules
    R['mpor'] = {c: {d: dict(cva=cvaval(th, [c]) if d == 10 else None) for d in DAYS} for c in ('BOREAL', 'CORVO')}
    MP = {}
    for c in ('BOREAL', 'CORVO'):
        for d in DAYS:
            p = profiles(th, c, withd(c, d)); MP[(c, d)] = p
            R['mpor'][c][d] = dict(cva=cva_p(p, H[c]), EEPE=p['EEPE'], peak=float(p['PFE'].max()), EE=list(p['EE']))
        print('mpor', c, [(d, round(R['mpor'][c][d]['cva']), round(R['mpor'][c][d]['peak'])) for d in DAYS])
    R['mprule'] = {c: dict(reg=mpreg(MPA[c]), int=mpint(MPA[c]), **MPA[c]) for c in MPA}
    R['mprule']['CORVO3'] = dict(reg=mpreg(dict(MPA['CORVO'], disputes=3)), int=mpint(dict(MPA['CORVO'], disputes=3)))
    print('mprule', R['mprule'])
    # scarce resources
    S = {c: saccr(c) for c in NS}; NF = nsfr(); R['saccr'] = S; R['nsfr'] = NF
    R['lev'] = {c: lev(c) for c in NS}; R['rwa'] = {c: RWS[c]*S[c]['EAD'] for c in NS}
    R['imm'] = {c: R['prof'][c + ('|csa' if CSA[c] else '|unc')]['EAD'] for c in NS}
    R['cost'] = {c: dict(cap=COC*.08*R['rwa'][c], lev=COC*LEVMIN*R['lev'][c], fund=SF*NF['sa'][c]) for c in NS}
    R['saccr_int'] = {c: saccr(c, mpint(MPA[c]))['EAD'] for c in MPA}
    for c in NS: print('saccr', c, {k: round(v, 4) if k == 'mult' else round(v) for k, v in S[c].items()}, 'rwa', round(R['rwa'][c]), 'lev', round(R['lev'][c]), 'imm', round(R['imm'][c]), 'cost', {k: round(v) for k, v in R['cost'][c].items()})
    print('nsfr', {k: (round(v) if not isinstance(v, dict) else {a: round(b) for a, b in v.items()}) for k, v in NF.items()}, 'ead at internal mpor', R['saccr_int'])
    # exposure explain for BOREAL: the explain day's market, a new 3y payer, then the threshold cut to 1mm
    R['pfex'] = pfex(th, th1, 'BOREAL', NEWTR, dict(CSA['BOREAL'], H=1e6)); print('pfex', R['pfex'])
    # collateral stress: CORVO posts HY bonds; shock the market and the collateral together
    def cs(thx, hc): p = profiles(thx, 'CORVO', dict(CSA['CORVO'], HC=hc)); return dict(cva=cva_p(p, thx[HIX['CORVO']]), PFE=float(p['PFE'].max()))
    thS = theta(ZR, S0*1.15, {c: [x*2 for x in CDS[c]] for c in CDS})
    R['cstress'] = [['base', cs(th, 0.)], ['collateral −15%', cs(th, .15)], ['market: spreads ×2, EUR +15%', cs(thS, 0.)], ['both together', cs(thS, .15)]]
    for r in R['cstress']: print('cstress', r[0], {k: round(v) for k, v in r[1].items()})
    # controls
    cube = {c: nsvals(th, c)[JG] for c in NS}
    R['ck'] = dict(shape=ck_shape(cube), ref=ck_ref(), recon=max(ck_recon(th, c, k) for c in NS for k in (0, 7, 15)), mart=ck_mart())
    bad = {c: v.copy() for c, v in cube.items()}; bad['CORVO'][4][17] = np.nan
    R['ck']['shape_bad'] = ck_shape(bad); print('controls', R['ck'])
    # pricing a new deal: the same 3y payer, quoted to BOREAL (it offsets) and to ACME (it adds)
    NA = dict(NEWTR, id='SW7', ns='ACME')
    R['quote'] = dict(BOREAL=quote(th, NEWTR), ACME=quote(th, NA)); print('quote', R['quote'])
    ev, eg = euler(th); R['euler'] = dict(total=ev, w=list(eg)); print('euler', ev, np.round(eg))
    R['incr'] = {t['id']: R['cva_' + t['ns']] - without(t['id'], lambda: cvaval(th, [t['ns']])) for t in TR}; print('incr', {k: round(v) for k, v in R['incr'].items()})
    # securities financing
    R['sft'] = sfts(); R['sft_stress'] = sfts((-.10, .20)); R['suff'] = {t['id']: suff(t) for t in SFT}
    R['cre22'] = {t['id']: cre22(t) for t in SFT}; R['sftcva'] = sftcva(R['sft']['DOVER']['EE'])
    R['sftrwa'] = SFTRW*sum(R['cre22'].values())
    print('sft', R['sft']); print('sft stress', R['sft_stress']); print('suff', R['suff']); print('cre22', R['cre22'], 'cva', R['sftcva'], 'rwa', R['sftrwa'])
    # CVA VaR: 500 historical days, each a full revaluation of CVA on the same paths
    CS, HS = cvastr(th); R['cvavar'] = {k: dict(VaR=vvar(.99, v), ES=ves(.975, v), at=int(np.argsort(v, kind='stable')[math.ceil(VS*.01 - 1e-9) - 1])) for k, v in CS.items()}
    R['cvastr'] = {k: list(v) for k, v in CS.items()}; R['cvahess'] = HS.tolist()
    R['cvaerr'] = dict(dl=float(np.abs(CS['dl'] - CS['fr']).max()), dg=float(np.abs(CS['dg'] - CS['fr']).max()))
    R['hth15'] = list(hth(15))
    R['cvadays'] = dict(ir=list(HW['ir']), fx=list(HW['fx']), cs=list(HW['cs']), **{c: list(IW[HMAP[c]]) for c in NS})
    print('cvavar', {k: {a: round(b) for a, b in v.items()} for k, v in R['cvavar'].items()}, 'err', R['cvaerr'])
    R['seeds'] = {sd: reseed(sd, lambda: cvaval(th)) for sd in range(17, 27)}; sv = np.array(list(R['seeds'].values()))
    R['seedsd'] = float(sv.std(ddof=1)); print('seeds', {k: round(v) for k, v in R['seeds'].items()}, 'sd', round(R['seedsd']), 'day-on-day noise', round(math.sqrt(2)*R['seedsd']))
    R['gate'] = {k: gate(CRASH, t) for k, t in (('rec', GREC), ('pay', NEWTR), ('cds', GCDS))}
    for k, v in R['gate'].items(): print('gate', k, v['accept'], [(r['metric'], round(r['before'], 1), round(r['after'], 1), r['limit'], r['ok']) for r in v['rows']])
    R['im'] = {}
    for c in ('BOREAL', 'CORVO'):
        IM = imcube(th, c); p0 = profiles(th, c, CSA[c]); p1 = profiles(th, c, withim(c, IM)); h = th[HIX[c]]
        R['im'][c] = dict(eim=IM.mean(1).tolist(), ee0=p0['EE'].tolist(), ee1=p1['EE'].tolist(), cva0=cva_p(p0, h), cva1=cva_p(p1, h),
            cva1t=cvaval_csa(th, c, withim(c, IM)), pfe0=float(p0['PFE'].max()), pfe1=float(p1['PFE'].max()), eepe0=p0['EEPE'], eepe1=p1['EEPE'],
            mva=mva(IM, th, c), gap=imgap(th, c, IM), cont=contingent(th, c, IM), cb=collbal(th, c).tolist(), im3=IM[3][:5].tolist())
        R['im'][c]['pv01'] = -1e-4*TAU*sum(R['im'][c]['cb'])
        z = withim(c, IM); z['H'] = 0.; R['im'][c]['cva1z'] = cvaval_csa(th, c, z)               # UMR terms: no VM threshold
        print('im', c, {k: (round(v) if isinstance(v, float) else v) for k, v in R['im'][c].items() if k not in ('eim', 'ee0', 'ee1', 'cb', 'im3')})
    # ratings: the generator, the trigger and its price
    pdb = 1 - Q(H['BANK'])[20]; kap = rclock(RG, 2, pdb, 5.); L_ = rlog(RP); R['rt'] = dict(G=RG.tolist(), clock=kap, neg=int((L_*(1 - np.eye(8)) < -1e-15).sum()), err=float(abs(rexp(RG) - RP).max()))
    R['rt']['hit'] = {t: [rtrig(RG*c, 2, 3, t) for c in (1, kap)] for t in (.25, 1, 2, 5)}; R['rt']['there5'] = rat(RG, 5.)[2, 3:].sum()
    for c in ('BOREAL', 'CORVO'):
        IM = imcube(th, c); R['rt'][c] = [[trigcall(th, c, IM, RG*x, 2, 3), trigcost(th, c, IM, RG*x, 2, 3)] for x in (1, kap)]
    print('ratings', {k: v for k, v in R['rt'].items() if k != 'G'})
    # settlement
    R['settle'] = {t['id']: dict(ns=t['ns'], **settle(t)) for t in TR if t['typ'] == 'fxf'}; print('settle', R['settle'])
    # data for the page: values of each netting set on 300 paths, at t_k and t_k-δ, in $k
    VV = {c: nsvals(th, c) for c in NS}
    D = {c: dict(V=np.round(VV[c][JG][:, :300]/1e3).astype(int).tolist(), L={d: np.round(VV[c][JL[d]][:, :300]/1e3).astype(int).tolist() for d in DAYS}) for c in NS}
    json.dump(dict(R=R, D=D), open('res.json', 'w'), default=float)
