/ xva.q - exposure paths and the price of a counterparty, in q.
/ A strip in the VaR paper was one position's P&L under each historical day. Here it is one netting set's value
/ on each Monte Carlo path at one future date: an exposure cube, paths x dates. Its axis is `mc, not `h.
/ Needs ad.q (the tape, from autodiff-q) and var.q (the generator and the scenario window, from var-agg) beside it.
system"l ad.q"; system"l var.q";

/ ======================= market: one curve, one FX rate, Hull-White =======================
.xva.ZT:1 2 5 10f; .xva.ZR:.036 .034 .033 .034;                               / zero-rate pillars, linear, flat ends
.xva.S0:1.10; .xva.RF:.022; .xva.SIGS:.09; .xva.RHO:-.25;                      / EURUSD, EUR rate, FX vol, FX-rates corr
.xva.A:.05; .xva.SIG:.01;                                                      / Hull-White mean reversion and vol
.xva.N:2000; .xva.K:20; .xva.TAU:.25; .xva.DAYS:10 20 30 40;                / paths, quarters, accrual, margin periods simulated
.xva.GRID:.xva.TAU*1+til .xva.K; .xva.U:asc .xva.GRID,raze .xva.GRID-/:.xva.DAYS%250;   / t_k and its lags
.xva.JG:.xva.U?.xva.GRID; .xva.JL:.xva.DAYS!{.xva.U?.xva.GRID-x%250} each .xva.DAYS;   / where they sit in U

.xva.wz:{[t] t:(),t; tt:.xva.ZT[0]|.xva.ZT[3]&t; j:0|2&.xva.ZT bin tt;     / weights on the four pillars
  f:(tt-.xva.ZT j)%.xva.ZT[j+1]-.xva.ZT j; {[j;f] @[4#0f;j,j+1;:;(1-f;f)]}'[j;f]}
.xva.lnP0:{[zp;t] t:(),t; neg (t*.xva.wz t) mmu zp}                            / ln P(0,t), off the tape
.xva.B:{[t;T] (1-exp neg .xva.A*T-t)%.xva.A}
.xva.V:{[t;T] a:.xva.A; d:T-t; ((.xva.SIG*.xva.SIG)%a*a)*(((d+2*exp[neg a*d]%a)-exp[-2*a*d]%2*a)-1.5%a)}   / Var of the integral of x, t to T
.xva.VI:{[t] a:.xva.A; e:exp neg a*t; ((.xva.SIG*.xva.SIG)%a*a)*((t-2*(1-e)%a)+(1-e*e)%2*a)}   / Var of the integral of x

/ x and its integral I are simulated exactly and jointly, so the bank account is exact on any grid
.xva.step:{[Z;s;j] x:s 0; I:s 1; W:s 2; d:.xva.U[j]-s 3; a:.xva.A; s2:.xva.SIG*.xva.SIG;
  e:exp neg a*d; b:(1-e)%a; v1:s2*(1-e*e)%2*a; v2:(s2%a*a)*((d-2*b)+(1-e*e)%2*a); c:s2*((1-e)*1-e)%2*a*a;
  e1:(sqrt v1)*Z[0;j]; e2:((c%sqrt v1)*Z[0;j])+(sqrt v2-c*c%v1)*Z[1;j];
  ((x*e)+e1;I+(x*b)+e2;W+(sqrt d)*(.xva.RHO*Z[0;j])+(sqrt 1-.xva.RHO*.xva.RHO)*Z[2;j];.xva.U j)}
/ all paths at once: 3 normals per path per date from the VaR paper's generator, scanned through .xva.step
.xva.sim:{[seed] M:count .xva.U; Z:.xva.N cut/: (M*.xva.N) cut .var.z[seed;3*M*.xva.N];
  .xva.step[Z]\[(.xva.N#0f;.xva.N#0f;.xva.N#0f;0f);til M]}
.xva.load:{[seed] .xva.RUN:`$"mc.s",string[seed],".hw",-2#"0",string `long$100*.xva.A;   / the run's identity
  S:.xva.sim seed; .xva.X:S[;0]; .xva.I:S[;1]; .xva.W:S[;2]; vi:.xva.VI .xva.U;
  .xva.DI:exp neg .xva.I+.5*vi;                                                / D(0,u) = P0(u) * DI(u)
  .xva.FXF:exp .xva.I+(.5*vi)+(.xva.SIGS*.xva.W)-.5*.xva.SIGS*.xva.SIGS*.xva.U;}  / S(u) = S0 e^-rf u / P0(u) * FXF(u)
.xva.load 17;
.xva.Gc:{[j;T] u:.xva.U j; exp (.5*(.xva.V[u;T]-.xva.V[0f;T])+.xva.V[0f;u])-.xva.B[u;T]*.xva.X j}   / P(u,T) = P0(T)/P0(u) * Gc (Brigo-Mercurio)

/ ======================= the book: netting sets and CSAs =======================
.xva.TR:([] id:`SW1`FX1`SW2`SW3`SW4`FX2`SW5`FX3; ns:`ACME`ACME`ACME`BOREAL`BOREAL`BOREAL`CORVO`CORVO;
  typ:`swp`fxf`swp`swp`swp`fxf`swp`fxf; side:1 1 -1 -1 1 -1 1 1f; nt:5e7 2e7 2e7 1e8 6e7 4e7 4e7 3e7;
  k:.033 1.125 .0335 .0325 .034 1.12 .032 1.14; T:5 2 3 5 4 1 5 3f)          / side +1: pay fixed, or buy EUR
.xva.NS:`ACME`BOREAL`CORVO;
.xva.CSA:.xva.NS!(();`H`M`D!(2e6;5e5;10);`H`M`D!(0f;2.5e5;10));             / threshold, MTA, MPoR in business days
.xva.CDS:`ACME`BOREAL`CORVO`BANK!(.008 .011 .014;.006 .0075 .009;.025 .03 .035;.005 .0065 .008);
.xva.REC:.4; .xva.SEG:0 1 3 5f; .xva.SF:.006;                                  / recovery, hazard segments, funding spread

/ ======================= credit: hazards stripped from CDS spreads =======================
.xva.QT:.xva.TAU*til 1+.xva.K;
.xva.HM:{[t] 0f|(.xva.SEG[1+til 3]&t)-.xva.SEG til 3} each .xva.QT;           / time spent in each segment by t_k
.xva.Q:{[h] exp neg .xva.HM mmu h}
/ a CDS's value per unit notional at spread s and maturity T, paid quarterly: zero at par
.xva.cdsv:{[zp;h;s;T] n:`long$T%.xva.TAU; q:exp neg (.xva.HM til n+1) mmu h; p:exp .xva.lnP0[zp;.xva.QT 1+til n];
  ((1-.xva.REC)*sum p*(-1_q)-1_q)-s*.xva.TAU*sum p*1_q}                        / protection - premium, per unit notional
/ bootstrap: one hazard per segment (0-1y, 1-3y, 3-5y), each found by 60 halvings so its CDS prices at par
.xva.strip:{[zp;sp] {[zp;sp;h;j] f:{[zp;sp;h;j;x] .xva.cdsv[zp;@[h;j;:;x];sp j;.xva.SEG j+1]}[zp;sp;h;j];
  b:{[f;b] m:avg b; $[0<f m;(b 0;m);(m;b 1)]}[f]/[60;0 1f]; @[h;j;:;avg b]}[zp;sp]/[3#0f;til 3]}
/ risky annuity: the value of 1 a year of premium, paid quarterly until default or T
.xva.rpv01:{[zp;h;T] n:`long$T%.xva.TAU; .xva.TAU*sum exp[.xva.lnP0[zp;.xva.QT 1+til n]]*exp neg (.xva.HM 1+til n) mmu h}
.xva.HIX:.xva.NS!5 6 7+/:3*til 3;                                              / where each name's hazards sit in theta
.xva.theta:{[zp;s0;sp] zp,s0,raze .xva.strip[zp] each sp .xva.NS}              / theta: 4 zero rates, spot, 9 hazards

/ ======================= revaluation on the tape =======================
/ Every price below is written in the tape's verbs, so the CVA built from them has a gradient in one backward pass.
/ The paths are constants; only theta (curve, spot, hazards) is on the tape.
.xva.lp:{[zn;t] t:(),t; .ad.mm[neg t*.xva.wz t;zn]}                            / ln P0(t), a node
/ an FX forward's value on path j at date u, written in tape verbs
.xva.fxv:{[th;tr;j;zn;u;T] l:.xva.lp[zn;u,T]; lu:.ad.ix[l;0];
  a:.ad.ex .ad.sb[.ad.ix[l;1];lu];                                             / P0(T)/P0(u)
  s:.ad.ml[.ad.ml[.ad.ix[th;4];.ad.ex .ad.ng lu];exp neg .xva.RF*T];          / S0 e^-rf T / P0(u)
  f:.ad.sb[.ad.ml[s;.xva.FXF j];.ad.ml[.ad.ml[a;tr`k];.xva.Gc[j;T]]];
  .ad.ml[f;tr[`side]*tr`nt]}
/ a swap on path j at date t: the floating leg less the fixed coupons still to come, all on the tape
.xva.swv:{[th;tr;j;t;zn;u;T] Ti:.xva.TAU*1+til `long$T%.xva.TAU; Tk:Ti where Ti>t+1e-9; n:count Tk;
  l:.xva.lp[zn;u,t,Tk];
  r:.ad.ex .ad.sb[.ad.ix[l;1+til n+1];.ad.ix[l;(n+1)#0]];                     / P0(t)/P0(u), P0(T_i)/P0(u)
  wc:(tr[`k]*.xva.TAU)+Tk=last Tk;                                             / K tau, plus the notional at T_n
  fl:.ad.ml[.ad.ix[r;0];.xva.Gc[j;t]];                                         / P(u,t): the float leg starts at t
  fx:.ad.mm[.ad.ml[.ad.ix[r;1+til n];wc];.xva.Gc[j] each Tk];
  .ad.ml[.ad.sb[fl;fx];tr[`side]*tr`nt]}
/ one trade on one path date, or (::) once it has matured
.xva.val:{[th;tr;j;t] u:.xva.U j; T:tr`T; if[T<=t+1e-9; :(::)]; zn:.ad.ix[th;0 1 2 3];   / cash flows after t, valued at u
  $[`fxf=tr`typ;.xva.fxv[th;tr;j;zn;u;T];.xva.swv[th;tr;j;t;zn;u;T]]}
.xva.WON:0b;                                                                   / on: theta carries a notional multiplier per trade
/ a netting set's value: the sum of its live trades. With WON set, each trade is scaled by a notional multiplier on the tape
.xva.nsv:{[th;ns;j;t] ix:where .xva.TR[`ns]=ns; v:.xva.val[th;;j;t] each .xva.TR ix; k:where not (::)~/:v;
  v:$[.xva.WON;{[th;x;i] .ad.ml[x;.ad.ix[th;14+i]]}[th]'[v k;ix k];v k];
  $[count v;.ad.ad/[v];.ad.L .xva.N#0f]}
/ collateral called at t-d on the trades still alive at t (the classical model: no cash flows inside the MPoR)
.xva.expo:{[th;ns;k;csa] v:.xva.nsv[th;ns;.xva.JG k;.xva.GRID k]; if[not count csa; :(.ad.rl v;v)];
  vl:.xva.nsv[th;ns;.xva.JL[csa`D] k;.xva.GRID k]; hm:csa[`H]+csa`M;
  rc:.ad.rl .ad.sb[vl;hm]; hc:0f^csa`HC;                                      / collateral held, after any haircut stress
  c:.ad.sb[$[hc>0;.ad.ml[rc;1-hc];rc];.ad.rl .ad.sb[.ad.ng vl;hm]];
  w:.ad.sb[v;c]; if[`IMV in key csa; w:.ad.sb[w;csa[`IMV] k]];                 / initial margin held, called at t - MPoR
  (.ad.rl w;w)}                                                  / (exposure; value net of collateral)
/ D(0,t_k) on every path: today's curve times the simulated discount factor
.xva.disc:{[th;k] .ad.ml[.ad.ex .ad.ix[.xva.lp[.ad.ix[th;0 1 2 3];.xva.GRID k];0];.xva.DI .xva.JG k]}
.xva.cva:{[th;ns] .xva.cvaq[th;ns;.xva.CSA ns]}                              / under the netting set's own CSA
.xva.cvaq:{[th;ns;csa] q:.ad.ex .ad.ng .ad.mm[.xva.HM;.ad.ix[th;.xva.HIX ns]];
  dpd:.ad.sb[.ad.ix[q;til .xva.K];.ad.ix[q;1+til .xva.K]];
  t:{[th;ns;csa;dpd;k] e:first .xva.expo[th;ns;k;csa];
    ee:.ad.ml[.ad.sm .ad.ml[.xva.disc[th;k];e];1%.xva.N]; .ad.ml[ee;.ad.ix[dpd;k]]}[th;ns;csa;dpd] each til .xva.K;
  .ad.ml[.ad.ad/[t];1-.xva.REC]}                                               / (1-R) sum EE*(t_k) dPD(t_k)
.xva.f:{[th] .ad.ad/[.xva.cva[th] each .xva.NS]}                               / the book's CVA
.xva.f1:{[ns;th] .xva.cva[th;ns]}                                              / one counterparty's

/ central differences on the same paths: the slow way, kept to check the tape
.xva.fd:{[f;th;h] {[f;th;h;j] e:h*j=til count th; (.ad.val[f;th+e]-.ad.val[f;th-e])%2*h}[f;th;h] each til count th}

/ ======================= exposure profiles: the tape's values, read off =======================
.xva.prof:{[th;ns;csa] .ad.reset[]; t:.ad.leaf th;
  r:{[t;ns;csa;k] e:.xva.expo[t;ns;k;csa]; d:.ad.V .xva.disc[t;k]; ev:.ad.V e 0; w:0f&.ad.V e 1; (ev;w;d*ev;d*w)}[t;ns;csa] each til .xva.K;
  E:r[;0]; ee:avg each E; eee:maxs ee;
  `EE`PFE`ENE`EEs`ENEs`EPE`EEPE`EAD!(ee;{asc[x] -1+.var.m[.025;count x]} each E;avg each r[;1];avg each r[;2];avg each r[;3];
    avg 4#ee;avg 4#eee;1.4*avg 4#eee)}                                         / PFE at 97.5%; EEPE over the first year
.xva.cvap:{[p;h] q:.xva.Q h; (1-.xva.REC)*sum p[`EEs]*(-1_q)-1_q}
.xva.dvap:{[p;hb] q:.xva.Q hb; neg (1-.xva.REC)*sum p[`ENEs]*(-1_q)-1_q}
.xva.fvap:{[p;h;hb] s:1_(.xva.Q h)*.xva.Q hb; .xva.SF*.xva.TAU*(sum p[`EEs]*s;sum p[`ENEs]*s)}   / (FCA; FBA)
/ the netting set's value on every simulated date, read off the tape as plain floats
.xva.nsvals:{[th;ns] .ad.reset[]; t:.ad.leaf th; {[t;ns;j] .ad.V .xva.nsv[t;ns;j;.xva.GRID .xva.GRID binr .xva.U[j]-1e-9]}[t;ns] each til count .xva.U}

/ ======================= wrong-way risk: hazard = exp(a_k + b V/1e7) (Hull and White, 2012) =======================
/ a_k is solved each quarter so that the average path survival still matches the CDS curve; b = 0 gives back the CVA.
.xva.wwr:{[th;ns;b] csa:.xva.CSA ns; q:.xva.Q th .xva.HIX ns; .ad.reset[]; t:.ad.leaf th;
  V:{[t;ns;k] .ad.V .xva.nsv[t;ns;.xva.JG k;.xva.GRID k]}[t;ns] each til .xva.K;
  DE:{[t;ns;csa;k] (.ad.V .xva.disc[t;k])*.ad.V first .xva.expo[t;ns;k;csa]}[t;ns;csa] each til .xva.K;
  r:{[q;b;V;DE;s;k] S:s 0; f:{[S;b;v;a] S*exp neg .xva.TAU*exp a+b*v%1e7}[S;b;V k];
    ab:{[f;qk;ab] m:avg ab; $[qk<avg f m;(m;ab 1);(ab 0;m)]}[f;q k+1]/[80;-30 5f];
    S1:f avg ab; (S1;s[1]+avg DE[k]*S-S1)}[q;b;V;DE]/[(.xva.N#1f;0f);til .xva.K];
  (1-.xva.REC)*r 1}

/ ======================= the margin period, stretched =======================
/ CRE52: 10 days; 20 with over 5,000 trades or illiquid collateral; doubled after more than two disputes in two quarters.
/ Internally, aged or failed payments and concentration add their own days, rounded up to the next simulated lag.
.xva.MPA:([ns:`BOREAL`CORVO] trades:3 2; illiq:01b; disputes:0 1; aged:6 0; conc:0 8);
.xva.mpreg:{[a] $[(a`illiq)|5000<a`trades;20;10]*$[2<a`disputes;2;1]}
.xva.mpint:{[a] 40&10*ceiling (.xva.mpreg[a]+a[`aged]+a`conc)%10}
.xva.withd:{[c;d] @[.xva.CSA c;`D;:;d]}

/ ======================= scarce resources: SA-CCR (CRE52), leverage (LEV30), NSFR =======================
.xva.RWS:.xva.NS!.75 .3 1f;                                                    / CRE20: BBB corporate, A bank, BB corporate
.xva.CASHVM:.xva.NS!010b;                                                      / variation margin in eligible cash?
.xva.COC:.1; .xva.LEVMIN:.03;                                                  / hurdle rate on capital, minimum leverage ratio
/ today's value of one trade, in closed form off the curve: the replacement cost SA-CCR starts from
.xva.pv0:{[tr] T:tr`T; $[`fxf=tr`typ;tr[`side]*tr[`nt]*(.xva.S0*exp neg .xva.RF*T)-tr[`k]*exp first .xva.lnP0[.xva.ZR;T];
  [Ti:.xva.TAU*1+til `long$T%.xva.TAU; P:exp .xva.lnP0[.xva.ZR;Ti]; tr[`side]*tr[`nt]*(1-last P)-tr[`k]*.xva.TAU*sum P]]}
.xva.nsv0:{[c] sum .xva.pv0 each .xva.TR where .xva.TR[`ns]=c}               / today's value of a netting set
.xva.coll:{[v;csa] hm:csa[`H]+csa`M; (0f|v-hm)-0f|neg[v]-hm}
/ SA-CCR add-on (CRE52): supervisory duration times notional per hedging set, scaled by the maturity factor mf
.xva.addon:{[c;mf] t:.xva.TR where .xva.TR[`ns]=c; s:t where `swp=t`typ; f:t where `fxf=t`typ;
  d:s[`side]*mf*s[`nt]*(1-exp -.05*s`T)%.05; D:@[3#0f;(1<=s`T)+5<s`T;+;d];   / supervisory duration, maturity buckets
  en:sqrt sum (D*D),(1.4*D[0]*D 1;1.4*D[1]*D 2;.6*D[0]*D 2);                   / effective notional, USD hedging set
  (.005*en)+.04*abs sum f[`side]*f[`nt]*.xva.S0*mf}                            / IR 0.5%, FX 4%
/ SA-CCR EAD = 1.4 (RC + multiplier x add-on); margined netting sets use the margin period in days
.xva.saccr:{[c;days] v:.xva.nsv0 c; csa:.xva.CSA c; au:.xva.addon[c;1f]; mu:1f&.05+.95*exp v%2*.95*au; eu:1.4*(0f|v)+mu*au;
  if[not count csa; :`V`C`RC`addon`mult`EAD`EADu!(v;0f;0f|v;au;mu;eu;eu)];
  if[null days; days:.xva.mpreg .xva.MPA c]; cl:.xva.coll[v;csa]; am:.xva.addon[c;1.5*sqrt days%250];
  rc:max(v-cl;csa[`H]+csa`M;0f); m:1f&.05+.95*exp (v-cl)%2*.95*am;
  `V`C`RC`addon`mult`EAD`EADu!(v;cl;rc;am;m;eu&1.4*rc+m*am;eu)}                 / margined EAD capped at unmargined
/ leverage exposure (LEV30): like SA-CCR, but only cash variation margin may reduce replacement cost
.xva.lev:{[c] v:.xva.nsv0 c; csa:.xva.CSA c; cl:$[(count csa)&.xva.CASHVM c;.xva.coll[v;csa];0f];
  1.4*(0f|v-0f|cl)+.xva.addon[c;1f]}                                           / multiplier 1; only cash VM offsets RC
/ NSFR required stable funding: 100% of net derivative assets, plus 5% of gross derivative liabilities
.xva.nsfr:{w:.xva.nsv0 each .xva.NS; vm:{[c;v] $[(count .xva.CSA c)&.xva.CASHVM c;.xva.coll[v;.xva.CSA c];0f]}'[.xva.NS;w];
  nd:w-vm; a:sum 0f|nd; l:sum 0f|neg nd; g:sum 0f|neg w;
  `assets`liab`gross`RSF`sa!(a;l;g;(0f|a-l)+.05*g;.xva.NS!(0f|nd)+.05*0f|neg w)}   / 100% of net assets, 5% of gross liabilities
/ one row per counterparty: EAD, RWA, leverage exposure, NSFR share and their yearly cost
.xva.resources:{[th] nf:.xva.nsfr[]; s:.xva.saccr[;0N] each .xva.NS;
  t:([] ns:.xva.NS; ead:s`EAD; imm:{[th;c] .xva.prof[th;c;.xva.CSA c]`EAD}[th] each .xva.NS; lev:.xva.lev each .xva.NS; rsf:nf[`sa] .xva.NS);
  update cap:.xva.COC*.08*rwa, levc:.xva.COC*.xva.LEVMIN*lev, fund:.xva.SF*rsf from update rwa:(.xva.RWS ns)*ead from t}   / costs per year

/ ======================= securities financing: a repo and a securities loan with DOVER =======================
/ GMRA and GMSLA are two master agreements, so two netting sets. Margined daily; repo-style MPoR is 5 days (CRE22).
.xva.SFT:([] id:`RP1`SL1; agr:`GMRA`GMSLA; kind:`repo`sec; lent:5e7 2e7; coll:5.1e7 2.1e7; vol:.04 .25; hsup:.02 .2);
.xva.SFTD:5; .xva.SFTH:.03; .xva.SFTRW:1f;
.xva.ZS:.xva.N cut .var.z[23;2*.xva.N];                                          / collateral moves, on their own seed
/ the 5-day gross return of the collateral or the stock lent, lognormal at its own vol
.xva.sftg:{[t;z] v:t[`vol]*sqrt .xva.SFTD%250; exp (v*z)-.5*v*v}
.xva.sftV:{[t;z;sh] g:.xva.sftg[t;z]*1+sh; $[`repo=t`kind;t[`lent]-t[`coll]*g;(t[`lent]*g)-t`coll]}   / signed, before netting
/ EE and 99% PFE for each SFT, and for DOVER with and without netting across the two agreements
.xva.sfts:{[sh] V:{[t;z;s] .xva.sftV[t;z;s]}'[.xva.SFT;.xva.ZS;sh]; E:0f|V; m:-1+.var.m[.01;.xva.N];
  x:{[m;e] `EE`PFE`hit!(avg e;asc[e] m;avg e>0)}[m] each E; tot:sum E; net:0f|sum V;   / x: a table, one row per trade
  (.xva.SFT[`id],`DOVER)!(x 0;x 1;`EE`PFE`netEE`netPFE!(avg tot;asc[tot] m;avg net;asc[net] m))}
/ is the margin enough? The buffer against the 99% move over the margin period: a ratio above 1 suffices
.xva.suff:{[i] t:.xva.SFT i; g:asc .xva.sftg[t;.xva.ZS i]; m:-1+.var.m[.01;.xva.N];
  mv:$[`repo=t`kind;1-g .xva.N-1+m;-1+g m]; buf:$[`sec=t`kind;-1+t[`coll]%t`lent;1-t[`lent]%t`coll];
  `buffer`move99`ratio!(buf;mv;buf%mv)}                                         / haircut against the 99% 5-day adverse move
/ CRE22 comprehensive approach: exposure after supervisory haircuts, scaled from 10 days to the margin period
.xva.cre22:{[t] sc:sqrt .xva.SFTD%10; $[`repo=t`kind;0f|t[`lent]-t[`coll]*1-t[`hsup]*sc;0f|(t[`lent]*1+t[`hsup]*sc)-t`coll]}
.xva.sftcva:{[ee] (1-.xva.REC)*ee*1-exp neg .xva.SFTH}                          / one year, rolled, EE flat

/ ======================= settlement: the receivable on delivery day =======================
/ Without payment-versus-payment the whole receivable is at risk for the settlement window; with PvP (CLS) the principal
/ risk goes and replacement cost, the MTM, remains. Maturities must sit on the grid: no interpolation, so off-grid is refused.
.xva.settle:{[tr] T:tr`T; if[1e-9<min abs .xva.GRID-T;'"off grid"]; k:.xva.GRID binr T-1e-9; S:(.xva.S0*exp neg .xva.RF*T)*.xva.FXF[.xva.JG k]%exp first .xva.lnP0[.xva.ZR;T];
  rec:$[0<tr`side;tr[`nt]*S;.xva.N#tr[`nt]*tr`k]; mtm:0f|tr[`side]*tr[`nt]*S-tr`k; m:-1+.var.m[.025;.xva.N];
  `T`EE`PFE`pvpEE`pvpPFE!(T;avg rec;asc[rec] m;avg mtm;asc[mtm] m)}

/ ======================= initial margin: SIMM-shaped delta IM on every path =======================
/ Sensitivities of each path's netting-set value to the four zero pillars and to spot, by bumping theta:
/ a pillar bump moves P0(T)/P0(t), and so shifts the time-t curve on every path at once.
.xva.IMRW:70 61 55 55f; .xva.IMFX:7.4; .xva.IMPSI:.27;                          / bp per pillar, per 1% of spot, IR-FX corr: illustrative
.xva.nsvat:{[th;ns;j;t] .ad.reset[]; .ad.V .xva.nsv[.ad.leaf th;ns;j;t]}         / a netting set's value on every path, off the tape
.xva.imsens:{[th;ns;j;t] h:1e-4; e:{[n;i] i=til n}[count th];
  d:{[th;ns;j;t;h;e;i] 1e-4*(.xva.nsvat[th+h*e i;ns;j;t]-.xva.nsvat[th-h*e i;ns;j;t])%2*h}[th;ns;j;t;h;e] each til 4;
  (d;.5*.xva.nsvat[th+.01*th[4]*e 4;ns;j;t]-.xva.nsvat[th-.01*th[4]*e 4;ns;j;t])}   / $ per bp by pillar; $ per 1% of spot
.xva.imat:{[th;ns;j;t] s:.xva.imsens[th;ns;j;t]; ws:.xva.IMRW*s 0;
  ir:sqrt 0f|sum ws*.xva.IRC mmu ws; f:abs .xva.IMFX*s 1; sqrt (ir*ir)+(f*f)+2*.xva.IMPSI*ir*f}
.xva.imcube:{[th;ns] D:.xva.CSA[ns]`D; {[th;ns;D;k] .xva.imat[th;ns;.xva.JL[D] k;.xva.GRID k]}[th;ns;D] each til .xva.K}   / IM at t - MPoR
.xva.withim:{[ns;IM] .xva.CSA[ns],enlist[`IMV]!enlist IM}                        / CSA terms with IM held
.xva.cvacsa:{[th;ns;csa] .ad.reset[]; .ad.V .xva.cvaq[.ad.leaf th;ns;csa]}       / one netting set's CVA under given CSA terms
/ MVA: funding the IM we post. SIMM is symmetric in sign, so we post what we hold.
.xva.mva:{[IM;th;ns] .ad.reset[]; t:.ad.leaf th; D:{[t;k] .ad.V .xva.disc[t;k]}[t] each til .xva.K;
  s:1_(.xva.Q th .xva.HIX ns)*.xva.Q .xva.strip[.xva.ZR;.xva.CDS`BANK]; .xva.SF*.xva.TAU*sum s*avg each D*IM}
/ gap risk: the move over the margin period against the IM called before it
.xva.lagval:{[th;ns;k] .xva.nsvat[th;ns;.xva.JL[.xva.CSA[ns]`D] k;.xva.GRID k]}
.xva.imgap:{[th;ns;IM] V:.xva.nsvals[th;ns]; dv:{[th;ns;V;k] V[.xva.JG k]-.xva.lagval[th;ns;k]}[th;ns;V] each til .xva.K;
  b:dv>IM; `breach`gap!(avg raze b;avg raze b*dv-IM)}
/ contingent collateral: the bank is downgraded at t_k, its threshold goes to zero and it must post IM
.xva.contingent:{[th;ns;IM;k] c:.xva.CSA ns; V:.xva.nsvals[th;ns] .xva.JG k;
  o:(IM[k]+0f|neg[V]-c`M)-0f|neg[V]-c[`H]+c`M; `mean`p99!(avg o;asc[o] -1+.var.m[.01;.xva.N])}
/ ======================= ratings: a one-year matrix, and every date inside it =======================
/ S&P's average one-year transitions, in % (CreditMetrics, 1997, table 1.8). P is the same with rows that add to 1.
.rt.R:`AAA`AA`A`BBB`BB`B`CCC`D;
.rt.P0:(90.81 8.33 .68 .06 .12 0 0 0;.7 90.65 7.79 .64 .06 .14 .02 0;.09 2.27 91.05 5.52 .74 .26 .01 .06;.02 .33 5.95 86.93 5.3 1.17 .12 .18;
  .03 .14 .67 7.73 80.53 8.84 1 1.06;0 .11 .24 .43 6.48 83.46 4.07 5.2;.22 0 .22 1.3 2.38 11.24 64.86 19.79;0 0 0 0 0 0 0 100f);
.rt.P:.rt.P0%sum each .rt.P0;
.rt.eye:{"f"$n=/:n:til x}
/ log A = 2(Z + Z^3/3 + Z^5/5 + ...), Z = (A-I) inv(A+I). The state is (the power; the sum; its order)
.rt.log:{[A] I:.rt.eye count A; Z:(A-I) mmu inv A+I;
  s:{[W;s] T:s[0] mmu W; k:2+s 2; (T;s[1]+T%k;k)}[Z mmu Z]/[{1e-17<(max raze abs x 0)%x 2};(Z;Z;1f)]; 2*s 1}
/ exp A: halve A until it is small, add up the series, then square as many times as it was halved
.rt.exp:{[A] n:0|1+ceiling 2 xlog 1e-300|max sum each abs A; I:.rt.eye count A;
  s:{[B;s] T:(s[0] mmu B)%s 2; (T;s[1]+T;1+s 2)}[A%2 xexp n]/[18;(I;I;1f)]; {x mmu x}/[n;s 1]}
/ row[a;i]: the nearest row to a with sum 0 and nothing negative off the diagonal: subtract one number, cut at zero
.rt.row:{[a;i] f:{[a;i;l] @[0f|a-l;i;:;a[i]-l]}[a;i];
  f avg {[f;b] m:avg b; $[0<sum f m;(m;b 1);(b 0;m)]}[f]/[60;-1 1f*max abs a]}
.rt.gen:{[P] L:.rt.log P; .rt.row'[L;til count L]}                              / the nearest generator to log P
.rt.at:{[G;t] .rt.exp G*t}                                                      / transitions over t years, any t
/ trig[G;i;j;t]: the chance that rating i has touched rating j or worse by time t. States j and beyond are made to absorb
.rt.trig:{[G;i;j;t] n:count G; 1-sum j#.rt.at[@[G;j _ til n;:;(n-j;n)#0f];t] i}
/ clock[G;i;pd;T]: how many times faster than history time must run for rating i to default by T with probability pd
.rt.clock:{[G;i;pd;T] avg {[G;i;pd;T;b] m:avg b; $[pd>last .rt.at[G;m*T] i;(m;b 1);(b 0;m)]}[G;i;pd;T]/[50;0 100f]}
.rt.G:.rt.gen .rt.P;

/ the extra collateral a downgrade would call, on every path and date: threshold to zero, and IM posted
.xva.contall:{[th;ns;IM] c:.xva.CSA ns; V:.xva.nsvals[th;ns] .xva.JG; (IM+0f|neg[V]-c`M)-0f|neg[V]-c[`H]+c`M}
/ the trigger's price: funding that collateral on the dates when the bank has been downgraded and nobody has defaulted
.xva.trigcost:{[th;ns;IM;G;i;j] o:.xva.contall[th;ns;IM]; .ad.reset[]; t:.ad.leaf th; D:{[t;k] .ad.V .xva.disc[t;k]}[t] each til .xva.K;
  p:{[G;i;j;t] .rt.trig[G;i;j;t]-last .rt.at[G;t] i}[G;i;j] each .xva.GRID;    / downgraded, not defaulted
  .xva.SF*.xva.TAU*sum p*(1_(.xva.Q th .xva.HIX ns))*avg each D*o}
/ expected call over the first year: the chance of the downgrade in each quarter times the mean outflow then
.xva.trigcall:{[th;ns;IM;G;i;j] o:4#avg each .xva.contall[th;ns;IM]; sum o*deltas .rt.trig[G;i;j] each 4#.xva.GRID}
/ differential discounting: E[D(0,t) C(t)], the collateral we hold; its PV01 prices the CSA's collateral rate
.xva.collbal:{[th;ns] .ad.reset[]; t:.ad.leaf th; csa:.xva.CSA ns;
  {[t;ns;csa;k] w:.ad.V last .xva.expo[t;ns;k;csa]; v:.ad.V .xva.nsv[t;ns;.xva.JG k;.xva.GRID k]; avg (.ad.V .xva.disc[t;k])*v-w}[t;ns;csa] each til .xva.K}

/ ======================= SA-CVA: MAR50, delta only, no hedges =======================
.xva.IRW:.0111 .0093 .0074 .0074; .xva.FXW:.11;                               / 1y 2y 5y 10y; FX
/ SA-CVA (MAR50): tenor correlations for the four IR buckets, then credit-spread buckets and risk weights
.xva.IRC:(1 .91 .72 .55;.91 1 .87 .72;.72 .87 1 .91;.55 .72 .91 1f);
.xva.CSB:([ns:`ACME`BOREAL`CORVO] bucket:3 2 7; cq:`IG`IG`HY; rw:.03 .05 .12);
.xva.gam:{[a;b] $[a=b;0f;(2 3)~(min a,b;max a,b);.05;0f]}                    / cross-bucket: 2-3 5%, 2-7 and 3-7 0%
/ dh/ds: how each hazard moves with each CDS spread, by bumping the strip
.xva.jac:{[zp;sp] flip {[zp;sp;j] e:1e-6*j=til 3; (.xva.strip[zp;sp+e]-.xva.strip[zp;sp-e])%2e-6}[zp;sp] each til 3}  / dh/ds
.xva.cs01b:{[th;ns;j] sp:.xva.CDS ns; e:1e-4*j=til 3;                         / CS01 the slow way: bump a spread, re-strip, reprice
  f:{[th;ns;sp] .ad.val[.xva.f1 ns;@[th;.xva.HIX ns;:;.xva.strip[.xva.ZR;sp]]]}[th;ns]; .5*(f sp+e)-f sp-e}
/ CVA sensitivity to each counterparty's three CDS spreads: the chain rule, J transposed times dCVA/dh
.xva.cs:{[g;J] {[g;J;c] (flip J c) mmu g .xva.HIX c}[g;J] each .xva.NS}        / CVA per unit spread, by tenor
/ SA-CVA delta capital: weighted sensitivities, aggregated within and across buckets with MAR50 correlations
.xva.sacva:{[g;J] ws:.xva.IRW*4#g; kir:sqrt ws mmu .xva.IRC mmu ws; kfx:abs .xva.FXW*g[4]*.xva.S0;
  w:(exec rw from .xva.CSB)*.xva.cs[g;J]; C:.9+.1*{x=/:x} til 3;               / tenor correlation 90%
  kb:{[C;w] sqrt w mmu C mmu w}[C] each w; sb:(neg kb)|kb&sum each w;
  bk:exec bucket from .xva.CSB; G:.xva.gam/:\:[bk;bk];
  kcs:sqrt (sum kb*kb)+sum raze G*sb*/:sb;
  `IR`FX`CCS`total`Kb!(kir;kfx;kcs;kir+kfx+kcs;kb)}

/ ======================= CVA VaR: the xVA desk's own P&L, on the VaR paper's history =======================
/ The VaR paper's window, days 1-500: the same scenario set as every other desk, so the CVA strip rolls up with theirs.
/ Every day is a full revaluation on the same paths, seed 17: the Monte Carlo sits inside each number, not on the axis.
.xva.HH:.var.hist 1+.var.S; .xva.HW:.var.win[.xva.HH;1]; .xva.IW:.var.win[.var.isp .xva.HH;1];
.xva.HMAP:.xva.NS!.var.iss;                                                    / ACME rides AXL, BOREAL BRN, CORVO CVO
.xva.hsp:{[d] .xva.CDS,.xva.NS!{[d;c] 1e-4|.xva.CDS[c]+1e-4*.xva.IW[.xva.HMAP c;d]}[d] each .xva.NS}   / bp moves, all tenors
.xva.hth:{[d] .xva.theta[.xva.ZR+1e-4*.xva.HW[`ir;d];.xva.S0*1+.xva.HW[`fx;d];.xva.hsp d]}   / day d's move on today's theta
/ Gamma: central differences of the tape's gradient, one bump per input, then symmetrised
.xva.hess:{[th] h:1e-4; G:{[th;h;j] e:h*j=til count th; ((last .ad.lg[.xva.f;th+e])-last .ad.lg[.xva.f;th-e])%2*h}[th;h] each til count th;
  .5*G+flip G}                                                                 / gamma: the tape's gradient, bumped
/ the CVA desk's strips: full revaluation, delta, delta-gamma, and delta split by rates, FX and credit
.xva.cvastr:{[th] L:.ad.lg[.xva.f;th]; g:L 1; Hs:.xva.hess th; D:(.xva.hth each til .var.S)-\:th;
  fr:neg (.ad.val[.xva.f] each th+/:D)-L 0; dl:neg D mmu g; dg:dl-.5*{[Hs;d] d mmu Hs mmu d}[Hs] each D;   / P&L = minus the change in CVA
  `fr`dl`dg`ir`fx`cr!(fr;dl;dg;neg D[;til 4] mmu 4#g;neg g[4]*D[;4];neg D[;5+til 9] mmu 5_g)}
/ VaR 99%, ES 97.5% and the VaR day for each strip, by the VaR paper's own quantile functions
.xva.cvavar:{[S] ([] model:key S; VaR:.var.var[.99] each value S; ES:.var.es[.975] each value S; at:.var.at[.99] each value S)}
/ the CVA strip as a row of the VaR paper's position table, ready for .var.roll
.xva.cvatab:{[S] ([] pos:enlist`CVA; entity:enlist`TOR; desk:enlist`xva; model:enlist`fr; axis:enlist .xva.HW`ax; strip:enlist S`fr)}
.xva.reseed:{[s;f] .xva.load s; r:@[f;::;{.xva.load 17; 'x}]; .xva.load 17; r}  / another run, then back to seed 17

/ ======================= desk oversight =======================
.xva.explain:{[th;g;th1] d:th1-th; r:g[til 4] mmu d til 4; x:g[4]*d 4; c:(5_g) mmu 5_d;
  f:.ad.val[.xva.f;th1]-.ad.val[.xva.f;th]; `rates`fx`credit`full`unexplained!(r;x;c;f;f-r+x+c)}
/ CDS hedge sized to the CS01, and its residual against CVA under spread shifts
.xva.hedge:{[th;ns;g;J;sh] cs01:1e-4*sum (.xva.cs[g;J]) .xva.NS?ns; h:th .xva.HIX ns;
  n:cs01%1e-4*.xva.rpv01[.xva.ZR;h;5f]; v0:.ad.val[.xva.f1 ns;th];
  rows:{[th;ns;n;v0;x] sp:.xva.CDS[ns]+x; h2:.xva.strip[.xva.ZR;sp]; t2:@[th;.xva.HIX ns;:;h2];
    dc:.ad.val[.xva.f1 ns;t2]-v0; hv:n*.xva.cdsv[.xva.ZR;h2;.xva.CDS[ns] 2;5f]; (x;dc;hv;dc-hv)}[th;ns;n;v0] each sh;
  (n;flip `shift`dCVA`hedge`net!flip rows)}
/ one stress scenario: shift rates by dz, scale spot by fx and spreads by m, and revalue the book on the same paths
.xva.sc:{[dz;fx;m] .ad.val[.xva.f;.xva.theta[.xva.ZR+dz;.xva.S0*fx;m*.xva.CDS]]}
.xva.stress:{([] scenario:("rates +100bp";"rates -100bp";"EUR -15%";"EUR +15%";"spreads x2";"combined");
  cva:(.xva.sc[.01;1;1];.xva.sc[-.01;1;1];.xva.sc[0;.85;1];.xva.sc[0;1.15;1];.xva.sc[0;1;2];.xva.sc[-.01;.85;2]))}
.xva.LIM:([ns:.xva.NS] pfe:5e6 5e6 2e6; cs01:200 300 100f);
/ peak PFE and CS01 per counterparty, against their limits
.xva.limits:{[th;g;J] pk:{[th;c] max .xva.prof[th;c;.xva.CSA c]`PFE}[th] each .xva.NS; cs:1e-4*sum each .xva.cs[g;J];
  update pfeBreach:peakPFE>pfeLim, cs01Breach:cs01>cs01Lim from
    ([] ns:.xva.NS; peakPFE:pk; pfeLim:exec pfe from .xva.LIM; cs01:cs; cs01Lim:exec cs01 from .xva.LIM)}

/ ======================= exposure explain: market, then trades, then collateral =======================
.xva.NEWTR:`id`ns`typ`side`nt`k`T!(`SW6;`BOREAL;`swp;1f;3e7;.0338;3f);         / today's new trade: pay fixed 3y
.xva.withtr:{[tr;f] old:.xva.TR; .xva.TR,:tr; r:@[f;::;{[o;e] .xva.TR:o; 'e}[old]]; .xva.TR:old; r}
/ exposure explain: yesterday, then the market, then the new trade, then the new collateral terms
.xva.pfex:{[th;th1;ns;tr;csa1] m:{(x`EEPE;max x`PFE)};
  a:m .xva.prof[th;ns;.xva.CSA ns]; b:m .xva.prof[th1;ns;.xva.CSA ns];
  c:.xva.withtr[tr;{[th1;ns;m;x] m .xva.prof[th1;ns;.xva.CSA ns]}[th1;ns;m]];
  d:.xva.withtr[tr;{[th1;ns;csa1;m;x] m .xva.prof[th1;ns;csa1]}[th1;ns;csa1;m]];
  ([] measure:`EEPE`PFE; yesterday:a; market:b-a; trades:c-b; collateral:d-c; today:d)}

/ ======================= pricing a new deal =======================
.xva.without:{[tid;f] old:.xva.TR; .xva.TR:select from .xva.TR where not id=tid; r:@[f;::;{[o;e] .xva.TR:o; 'e}[old]]; .xva.TR:old; r}
/ Euler shares: the gradient of CVA in the trade multipliers, each multiplier at 1
.xva.euler:{[th] .xva.WON:1b; r:@[.ad.lg[.xva.f];th,(count .xva.TR)#1f;{.xva.WON:0b; 'x}]; .xva.WON:0b; (r 0;14_r 1)}   / w dCVA/dw at w = 1
/ the risk-free annuity of a swap of maturity T, to turn a cost into a running spread
.xva.annuity:{[T] Ti:.xva.TAU*1+til `long$T%.xva.TAU; .xva.TAU*sum exp .xva.lnP0[.xva.ZR;Ti]}
.xva.kfac:{[T] Ti:.xva.TAU*1+til `long$T%.xva.TAU; .xva.TAU*sum exp[.xva.lnP0[.xva.ZR;Ti]]*(.xva.TAU+T-Ti)%T}   / capital amortising to zero
/ one netting set's CVA, FVA and capital, the three things a new trade changes
.xva.xvans:{[th;ns] p:.xva.prof[th;ns;.xva.CSA ns]; f:.xva.fvap[p;th .xva.HIX ns;.xva.strip[.xva.ZR;.xva.CDS`BANK]];
  `cva`fva`cap!(.xva.cvap[p;th .xva.HIX ns];sum f;.08*(.xva.RWS ns)*.xva.saccr[ns;0N]`EAD)}
/ the all-in quote: the change in CVA, FVA and KVA from adding a trade, in bp a year
.xva.quote:{[th;tr] a:.xva.xvans[th;tr`ns]; b:.xva.withtr[tr;{[th;ns;x] .xva.xvans[th;ns]}[th;tr`ns]]; d:b-a;
  kva:.xva.COC*d[`cap]*.xva.kfac tr`T; tot:d[`cva]+d[`fva]+kva;
  `cva`fva`dcap`kva`total`bp!(d`cva;d`fva;d`cap;kva;tot;1e4*tot%tr[`nt]*.xva.annuity tr`T)}

/ ======================= the gate: a new trade against the limits, by how it moves them =======================
/ A trade passes a limit if it ends inside it, or if it does not make a breach worse: a hedge is never refused.
.xva.mkt:{[dz;fx;ds] (.xva.ZR+dz;.xva.S0*fx;.xva.CDS+ds)}                     / a market: curve, spot, spreads
.xva.CRASH:.xva.mkt[-.0075;.95;.015];                                        / the series' shared shock, on this book
/ CS01 and peak PFE for one counterparty in a given market
.xva.lim1:{[mk;ns] th:.xva.theta . mk; g:last .ad.lg[.xva.f;th]; J:.xva.NS!.xva.jac[mk 0] each mk[2] .xva.NS;
  `cs01`pfe!(1e-4*sum (.xva.cs[g;J]) .xva.NS?ns;max .xva.prof[th;ns;.xva.CSA ns]`PFE)}
.xva.cdscs01:{[mk;ns;n] n*1e-4*.xva.rpv01[mk 0;.xva.strip[mk 0;mk[2] ns];5f]}  / bought protection takes CS01 off the book
.xva.gate:{[mk;tr] ns:tr`ns; a:.xva.lim1[mk;ns]; l:(0!.xva.LIM) .xva.NS?ns;
  b:$[`cds=tr`typ;a-`cs01`pfe!(.xva.cdscs01[mk;ns;tr`nt];0f);.xva.withtr[tr;{[mk;ns;x] .xva.lim1[mk;ns]}[mk;ns]]];
  r:([] metric:`cs01`pfe; before:a`cs01`pfe; after:b`cs01`pfe; limit:l`cs01`pfe);
  r:update ok:(after<=limit)|after<=before from r; `accept`checks!(all r`ok;r)}
.xva.GREC:`id`ns`typ`side`nt`k`T!(`SW8;`BOREAL;`swp;-1f;3e7;.0338;3f);         / receive fixed 3y: adds to BOREAL
.xva.GCDS:`id`ns`typ`side`nt`k`T!(`CD1;`BOREAL;`cds;1f;2.5e5;0n;5f);           / buy 5y protection on BOREAL

/ ======================= controls on the cube: each returns the rows that are wrong =======================
.xops.shape:{[C] raze {[ns;V] ns,/:where {(.xva.N<>count x)|any not x within -1e300 1e300} each V}'[key C;value C]}   / length, null or inf
.xops.ref:{t:.xva.TR; (exec id from t where not ns in key .xva.CSA),(exec id from t where not ns in key .xva.CDS),
  exec id from t where 1<(count each group t`id) id}                           / unknown netting set or name, duplicate id
.xops.recon:{[th;ns;k] .ad.reset[]; t:.ad.leaf th; v:.ad.V .xva.nsv[t;ns;.xva.JG k;.xva.GRID k];
  s:sum {.ad.V x} each {x where not (::)~/:x} .xva.val[t;;.xva.JG k;.xva.GRID k] each .xva.TR where .xva.TR[`ns]=ns;
  max abs v-s}                                                                 / the netting set = the sum of its trades
.xops.mart:{.xva.U where (abs -1+avg each .xva.DI)>3*(dev each .xva.DI)%sqrt .xva.N}   / dates whose discounting drifts
.xops.stale:{[C0;C1] $[(C0[`run]~C1`run)&(C0`cube)~C1`cube;`stale;`fresh]}      / same run ID and same numbers: not rerun

/ ======================= the one contract, again =======================
/ exposure strips carry the run's axis, `mc.s17.hw05: seed and calibration. .var.roll refuses history, and other runs.
.xva.cube:{[th;ns] V:.xva.nsvals[th;ns] .xva.JG; ([] ns:ns; date:.xva.GRID; axis:.xva.RUN; strip:V)}
