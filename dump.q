/ dump.q - the tests. Run: q dump.q   (ad.q and var.q beside it)
system"l xva.q";
.t.F:0;
.t.run:{[name;f;tol] r:@[{(1b;x[])};f;{(0b;x)}]; e:$[r 0;"f"$r 1;0w]; p:(e<=tol)&not null e;
  .t.F+:not p; -1 (46$name),$[p;"PASS  ";"FAIL  "],$[r 0;string e;"'",r 1];}
th:.xva.theta[.xva.ZR;.xva.S0;.xva.CDS];                                   / theta: curve, spot, nine hazards
L:.ad.lg[.xva.f;th];                                                       / the book's CVA and its gradient: one backward pass
Pa:.xva.prof[th;`ACME;()]; Pb:.xva.prof[th;`BOREAL;.xva.CSA`BOREAL];
Pc:.xva.prof[th;`CORVO;.xva.CSA`CORVO]; Pu:.xva.prof[th;`CORVO;()];
J:.xva.NS!.xva.jac[.xva.ZR] each .xva.CDS .xva.NS; SA:.xva.sacva[L 1;J];
th1:.xva.theta[.xva.ZR+.0008;.xva.S0*.985;.xva.CDS+`ACME`BOREAL`CORVO!.0015 .0005 .004];
.t.run["hazards: ACME stripped from its CDS";{max abs th[5 6 7]-0.013311160370698693 0.020981608806512717 0.031880631753360686};1e-12];
.t.run["CDS: every par spread reprices";{max raze {[c] {[c;j] abs .xva.cdsv[.xva.ZR;.xva.strip[.xva.ZR;.xva.CDS c];.xva.CDS[c] j;.xva.SEG j+1]}[c] each til 3} each key .xva.CDS};1e-12];
.t.run["martingale: E[DI] = 1, as the mirror";{abs 0.0010283937375867858-max abs -1+avg each .xva.DI};1e-9];
.t.run["martingale: E[DI FXF] = 1, as the mirror";{abs 0.009303314851426103-max abs -1+avg each .xva.DI*.xva.FXF};1e-9];
.t.run["martingale: both within 2 standard errors";{$[(.003>max abs -1+avg each .xva.DI)&.01>max abs -1+avg each .xva.DI*.xva.FXF;0f;1f]};0];
.t.run["bond: E[D P(t,T)] = P(0,T), exactly";{a:.xva.A; s2:.xva.SIG*.xva.SIG; u:3f; T:5f; b:.xva.B[u;T]; c:s2*((1-exp neg a*u)*1-exp neg a*u)%2*a*a; vx:s2*(1-exp -2*a*u)%2*a; abs (.xva.V[u;T]-.xva.V[0f;T])+.xva.V[0f;u]+(b*b*vx)+2*b*c};1e-15];
.t.run["ACME EPE, uncollateralised";{abs 672885.0059911208-Pa`EPE};1e-4];
.t.run["ACME EAD = 1.4 EEPE";{abs Pa[`EAD]-1.4*Pa`EEPE};1e-6];
.t.run["BOREAL EEPE under its CSA";{abs 840651.1115970823-Pb`EEPE};1e-4];
.t.run["CORVO peak PFE 97.5%, collateralised";{abs 1420890.7407630645-max Pc`PFE};1e-4];
.t.run["CORVO CVA without its CSA";{abs 125636.53754371284-.xva.cvap[Pu;th .xva.HIX`CORVO]};1e-6];
.t.run["the CSA cuts CORVO's CVA by 80%";{$[.21>(.xva.cvap[Pc;th .xva.HIX`CORVO])%.xva.cvap[Pu;th .xva.HIX`CORVO];0f;1f]};0];
.t.run["book CVA on the tape";{abs 80017.05709949722-first L};1e-6];
.t.run["tape CVA = profile CVA, ACME";{abs .ad.val[.xva.f1`ACME;th]-.xva.cvap[Pa;th .xva.HIX`ACME]};1e-6];
.t.run["gradient: rates 5y pillar";{abs 1889674.2331813187-L[1] 2};1e-4];
.t.run["gradient: the 10y pillar is untouched";{abs L[1] 3};0];
.t.run["gradient: EURUSD spot";{abs 194576.44072032548-L[1] 4};1e-4];
.t.run["gradient: tape = bumps, to 0.2%";{d:.xva.fd[.xva.f;th;1e-6]; max abs[d-L 1]%1+abs d};2e-3];
.t.run["CS01: chain rule = re-stripped bumps, ACME";{b:.xva.cs01b[th;`ACME] each til 3; c:1e-4*first .xva.cs[L 1;J]; max abs[c-b]%abs b};1e-6];
.t.run["trades: unique ids, all in a netting set";{$[((count distinct .xva.TR`id)=count .xva.TR)&all .xva.TR[`ns] in .xva.NS;0f;1f]};0];
.t.run["DVA, ACME";{abs 19357.94672906961-.xva.dvap[Pa;.xva.strip[.xva.ZR;.xva.CDS`BANK]]};1e-6];
.t.run["FCA, CORVO collateralised";{abs 4713.868090124375-first .xva.fvap[Pc;th .xva.HIX`CORVO;.xva.strip[.xva.ZR;.xva.CDS`BANK]]};1e-6];
.t.run["FBA, CORVO collateralised: a benefit";{v:last .xva.fvap[Pc;th .xva.HIX`CORVO;.xva.strip[.xva.ZR;.xva.CDS`BANK]]; $[v<0;abs -4629.979193774919-v;1f]};1e-6];
.t.run["wrong-way: b = 0 gives back the CVA";{abs .xva.wwr[th;`CORVO;0f]-.ad.val[.xva.f1`CORVO;th]};1e-6];
.t.run["wrong-way: CORVO at b = 1";{abs 30790.791225262506-.xva.wwr[th;`CORVO;1f]};1e-4];
.t.run["SA-CVA: IR";{abs 11723.050210709205-SA`IR};1e-4];
.t.run["SA-CVA: FX";{abs 23543.74932715939-SA`FX};1e-4];
.t.run["SA-CVA: total";{abs 206346.3569847628-SA`total};1e-3];
.t.run["explain: first order leaves -155";{abs -154.6092207289248-.xva.explain[th;L 1;th1]`unexplained};1e-4];
.t.run["hedge: residual at +100bp";{abs 197.66569914562933-last (last .xva.hedge[th;`ACME;L 1;J;enlist .01])`net};1e-4];
.t.run["stress: spreads doubled";{abs 152005.8192228243-.xva.sc[0;1;2]};1e-4];
.t.run["MPoR rules: BOREAL 10/20, CORVO 20/30";{$[(10 20 20 30~raze {(.xva.mpreg x;.xva.mpint x)} each .xva.MPA each `BOREAL`CORVO);0f;1f]};0];
.t.run["MPoR rules: three disputes double CORVO";{$[40=.xva.mpreg @[.xva.MPA`CORVO;`disputes;:;3];0f;1f]};0];
.t.run["MPoR: CORVO's CVA at 30 days";{abs 39122.16558148068-.xva.cvap[.xva.prof[th;`CORVO;.xva.withd[`CORVO;30]];th .xva.HIX`CORVO]};1e-6];
.t.run["MPoR: CORVO's CVA rises with the period";{v:{.xva.cvap[.xva.prof[th;`CORVO;.xva.withd[`CORVO;x]];th .xva.HIX`CORVO]} each .xva.DAYS; $[all 0<1_deltas v;0f;1f]};0];
.t.run["SA-CCR: ACME EAD";{abs 2470531.024118523-.xva.saccr[`ACME;0N]`EAD};1e-6];
.t.run["SA-CCR: CORVO EAD at its 20-day MPoR";{abs 1659582.525691746-.xva.saccr[`CORVO;0N]`EAD};1e-6];
.t.run["SA-CCR: BOREAL capped at unmargined";{s:.xva.saccr[`BOREAL;0N]; $[(s[`EAD]=s`EADu)&s[`EADu]<1.4*s[`RC]+s[`mult]*s`addon;0f;1f]};0];
.t.run["leverage exposure, BOREAL";{abs 4038127.362855379-.xva.lev`BOREAL};1e-6];
.t.run["NSFR: required stable funding";{abs 13845.575125314954-.xva.nsfr[][`RSF]};1e-6];
.t.run["resources: ACME's RWA";{abs 1852898.2680888923-first exec rwa from .xva.resources[th] where ns=`ACME};1e-6];
.t.run["limits: ACME breaches both, nobody else";{l:.xva.limits[th;L 1;J]; $[(100b~l`pfeBreach)&100b~l`cs01Breach;0f;1f]};0];
.t.run["run ID: the cube is `mc.s17.hw05";{$[`mc.s17.hw05~first exec axis from .xva.cube[th;`ACME];0f;1f]};0];
.t.run["the VaR roll refuses two Monte Carlo seeds";{X:1#.xva.cube[th;`ACME]; r:@[.var.roll[;enlist`ns];X,update axis:`mc.s19.hw05 from X;{x}]; $[r~"axis";0f;1f]};0];
.t.run["the VaR roll refuses an exposure strip";{X:update axis:`h from 1#.xva.cube[th;`ACME]; r:@[.var.roll[;enlist`ns];X,1#.xva.cube[th;`ACME];{x}]; $[r~"axis";0f;1f]};0];
-1 $[.t.F;string[.t.F]," FAILED";"all passed"];
exit .t.F
