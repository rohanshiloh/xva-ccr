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
.t.run["martingale: E[DI] = 1, as the mirror";{abs 0.0013317356548072645-max abs -1+avg each .xva.DI};1e-9];
.t.run["martingale: E[DI FXF] = 1, as the mirror";{abs 0.004560603902949101-max abs -1+avg each .xva.DI*.xva.FXF};1e-9];
.t.run["martingale: both within 2 standard errors";{$[(.003>max abs -1+avg each .xva.DI)&.01>max abs -1+avg each .xva.DI*.xva.FXF;0f;1f]};0];
.t.run["bond: E[D P(t,T)] = P(0,T), exactly";{a:.xva.A; s2:.xva.SIG*.xva.SIG; u:3f; T:5f; b:.xva.B[u;T]; c:s2*((1-exp neg a*u)*1-exp neg a*u)%2*a*a; vx:s2*(1-exp -2*a*u)%2*a; abs (.xva.V[u;T]-.xva.V[0f;T])+.xva.V[0f;u]+(b*b*vx)+2*b*c};1e-15];
.t.run["ACME EPE, uncollateralised";{abs 709515.7337093528-Pa`EPE};1e-4];
.t.run["ACME EAD = 1.4 EEPE";{abs Pa[`EAD]-1.4*Pa`EEPE};1e-6];
.t.run["BOREAL EEPE under its CSA";{abs 785643.2919108417-Pb`EEPE};1e-4];
.t.run["CORVO peak PFE 97.5%, collateralised";{abs 1456877.4151507868-max Pc`PFE};1e-4];
.t.run["CORVO CVA without its CSA";{abs 127270.68933935465-.xva.cvap[Pu;th .xva.HIX`CORVO]};1e-6];
.t.run["the CSA cuts CORVO's CVA by 80%";{$[.21>(.xva.cvap[Pc;th .xva.HIX`CORVO])%.xva.cvap[Pu;th .xva.HIX`CORVO];0f;1f]};0];
.t.run["book CVA on the tape";{abs 79603.64744154701-first L};1e-6];
.t.run["tape CVA = profile CVA, ACME";{abs .ad.val[.xva.f1`ACME;th]-.xva.cvap[Pa;th .xva.HIX`ACME]};1e-6];
.t.run["gradient: rates 5y pillar";{abs 1976466.9683509246-L[1] 2};1e-4];
.t.run["gradient: the 10y pillar is untouched";{abs L[1] 3};0];
.t.run["gradient: EURUSD spot";{abs 201385.87921779093-L[1] 4};1e-4];
.t.run["gradient: tape = bumps, to 0.1%";{d:.xva.fd[.xva.f;th;1e-6]; max abs[d-L 1]%1+abs d};1e-3];
.t.run["CS01: chain rule = re-stripped bumps, ACME";{b:.xva.cs01b[th;`ACME] each til 3; c:1e-4*first .xva.cs[L 1;J]; max abs[c-b]%abs b};1e-6];
.t.run["trades: unique ids, every one in a netting set";{$[((count distinct .xva.TR`id)=count .xva.TR)&all .xva.TR[`ns] in .xva.NS;0f;1f]};0];
.t.run["DVA, ACME";{abs 19063.604821764467-.xva.dvap[Pa;.xva.strip[.xva.ZR;.xva.CDS`BANK]]};1e-6];
.t.run["FCA, CORVO collateralised";{abs 4702.294853448871-first .xva.fvap[Pc;th .xva.HIX`CORVO;.xva.strip[.xva.ZR;.xva.CDS`BANK]]};1e-6];
.t.run["FBA, CORVO collateralised: a benefit";{v:last .xva.fvap[Pc;th .xva.HIX`CORVO;.xva.strip[.xva.ZR;.xva.CDS`BANK]]; $[v<0;abs -4573.983249479876-v;1f]};1e-6];
.t.run["wrong-way: b = 0 gives back the CVA";{abs .xva.wwr[th;`CORVO;0f]-.ad.val[.xva.f1`CORVO;th]};1e-6];
.t.run["wrong-way: CORVO at b = 1";{abs 30526.034755571713-.xva.wwr[th;`CORVO;1f]};1e-4];
.t.run["SA-CVA: IR";{abs 12146.357908777245-SA`IR};1e-4];
.t.run["SA-CVA: FX";{abs 24367.691385352708-SA`FX};1e-4];
.t.run["SA-CVA: total";{abs 205084.69184623045-SA`total};1e-3];
.t.run["explain: first order leaves -181";{abs -180.9804181603913-.xva.explain[th;L 1;th1]`unexplained};1e-4];
.t.run["hedge: residual at +100bp";{abs 207.21847843923024-last (last .xva.hedge[th;`ACME;L 1;J;enlist .01])`net};1e-4];
.t.run["stress: spreads doubled";{abs 151210.8239542994-.xva.sc[0;1;2]};1e-4];
.t.run["limits: ACME breaches both, nobody else";{l:.xva.limits[th;L 1;J]; $[(100b~l`pfeBreach)&100b~l`cs01Breach;0f;1f]};0];
.t.run["the VaR roll refuses an exposure strip";{X:update axis:`h from 1#.xva.cube[th;`ACME]; r:@[.var.roll[;enlist`ns];X,1#.xva.cube[th;`ACME];{x}]; $[r~"axis";0f;1f]};0];
-1 $[.t.F;string[.t.F]," FAILED";"all passed"];
exit .t.F
