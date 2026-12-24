/ mcmc-particle : write every lab's output to pfData.txt
/ usage, in a q session started in the repo root:   \l dump.q      then   pfDump[]   then   chainDump[]
/ It loads mcmc.q, gibbs.q, pf.q, models.q and rt.q itself if they are not loaded yet.
/ Each query is trapped, so one failure prints its error and the rest still run.
/ Every lab from A1 to C2 runs on the same seed, so two runs write the same numbers (timings aside).
/ The long labs are A3, B1 and B3: every PMMH iteration runs a whole particle filter. Progress is printed.
/ Names made here start with dmp, so nothing of the labs' own is overwritten.
/ chainDump[] writes the data behind the charts to bench/*.csv and every number the page quotes to
/ bench/facts.csv; python3 charts.py then puts both into index.html.

.rt.dmp:1b;                                      / rt.q: do not subscribe
if[not `tk in key `; system"l models.q"];
system"l rt.q";

DMPDIR:raze system"cd";                          / write beside the files: start q in the repo root
if[not `pf.q in key hsym `$DMPDIR; -1"dump: ",DMPDIR," has no pf.q: start q in the repo root"];

/ seconds a function of a dummy argument takes, with its result: (result; seconds)
dmpTime:{[f] t0:.z.p; r:f[]; (r;1e-9*`long$.z.p-t0)};
dmpNat:{(x 0;.ksc.tanh x 1;exp x 2)};             / θ → (μ; φ; σ)
dmpSay:{-1 (string .z.t),"  ",x;};

pfQueries:(
  ".z.P";
  "(.z.K;.z.k;.z.o)";
  "system\"S 42\"";
  / ── Lab A1: the filter against Kalman, where the answer is exact
  "dmpPl:0.95 0.3 0.25; dmpLs:.sim.lin[200;dmpPl]; dmpLy:dmpLs`y; dmpLx:.lin.ll[dmpPl;dmpLy]; dmpLx";
  "dmpNa:25 50 100 200 400 800";
  "dmpLl:{[n] {[n;i] .pf.ll[.lin.m;n;dmpPl;dmpLy]}[n] each til 1000} each dmpNa";
  "dmpA1:([] N:dmpNa; meanDiff:(avg each dmpLl)-dmpLx; sdLL:dev each dmpLl; meanRatio:{avg exp x-dmpLx} each dmpLl; seRatio:{(dev exp x-dmpLx)%sqrt count x} each dmpLl); dmpA1";
  "dmpLr:.pf.run[.lin.m;1000;dmpPl;dmpLy]; dmpLp:{x[1] wavg x 0} each dmpLr; dmpLk:.lin.kf[dmpPl;dmpLy]; `maxAbsDiff`rmsDiff`kalmanSd!(max abs dmpLp-dmpLk[;0];sqrt avg {x*x} dmpLp-dmpLk[;0];sqrt last dmpLk[;1])";
  / ── the data for Labs A2 to B2 and C1: 2,500 days; the first 1,500 to fit, the rest to forecast
  "dmpPs:0 0.97 0.2; dmpSv:.sim.sv[2500;0f;0.97;0.2]; dmpY:1500#dmpSv`y; dmpY5:500#dmpY; `T`sdY`sdFit!(2500;dev dmpSv`y;dev dmpY)";
  / ── Lab A2: to resample or not
  "dmpOpt:{[rs;thr] `m`p`rs`thr!(.svb.m;dmpPs;rs;thr)}";
  "dmpSch:`never`multinomial`systematic`systematicHalf; dmpOs:(dmpOpt[.pf.syst;0f];dmpOpt[.pf.mult;2f];dmpOpt[.pf.syst;2f];dmpOpt[.pf.syst;0.5])";
  "dmpE:{[o] {[o;i] r:.pf.runE[o;200;dmpY5]; (last[r] 2;.pf.wess last[r] 1;avg 1_r[;3])}[o] each til 200} each dmpOs";
  "dmpA2:([] scheme:dmpSch; meanLL:avg each dmpE[;;0]; sdLL:dev each dmpE[;;0]; lastEss:avg each dmpE[;;1]; resampled:avg each dmpE[;;2]); dmpA2";
  "dmpEp:{.pf.wess each .pf.runE[x;200;dmpY5][;1]} each dmpOs 0 2 3; `neverAt10`neverAt50`neverAt500!dmpEp[0] 9 49 499";
  / ── Lab A3: how many particles? PMMH on 500 days
  "dmpTh0:.svb.th 0 0.95 0.2; dmpSc0:0.2 0.3 0.2";
  "dmpPilr:dmpTime {.pf.pilot[.svb.m;200;dmpY5;dmpTh0;dmpSc0;300;5]}; dmpPil:dmpPilr 0; `seconds`accs!(dmpPilr 1;dmpPil`accs)";
  "dmpNb:10 20 40 80 160 320";
  "dmpSdl:{[n] dev {[n;i] .pf.ll[.svb.m;n;dmpPs;dmpY5]}[n] each til 300} each dmpNb; dmpNb!dmpSdl";
  "dmpA3r:{[n] dmpSay\"A3 N=\",string n; dmpTime {[n;x] .pf.pmmh[.svb.m;n;dmpY5;dmpPil`th;dmpPil`L;10000]}[n]} each dmpNb";
  "dmpA3:([] N:dmpNb; sdLL:dmpSdl; accept:{x[0;`acc]} each dmpA3r; stick:{.mc.stick (x[0;`draws])[;2]} each dmpA3r; sigma:{avg exp 1000_(x[0;`draws])[;2]} each dmpA3r; essSigma:{.gb.ess exp 1000_(x[0;`draws])[;2]} each dmpA3r; seconds:dmpA3r[;1])";
  "dmpA3:update essPerM:essSigma%1e-6*N*500*9000, essPerSec:essSigma%seconds*0.9, accPerM:accept%1e-6*N*500 from dmpA3; dmpA3";
  "dmpWr:{[n] .pf.mcwm[.svb.m;n;dmpY5;dmpPil`th;dmpPil`L;10000]} each 10 40; dmpRef:1000_dmpA3r[5;0;`draws]";
  "dmpWs:{[D] s:exp D[;2]; f:.ksc.tanh D[;1]; (avg s;dev s;avg f)}; dmpA3w:([] chain:`refreshedN10`refreshedN40`keptN40`keptN320),'flip `sigma`sdSigma`phi!flip dmpWs each (1000_dmpWr[0]`draws;1000_dmpWr[1]`draws;1000_dmpA3r[2;0;`draws];dmpRef); dmpA3w";
  / ── Lab B1: 1,500 days, four samplers, one posterior
  "dmpNs:400; dmpSd1:dev {.pf.ll[.svb.m;dmpNs;dmpPs;dmpY]} each til 100; (enlist`sdLLatN)!enlist dmpSd1";
  "dmpSay\"B1 pilot\"; dmpB1pr:dmpTime {.pf.pilot[.svb.m;dmpNs;dmpY;dmpTh0;dmpSc0;300;5]}; dmpB1p:dmpB1pr 0; `seconds`accs!(dmpB1pr 1;dmpB1p`accs)";
  "dmpSay\"B1 PMMH\"; dmpB1r:dmpTime {.pf.pmmh[.svb.m;dmpNs;dmpY;dmpB1p`th;dmpB1p`L;10000]}; dmpB1:dmpB1r 0; `seconds`accept!(dmpB1r 1;dmpB1`acc)";
  "dmpDp:dmpNat each dmpB1`draws; .gb.summ[`mu`phi`sigma;dmpDp]";
  "dmpSay\"B1 particle Gibbs\"; dmpGr:dmpTime {.gb.chain[.svb.pg[dmpY;20;1b];{x`mu`phi`s2};.svb.pgInit dmpY;10000;5]}; dmpG:dmpGr 0; dmpDg:{(x 0;x 1;sqrt x 2)} each 1000_dmpG`draws; .gb.summ[`mu`phi`sigma;dmpDg]";
  "dmpSay\"B1 Chapter Two\"; dmpIx:.svm.ix 1500; dmpSr:dmpTime {.gb.chain[.svm.siteStep[dmpY;dmpIx];{x`mu`phi`s2};.svm.init dmpY;60000;10]}; dmpDs:{(x 0;x 1;sqrt x 2)} each 5000_dmpSr[0]`draws; .gb.summ[`mu`phi`sigma;dmpDs]";
  "dmpYs:.ksc.ys dmpY; dmpKr:dmpTime {.gb.chain[.ksc.bstep dmpYs;{x`mu`phi`s2};.svm.init dmpY;10000;5]}; dmpDk:{(x 0;x 1;sqrt x 2)} each 1000_dmpKr[0]`draws; .gb.summ[`mu`phi`sigma;dmpDk]";
  "dmpRow:{[nm;D;sec;sw] e:.gb.ess each flip D; k:count D; `sampler`kept`seconds`mu`phi`sigma`sdSigma`essPhi`essSigma`essSigmaPer1k`essSigmaPerSec!(nm;k;sec),(avg D),(dev D[;2];e 1;e 2;1000*e[2]%k;e[2]%sec*k%sw)}";
  "dmpT1:(dmpRow[`singleSite;dmpDs;dmpSr 1;60000];dmpRow[`kscBlock;dmpDk;dmpKr 1;10000];dmpRow[`pmmh;dmpDp;dmpB1r 1;10000];dmpRow[`particleGibbs;dmpDg;dmpGr 1;10000]); dmpT1";
  "dmpHg:flip 200_(dmpG`states)@\\:`h; dmpHs:flip 500_(dmpSr[0]`states)@\\:`h; `corPathMeans`maxAbsDiff`rmsDiff!((avg each dmpHg) cor avg each dmpHs;max abs (avg each dmpHg)-avg each dmpHs;sqrt avg {x*x} (avg each dmpHg)-avg each dmpHs)";
  / ── Lab B2: particle Gibbs with and without ancestor sampling, 500 days
  "dmpB2f:{[anc;n] dmpSay\"B2 N=\",(string n),$[anc;\" AS\";\"\"]; r:dmpTime {[anc;n;x] .gb.chain[.svb.pg[dmpY5;n;anc];{x`mu`phi`s2};.svb.pgInit dmpY5;5000;5]}[anc;n]; c:(last r[0]`states)`chg; s:sqrt 500_r[0][`draws][;2]; `anc`N`seconds`essSigma`moveFirst`moveLast`moveMean`rate!(anc;n;r 1;.gb.ess s;avg 50#c%5000;avg -50#c%5000;avg c%5000;c%5000)}";
  "dmpB2:raze {[anc] dmpB2f[anc] each 5 20 100} each 01b; delete rate from dmpB2";
  / ── Lab B3: leverage
  "dmpPv:0 0.97 0.2 -0.6; dmpSl:.sim.svl[1500;dmpPv]; dmpYl:dmpSl`y; `sdY`corRetNextLogVol!(dev dmpYl;(-1_dmpYl) cor 1_deltas dmpSl`h)";
  "dmpSay\"B3 pilot\"; dmpTv0:dmpTh0,0f; dmpVp:.pf.pilot[.svl.m;400;dmpYl;dmpTv0;dmpSc0,0.2;300;5]; dmpVp`accs";
  "dmpSay\"B3 leverage\"; dmpVr:dmpTime {.pf.pmmh[.svl.m;400;dmpYl;dmpVp`th;dmpVp`L;10000]}; dmpV:dmpVr 0; `seconds`accept!(dmpVr 1;dmpV`acc)";
  "dmpDv:{(dmpNat x),.ksc.tanh x 3} each 1000_dmpV`draws; .gb.summ[`mu`phi`sigma`rho;dmpDv]";
  "dmpSay\"B3 without\"; dmpWp:.pf.pilot[.svb.m;400;dmpYl;dmpTh0;dmpSc0;300;5]; dmpW:.pf.pmmh[.svb.m;400;dmpYl;dmpWp`th;dmpWp`L;5000]; dmpDw:dmpNat each 500_dmpW`draws; .gb.summ[`mu`phi`sigma;dmpDw]";
  "dmpLl2:{[m;p] avg {[m;p;i] .pf.ll[m;4000;p;dmpYl]}[m;p] each til 20}; dmpGain:dmpLl2[.svl.m;avg dmpDv]-dmpLl2[.svb.m;avg dmpDw]; (enlist`logLikGain)!enlist dmpGain";
  "dmpMv:-3 -2 -1 0 1 2 3f; dmpTv:(1000_dmpV`draws) 45*til 200; dmpTw:(500_dmpW`draws) 22*til 200";
  "dmpB3:([] ret:dmpMv; leverage:avg .svl.next[.svl.m;400;dmpYl;dmpMv] each dmpTv; plain:avg .svl.next[.svb.m;400;dmpYl;dmpMv] each dmpTw); dmpB3";
  / ── Lab C1: the filter alone, online, on 1,000 days the fit never saw
  "dmpPf:avg 1000_dmpDp; dmpYo:1500_dmpSv`y; dmpPf";
  "dmpSt0:last .pf.run[.svb.m;1000;dmpPf;dmpY]";
  "dmpOn:{[x;y] u:.on.pit[.svb.m;dmpPf;x 0;x 1;y]; s:.on.one[.svb.m;dmpPf;x 0;y;x 1]; (s;y;u;.on.vol s)}\\[(dmpSt0;last dmpY;0n;0n);dmpYo]";
  "dmpU:dmpOn[;2]; dmpVo:dmpOn[;3]; dmpUc:.gb.ncdf dmpYo%dev dmpY; dmpHo:exp .5*1500_dmpSv`h";
  "dmpKs:{n:count x; max abs (asc x)-(.5+til n)%n}; dmpC1:([] forecast:`filter`constantVol; below1pc:(sum dmpU<0.01;sum dmpUc<0.01); below5pc:(sum dmpU<0.05;sum dmpUc<0.05); ks:(dmpKs dmpU;dmpKs dmpUc)); dmpC1";
  "dmpHi:1500_dmpSv`h; dmpHiq:dmpHi>=med dmpHi; `viol5FilterCalm`viol5FilterStormy`viol5ConstCalm`viol5ConstStormy!(sum (dmpU<0.05)&not dmpHiq;sum (dmpU<0.05)&dmpHiq;sum (dmpUc<0.05)&not dmpHiq;sum (dmpUc<0.05)&dmpHiq)";
  "`corFilteredTrue`rmseFiltered!(dmpVo cor dmpHo;sqrt avg {x*x} dmpVo-dmpHo)";
  "dmpZt:(1000;500)#.mc.nrm 500000; dmpUt:1000?1f; dmpBt:last .pf.runz[.svb.m;dmpPf;1000#dmpY;dmpZt;dmpUt]; dmpOt:.pf.step[.svb.m;dmpPf]/[.pf.start[.svb.m;dmpPf;dmpY 0;dmpZt 0];dmpY 1+til 999;dmpY til 999;1_dmpZt;1_dmpUt]; (enlist`onlineMatchesBatch)!enlist dmpBt~dmpOt";
  "dmpNt:100 500 1000 5000 20000; dmpUs:{[n] s:.pf.start[.svb.m;dmpPf;dmpY 0;.mc.nrm n]; r:dmpTime {[s;x] {[s;i] .on.one[.svb.m;dmpPf;s;dmpY i;dmpY i-1]}/[s;1+til 1000]}[s]; 1e3*r 1} each dmpNt; dmpNt!dmpUs";
  / ── Lab C2: spread, volatility and mid, print by print, through rt.q's upd
  "dmpK:.sim.ticks 5000; dmpTr:([] time:0D09:30+0D00:00:00.5*til 5000; sym:5000#`ABC; price:0.01*dmpK`y; size:5000#100)";
  "dmpC2r:dmpTime {upd[`trade;dmpTr]}; `usPerPrint`rows!(1e6*dmpC2r[1]%5000;count latent)";
  "dmpRo:.tk.roll[200;dmpK`y]; dmpL:update trueMid:dmpK`m, trueHalf:dmpK`c, trueVol:dmpK`s, roll:dmpRo from select half,vol,mid,pess from latent; 5#dmpL";
  "dmpRm:{sqrt avg {x*x} 200_x-y}; dmpC2:([] quantity:`halfFilter`halfRoll`volFilter`midFilter`midLastPrint; rmse:(dmpRm[dmpL`half;dmpK`c];dmpRm[0f^dmpRo;dmpK`c];dmpRm[dmpL`vol;dmpK`s];dmpRm[dmpL`mid;dmpK`m];dmpRm[dmpK`y;dmpK`m])); dmpC2";
  "dmpLag:{[x] first where 1.75<1500_x}; `printsToSeeWideningFilter`printsToSeeWideningRoll!(dmpLag dmpL`half;dmpLag dmpRo)");

pfDump:{[]
  file:hsym `$DMPDIR,"/pfData.txt";
  c:system"c"; system"c 2000 2000";                 / wide console so tables are not truncated
  run:{[q] dmpSay (80&count q)#q; "q)",q,"\n",@[{.Q.s value x};q;{-1"  '",x; "'",x,"\n"}],"\n"};
  out:raze run each pfQueries;
  system"c ",(" " sv string c);                     / restore the console size
  file 0: "\n" vs out;
  -1"wrote ",(1_string file);
  file };

/ every number the page quotes, by name: charts.py reads this and nothing else for the text
dmpFacts:{[]
  f:`engine`date!(`$"KDB-X ",string .z.K;.z.d);
  g:{[pre;ks;t;c] (`$(pre,/:(string ks),\:"_",string c))!t c};      / a column as facts: pre, key, _column
  tb:{[g;pre;ks;t;cs] (,/) g[pre;ks;t] each cs}[g];
  f,:`a1_exact`a1_max`a1_rms`a1_ksd!(dmpLx;max abs dmpLp-dmpLk[;0];sqrt avg {x*x} dmpLp-dmpLk[;0];sqrt last dmpLk[;1]);
  f,:tb["a1_";dmpNa;dmpA1;`meanDiff`sdLL`meanRatio`seRatio];
  f,:tb["a2_";dmpSch;dmpA2;`meanLL`sdLL`lastEss`resampled];
  f,:`a2_e10`a2_e50`a2_e500!dmpEp[0] 9 49 499;
  f,:tb["a3_";dmpNb;dmpA3;`sdLL`accept`stick`sigma`essSigma`essPerM`seconds`essPerSec`accPerM];
  f,:tb["a3w_";dmpA3w`chain;dmpA3w;`sigma`sdSigma`phi];
  f,:tb["b1_";dmpT1`sampler;dmpT1;`kept`seconds`mu`phi`sigma`sdSigma`essPhi`essSigma`essSigmaPer1k`essSigmaPerSec];
  f,:`b1_N`b1_sdLL`b1_accept`b1_pathCor`b1_pathMax`b1_pathRms!(dmpNs;dmpSd1;dmpB1`acc;(avg each dmpHg) cor avg each dmpHs;max abs (avg each dmpHg)-avg each dmpHs;sqrt avg {x*x} (avg each dmpHg)-avg each dmpHs);
  b2:update k:`$((("pg";"as") anc),'string N) from dmpB2;   / the outer brackets matter: a bare comma would start a new column
  f,:tb["b2_";b2`k;b2;`essSigma`moveFirst`moveLast`moveMean`seconds];
  s:.gb.summ[`mu`phi`sigma`rho;dmpDv]; w:.gb.summ[`mu`phi`sigma;dmpDw];
  f,:tb["b3_";s`param;s;`mean`sd`q025`q975`ess]; f,:tb["b3w_";w`param;w;`mean`sd];
  f,:`b3_accept`b3_seconds`b3_gain!(dmpV`acc;dmpVr 1;dmpGain);
  f,:tb["b3r_";`m3`m2`m1`z0`p1`p2`p3;dmpB3;`leverage`plain];
  f,:tb["c1_";dmpC1`forecast;dmpC1;`below1pc`below5pc`ks];
  f,:`c1_fCalm`c1_fStorm`c1_cCalm`c1_cStorm!(sum (dmpU<0.05)&not dmpHiq;sum (dmpU<0.05)&dmpHiq;sum (dmpUc<0.05)&not dmpHiq;sum (dmpUc<0.05)&dmpHiq);
  f,:`c1_cor`c1_rmse`c1_match!(dmpVo cor dmpHo;sqrt avg {x*x} dmpVo-dmpHo;`long$dmpBt~dmpOt);
  f,:(`$"c1_us_",/:string dmpNt)!dmpUs;
  f,:tb["c2_";dmpC2`quantity;dmpC2;enlist`rmse];
  f,:`c2_us`c2_lagF`c2_lagR!(1e6*dmpC2r[1]%5000;dmpLag dmpL`half;dmpLag dmpRo);
  ([] name:key f; val:{$[10h=type x;x;string x]} each value f)};

/ the data behind the charts: one CSV each in bench/. Run pfDump[] first.
chainDump:{[]
  if[not `dmpC2 in key `.; :"run pfDump[] first"];
  system"mkdir -p ",DMPDIR,"/bench"; system"P 10";
  w:{[nm;t] p:hsym `$DMPDIR,"/bench/",nm,".csv"; p 0: csv 0: t;
     -1"wrote ",(1_string p)," · ",string[count t]," rows"; p};
  w["facts"; dmpFacts[]];
  w["a1_ll"; dmpA1];
  w["a1_path"; ([] t:til 200; y:dmpLy; x:dmpLs`x; kalman:dmpLk[;0]; pf:dmpLp)];
  w["a2_ess"; ([] t:1+til 500; never:dmpEp 0; always:dmpEp 1; half:dmpEp 2)];
  w["a3_n"; dmpA3];
  w["a3_trace"; ([] i:til 2000; n10:exp 2000#dmpA3r[0;0;`draws][;2]; n80:exp 2000#dmpA3r[3;0;`draws][;2])];
  w["a3_sigma"; ([] refreshedN40:exp (1000_dmpWr[1]`draws)[;2]; keptN40:exp (1000_dmpA3r[2;0;`draws])[;2]; keptN320:exp dmpRef[;2])];
  w["b1_path"; ([] t:til 1500; y:dmpY; hTrue:1500#dmpSv`h; hMean:avg each dmpHg; hQ05:.mc.qt[.05] each dmpHg; hQ95:.mc.qt[.95] each dmpHg; hSite:avg each dmpHs)];
  w["b1_sigma"; ([] singleSite:dmpDs[6*til 9000;2]; kscBlock:dmpDk[;2]; pmmh:9000#1000_dmpDp[;2]; particleGibbs:dmpDg[;2])];
  w["b2_moves"; ([] t:til 500),'flip (`$"k",/:string til 6)!dmpB2`rate];
  w["b3_draws"; ([] rho:dmpDv[;3]; sigma:dmpDv[;2])];
  w["b3_react"; dmpB3];
  w["c1_online"; ([] t:til 1000; y:dmpYo; volTrue:dmpHo; volFiltered:dmpVo; pit:dmpU; pitConst:dmpUc)];
  w["c2_ticks"; ([] i:til 5000),'select half,vol,trueHalf,trueVol,roll from dmpL];
  system"P 7"; };
