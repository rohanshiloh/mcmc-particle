if[not `pf in key `; system"l pf.q"];                                          / models need the .pf engine (it loads .mc and .gb)
/ models.q — Chapter Six's labs: synthetic data (.sim) and, for each model, the functions pf.q asks for.

/ ======================= A1 · linear and Gaussian, where the answer is known =======================
/ x_t = φ x_(t-1) + σ η_t,  y_t = x_t + N(0, R).  p = (φ; σ; R).  The Kalman filter gives the exact likelihood.
.sim.lin:{[T;p] x:{[p;x;z] (p[0]*x)+p[1]*z}[p]\[(p[1]%sqrt 1-p[0]*p 0)*first .mc.nrm 1;.mc.nrm T]; `x`y!(x;x+(sqrt p 2)*.mc.nrm T)}
.lin.m:`init`prop`lw!(
  {[p;z] z*p[1]%sqrt 1-p[0]*p 0};
  {[p;yp;x;z] (p[0]*x)+p[1]*z};
  {[p;y;x] neg .5*(log p 2)+(e*e:y-x)%p 2})
.lin.ll:{[p;y] .ksc.kll[0f;p 0;p[1]*p 1;y;(count y)#p 2]}                      / exact: Chapter Two's Kalman likelihood
.lin.kf:{[p;y] {[p;s;y] P:(p[0]*p[0]*s 1)+p[1]*p 1; K:P%P+p 2; a:p[0]*s 0; (a+K*y-a;P*1-K)}[p]\[(0f;(p[1]*p 1)%1-p[0]*p 0);y]}

/ ======================= Chapter Two's stochastic volatility samplers, unchanged =======================
/ Copied from its models.q: Lab B1 runs them on the same returns. .svm.par is also particle Gibbs' second half.
/ y_t = e^(h_t/2) ε_t,  h_t = μ + φ(h_(t−1) − μ) + σ η_t,  h_1 ~ N(μ, σ²/(1−φ²)).  y in % a day.
/ Priors: μ ~ N(0, 10²),  φ uniform on (−1, 1),  σ² ~ IG(2.5, 0.025).
.sim.sv:{[T;mu;phi;s] h0:mu+(s%sqrt 1-phi*phi)*first .mc.nrm 1;
  h:h0,{[mu;phi;s;h;z] mu+(phi*h-mu)+s*z}[mu;phi;s]\[h0;.mc.nrm T-1];
  `h`y!(h;(exp .5*h)*.mc.nrm T)}

/ the parameters given the path h — the same three conditionals for every SV sampler below
.svm.par:{[h;s] mu:s`mu; phi:s`phi; s2:s`s2; T:count h;
  / φ: propose from the AR(1) regression's normal, N(φ̂, σ²/Σx²); keep with the ratio of what that
  / normal leaves out, √(1−φ²) exp(−(1−φ²)(h_1−μ)²/2σ²). An independence step inside Gibbs.
  x:-1_h-mu; z:1_h-mu; sxx:x wsum x; ph:(x wsum z)%sxx;
  pp:ph+(sqrt s2%sxx)*first .mc.nrm 1;
  g:{[s2;h1;p] $[1<=abs p; -0w; (.5*log 1-p*p)-.5*(1-p*p)*h1*h1%s2]}[s2;h[0]-mu];
  phi:$[(log 1-first 1?1f)<(g pp)-g phi; pp; phi];
  / μ | φ, σ², h: normal
  P:(((1-phi*phi)+(T-1)*(1-phi)*1-phi)%s2)+1%100f;
  num:(((1-phi*phi)*h 0)+(1-phi)*sum (1_h)-phi*-1_h)%s2;
  mu:(num%P)+(sqrt 1%P)*first .mc.nrm 1;
  / σ² | μ, φ, h: inverse gamma
  e:(1_h-mu)-phi*-1_h-mu; sq:((1-phi*phi)*(h[0]-mu)*h[0]-mu)+e wsum e;
  `mu`phi`s2!(mu;phi;.gb.ig[2.5+.5*T;0.025+.5*sq])}

/ B2 · single-site: each h_t from p(h_t | h_(t−1), h_(t+1), y_t). Propose from the AR(1) part,
/ N(m_t, v_t), and keep with the likelihood ratio: an independence Metropolis step per site.
/ h_t depends only on its neighbours, so odd t then even t are two vector updates (as Roll's signs).
.svm.hsite:{[y;mu;phi;s2;h;ix]
  T:count h; d:1+phi*phi; hp:0n,-1_h; hn:(1_h),0n;
  m:mu+phi*((hp-mu)+hn-mu)%d; v:T#s2%d;
  m[0]:mu+phi*h[1]-mu; m[T-1]:mu+phi*h[T-2]-mu; v[0,T-1]:s2;                  / the ends have one neighbour
  hx:m[ix]+(sqrt v ix)*.mc.nrm count ix;
  ll:{[y;h] neg .5*h+(y*y)*exp neg h};                                         / log N(y; 0, e^h)
  ok:(log 1-(count ix)?1f)<(ll[y ix;hx])-ll[y ix;h ix];
  @[h;ix;:;?[ok;hx;h ix]]}
.svm.siteStep:{[y;ix;s] h:.svm.hsite[y;s`mu;s`phi;s`s2]/[s`h;ix];
  (.svm.par[h;s]),`h`hacc!(h;avg h<>s`h)}
.svm.ix:{i:til x; (i where 1=i mod 2;i where 0=i mod 2)}
.svm.init:{[y] `mu`phi`s2`h`hacc!(0f;0.9;0.05;(count y)#log var y;0f)}

/ B3 · Kim, Shephard & Chib (1998): log y_t² = h_t + log ε_t², and log χ²₁ is close to a mix of seven normals.
/ Given which normal each day drew from (s_t), the model is linear and Gaussian in h:
/ the whole path is one draw, by forward filtering, backward sampling.
.ksc.q:0.00730 0.10556 0.00002 0.04395 0.34001 0.24566 0.25750
.ksc.m:(-10.12999 -3.97281 -8.56686 2.77786 0.61942 1.79518 -1.08819)-1.2704
.ksc.v:5.79596 2.61369 5.17950 0.16735 0.64009 0.34023 1.26261
.ksc.ys:{log 0.0001+x*x}                                                       / y* = log(y² + c), c keeps log off 0
/ s_t | h_t, y*_t: categorical, weight q_i N(y*_t − h_t; m_i, v_i)
.ksc.ind:{[ys;h] E:{x*x} (ys-h)-\:.ksc.m;
  .gb.catl {(log .ksc.q)-.5*(log .ksc.v)+x%.ksc.v} each E}
/ the path h | o, R, μ, φ, σ²: Kalman filter forward, then sample backward. o_t = h_t + N(0, R_t).
.ksc.ffbs:{[mu;phi;s2;o;R]
  f:{[mu;phi;s2;x;o;R] a:mu+phi*x[0]-mu; P:(phi*phi*x 1)+s2; K:P%P+R; (a+K*o-a;P*1-K)}[mu;phi;s2];
  F:f\[(mu;s2%1-phi*phi);o;R]; m:F[;0]; C:F[;1];                              / start: predicts N(μ, σ²/(1−φ²))
  z:.mc.nrm count o; hT:(last m)+(sqrt last C)*last z;
  b:{[mu;phi;s2;hn;m;C;z] J:phi*C%(phi*phi*C)+s2; (m+J*hn-mu+phi*m-mu)+z*sqrt C-J*phi*C}[mu;phi;s2]\[hT;reverse -1_m;reverse -1_C;reverse -1_z];
  reverse hT,b}
/ the log likelihood of o given (μ, φ, σ²), h integrated out: the same filter, summing log N(o_t; a_t, P_t + R_t)
.ksc.kll:{[mu;phi;s2;o;R]
  if[(1<=abs phi)|s2<=0; :-0w];
  f:{[mu;phi;s2;x;o;R] a:mu+phi*x[0]-mu; P:(phi*phi*x 1)+s2; F:P+R; e:o-a; K:P%F;
     (a+K*e;P*1-K;x[2]-.5*(log F)+e*e%F)}[mu;phi;s2];
  last f/[(mu;s2%1-phi*phi;0f);o;R]}
/ blocked: s | h, then h | s (one FFBS draw), then (μ, φ, σ²) | h as in B2
.ksc.bstep:{[ys;s] si:.ksc.ind[ys;s`h];
  h:.ksc.ffbs[s`mu;s`phi;s`s2;ys-.ksc.m si;.ksc.v si];
  (.svm.par[h;s]),`h`hacc!(h;1f)}
.ksc.tanh:{e:exp 2*x; (e-1)%e+1}
/ tomorrow's one-day 99% VaR (in %) from one state: draw h_(T+1), then 2.326 e^(h/2)
.svm.var99:{[s] h1:s[`mu]+(s[`phi]*last[s`h]-s`mu)+(sqrt s`s2)*first .mc.nrm 1; 2.326*exp .5*h1}

/ ======================= A2–B2, C1 · stochastic volatility for the filter =======================
/ Chapter Two's model and priors, as pf.q wants them. θ = (μ; atanh φ; log σ), p = (μ; φ; σ).
/ Nothing is approximated: no mixture of seven normals, no offset inside the log.
.svb.par:{(x 0;.ksc.tanh x 1;exp x 2)}
.svb.th:{(x 0;.5*log (1+x 1)%1-x 1;log x 2)}                                   / p back to θ, to start a chain
.svb.lpr:{[th] p:.svb.par th; s2:p[2]*p 2;
  (log 1-p[1]*p 1)-(p[0]*p[0]%200)+(2.5*log s2)+0.025%s2}                      / N(0,10²), uniform, IG(2.5,0.025), Jacobians
.svb.init:{[p;z] p[0]+z*p[2]%sqrt 1-p[1]*p 1}
.svb.prop:{[p;yp;x;z] p[0]+(p[1]*x-p 0)+p[2]*z}
.svb.lw:{[p;y;x] neg .5*x+(y*y)*exp neg x}
.svb.lf:{[p;yp;h;x] neg .5*e*e:(h-p[0]+p[1]*x-p 0)%p 2}
.svb.m:`par`lpr`init`prop`lw`lf!(.svb.par;.svb.lpr;.svb.init;.svb.prop;.svb.lw;.svb.lf)
/ particle Gibbs: h | θ by conditional SMC, then θ | h by Chapter Two's .svm.par. chg counts how often each day moved.
.svb.pg:{[y;N;anc;s] h:.pf.csmc[`m`p`anc!(.svb.m;(s`mu;s`phi;sqrt s`s2);anc);N;y;s`h];
  (.svm.par[h;s]),`h`hacc`chg!(h;avg h<>s`h;s[`chg]+h<>s`h)}
/ started from 200 single-site sweeps: from a flat path σ² collapses, and without anc:1b the path never recovers
.svb.pgInit:{[y] (200 .svm.siteStep[y;.svm.ix count y]/.svm.init y),enlist[`chg]!enlist (count y)#0}

/ ======================= B3 · leverage: a fall raises tomorrow's volatility =======================
/ h_(t+1) = μ + φ(h_t − μ) + σ(ρ ε_t + √(1−ρ²) η_t), with ε_t = y_t e^(−h_t/2) today's standardised return.
/ θ gains atanh ρ, ρ uniform on (−1, 1). Two functions change; pf.q does not.
.sim.svl:{[T;p] z:.mc.nrm T; e:.mc.nrm T;
  h:{[p;h;e;z] p[0]+(p[1]*h-p 0)+p[2]*(p[3]*e)+z*sqrt 1-p[3]*p 3}[p]\[p[0]+z[0]*p[2]%sqrt 1-p[1]*p 1;-1_e;1_z];
  h:(p[0]+z[0]*p[2]%sqrt 1-p[1]*p 1),h; `h`y!(h;e*exp .5*h)}
.svl.par:{(.svb.par x),.ksc.tanh x 3}
.svl.lpr:{[th] r:.ksc.tanh th 3; .svb.lpr[th]+log 1-r*r}
.svl.prop:{[p;yp;x;z] p[0]+(p[1]*x-p 0)+p[2]*(p[3]*yp*exp neg .5*x)+z*sqrt 1-p[3]*p 3}
.svl.m:`par`lpr`init`prop`lw!(.svl.par;.svl.lpr;.svb.init;.svl.prop;.svb.lw)
/ tomorrow's volatility, % a day, for each possible return today in yT: filter the past once, then step and move
.svl.next:{[m;N;y;yT;th] p:m[`par] th; s:last .pf.run[m;N;p;-1_y]; yp:last -1_y;
  {[m;p;N;s;yp;yT] t:.on.one[m;p;s;yT;yp];
    avg exp .5*m[`prop][p;yT;t[0] .pf.syst[t 1;first 1?1f];.mc.nrm N]}[m;p;N;s;yp] each yT}

/ ======================= C1 · the filter alone, one observation at a time =======================
/ on1 is .pf.step with its own randomness: state in, state out. The forecast is made before y is seen.
.on.one:{[m;p;s;y;yp] .pf.step[m;p;s;y;yp;.mc.nrm count s 0;first 1?1f]}
.on.pit:{[m;p;s;yp;y] x:m[`prop][p;yp;s[0] .pf.syst[s 1;first 1?1f];.mc.nrm count s 0]; avg .gb.ncdf y*exp neg .5*x}
.on.vol:{[s] s[1] wavg exp .5*s 0}

/ ======================= C2 · spread, volatility and the efficient price, print by print =======================
/ Chapter Two's Roll model with everything moving: p_t = m_t + c_t q_t,  m_t = m_(t-1) + e^(h_t/2) ε_t,
/ log c_t and h_t random walks with steps sc and sh, q_t = ±1. Prices in cents. v = (sh; sc).
/ Given c_t and q_t the print fixes m_t exactly, so the sign is summed out of the weight and then drawn: no noise added.
/ state (X; w; ll), X = (m; h; log c), three vectors of N.
.tk.init:{[N;y;g0;h0] (((y+(exp g0)*-1 1f N?2);h0+.5*.mc.nrm N;g0+.5*.mc.nrm N);N#1f;0f)}
.tk.stepz:{[v;s;y;z;u;r]
  X:s[0][;.pf.syst[s 1;u]]; h:X[1]+v[0]*z 0; g:X[2]+v[1]*z 1; c:exp g; e:exp neg h;
  a:(y-c)-X 0; b:(y+c)-X 0;                                                    / the mid's move if a buy, if a sell
  la:neg .5*h+a*a*e; lb:neg .5*h+b*b*e; k:max la|lb;
  wa:exp la-k; wb:exp lb-k; t:wa+wb;
  ((y+c*?[r<wa%t;-1f;1f];h;g);t;s[2]+k+log .5*avg t)}
.tk.step:{[v;s;y] N:count s 1; .tk.stepz[v;s;y;(2;N)#.mc.nrm 2*N;first 1?1f;N?1f]}
.tk.out:{[s] w:s 1; X:s 0; `mid`half`vol`pess!(w wavg X 0;w wavg exp X 2;w wavg exp .5*X 1;.pf.wess w)}
/ prints with a known truth: half-spread 1c, widening to 2.5c; then a volatility burst, 0.5c to 1.5c a print
.sim.ticks:{[n] i:til n; c:?[i within (n*3%10;n*5%10);2.5;1f]; s:?[i within (n*7%10;n*8%10);1.5;0.5];
  m:10000+sums s*.mc.nrm n; `c`s`m`y!(c;s;m;m+c*-1 1f n?2)}
/ the baseline: Roll's moment estimate on the last k price changes, √(−cov(Δp_t, Δp_(t-1)))
.tk.roll:{[k;y] d:1_deltas y; 0n,0n,{[k;d;i] j:(1|1+i-k)+til k&i; g:cov[d j;d j-1]; $[g<0;sqrt neg g;0f]}[k;d] each 1+til -1+count d}
