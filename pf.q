/ pf.q — Markov chain Monte Carlo in q. Chapter Six: particle filters, and the MCMC built on them.
/ Adds .pf beside Chapter One's .mc (mcmc.q) and Chapter Two's .gb (gibbs.q), both unchanged.
/ A state-space model is a dictionary of functions. p is its natural parameters, x a vector of N particles:
/   par  θ           -> p          unbounded θ, as the sampler walks it, to natural parameters
/   lpr  θ           -> log prior of θ, Jacobians included
/   init [p;z]       -> N particles at t = 1, from N normals z
/   prop [p;yp;x;z]  -> each particle moved one step; yp is yesterday's observation (only leverage uses it)
/   lw   [p;y;x]     -> log p(y_t | x_t), one per particle, up to a constant
/   lf   [p;yp;h;x]  -> log p(x_t = h | x_(t-1) = x), one per particle: particle Gibbs needs it, the filter does not
/ Load: q pf.q        Then: \l models.q   for the labs' models and data.

if[not `mc in key `; system"l mcmc.q"];
if[not `gb in key `; system"l gibbs.q"];

\d .pf

/ ---------- weights and resampling --------------------------------------------
/ ancestors from weights w (they need not sum to 1): N indices, index i about N w_i times.
/ systematic: one uniform u, then N evenly spaced points read through the cumulative weights
syst:{[w;u] n:count w; c:sums w; c binr (last c)*(u+til n)%n}
/ multinomial: N independent points. Simpler to reason about, noisier. u is ignored; it keeps the signature
mult:{[w;u] c:sums w; c binr (last c)*(count w)?1f}
wess:{(t*t:sum x)%x wsum x}                                     / effective number of particles, (Σw)²/Σw²
wq:{[q;x;w] i:iasc x; c:sums w i; x i c binr q*last c}          / weighted quantile(s) q of particles x

/ ---------- the bootstrap filter ------------------------------------------------
/ state: (x; w; ll) — particles, weights scaled so the largest is 1, log likelihood estimate so far
start:{[m;p;y;z] x:m[`init][p;z]; l:m[`lw][p;y;x]; k:max l; w:exp l-k; (x;w;k+log avg w)}
/ one observation: resample by the old weights, move, weigh by the new y
step:{[m;p;s;y;yp;z;u]
  a:syst[s 1;u];                                                / who survives
  x:m[`prop][p;yp;s[0] a;z];                                    / move each survivor
  l:m[`lw][p;y;x]; k:max l; w:exp l-k;                          / weigh; k keeps exp from underflowing
  (x;w;s[2]+k+log avg w)}                                       / log p̂(y_t | y_1..t-1) = log of the mean weight
/ the log likelihood estimate from supplied randomness: Z a T×N matrix of N(0,1), U T uniforms
llz:{[m;p;y;Z;U] last step[m;p]/[start[m;p;y 0;Z 0];1_y;-1_y;1_Z;1_U]}
ll:{[m;N;p;y] T:count y; llz[m;p;y;(T;N)#.mc.nrm T*N;T?1f]}
/ the same filter keeping every step: a list of T states
runz:{[m;p;y;Z;U] s:start[m;p;y 0;Z 0]; (enlist s),step[m;p]\[s;1_y;-1_y;1_Z;1_U]}
run:{[m;N;p;y] T:count y; runz[m;p;y;(T;N)#.mc.nrm T*N;T?1f]}

/ the filter with the resampler and its trigger as options (Lab A2). o: m, p, rs the resampler,
/ thr: resample when the effective number falls below thr·N (2 = always, 0 = never). Weights now carry over.
stepE:{[o;s;y;yp;z;u]
  n:count z; r:wess[s 1]<n*o`thr; m:o`m;
  x:$[r;s[0] o[`rs][s 1;u];s 0]; W:$[r;n#1%n;s 1];
  x:m[`prop][o`p;yp;x;z]; l:m[`lw][o`p;y;x]; k:max l; w:W*exp l-k; t:sum w;
  (x;w%t;s[2]+k+log t;r)}
runE:{[o;N;y] T:count y; Z:(T;N)#.mc.nrm T*N; s:start[o`m;o`p;y 0;Z 0]; s:(s 0;s[1]%sum s 1;s 2;0b);
  (enlist s),stepE[o]\[s;1_y;-1_y;1_Z;1_(T?1f)]}

/ ---------- particle marginal Metropolis–Hastings -------------------------------
/ The log posterior with the likelihood replaced by the filter's estimate. Call it twice, get two answers.
lpost:{[m;N;y;th] l:m[`lpr] th; $[l=-0w;l;l+ll[m;N;m[`par] th;y]]}
/ PMMH is Chapter One's block random walk, unchanged: .mc.bstep keeps the current state's lp and never
/ recomputes it, which is the one thing the method asks for.
pmmh:{[m;N;y;th0;L;n] c:.mc.brw[lpost[m;N;y];th0;L;n]; `draws`lp`acc!(c`th;c`lp;(last c`acc)%n)}
/ the proposal's shape, learned by Chapter One's adaptive Metropolis in nb batches of B, then frozen
pilot:{[m;N;y;th0;sc0;B;nb] a:.mc.am[lpost[m;N;y];th0;sc0;B;nb;1]; `L`th`accs!(a`L;last a`draws;a`accs)}
/ WRONG on purpose (Lab A3): refreshes the current estimate every iteration, and so targets something else
mcwm:{[m;N;y;th0;L;n] lp:lpost[m;N;y]; k:count th0;
  c:{[lp;L;s;z;u] .mc.bstep[lp;L;@[s;`lp;:;lp s`th];z;u]}[lp;L]\[`th`lp`acc!(th0;lp th0;0);(n;k)#.mc.nrm n*k;1-n?1f];
  `draws`lp`acc!(c`th;c`lp;(last c`acc)%n)}

/ ---------- particle Gibbs: a whole path, given the old one ----------------------
/ Conditional SMC: particle N−1 is pinned to the reference path h. o: m, p, as.
/ anc:1b samples the pinned particle's ancestor too (ancestor sampling); 0b leaves it as itself.
cstep:{[o;s;y;yp;h;z;u]
  m:o`m; p:o`p; n:count z; c:sums s 1;
  a:c binr (last c)*u;                                          / multinomial ancestors
  a[n-1]:$[o`anc; [l:(log s 1)+m[`lf][p;yp;h;s 0]; v:sums exp l-max l; v binr (last v)*u n-1]; n-1];
  x:m[`prop][p;yp;s[0] a;z]; x[n-1]:h;                          / move, then pin
  l:m[`lw][p;y;x]; (x;exp l-max l;a)}
/ Z and U are T×N; uT picks the particle whose line is followed back to t = 1. Returns the new path.
csmcz:{[o;y;h;Z;U;uT]
  n:count Z 0; x:o[`m][`init][o`p;Z 0]; x[n-1]:h 0; l:o[`m][`lw][o`p;y 0;x];
  s:(x;exp l-max l;til n); r:(enlist s),cstep[o]\[s;1_y;-1_y;1_h;1_Z;1_U];
  c:sums last[r] 1; k:c binr uT*last c;
  ks:reverse k,{y x}\[k;reverse 1_r[;2]];                       / its ancestors, last day to first
  r[;0]@'ks}
csmc:{[o;N;y;h] T:count y; csmcz[o;y;h;(T;N)#.mc.nrm T*N;(T;N)#(T*N)?1f;first 1?1f]}

\d .
