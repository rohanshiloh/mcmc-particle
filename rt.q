/ rt.q — the particle filter as a tickerplant subscriber: latent mid, spread and volatility, one row per trade.
/ Alone:      q rt.q                          then   upd[`trade;t]   with a table of time, sym, price, …
/ Chained:    q rt.q localhost:5010 -p 5013   subscribes to trade on that (chained) tickerplant
/ Each sym keeps its own N particles in .rt.st; nothing is ever refiltered.

if[not `tk in key `; system"l models.q"];

.rt.N:500                                                       / particles a sym
.rt.v:0.05 0.03                                                 / steps a trade: h (log variance), log half-spread
.rt.px:100f                                                     / price → cents
.rt.st:(`symbol$())!()                                          / sym → (X; w; ll)
latent:([] time:`timespan$(); sym:`symbol$(); price:`float$(); mid:`float$(); half:`float$(); vol:`float$(); pess:`float$())

/ one print: a sym's first sets its particles up, every later one is a filter step
.rt.one:{[sy;y]
  s:$[sy in key .rt.st; .tk.step[.rt.v;.rt.st sy;y]; .tk.init[.rt.N;y;0f;log .25]];
  .rt.st[sy]:s; .tk.out s}

/ the tickerplant calls upd[t;x]; x is a table, or a list of columns from a log replay
upd:{[t;x]
  if[not t=`trade; :()];
  if[not 98h=type x; x:flip (count[x]#`time`sym`price`size)!x];
  r:.rt.one'[x`sym;.rt.px*x`price];                             / in arrival order: the state threads through .rt.st
  `latent insert (select time,sym,price from x),'r;}

/ the latest estimate for every sym: what a gateway or a pre-trade check would ask for
.rt.last:{select by sym from latent}

if[(count .z.x)&not `dmp in key `.rt; if[(.z.x 0) like "*:*"; .rt.h:hopen hsym `$.z.x 0; .rt.h(".u.sub";`trade;`)]];
