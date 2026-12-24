"""charts.py — puts one run's results into the page. Run from the repo root, after pfDump[] and chainDump[]:

    python3 charts.py

It reads the bench/*.csv files that chainDump[] (dump.q) writes and does two things:
  1. draws the labs' Measured charts into measured/A1.svg … measured/C2.svg, and into index.html;
  2. rewrites every quoted number in index.html from bench/facts.csv. A number on the page is a
     <span data-m="name" data-f="format">: nothing measured is typed by hand.
Timings are shown only if the run was made by q itself. The SVGs use the page's CSS variables, so they
follow its light and dark themes. Needs numpy and pandas only."""
import re
import numpy as np, pandas as pd, math, os
B = os.environ.get("BENCH", "bench")
F = 'font-family="Schibsted Grotesk,sans-serif"'
M = 'font-family="JetBrains Mono,monospace"'
C0, C1, C2, REF = "var(--s0)", "var(--sig)", "var(--sh)", "var(--muted)"   # blue / orange / teal
rd = lambda f: pd.read_csv(os.path.join(B, f))

def esc(s): return str(s).replace("&", "&amp;").replace("<", "&lt;")
def T(x, y, s, size=11, fill="var(--muted)", anchor="start", fam=F, extra=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" {fam} font-size="{size}" fill="{fill}" {extra}>{esc(s)}</text>'
HALO = 'stroke="var(--sheet)" stroke-width="3" paint-order="stroke"'

def fmt(v):
    a = abs(v)
    if a == 0: return "0"
    if a >= 1000: return f"{v:,.0f}"
    if a >= 10: return f"{v:.0f}"
    if a >= 1: return f"{v:.2f}".rstrip("0").rstrip(".")
    if a >= 0.01: return f"{v:.3f}".rstrip("0").rstrip(".")
    return f"{v:.1e}"

class Panel:
    """One plot area: scales, recessive grid, axes, title."""
    def __init__(s, x, y, w, h, xl, yl, title, xt=None, yt=None, xlab="", ylab="", logx=False, logy=False, xfmt=fmt, yfmt=fmt):
        s.x, s.y, s.w, s.h, s.xl, s.yl, s.logx, s.logy = x, y, w, h, xl, yl, logx, logy
        s.o = [T(x, y - 12, title, 12, "var(--fg)", extra='font-weight="600"')]
        for v in (yt if yt is not None else np.linspace(*yl, 5)):
            yy = s.sy(v)
            s.o.append(f'<line x1="{x}" x2="{x+w}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="var(--line)" stroke-width="1"/>')
            s.o.append(T(x - 6, yy + 3.5, yfmt(v), 10, anchor="end", fam=M))
        for v in (xt if xt is not None else np.linspace(*xl, 5)):
            s.o.append(T(s.sx(v), y + h + 15, xfmt(v), 10, anchor="middle", fam=M))
        s.o.append(f'<line x1="{x}" x2="{x+w}" y1="{y+h}" y2="{y+h}" stroke="var(--muted)" stroke-width="1"/>')
        if xlab: s.o.append(T(x + w / 2, y + h + 31, xlab, 10.5, anchor="middle"))
        if ylab: s.o.append(T(x - 46, y + h / 2, ylab, 10.5, anchor="middle", extra=f'transform="rotate(-90 {x-46} {y+h/2})"'))
    def sx(s, v):
        a, b = s.xl
        if s.logx: v, a, b = math.log10(v), math.log10(a), math.log10(b)
        return s.x + (min(max(v, a), b) - a) / (b - a) * s.w
    def sy(s, v):
        a, b = s.yl
        if s.logy: v, a, b = math.log10(max(v, 1e-12)), math.log10(a), math.log10(b)
        return s.y + s.h - (min(max(v, a), b) - a) / (b - a) * s.h
    def line(s, xs, ys, col, w=2, dash="", tip="", op=1):
        pts = " ".join(f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs, ys))
        d = f' stroke-dasharray="{dash}"' if dash else ""
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="{w}" stroke-linejoin="round" stroke-opacity="{op}"{d}>{t}</polyline>')
    def band(s, xs, lo, hi, col, op=.18, tip=""):
        pts = [f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs, hi)] + [f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs[::-1], lo[::-1])]
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<polygon points="{" ".join(pts)}" fill="{col}" fill-opacity="{op}" stroke="none">{t}</polygon>')
    def hline(s, v, col=REF, lab="", dash="4 3", right=True):
        yy = s.sy(v)
        s.o.append(f'<line x1="{s.x}" x2="{s.x+s.w}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.2" stroke-dasharray="{dash}"/>')
        if lab: s.o.append(T(s.x + s.w - 4 if right else s.x + 4, yy - 5, lab, 10, "var(--fg)", "end" if right else "start", extra=HALO))
    def vline(s, v, col=REF, lab="", dash="4 3", top=0):
        xx = s.sx(v)
        s.o.append(f'<line x1="{xx:.1f}" x2="{xx:.1f}" y1="{s.y}" y2="{s.y+s.h}" stroke="{col}" stroke-width="1.2" stroke-dasharray="{dash}"/>')
        if lab: s.o.append(T(xx + 5, s.y + 10 + top, lab, 10, "var(--fg)", extra=HALO))
    def bars(s, x0s, x1s, ys, col, tips, op=1):
        for a, b, v, t in zip(x0s, x1s, ys, tips):
            X0, X1 = s.sx(a) + 1, s.sx(b) - 1
            Y = s.sy(v); H = s.y + s.h - Y
            if H <= 0: continue
            r = min(3, (X1 - X0) / 2, H)
            s.o.append(f'<path d="M{X0:.1f},{s.y+s.h:.1f} V{Y+r:.1f} Q{X0:.1f},{Y:.1f} {X0+r:.1f},{Y:.1f} H{X1-r:.1f} Q{X1:.1f},{Y:.1f} {X1:.1f},{Y+r:.1f} V{s.y+s.h:.1f}Z" fill="{col}" fill-opacity="{op}"><title>{esc(t)}</title></path>')
    def dot(s, x, y, col, tip="", r=4.5, op=1, ring=True):
        st = ' stroke="var(--sheet)" stroke-width="1.5"' if ring else ""
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<circle cx="{s.sx(x):.1f}" cy="{s.sy(y):.1f}" r="{r}" fill="{col}" fill-opacity="{op}"{st}>{t}</circle>')
    def label(s, x, y, txt, col="var(--fg)", anchor="start", dx=6, dy=-6, size=10.5):
        s.o.append(T(s.sx(x) + dx, s.sy(y) + dy, txt, size, col, anchor, extra=HALO))
    def svg(s): return "".join(s.o)

def legend(x, y, items):
    o, cx = [], x
    for lab, col, dash in items:
        if dash == "dot":
            o.append(f'<circle cx="{cx+9}" cy="{y-4}" r="4" fill="{col}"/>')
        else:
            d = f' stroke-dasharray="{dash}"' if dash else ""
            o.append(f'<line x1="{cx}" x2="{cx+18}" y1="{y-4}" y2="{y-4}" stroke="{col}" stroke-width="2.5"{d}/>')
        o.append(T(cx + 24, y, lab, 10.5, "var(--fg)"))
        cx += 34 + 6.2 * len(lab)
    return "".join(o)

def svg(W, H, aria, parts):
    return f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{esc(aria)}">' + "".join(parts) + "</svg>"

C3 = "var(--s1)"   # purple, a fourth series
BAD = "var(--bad)"


def hist(p, x, col, bins, op=.35, tip=""):
    d, e = np.histogram(x, bins=bins, density=True)
    p.bars(e[:-1], e[1:], d, col, [f"{tip} {a:.3f}–{b:.3f}" for a, b in zip(e[:-1], e[1:])], op)
def dens(x, grid):
    """a Gaussian kernel density on grid"""
    x = np.asarray(x, float); x = x[::max(1, len(x) // 4000)]; h = 1.06 * x.std() * len(x) ** -.2
    return np.exp(-.5 * ((grid[:, None] - x) / h) ** 2).sum(1) / (len(x) * h * np.sqrt(2 * np.pi))
pct = lambda v: f"{100*v:.0f}%"

def a1():
    t, d = rd("a1_ll.csv"), rd("a1_path.csv")
    p = Panel(70, 40, 360, 230, (20, 1000), (0.1, 10), "Spread of the estimate, and its mean", xt=t.N, yt=[.1, .3, 1, 3, 10], logx=True, logy=True,
              xlab="particles N (log scale)", ylab="log scale", xfmt=lambda v: f"{v:.0f}")
    p.hline(1, REF, "exact: ratio = 1")
    p.line(t.N, t.sdLL, C0, 2.2)
    for r in t.itertuples():
        p.dot(r.N, r.sdLL, C0, f"N = {r.N}: sd of log estimate {r.sdLL:.2f}")
        lo, hi = max(r.meanRatio - 2 * r.seRatio, .1), r.meanRatio + 2 * r.seRatio
        p.o.append(f'<line x1="{p.sx(r.N):.1f}" x2="{p.sx(r.N):.1f}" y1="{p.sy(lo):.1f}" y2="{p.sy(hi):.1f}" stroke="{C1}" stroke-width="1.6"/>')
        p.dot(r.N, r.meanRatio, C1, f"N = {r.N}: mean of p̂/p {r.meanRatio:.2f} ± {r.seRatio:.2f}")
    u = d[:120]
    lim = (min(u.y.min(), u.x.min()) - .2, max(u.y.max(), u.x.max()) + .2)
    q = Panel(530, 40, 420, 230, (0, 120), lim, "Filtered mean, first 120 steps", xt=[0, 30, 60, 90, 120], xlab="step t", ylab="x", yfmt=lambda v: f"{v:.1f}")
    for a, b in zip(u.t, u.y): q.dot(a, b, REF, "", 1.8, .5, False)
    q.line(u.t, u.kalman, C1, 4, op=.45, tip="Kalman, exact"); q.line(u.t, u.pf, C0, 1.5, tip="particle filter, N = 1,000")
    return svg(980, 330, "Lab A1 measured. Left: the standard deviation of the log likelihood estimate falls as particles are added, while the mean of the estimated over the exact likelihood stays near one. Right: the particle filter's mean lies on the Kalman filter's.",
               [p.svg(), q.svg(), legend(70, 322, [("sd of log p̂", C0, "dot"), ("mean of p̂/p, ± 2 s.e.", C1, "dot")]),
                legend(530, 322, [("Kalman, exact", C1, ""), ("particles", C0, ""), ("observations", REF, "dot")])])

def a2():
    d = rd("a2_ess.csv")
    p = Panel(70, 40, 880, 220, (1, 150), (0, 200), "Effective number of particles, N = 200, first 150 days", xt=[1, 25, 50, 75, 100, 125, 150], yt=[0, 50, 100, 150, 200],
              xlab="day t", ylab="effective number")
    u = d[:150]
    p.hline(100, REF, "N/2: the trigger")
    p.line(u.t, u.half, C2, 1.5, tip="resample below N/2"); p.line(u.t, u.always, C0, 1.6, tip="resample every day"); p.line(u.t, u.never, C1, 2.4, tip="never resample")
    return svg(980, 320, "Lab A2 measured. Without resampling the effective number of particles falls from 200 towards one within a couple of months. Resampling every day keeps it near 190; resampling only below half keeps it between 100 and 200.",
               [p.svg(), legend(70, 312, [("never resample", C1, ""), ("every day, systematic", C0, ""), ("only below N/2", C2, "")])])

def a3():
    t, tr, s = rd("a3_n.csv"), rd("a3_trace.csv"), rd("a3_sigma.csv")
    top = t.accPerM.max() * 1.25
    p = Panel(70, 40, 250, 220, (8, 400), (0, top), "Accepted moves per unit of work", xt=t.N, logx=True, xlab="particles N (log scale)", ylab="moves per million particle-steps", xfmt=lambda v: f"{v:.0f}", yfmt=lambda v: f"{v:.1f}")
    p.line(t.N, t.accPerM, C0, 2.2)
    for r in t.itertuples():
        p.dot(r.N, r.accPerM, C0, f"N = {r.N}: sd {r.sdLL:.2f}, acceptance {r.accept:.2f}")
        p.label(r.N, r.accPerM, f"sd {r.sdLL:.1f}", "var(--fg)", "middle", 0, -10, 10)
    hi = max(tr.n10.max(), tr.n80.max()) * 1.05
    q = Panel(390, 40, 250, 220, (0, 2000), (0, hi), "σ, first 2,000 iterations", xt=[0, 500, 1000, 1500, 2000], xlab="iteration", xfmt=lambda v: f"{v:.0f}", yfmt=lambda v: f"{v:.2f}")
    q.line(tr.i, tr.n80, C0, 1, op=.75, tip="N = 80"); q.line(tr.i, tr.n10, C1, 2, tip="N = 10")
    g = np.linspace(0, np.quantile(s.refreshedN40, .995), 120); ds = [dens(s[c], g) for c in ("keptN320", "keptN40", "refreshedN40")]
    r = Panel(710, 40, 240, 220, (g[0], g[-1]), (0, max(map(max, ds)) * 1.08), "σ: estimate kept, or refreshed", xlab="σ", xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:.0f}")
    r.line(g, ds[0], REF, 4, op=.6, tip="kept, N = 320"); r.line(g, ds[1], C0, 1.8, tip="kept, N = 40"); r.line(g, ds[2], BAD, 2, "5 3", tip="refreshed, N = 40")
    return svg(980, 330, "Lab A3 measured. Left: accepted moves per million particle-steps against the number of particles rise and then fall: too few and the chain sticks, too many and each step costs more than it gains. Middle: with 10 particles the chain stays on one value for long stretches; with 80 it moves. Right: keeping the old estimate gives the same posterior at 40 particles as at 320; refreshing it shifts and widens the posterior.",
               [p.svg(), q.svg(), r.svg(), legend(390, 322, [("N = 80", C0, ""), ("N = 10", C1, "")]), legend(640, 322, [("kept 320", REF, ""), ("kept 40", C0, ""), ("refreshed 40", BAD, "5 3")])])

def b1():
    d, s = rd("b1_path.csv"), rd("b1_sigma.csv"); v = lambda h: np.exp(h / 2)
    u = d[:500]
    p = Panel(70, 40, 530, 230, (0, 500), (0, v(u.hQ95).max() * 1.05), "Daily volatility, first 500 of 1,500 days (%)", xt=[0, 100, 200, 300, 400, 500], xlab="day", ylab="e^(h/2), %", xfmt=lambda x: f"{x:.0f}", yfmt=lambda x: f"{x:.1f}")
    p.band(list(u.t), list(v(u.hQ05)), list(v(u.hQ95)), C0, .2, "particle Gibbs, 90% band")
    p.line(u.t, v(u.hTrue), C1, 1.2, tip="truth"); p.line(u.t, v(u.hMean), C0, 2, tip="particle Gibbs mean"); p.line(u.t, v(u.hSite), "var(--fg)", 1, "2 3", tip="Chapter Two, single-site")
    g = np.linspace(s.pmmh.min() * .9, np.quantile(s.pmmh, .998), 140)
    cs = [("singleSite", "var(--fg)", "2 3", "single-site"), ("kscBlock", C1, "", "seven normals"), ("pmmh", C0, "", "PMMH"), ("particleGibbs", C2, "", "particle Gibbs")]
    ds = {c: dens(s[c], g) for c, *_ in cs}
    q = Panel(680, 40, 270, 230, (g[0], g[-1]), (0, max(map(max, ds.values())) * 1.08), "Posterior of σ, four samplers", xlab="σ", xfmt=lambda x: f"{x:.2f}", yfmt=lambda x: f"{x:.0f}")
    q.vline(.2, REF, "truth")
    for c, col, dash, lab in cs: q.line(g, ds[c], col, 1.9, dash, lab)
    return svg(980, 335, "Lab B1 measured. Left: particle Gibbs' volatility path and 90 percent band over the first 500 days, with the true path and Chapter Two's single-site posterior mean, which lies on it. Right: four samplers' posterior densities of sigma nearly coincide.",
               [p.svg(), q.svg(), legend(70, 327, [("truth", C1, ""), ("particle Gibbs, 90% band", C0, ""), ("Chapter Two", "var(--fg)", "2 3")]),
                legend(560, 327, [(l, c, dd) for _, c, dd, l in cs])])

def b2():
    d = rd("b2_moves.csv"); o = []
    for k, (ttl, cols) in enumerate((("Without ancestor sampling", (0, 1, 2)), ("With ancestor sampling", (3, 4, 5)))):
        p = Panel(70 + 480 * k, 40, 400, 220, (0, 500), (0, 1), ttl, xt=[0, 100, 200, 300, 400, 500], yt=[0, .25, .5, .75, 1], xlab="day t of 500", ylab="share of sweeps that moved h_t" if k == 0 else "", xfmt=lambda v: f"{v:.0f}", yfmt=pct)
        for c, col, n in zip(cols, (C1, C0, C2), (5, 20, 100)):
            y = d[f"k{c}"].rolling(5, center=True, min_periods=1).mean()
            p.line(d.t, y, col, 1.8, tip=f"N = {n}")
            if not k or n != 20: pass
        o.append(p.svg())
    return svg(980, 325, "Lab B2 measured. How often each day's log variance changes from one sweep to the next. Without ancestor sampling only the last days move, and more particles extend the reach slowly. With it every day moves, even with five particles.",
               o + [legend(70, 317, [("N = 5", C1, ""), ("N = 20", C0, ""), ("N = 100", C2, "")])])

def b3():
    d, r = rd("b3_draws.csv"), rd("b3_react.csv")
    h, e = np.histogram(d.rho, bins=40, density=True)
    p = Panel(70, 40, 380, 230, (min(-1, d.rho.min()), 0.2), (0, h.max() * 1.1), "Posterior of the leverage ρ", xt=[-1, -.8, -.6, -.4, -.2, 0, .2], xlab="ρ", ylab="density", xfmt=lambda v: f"{v:.1f}", yfmt=lambda v: f"{v:.0f}")
    hist(p, d.rho, C0, 40, .55, "ρ"); p.vline(-.6, C1, "truth −0.6"); p.vline(0, REF, "no leverage", top=14)
    lo, hi = min(r.leverage.min(), r.plain.min()), max(r.leverage.max(), r.plain.max())
    q = Panel(550, 40, 400, 230, (-3, 3), (lo - .1 * (hi - lo), hi + .15 * (hi - lo)), "Tomorrow's volatility, by today's return", xt=r.ret, xlab="today's return, %", ylab="e^(h/2), %", xfmt=lambda v: f"{v:+.0f}" if v else "0", yfmt=lambda v: f"{v:.2f}")
    q.line(r.ret, r.plain, REF, 2, "4 3"); q.line(r.ret, r.leverage, C0, 2.4)
    for a in r.itertuples():
        q.dot(a.ret, a.plain, REF, f"{a.ret:+.0f}%: plain {a.plain:.3f}"); q.dot(a.ret, a.leverage, C0, f"{a.ret:+.0f}%: leverage {a.leverage:.3f}")
    return svg(980, 330, "Lab B3 measured. Left: the posterior of the leverage correlation rho sits well below zero, around the truth of minus 0.6. Right: forecast volatility for tomorrow against today's return; the plain model is symmetric, the leverage model rises after a fall and not after a rise of the same size.",
               [p.svg(), q.svg(), legend(550, 322, [("with leverage", C0, ""), ("without", REF, "4 3")])])

def c1():
    d = rd("c1_online.csv"); o = []
    top = max(d.volTrue.max(), d.volFiltered.max()) * 1.05
    p = Panel(70, 40, 880, 190, (0, 1000), (0, top), "1,000 days the fit never saw: volatility, % a day", xt=range(0, 1001, 200), ylab="e^(h/2), %", yfmt=lambda v: f"{v:.1f}", xfmt=lambda v: f"{v:.0f}")
    p.line(d.t, d.volTrue, C1, 1.1, tip="truth"); p.line(d.t, d.volFiltered, C0, 1.8, tip="filtered, today's data included")
    o.append(p.svg())
    for k, (c, lab, col) in enumerate((("pit", "filter", C0), ("pitConst", "constant", REF))):
        y = 272 + 24 * k; v = d.t[d[c] < .05]
        o.append(T(62, y + 4, lab, 10.5, anchor="end")); o.append(f'<line x1="70" x2="950" y1="{y}" y2="{y}" stroke="var(--line)"/>')
        o += [f'<line x1="{p.sx(i):.1f}" x2="{p.sx(i):.1f}" y1="{y-8}" y2="{y+8}" stroke="{col}" stroke-width="1.6"><title>day {i}</title></line>' for i in v]
    o.append(T(510, 318, "days whose return fell below the 5% forecast quantile: 50 expected", 10.5, anchor="middle"))
    return svg(980, 345, "Lab C1 measured. Filtered volatility follows the true path with a short lag over 1,000 new days. Below, the days that broke the 5 percent quantile: the constant-volatility forecast's bunch in the stormy stretches more than the filter's.",
               o + [legend(70, 338, [("truth", C1, ""), ("filtered online", C0, "")])])

def c2():
    d = rd("c2_ticks.csv")[200:][::3]; o = []
    r = d.roll.fillna(0)
    p = Panel(70, 40, 880, 170, (0, 5000), (0, 3.2), "Half-spread, cents", xt=range(0, 5001, 1000), yt=[0, 1, 2, 3], xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:.0f}")
    p.line(d.i, r, REF, 1.2, op=.9, tip="Roll's moment, last 200"); p.line(d.i, d.trueHalf, C1, 2, tip="truth"); p.line(d.i, d.half, C0, 1.7, tip="filter")
    q = Panel(70, 262, 880, 130, (0, 5000), (0, max(2, d.vol.max() * 1.05)), "Volatility of the efficient price, cents a print", xt=range(0, 5001, 1000), yt=[0, .5, 1, 1.5, 2], xlab="print", xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:.1f}")
    q.line(d.i, d.trueVol, C1, 2, tip="truth"); q.line(d.i, d.vol, C0, 1.5, tip="filter")
    return svg(980, 450, "Lab C2 measured. Over 5,000 prints the half-spread widens from 1 to 2.5 cents between prints 1,500 and 2,500 and volatility triples between 3,500 and 4,000. The particle filter follows both; the 200-print Roll estimate lags the widening and is disturbed by the volatility burst.",
               [p.svg(), q.svg(), legend(70, 442, [("truth", C1, ""), ("particle filter", C0, ""), ("Roll's moment, 200 prints", REF, "")])])

# ───────────────────────── the page ─────────────────────────
def fill(page):
    """charts between their markers, numbers into their spans, timings only from q"""
    f = pd.read_csv(os.path.join(B, "facts.csv"), dtype=str).set_index("name").val.to_dict()
    byq = f["engine"].startswith("KDB-X") and "bench" not in f["engine"]
    timing = lambda k: re.search(r"(seconds|PerSec|_us)", k) is not None
    def num(m):
        k, spec = m[1], m[2]
        if k not in f: raise SystemExit(f"index.html quotes {k}, which bench/facts.csv does not have")
        if timing(k) and not byq: v = "—"
        elif spec == "s": v = f[k]
        else:
            x = float(f[k]); v = f"{100*x:.0f}%" if spec == "pct" else format(x, spec)
            v = v.replace("-", "−")
        return f'<span data-m="{k}" data-f="{spec}">{v}</span>'
    page = re.sub(r'<span data-m="([^"]+)" data-f="([^"]+)">[^<]*</span>', num, page)
    for nm, g in CHARTS:
        page, n = re.subn(rf"(<!--chart:{nm}-->).*?(<!--/chart-->)", lambda m: m[1] + g() + m[2], page, flags=re.S)
        if n != 1: raise SystemExit(f"index.html has {n} places for chart {nm}")
    for who in ("q", "bench"):                  # sentences that hold only for a q run, or only before one
        show = (who == "q") == byq
        page = re.sub(f'data-run="{who}"( hidden)?', f'data-run="{who}"' + ("" if show else " hidden"), page)
    return page

CHARTS = [("A1", a1), ("A2", a2), ("A3", a3), ("B1", b1), ("B2", b2), ("B3", b3), ("C1", c1), ("C2", c2)]
if __name__ == "__main__":
    os.makedirs("measured", exist_ok=True)
    for nm, g in CHARTS:
        open(f"measured/{nm}.svg", "w", encoding="utf-8").write(g()); print("wrote measured/" + nm + ".svg")
    page = open("index.html", encoding="utf-8").read()
    open("index.html", "w", encoding="utf-8").write(fill(page)); print("updated index.html")
