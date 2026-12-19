#!/usr/bin/env python3
"""Allele balance at heterozygous sites, by capture reference (standard library only).

m4_analyse.py sites   candidate files of the W and N libraries -> sites.tsv, sites.pos.tsv
m4_analyse.py stats   per-site counts of every library         -> summary on stdout, m4_per_sample.tsv

Groups: D = adaptive sampling, capture reference with ALT contigs (depleted at the MHC); N = adaptive sampling, alt-free
capture reference; W = whole genome. Sites are chosen in W and N only (heterozygous in at least two libraries), so the
choice does not depend on the D libraries.

A (library, site) pair is an "apparent heterozygote" when depth >= 6, both alleles have >= 2 reads and the minor allele
holds >= 20 % of the reads. Depth changes that proportion, so N and W are not compared as they are: their read counts are
thinned to the depths seen in D (hypergeometric sampling, computed exactly, not drawn). If ejection took one haplotype
more than the other, D would show fewer apparent heterozygotes and a lower minor-allele fraction than thinned N or W.
"""
import collections, csv, glob, math, os, random, sys

D0 = os.path.dirname(os.path.abspath(__file__))
MIN_DP, MIN_MINOR, MIN_FRAC = 6, 2, 0.20
REG = [l.rstrip("\n").split("\t") for l in open(f"{D0}/m4_regions.tsv")]


def cls_of(c, p):
    for k, ch, a, b, n in REG:
        if c == ch and int(a) < p <= int(b): return k
    return None


SAMPLES = [l.rstrip("\n").split("\t") for l in open(f"{D0}/samples.tsv")]
GROUP = {s[0]: s[1] for s in SAMPLES}
if os.environ.get("KEEP"):                                    # sensitivity: restrict to a list of library codes
    _k = set(open(os.environ["KEEP"]).read().split()); GROUP = {c: g for c, g in GROUP.items() if c in _k}

if sys.argv[1] == "sites":
    n = collections.Counter(); nlib = 0
    for code, g in GROUP.items():
        if g == "D": continue
        f = f"{D0}/pile/{code}.cand.tsv"
        if not os.path.exists(f): continue
        nlib += 1
        for l in open(f):
            if l[0] == "#": continue
            c, p, ref, alt, r, a = l.rstrip("\n").split("\t"); r, a = int(r), int(a)
            if len(ref) == 1 and len(alt) == 1 and r >= 3 and a >= 3 and r + a >= 10 and 0.25 <= a / (r + a) <= 0.75:
                n[(c, int(p), ref, alt)] += 1
    best = {}
    for (c, p, ref, alt), k in n.items():                     # one alternate allele per position
        if k >= 2 and k > best.get((c, p), ("", "", 0))[2]: best[(c, p)] = (ref, alt, k)
    with open(f"{D0}/sites.tsv", "w") as o, open(f"{D0}/sites.pos.tsv", "w") as q:
        for (c, p) in sorted(best):
            ref, alt, k = best[(c, p)]
            o.write(f"{c}\t{p}\t{ref}\t{alt}\t{k}\t{cls_of(c, p)}\n"); q.write(f"{c}\t{p}\n")
    print(f"sites: {len(best)} from {nlib} W and N libraries;", dict(collections.Counter(cls_of(c, p) for c, p in best)))
    sys.exit(0)

# ------------------------------------------------------------------ stats
SITES = {}
for l in open(f"{D0}/sites.tsv"):
    c, p, ref, alt, k, cl = l.rstrip("\n").split("\t"); SITES[(c, int(p))] = (ref, alt, cl)
CLASSES = ["C2_CFB", "HLA_I", "HLA_II", "CTRL"]
# Leave-one-out: a site counts for an N or W library only if at least two OTHER N or W libraries are heterozygous there.
# Without this, the libraries that defined the sites would show more heterozygotes than the D libraries by construction.
KS = {}
for l in open(f"{D0}/sites.tsv"):
    c, p, ref, alt, k, cl = l.rstrip("\n").split("\t"); KS[(c, int(p))] = int(k)
HET = {}
for code, g in GROUP.items():
    if g == "D": continue
    h = set(); f = f"{D0}/pile/{code}.cand.tsv"
    if os.path.exists(f):
        for l in open(f):
            if l[0] == "#": continue
            c, p, ref, alt, r, a_ = l.rstrip("\n").split("\t"); r, a_ = int(r), int(a_); s = SITES.get((c, int(p)))
            if s and s[0] == ref and s[1] == alt and r >= 3 and a_ >= 3 and r + a_ >= 10 and 0.25 <= a_ / (r + a_) <= 0.75: h.add((c, int(p)))
    HET[code] = h
def usable_site(code, site): return GROUP[code] == "D" or KS[site] - (site in HET[code]) >= 2
cnt = {}                                                      # code -> class -> list of (site, ref reads, alt reads)
nsq = {}
for code in GROUP:
    f = f"{D0}/pile/{code}.sites.tsv"
    if not os.path.exists(f) or os.path.getsize(f) == 0: continue
    d = collections.defaultdict(list)
    for l in open(f):
        c, p, ref, alts, ad = l.rstrip("\n").split("\t")[:5]
        s = SITES.get((c, int(p)))
        if not s: continue
        al = [ref] + alts.split(","); ad = [int(x) if x.isdigit() else 0 for x in ad.split(",")]
        m = dict(zip(al, ad)); r, a = m.get(s[0], 0), m.get(s[1], 0)
        if r + a: d[s[2]].append(((c, int(p)), r, a))
    cnt[code] = d
    try: nsq[code] = int(open(f"{D0}/pile/{code}.nsq").read().split("\t")[1])
    except Exception: nsq[code] = -1
LF = [0.0]
for i in range(1, 20002): LF.append(LF[-1] + math.log(i))


def lchoose(n, k): return LF[n] - LF[k] - LF[n - k]


def het_bounds(t):
    lo = max(MIN_MINOR, int(math.ceil(MIN_FRAC * t - 1e-9))); return lo, t - lo


def thin(r, a, t):
    """Exact expectation after thinning (r, a) to depth t: P(apparent het), E[minor fraction; het], E[ref reads; het]."""
    d = r + a; lo, hi = het_bounds(t); x0, x1 = max(lo, t - r), min(hi, a)
    if x1 < x0: return 0.0, 0.0, 0.0
    base = lchoose(d, t); ph = em = er = 0.0
    for x in range(x0, x1 + 1):
        p = math.exp(lchoose(a, x) + lchoose(r, t - x) - base)
        ph += p; em += p * min(x, t - x) / t; er += p * (t - x)
    return ph, em, er


def observed(r, a):
    d = r + a
    if d < MIN_DP: return None
    h = min(r, a) >= MIN_MINOR and min(r, a) / d >= MIN_FRAC
    return (1.0, 1.0 if h else 0.0, min(r, a) / d if h else 0.0, float(r) if h else 0.0, float(d) if h else 0.0)


def per_sample(code, cl, T):
    """Sums for one library and class: usable pairs, apparent hets, sum of minor fraction, ref reads and depth at hets.
    T = None: counts as observed. T = {depth: weight}: counts thinned to that depth distribution."""
    s = [0.0] * 5
    for site, r, a in cnt[code].get(cl, ()):
        if not usable_site(code, site): continue
        if T is None:
            o = observed(r, a)
            if o: s = [x + y for x, y in zip(s, o)]
        else:
            d = r + a
            for t, w in T.items():
                if t > d: continue
                ph, em, er = thin(r, a, t) if (r >= MIN_MINOR and a >= MIN_MINOR) else (0.0, 0.0, 0.0)
                s[0] += w; s[1] += w * ph; s[2] += w * em; s[3] += w * er; s[4] += w * ph * t
    return s


def stat(sums):
    n = sum(x[0] for x in sums); h = sum(x[1] for x in sums)
    return (h / n if n else float("nan"), sum(x[2] for x in sums) / h if h else float("nan"),
            sum(x[3] for x in sums) / sum(x[4] for x in sums) if h else float("nan"), n, h)


def ci(v):
    v = sorted(x for x in v if x == x)
    return (v[int(0.025 * len(v))], v[int(0.975 * len(v)) - 1]) if len(v) > 20 else (float("nan"), float("nan"))


rng = random.Random(20261219)
byg = {g: [c for c in cnt if GROUP[c] == g] for g in "DNW"}
print("libraries with counts:", {g: len(v) for g, v in byg.items()}, "| sites:", dict(collections.Counter(v[2] for v in SITES.values())))
print("analysis reference of the D libraries (number of @SQ lines: count):", dict(collections.Counter(nsq[c] for c in byg["D"])))
print("analysis reference of the N libraries:", dict(collections.Counter(nsq[c] for c in byg["N"])))


def depth_dist(cl):
    c = collections.Counter(min(r + a, 60) for code in byg["D"] for _, r, a in cnt[code].get(cl, ()) if r + a >= MIN_DP)
    n = sum(c.values()); return {t: k / n for t, k in c.items()} if n else {}


TD = {cl: depth_dist(cl) for cl in CLASSES}
print("\nmedian depth at the sites, per library (median of libraries):")
for cl in CLASSES:
    row = []
    for g in "DNW":
        m = []
        for c in byg[g]:
            v = sorted(r + a for _, r, a in cnt[c].get(cl, ()))
            if len(v) >= 5: m.append(v[len(v) // 2])
        m.sort(); row.append(f"{g} {m[len(m)//2] if m else 'NA'} (n={len(m)})")
    print(f"  {cl:7s}", " | ".join(row))

print("\nApparent heterozygotes. het = share of (library, site) pairs; minor = mean minor-allele fraction at apparent hets;")
print("ref = share of reference-allele reads at apparent hets. N and W thinned to the depths of D in the same class;")
print("in CTRL, D, N and W are all thinned to the depths of D at C2_CFB. 95 % CI: 1,000 bootstraps of libraries.\n")
out_rows = []
for cl in CLASSES:
    T = TD["C2_CFB"] if cl == "CTRL" else TD[cl]
    if not T: print(cl, "no D depth"); continue
    S = {}
    for g in "DNW":
        S[g] = {c: per_sample(c, cl, None if (g == "D" and cl != "CTRL") else T) for c in byg[g]}
        for c, s in S[g].items(): out_rows.append([c, g, cl] + [f"{x:.2f}" for x in s])
    est = {g: stat(list(S[g].values())) for g in "DNW"}
    boot = {g: [] for g in "DNW"}
    for _ in range(1000):
        for g in "DNW":
            k = byg[g]
            if k: boot[g].append(stat([S[g][rng.choice(k)] for _ in k]))
    for g in "DNW":
        e = est[g]
        if not byg[g]: continue
        c = [ci([b[i] for b in boot[g]]) for i in range(3)]
        print(f"  {cl:7s} {g}  pairs {e[3]:9.0f}  het {e[0]:.3f} ({c[0][0]:.3f}-{c[0][1]:.3f})  minor {e[1]:.3f} ({c[1][0]:.3f}-{c[1][1]:.3f})  ref {e[2]:.3f} ({c[2][0]:.3f}-{c[2][1]:.3f})")
    for g in "NW":
        if not byg[g] or not byg["D"]: continue
        for i, nm in ((0, "het"), (1, "minor"), (2, "ref")):
            r = est["D"][i] / est[g][i] if est[g][i] else float("nan")
            c = ci([d[i] / b[i] for d, b in zip(boot["D"], boot[g]) if b[i]])
            print(f"     D / {g} thinned, {nm:5s}: {r:.3f} ({c[0]:.3f}-{c[1]:.3f})")
    print()
with open(f"{D0}/m4_per_sample.tsv", "w") as o:
    o.write("code\tgroup\tclass\tpairs\thets\tsum_minor_fraction\tref_reads_at_hets\tdepth_at_hets\n")
    for r in out_rows: o.write("\t".join(r) + "\n")

# ------------------------------------------------------------------ same person sequenced twice (D library and N or W library)
def gt(r, a):
    d = r + a
    if d < 10: return None
    f = a / d
    if min(r, a) >= 3 and 0.25 <= f <= 0.75: return 1
    return 0 if f <= 0.15 else (2 if f >= 0.85 else None)


G = {c: {s: gt(r, a) for s, r, a in cnt[c].get("CTRL", ())} for c in cnt}
pairs = []
for d in byg["D"]:
    for x in byg["N"] + byg["W"]:
        n = k = 0
        for s, g1 in G[d].items():
            g2 = G[x].get(s)
            if g1 is None or g2 is None or (g1 == 0 and g2 == 0): continue
            n += 1; k += g1 == g2
        if n >= 30 and k / n >= 0.90: pairs.append((d, x, n, k / n))
print(f"same person in a D library and in an N or W library (>= 30 informative control sites, >= 90 % identical genotypes): {len(pairs)} pairs")
print("  At sites heterozygous in the N or W library (depth >= 12, minor >= 4 reads and >= 30 %), counts of the D library,")
print("  against the N or W counts thinned to the depth of the D library at the same site (depth >= 4 in D).")
for cl in CLASSES:
    n = 0; ob = ex = 0.0; om = xm = 0.0; dsum = 0; refo = refx = 0.0
    for d, x, _, _ in pairs:
        dd = {s: (r, a) for s, r, a in cnt[d].get(cl, ())}
        for s, r, a in cnt[x].get(cl, ()):
            if r + a < 12 or min(r, a) < 4 or min(r, a) / (r + a) < 0.30 or s not in dd: continue
            r2, a2 = dd[s]; t = r2 + a2
            if t < 4 or t > r + a: continue
            n += 1; dsum += t; ob += min(r2, a2) >= 1; om += min(r2, a2); refo += r2
            base = lchoose(r + a, t)
            for k in range(max(0, t - r), min(t, a) + 1):
                p = math.exp(lchoose(a, k) + lchoose(r, t - k) - base)
                ex += p * (min(k, t - k) >= 1); xm += p * min(k, t - k); refx += p * (t - k)
    if n:
        print(f"  {cl:7s} sites {n:5d}  mean depth in D {dsum/n:5.1f}  both alleles seen: observed {ob/n:.3f}, expected {ex/n:.3f}"
              f"  | minor-allele reads: observed {om/dsum:.3f}, expected {xm/dsum:.3f}  | reference-allele reads: observed {refo/dsum:.3f}, expected {refx/dsum:.3f}")
    else:
        print(f"  {cl:7s} no site")
print("  pairs:", ", ".join(f"{d}-{x} ({n} sites, {100*c:.0f} %)" for d, x, n, c in pairs[:40]))
