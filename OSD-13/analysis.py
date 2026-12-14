"""NASA OSD-13, activated T cells, microgravity minus onboard 1 g."""
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from subprocess import run
import numpy as np
import pandas as pd
from scipy import stats, special, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = Path("results")
out.mkdir(exist_ok=True)


def fetch(path, url, digest):
    f = Path(path)
    if not f.exists():
        run(["curl", "-fsSL", "--retry", "3", url, "-o", path], check=True)
    if sha256(f.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected input version: {path}")
    return f


base = "https://osdr.nasa.gov/geode-py/ws/studies/OSD-13/download?source=datamanager&file=GLDS-13_array_"
meta = pd.read_csv(fetch("data/samples.csv", base+"microarray_v0_runsheet.csv",
                         "32a9da11bb6d9ea5172e26e59a3d68deb317bff7d929547c4c5a75374f8d722f"))
matrix = fetch("data/expression.csv", base+"normalized_expression_probeset_GLmicroarray.csv",
               "b1acce88bf5da9206b6e562b4a25ffa5e2b195bbf613c9f48fb27573de685487")
gmt = fetch("data/h.gmt", "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt",
            "ee2463540042078bfa3f67828e1e223bb354446d9fbb4d22845866835ba5c772")
active = meta[meta["Factor Value[Treatment]"] == "Activated"]
assert active["Factor Value[Altered Gravity]"].tolist() == ["uG"]*3 + ["1G by centrifugation"]*3
samples = active["Sample Name"].tolist()
d = pd.read_csv(matrix, low_memory=False)
d = d[d.count_ENSEMBL_mappings.eq(1) & d.SYMBOL.notna()].copy()
d["mean_signal"] = d[samples].mean(axis=1)
d = d.sort_values("mean_signal", ascending=False).drop_duplicates("SYMBOL").set_index("SYMBOL")
x = d[samples].to_numpy()
assert np.isfinite(x).all()
a, b = x[:, :3], x[:, 3:]
fc = a.mean(1)-b.mean(1)

# Scaled F moment fit on log residual variances (Smyth, 2004).
df = 4
v = (a.var(1, ddof=1)+b.var(1, ddof=1))/2
lv = np.log(np.maximum(v, np.median(v)*1e-5))
excess = lv.var(ddof=1)-special.polygamma(1, df/2)
prior = optimize.brentq(lambda z: special.polygamma(1, z/2)-excess, .001, 1e7)
bias = lambda n: special.digamma(n/2)-np.log(n/2)
scale = np.exp(lv.mean()-bias(df)+bias(prior))
se = np.sqrt((df*v+prior*scale)/(df+prior)*2/3)
t = fc/se
p = 2*stats.t.sf(abs(t), df+prior)
genes = d[["ProbesetID"]].assign(log2FC=fc, moderated_t=t, p=p,
                                FDR=stats.false_discovery_control(p)).sort_values("p")
genes.to_csv(out/"genes.csv")
print(len(genes), prior, (genes.FDR < .05).sum(), genes.head(8))

# Exact two-sided label test on mean within-gene standardized expression.
z = stats.zscore(x, axis=1, ddof=1)
assert np.isfinite(z).all()
weights = np.array([[1 if i in group else -1 for i in range(6)]
                    for group in combinations(range(6), 3)])/3
rows = []
for line in gmt.read_text().splitlines():
    term, url, *members = line.split("\t")
    name = term.removeprefix("HALLMARK_")
    if name not in ("TNFA_SIGNALING_VIA_NFKB", "IL2_STAT5_SIGNALING", "INFLAMMATORY_RESPONSE",
                    "DNA_REPAIR", "P53_PATHWAY", "REACTIVE_OXYGEN_SPECIES_PATHWAY"):
        continue
    mask = d.index.isin(members)
    delta = weights @ z[mask].mean(0)
    prob = (abs(delta) >= abs(delta[0])-1e-12).mean()
    rows.append([name, mask.sum(), len(members), delta[0], fc[mask].mean(), prob])
sets = pd.DataFrame(rows, columns=["set","matched","total","delta_z","mean_log2FC","p"])
assert len(sets) == 6
sets["FDR"] = stats.false_discovery_control(sets.p)
sets.to_csv(out/"pathways.csv", index=False)
print(sets.to_string(index=False))

u, s, _ = np.linalg.svd((x-x.mean(1, keepdims=True)).T, full_matrices=False)
pc = u[:, :2]*s[:2]
pct = 100*s**2/(s@s)
print(pc, pct[:2])
pd.DataFrame(pc, index=samples, columns=["PC1","PC2"]).to_csv(out/"pca.csv")

plt.rcParams.update({"axes.spines.top":False, "axes.spines.right":False,
                     "axes.titleweight":"bold", "axes.titlepad":14, "font.size":11})
teal, rust = "#00766c", "#c04d24"
labels = ["µg 1","µg 2","µg 3","1 g A","1 g B","1 g C"]


def save(name):
    plt.savefig(out/(name+".png"), dpi=180, bbox_inches="tight")
    plt.close()


fig, ax = plt.subplots(figsize=(7,4.5))
for i, (h,k) in enumerate(pc):
    color = teal if i < 3 else rust
    ax.scatter(h,k,s=85,color=color,marker="o" if i<3 else "s")
    ax.annotate(labels[i],(h,k),xytext=(8,4 if i!=3 else -12),
                textcoords="offset points",color=color)
ax.margins(.22)
ax.set(title="PCA  •  Activated T cells aboard the ISS", xlabel=f"PC1 ({pct[0]:.1f}%)",
       ylabel=f"PC2 ({pct[1]:.1f}%)")
save("pca")

fig, ax = plt.subplots(figsize=(7,4.5))
hit = genes[genes.FDR < .05]
ax.scatter(fc,-np.log10(p),s=6,c="#a1b2bf",alpha=.48,linewidths=0)
ax.scatter(hit.log2FC,-np.log10(hit.p),s=30,c=teal,label=f"BH FDR < 0.05  (n = {len(hit)})")
for gene in ["NR4A3","EGR3","IL3","TAGAP"]:
    r = genes.loc[gene]
    ax.annotate(gene,(r.log2FC,-np.log10(r.p)),xytext=(8,0),textcoords="offset points")
ax.set_ylim(0,7)
ax.legend(frameon=False,loc="upper right")
ax.set(title="Volcano  •  Microgravity vs onboard 1 g",xlabel="log₂ fold change (µg − 1 g)",
       ylabel="−log₁₀ nominal p")
save("volcano")

fig, ax = plt.subplots(figsize=(6,5))
im = ax.imshow(z[d.index.get_indexer(hit.index)],cmap="RdBu_r",vmin=-2,vmax=2,aspect="auto")
ax.set_xticks(range(6),labels)
ax.set_yticks(range(len(hit)),hit.index)
ax.axvline(2.5,color="white",lw=4)
ax.set_title("Expression  •  Genes at BH FDR < 0.05")
fig.colorbar(im,ax=ax,label="Within-gene z score",shrink=.75)
save("heatmap")
