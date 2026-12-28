#!/usr/bin/env python3
"""Day-1 AF3 figures for Conjecture #170.

Every number drawn (coordinates, distances, pLDDT, ipTM, H-bond counts) is read
or computed from the input files at run time.

Inputs
  --zip   folds_2026_12_28_10_42.zip  (AF3 Server day-1, 29 jobs x 5 samples)
  --ref   3ZYP.cif                   (experimental X-ray, Cip1)
Outputs (300 DPI PNG) in --outdir
  fig1_ca_coordination_vs_3zyp.png
  fig2_trp_exclusion_natp3_vs_xm3.png
  fig3_day1_summary_iptm_hbonds_ca.png

Model choice: sample model_0 of each job. AF3 Server writes samples in ranking
order, and model_0 is the top-ranked sample; several jobs have ranking_score
ties at the two decimals stored in the JSON, so model_0 (not a max() over the
rounded scores) is used consistently. These are the models used in
audit/af3_server_day1/af3_day1_ca_trp_geometry.md.

H-bonds: inter-chain backbone N...O <= 3.3 A, both directions, identical to
scripts/analyse_interchain_hbonds.py.
ipTM: socket-tag chain_pair_iptm[0][1] from summary_confidences_0.json (the
metric tabulated in the day-1 audit).
Per-residue pLDDT: mean B-factor over all atoms of the residue (matches the
audit values 98.6 / 97.9 / 46.1 / 42.1 for the Trp residues).
"""
import argparse, glob, io, itertools, json, os, re, tempfile, zipfile
import numpy as np
import gemmi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})

AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL PCA".split())
ONE = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL PCA".split(),
               "ARNDCQEGHILKMFPSTWYV"))

# palette
C_CA = "#00A86B"        # emerald Ca2+
C_SOCK = "#4682B4"      # steel blue socket ligands
C_TAG = "#FF7F50"       # coral tag ligands
C_TRACE_SOCK = "#B0B8C4"  # light slate socket trace
C_TRACE_TAG = "#F4A261"   # warm orange tag trace
C_TRP = "#C2183A"       # crimson Trp
C_W6 = "#2F5F9E"        # socket W6 blue
C_SS = "#D4A017"        # gold disulfide
C_MISS = "#B00020"

LIG_CUT = 3.2   # Ca2+ ligand cutoff (A), as in the day-1 geometry audit
HB_CUT = 3.3    # backbone H-bond cutoff (A), as in analyse_interchain_hbonds.py


# ----------------------------------------------------------------------------- io
def load_atoms(cif):
    st = gemmi.read_structure(cif)
    out = []
    for ch in st[0]:
        for res in ch:
            for a in res:
                out.append(dict(chain=ch.name, seq=res.seqid.num, comp=res.name, atom=a.name,
                                el=a.element.name, xyz=np.array([a.pos.x, a.pos.y, a.pos.z]),
                                b=float(a.b_iso)))
    return out


class Day1:
    def __init__(self, zip_path):
        self.tmp = tempfile.mkdtemp(prefix="af3_day1_")
        with zipfile.ZipFile(zip_path) as z:
            z.extractall(self.tmp)
        self.jobs = sorted(d for d in os.listdir(self.tmp) if d.startswith("c170_"))

    def cif(self, job, i=0):
        return glob.glob(os.path.join(self.tmp, job, f"*model_{i}.cif"))[0]

    def summary(self, job, i=0):
        return json.load(open(glob.glob(os.path.join(self.tmp, job, f"*summary_confidences_{i}.json"))[0]))

    def name(self, job):
        return json.load(open(glob.glob(os.path.join(self.tmp, job, "*job_request.json"))[0]))[0]["name"]


def atom(at, chain, seq, name):
    for a in at:
        if a["chain"] == chain and a["seq"] == seq and a["atom"] == name:
            return a
    return None


def ca_ion(at):
    c = [a for a in at if a["comp"] == "CA" and a["el"] == "Ca"]
    return c[0] if c else None


def dist(a, b):
    return float(np.linalg.norm(a["xyz"] - b["xyz"]))


def residue_atoms(at, chain, seq):
    return [a for a in at if a["chain"] == chain and a["seq"] == seq]


def residue_plddt(at, chain, seq):
    return float(np.mean([a["b"] for a in residue_atoms(at, chain, seq)]))


def chain_seq(at, chain):
    seen = {}
    for a in at:
        if a["chain"] == chain and a["atom"] == "CA" and a["comp"] in ONE:
            seen[a["seq"]] = ONE[a["comp"]]
    ks = sorted(seen)
    return "".join(seen[k] for k in ks), ks


def ca_ligands(at, cut=LIG_CUT):
    ca = ca_ion(at)
    if ca is None:
        return None, []
    lig = []
    for a in at:
        if a is ca or a["el"] not in ("O", "N", "S") or a["comp"] not in AA3:
            continue
        d = dist(a, ca)
        if d < cut:
            lig.append(dict(chain=a["chain"], seq=a["seq"], comp=a["comp"], atom=a["atom"], d=d))
    return ca, sorted(lig, key=lambda x: x["d"])


def hbonds(at, cut=HB_CUT):
    prot = [a for a in at if a["comp"] in AA3]
    chains = sorted({a["chain"] for a in prot})
    A, B = chains[0], chains[1]
    hb = []
    for c1, c2 in ((A, B), (B, A)):
        for n in prot:
            if n["chain"] != c1 or n["atom"] != "N":
                continue
            for o in prot:
                if o["chain"] != c2 or o["atom"] != "O":
                    continue
                d = dist(n, o)
                if d <= cut:
                    hb.append((c1, n["seq"], c2, o["seq"], d))
    return hb


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc


def apply(at_or_xyz, R, t):
    return (R @ np.asarray(at_or_xyz).T).T + t


# ----------------------------------------------------------------------------- geometry helpers
def shade(hexcol, f):
    """f<1 darken, f>1 lighten toward white."""
    rgb = np.array(matplotlib.colors.to_rgb(hexcol))
    if f <= 1:
        rgb = rgb * f
    else:
        rgb = rgb + (1 - rgb) * (f - 1)
    return tuple(np.clip(rgb, 0, 1))


def draw_sphere(ax, x, y, r, color, zorder=5, alpha=1.0, ec=None, lw=0.6):
    from matplotlib.patches import Circle
    ax.add_patch(Circle((x + 0.10 * r, y - 0.12 * r), r, fc=shade(color, 0.55), ec="none",
                        alpha=0.25 * alpha, zorder=zorder - 0.1))
    ax.add_patch(Circle((x, y), r, fc=color, ec=ec or shade(color, 0.6), lw=lw, alpha=alpha, zorder=zorder))
    ax.add_patch(Circle((x - 0.33 * r, y + 0.35 * r), 0.36 * r, fc=shade(color, 1.65), ec="none",
                        alpha=0.85 * alpha, zorder=zorder + 0.1))


def draw_stick(ax, p, q, color, lw=3.0, zorder=3, alpha=1.0):
    ax.plot([p[0], q[0]], [p[1], q[1]], color=shade(color, 0.7), lw=lw + 1.4, solid_capstyle="round",
            zorder=zorder - 0.05, alpha=alpha)
    ax.plot([p[0], q[0]], [p[1], q[1]], color=color, lw=lw, solid_capstyle="round", zorder=zorder, alpha=alpha)


def draw_dashed(ax, p, q, color="#333333", lw=1.0, zorder=4, ls=(0, (3, 2))):
    ax.plot([p[0], q[0]], [p[1], q[1]], color=color, lw=lw, ls=ls, zorder=zorder, dash_capstyle="round")


class LabelPlacer:
    """Place text labels near anchors without overlap (greedy search over candidate offsets)."""
    def __init__(self, ax, fig):
        self.ax, self.fig = ax, fig
        self.boxes = []   # occupied boxes in display coords
        self.r = fig.canvas.get_renderer()

    def reserve_point(self, xy, radius_px):
        x, y = self.ax.transData.transform(xy)
        self.boxes.append((x - radius_px, y - radius_px, x + radius_px, y + radius_px))

    def reserve_segment(self, p, q, width_px=3, n=40):
        p = self.ax.transData.transform(p); q = self.ax.transData.transform(q)
        for t in np.linspace(0, 1, n):
            x, y = p + (q - p) * t
            self.boxes.append((x - width_px, y - width_px, x + width_px, y + width_px))

    @staticmethod
    def _overlap(a, b, pad=2):
        return not (a[2] + pad < b[0] or b[2] + pad < a[0] or a[3] + pad < b[1] or b[3] + pad < a[1])

    def place(self, anchor, text, direction, fontsize=8.5, color="#222222", weight="normal",
              zorder=10, leader=True, extra_dirs=(), bbox=None):
        ax = self.ax
        best = None
        dirs = [direction] + list(extra_dirs)
        cands = []
        for di, d in enumerate(dirs):
            d = np.asarray(d, float); d = d / (np.linalg.norm(d) + 1e-9)
            for rad in (14, 20, 27, 35, 44, 54, 66, 80):
                for ang in (0, 20, -20, 40, -40, 60, -60, 90, -90):
                    th = np.deg2rad(ang)
                    Rm = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
                    cands.append((di * 3 + rad / 20.0 + abs(ang) / 45.0, d @ Rm.T * rad))
        cands.sort(key=lambda c: c[0])
        a_disp = ax.transData.transform(anchor)
        for cost, off in cands:
            t = ax.annotate(text, xy=anchor, xytext=tuple(off), textcoords="offset points",
                            fontsize=fontsize, color=color, weight=weight, ha="center", va="center",
                            zorder=zorder, bbox=bbox)
            bb = t.get_window_extent(self.r)
            box = (bb.x0, bb.y0, bb.x1, bb.y1)
            axbb = ax.get_window_extent(self.r)
            inside = box[0] > axbb.x0 + 2 and box[2] < axbb.x1 - 2 and box[1] > axbb.y0 + 2 and box[3] < axbb.y1 - 2
            if inside and not any(self._overlap(box, b) for b in self.boxes):
                best = (t, box)
                break
            t.remove()
        if best is None:
            t = ax.annotate(text, xy=anchor, xytext=tuple(np.asarray(direction) * 30), textcoords="offset points",
                            fontsize=fontsize, color=color, weight=weight, ha="center", va="center", zorder=zorder)
            bb = t.get_window_extent(self.r)
            best = (t, (bb.x0, bb.y0, bb.x1, bb.y1))
        t, box = best
        self.boxes.append(box)
        if leader:
            cx, cy = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
            if np.hypot(cx - a_disp[0], cy - a_disp[1]) > 34:
                # thin leader from label edge toward anchor
                v = a_disp - np.array([cx, cy]); v = v / np.linalg.norm(v)
                hw, hh = (box[2] - box[0]) / 2 + 1, (box[3] - box[1]) / 2 + 1
                s = min(hw / (abs(v[0]) + 1e-9), hh / (abs(v[1]) + 1e-9))
                start = np.array([cx, cy]) + v * s
                end = a_disp - v * 5
                p0 = ax.transData.inverted().transform(start); p1 = ax.transData.inverted().transform(end)
                ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color="#999999", lw=0.5, zorder=zorder - 1)
        return t


def panel_label(ax, letter, x=-0.02, y=1.02):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left")


# ----------------------------------------------------------------------------- FIG 1
# 3ZYP reference: Ca2+ + socket coordinating oxygens (the alignment frame)
REF_SOCKET = [("A", 37, "O"), ("A", 37, "OG"), ("A", 40, "O"), ("A", 206, "OD1"), ("A", 206, "OD2")]


def align_to_reference(at, ref):
    """Kabsch on Ca2+ + socket coordinating oxygens onto the 3ZYP frame.
    Correspondence between socket ligands is chosen as the assignment with the
    lowest RMSD over Ca2+ plus the matched oxygens."""
    rca = ca_ion(ref)
    RQ = [rca["xyz"]] + [atom(ref, *l)["xyz"] for l in REF_SOCKET]
    mca, lig = ca_ligands(at, 3.2)
    sock = [(l["chain"], l["seq"], l["atom"]) for l in lig if l["chain"] == "A"]
    P = np.array([mca["xyz"]] + [atom(at, *l)["xyz"] for l in sock])
    best = None
    for perm in itertools.permutations(range(len(REF_SOCKET)), len(sock)):
        Q = np.array([RQ[0]] + [RQ[1 + i] for i in perm])
        R, t = kabsch(P, Q)
        rms = float(np.sqrt(((apply(P, R, t) - Q) ** 2).sum(1).mean()))
        if best is None or rms < best[0]:
            best = (rms, perm, R, t)
    rms, perm, R, t = best
    mapping = {sock[k]: REF_SOCKET[perm[k]] for k in range(len(sock))}
    return R, t, rms, mapping


def ligand_group(at, chain, seq, lig_atoms):
    """Atoms and bonds to draw for a coordinating residue."""
    res = {a["atom"]: a for a in residue_atoms(at, chain, seq)}
    comp = next(iter(res.values()))["comp"]
    names, bonds = set(), []
    def add_chain(seq_names):
        for n in seq_names:
            if n in res:
                names.add(n)
        for a, b in zip(seq_names[:-1], seq_names[1:]):
            if a in res and b in res:
                bonds.append((a, b))
    if any(n in ("O", "OXT") for n in lig_atoms):
        add_chain(["N", "CA", "C", "O"])
        if "OXT" in lig_atoms:
            add_chain(["C", "OXT"])
    if comp in ("ASP",) and any(n.startswith("OD") for n in lig_atoms):
        add_chain(["N", "CA", "C", "O"]) if "C" not in names else None
        add_chain(["CA", "CB", "CG", "OD1"]); add_chain(["CG", "OD2"])
    if comp in ("GLU",) and any(n.startswith("OE") for n in lig_atoms):
        add_chain(["N", "CA", "C", "O"]) if "C" not in names else None
        add_chain(["CA", "CB", "CG", "CD", "OE1"]); add_chain(["CD", "OE2"])
    if comp in ("SER", "THR") and any(n in ("OG", "OG1") for n in lig_atoms):
        add_chain(["N", "CA", "C", "O"]) if "C" not in names else None
        add_chain(["CA", "CB", "OG" if comp == "SER" else "OG1"])
    if comp in ("ASN", "GLN") and any(n in ("OD1", "ND2", "OE1", "NE2") for n in lig_atoms):
        if comp == "ASN":
            add_chain(["CA", "CB", "CG", "OD1"]); add_chain(["CG", "ND2"])
        else:
            add_chain(["CA", "CB", "CG", "CD", "OE1"]); add_chain(["CD", "NE2"])
    return res, names, bonds


# manual label offsets for fig1: key -> (dx, dy in points, ha, va); chosen by visual QA
FIG1_LABEL_OFFSETS = {
    "A": {
        "A:S37:OG": (-4, 34, "center", "bottom"),
        "A:S37:O": (-26, 8, "right", "center"),
        "A:E7:OE2": (-24, -6, "right", "center"),
        "A:D5:O": (-30, -26, "right", "top"),
        "A:N40:O": (16, -36, "left", "top"),
        "A:D206:OD1": (34, -20, "left", "center"),
        "A:D206:OD2": (26, 12, "left", "center"),
    },
    "B": {
        "A:T2:O": (-22, 14, "right", "center"),
        "B:E13:OE2": (-22, 10, "right", "center"),
        "A:D161:OD2": (26, 12, "left", "center"),
        "A:D161:OD1": (30, -6, "left", "center"),
        "B:G11:O": (34, -22, "left", "center"),
        "A:F5:O": (-30, -34, "right", "top"),
    },
    "C": {
        "A:G30:O": (-30, 16, "right", "center"),
        "B:E20:OE2": (-22, 0, "right", "center"),
        "A:D184:OD2": (4, 26, "center", "bottom"),
        "A:D184:OD1": (30, -6, "left", "center"),
        "A:C33:O": (-30, -22, "right", "center"),
        "B:G18:O": (14, -34, "left", "top"),
    },
    "D": {
        "A:G30:O": (-30, 16, "right", "center"),
        "B:E17:OE1": (-22, 6, "right", "center"),
        "A:D184:OD2": (4, 26, "center", "bottom"),
        "A:D184:OD1": (30, -6, "left", "center"),
        "A:C33:O": (26, -12, "left", "center"),
    },
}


def fig1(day1, ref_path, out):
    ref = load_atoms(ref_path)
    panels = []
    # A: 3ZYP
    rca = ca_ion(ref)
    _, rlig = ca_ligands(ref, 3.2)
    panels.append(dict(title="3ZYP  ·  X-ray, 1.5 Å", sub="Cip1, single chain: N-terminal strand + socket",
                       at=ref, R=np.eye(3), t=np.zeros(3), ca=rca, lig=rlig,
                       tag_chain="A", tag_residues={5, 7}, letter="A",
                       note="D5:O + E7:OE2 from the N-terminal strand"))
    specs = [
        ("c170_nat_p3_wt25_pca", "NAT_P3_WT25_pCa", "Pair 3 socket + cognate tag  IFSDGFE", "B"),
        ("c170_xs2_p2sock_p1tag_pca", "XS2_P2sock_P1tag_pCa", "Pair 2 socket + Pair 1 tag  IFIDGFE  (cross)", "C"),
        ("c170_nat_p2_wt20_pca", "NAT_P2_WT20_pCa", "Pair 2 socket + MS-backed tag  IFHDAFEADQ", "D"),
    ]
    for job, title, sub, letter in specs:
        at = load_atoms(day1.cif(job))
        R, t, rms, mapping = align_to_reference(at, ref)
        ca, lig = ca_ligands(at, 3.2)
        panels.append(dict(title=title, sub=sub, at=at, R=R, t=t, ca=ca, lig=lig, tag_chain="B",
                           tag_residues=None, letter=letter, rms=rms, job=job))

    # classify bridge for subtitles
    for p in panels[1:]:
        tagl = [l for l in p["lig"] if l["chain"] == "B"]
        has_o = any(l["atom"] in ("O", "OXT") for l in tagl)
        has_e = any(l["comp"] == "GLU" and l["atom"].startswith("OE") for l in tagl)
        p["bridge"] = "full" if (has_o and has_e) else ("half" if has_e else "none")

    # common view: rotate reference frame so ligand spread is maximal in-plane (PCA), then tilt
    pts = np.array([rca["xyz"]] + [atom(ref, *l)["xyz"] for l in REF_SOCKET]
                   + [atom(ref, "A", 5, "O")["xyz"], atom(ref, "A", 7, "OE2")["xyz"]])
    X = pts - pts.mean(0)
    _, _, Vt = np.linalg.svd(X)
    V = Vt.T  # columns = principal axes
    if np.linalg.det(V) < 0:
        V[:, 2] *= -1
    tilt = np.deg2rad(18)
    Rx = np.array([[1, 0, 0], [0, np.cos(tilt), -np.sin(tilt)], [0, np.sin(tilt), np.cos(tilt)]])
    VIEW = Rx @ V.T   # world -> view

    fig, axes = plt.subplots(2, 2, figsize=(11.2, 11.0))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.90, bottom=0.11, wspace=0.04, hspace=0.26)
    report = []
    for ax, p in zip(axes.ravel(), panels):
        ax.set_aspect("equal"); ax.axis("off")
        at, R, t = p["at"], p["R"], p["t"]
        def P3(xyz):
            return VIEW @ apply(xyz, R, t)
        ca3 = P3(p["ca"]["xyz"])
        # gather ligand residues
        groups = {}
        for l in p["lig"]:
            groups.setdefault((l["chain"], l["seq"]), []).append(l["atom"])
        missing = None
        if p.get("bridge") == "half":
            # position-5 residue of the HDAFE motif: find motif in tag
            s, ks = chain_seq(at, "B")
            m = re.search("HDAFE", s)
            pos5 = ks[m.start() + 2]
            missing = ("B", pos5)
            groups.setdefault(missing, []).append("O")
        items = []  # drawable bonds with depth
        labels = []
        drawn_atoms = {}
        for (ch, sq), la in groups.items():
            res, names, bonds = ligand_group(at, ch, sq, la)
            is_tag = (ch == p["tag_chain"] and (p["tag_residues"] is None or sq in p["tag_residues"]))
            col = C_TAG if is_tag else C_SOCK
            if missing and (ch, sq) == missing:
                col = "#9AA0A6"
            for a, b in bonds:
                pa, pb = P3(res[a]["xyz"]), P3(res[b]["xyz"])
                items.append(((pa[2] + pb[2]) / 2, pa, pb, col))
            for n in names:
                drawn_atoms[(ch, sq, n)] = (P3(res[n]["xyz"]), col, res[n]["el"])
        # draw bonds back-to-front
        for z, pa, pb, col in sorted(items, key=lambda x: x[0]):
            draw_stick(ax, pa, pb, col, lw=3.2, zorder=3 + z * 0.001)
        # coordination lines
        coord = []
        for l in p["lig"]:
            lp = P3(atom(at, l["chain"], l["seq"], l["atom"])["xyz"])
            coord.append((l, lp))
            draw_dashed(ax, ca3, lp, color="#3A3A3A", lw=0.9, zorder=4)
        if missing:
            mp = P3(atom(at, *missing, "O")["xyz"])
            draw_dashed(ax, ca3, mp, color=C_MISS, lw=1.1, zorder=4, ls=(0, (1.5, 2.2)))
        # atoms
        for key, (pos, col, el) in sorted(drawn_atoms.items(), key=lambda kv: kv[1][0][2]):
            is_lig = any(l["chain"] == key[0] and l["seq"] == key[1] and l["atom"] == key[2] for l in p["lig"])
            if el == "O":
                draw_sphere(ax, pos[0], pos[1], 0.30 if is_lig else 0.22, "#E0413A" if not (missing and key[:2] == missing) else "#BDBDBD",
                            zorder=6 + pos[2] * 0.001)
            elif el == "N":
                draw_sphere(ax, pos[0], pos[1], 0.22, "#3B5BA5", zorder=6 + pos[2] * 0.001)
            else:
                draw_sphere(ax, pos[0], pos[1], 0.20, shade(col, 1.25), zorder=5.5 + pos[2] * 0.001, ec=shade(col, 0.7))
        draw_sphere(ax, ca3[0], ca3[1], 0.62, C_CA, zorder=8, ec="#006B43", lw=0.8)
        ax.text(ca3[0], ca3[1] - 0.02, "Ca", ha="center", va="center", fontsize=7.5, color="white",
                fontweight="bold", zorder=9)

        # limits
        allxy = np.array([v[0][:2] for v in drawn_atoms.values()] + [ca3[:2]])
        cx, cy = (allxy.min(0) + allxy.max(0)) / 2
        half = max(np.ptp(allxy[:, 0]), np.ptp(allxy[:, 1])) / 2 + 1.9
        ax.set_xlim(cx - half * 1.08, cx + half * 1.08); ax.set_ylim(cy - half, cy + half)

        # labels
        fig.canvas.draw()
        lp_ = LabelPlacer(ax, fig)
        px_per_A = abs(ax.transData.transform((1, 0))[0] - ax.transData.transform((0, 0))[0])
        lp_.reserve_point(ca3[:2], 0.66 * px_per_A)
        for pos, col, el in drawn_atoms.values():
            lp_.reserve_point(pos[:2], 0.30 * px_per_A)
        for l, lpos in coord:
            lp_.reserve_segment(ca3[:2], lpos[:2], width_px=2)
        if missing:
            lp_.reserve_segment(ca3[:2], mp[:2], width_px=2)
        for z, pa, pb, col in items:
            lp_.reserve_segment(pa[:2], pb[:2], width_px=3)
        centre2 = ca3[:2]
        manual = FIG1_LABEL_OFFSETS.get(p["letter"], {})
        for l, lpos in coord:
            one = ONE[l["comp"]]
            if p["letter"] == "A":
                txt = f"{one}{l['seq']}:{l['atom']}\n{l['d']:.2f} Å"
            else:
                txt = f"{l['chain']}:{one}{l['seq']}:{l['atom']}\n{l['d']:.2f} Å"
            key = f"{l['chain']}:{one}{l['seq']}:{l['atom']}"
            bb = dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85)
            if key in manual:
                dx, dy, ha, va = manual[key]
                ax.annotate(txt, xy=tuple(lpos[:2]), xytext=(dx, dy), textcoords="offset points",
                            fontsize=8.2, color="#1A1A1A", ha=ha, va=va, zorder=10, bbox=bb,
                            arrowprops=dict(arrowstyle="-", color="#999999", lw=0.5, shrinkA=1, shrinkB=3))
            else:
                lp_.place(lpos[:2], txt, lpos[:2] - centre2, fontsize=8.2, color="#1A1A1A", bbox=bb)
        if missing:
            one = ONE[atom(at, *missing, "O")["comp"]]
            dm = float(np.linalg.norm(atom(at, *missing, "O")["xyz"] - p["ca"]["xyz"]))
            txt = f"{missing[0]}:{one}{missing[1]}:O\n{dm:.2f} Å — not coordinated"
            lp_.place(mp[:2], txt, mp[:2] - centre2, fontsize=8.2, color=C_MISS, weight="bold",
                      bbox=dict(boxstyle="round,pad=0.2", fc="#FFF3F3", ec=C_MISS, lw=0.6))
            p["missing_d"] = dm
            p["missing_res"] = (missing, one)

        # titles
        panel_label(ax, p["letter"], x=-0.01, y=1.0)
        ax.set_title(p["title"], fontsize=12, fontweight="bold", pad=20, loc="center")
        ax.text(0.5, 1.012, p["sub"], transform=ax.transAxes, ha="center", va="bottom", fontsize=9, color="#444444")
        # status line under panel
        scol = "#1A1A1A"
        if p["letter"] == "A":
            status = "Reference Ca²⁺ shell: 7 ligands, 2.36–2.52 Å"
        else:
            caplddt = p["ca"]["b"]
            if p["bridge"] == "full":
                status = f"Full bridge: pos-5 carbonyl O + E:OE2   ·   Ca²⁺ pLDDT {caplddt:.1f}"
                scol = "#0B6E4F"
            elif p["bridge"] == "half":
                status = f"Half-bridge: E:OE1 only, pos-5 carbonyl absent   ·   Ca²⁺ pLDDT {caplddt:.1f}"
                scol = C_MISS
            else:
                status = f"No tag bridge   ·   Ca²⁺ pLDDT {caplddt:.1f}"
                scol = "#444444"
        ax.text(0.5, -0.01, status, transform=ax.transAxes, ha="center", va="top", fontsize=9.5,
                color=scol, fontweight="bold")
        if p["letter"] != "A":
            ax.text(0.5, -0.055, f"socket-ligand alignment to 3ZYP: RMSD {p['rms']:.2f} Å",
                    transform=ax.transAxes, ha="center", va="top", fontsize=8, color="#666666")
        report.append({k: p.get(k) for k in ("title", "bridge", "rms", "missing_d")})
        report[-1]["lig"] = [(l["chain"], l["comp"], l["seq"], l["atom"], round(l["d"], 2)) for l in p["lig"]]
        report[-1]["ca_plddt"] = round(p["ca"]["b"], 2)

    # legend
    handles = [
        Line2D([], [], marker="o", ls="", ms=12, mfc=C_CA, mec="#006B43", label="Ca²⁺"),
        Line2D([], [], marker="o", ls="", ms=9, mfc="#E0413A", mec="#8B1E1E", label="coordinating O"),
        Line2D([], [], lw=3.2, color=C_SOCK, label="socket ligand residue"),
        Line2D([], [], lw=3.2, color=C_TAG, label="tag ligand residue (N-terminal strand in 3ZYP)"),
        Line2D([], [], lw=1.0, color="#3A3A3A", ls=(0, (3, 2)), label="Ca²⁺ coordination (distance in Å)"),
        Line2D([], [], lw=1.1, color=C_MISS, ls=(0, (1.5, 2.2)), label="pos-5 carbonyl not coordinating"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=9,
               bbox_to_anchor=(0.5, 0.0), handlelength=2.2, columnspacing=2.0)
    fig.suptitle("Ca²⁺ coordination shell: AF3 Day-1 complexes vs experimental 3ZYP",
                 fontsize=14, fontweight="bold", y=0.975)
    fig.text(0.5, 0.945, "All panels in the same orientation: Kabsch superposition on Ca²⁺ + socket coordinating oxygens of 3ZYP",
             ha="center", fontsize=9.5, color="#444444")
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return report


# ----------------------------------------------------------------------------- FIG 2
def smooth_trace(xyz, n_per=8):
    xyz = np.asarray(xyz)
    if len(xyz) < 3:
        return xyz
    t = np.arange(len(xyz))
    tt = np.linspace(0, len(xyz) - 1, (len(xyz) - 1) * n_per + 1)
    out = []
    for k in range(3):
        # Catmull-Rom spline
        p = xyz[:, k]
        vals = []
        for u in tt:
            i = min(int(np.floor(u)), len(p) - 2)
            s = u - i
            p0 = p[max(i - 1, 0)]; p1 = p[i]; p2 = p[i + 1]; p3 = p[min(i + 2, len(p) - 1)]
            vals.append(0.5 * ((2 * p1) + (-p0 + p2) * s + (2 * p0 - 5 * p1 + 4 * p2 - p3) * s ** 2
                               + (-p0 + 3 * p1 - 3 * p2 + p3) * s ** 3))
        out.append(vals)
    return np.array(out).T


def align_socket_core(at_mob, at_ref):
    """Sequence-alignment seeded Kabsch on socket (chain A) Ca atoms, iteratively
    restricted to the common beta-core (pairs within 3 A)."""
    sm, km = chain_seq(at_mob, "A")
    sr, kr = chain_seq(at_ref, "A")
    res = gemmi.align_string_sequences(list(sm), list(sr), [])
    ia = ib = 0; pairs = []
    for n, op in re.findall(r"(\d+)([MID])", res.cigar_str()):
        n = int(n)
        if op == "M":
            pairs += [(ia + k, ib + k) for k in range(n)]; ia += n; ib += n
        elif op == "I":
            ia += n
        else:
            ib += n
    P = np.array([atom(at_mob, "A", km[i], "CA")["xyz"] for i, j in pairs])
    Q = np.array([atom(at_ref, "A", kr[j], "CA")["xyz"] for i, j in pairs])
    idx = list(range(len(P)))
    for _ in range(15):
        R, t = kabsch(P[idx], Q[idx])
        dd = np.linalg.norm(apply(P, R, t) - Q, axis=1)
        new = [i for i in range(len(P)) if dd[i] < 3.0]
        if len(new) < 10:
            new = list(np.argsort(dd)[: max(10, len(P) // 2)])
        if new == idx:
            break
        idx = new
    R, t = kabsch(P[idx], Q[idx])
    rms = float(np.sqrt((np.linalg.norm(apply(P[idx], R, t) - Q[idx], axis=1) ** 2).mean()))
    return R, t, len(idx), rms


def trp_ring_atoms(at, chain, seq):
    return [a for a in residue_atoms(at, chain, seq) if a["atom"] not in ("N", "CA", "C", "O", "OXT")]


def contacting_residues(at, chain, seq, other, cut=4.5):
    ring = [a for a in residue_atoms(at, chain, seq) if a["atom"] not in ("N", "CA", "C", "O", "CB", "OXT")]
    hits = set()
    for a in ring:
        for b in at:
            if b["chain"] == other and b["el"] != "H" and b["comp"] in AA3 and dist(a, b) <= cut:
                hits.add(b["seq"])
    return sorted(hits)


def fig2(day1, out):
    nat = load_atoms(day1.cif("c170_nat_p3_wt25_pca"))
    xm3 = load_atoms(day1.cif("c170_xm3_p2sock_p3tag_pca"))
    R3, t3, ncore, rms_core = align_socket_core(xm3, nat)

    def coords(at, R, t, chain, names=None):
        ks = chain_seq(at, chain)[1]
        return ks, np.array([apply(atom(at, chain, k, "CA")["xyz"], R, t) for k in ks])

    I = np.eye(3); z = np.zeros(3)
    # view: PCA of NAT_P3 socket Ca, with the tag Trp pointing to a readable side
    _, sock_nat = coords(nat, I, z, "A")
    X = sock_nat - sock_nat.mean(0)
    _, _, Vt = np.linalg.svd(X)
    V = Vt.T
    if np.linalg.det(V) < 0:
        V[:, 2] *= -1
    VIEW = V.T

    fig = plt.figure(figsize=(12.0, 11.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 0.85], left=0.07, right=0.975, top=0.91, bottom=0.12,
                          wspace=0.04, hspace=0.30)
    axA = fig.add_subplot(gs[0, 0]); axB = fig.add_subplot(gs[0, 1]); axC = fig.add_subplot(gs[1, :])

    panels = [
        (axA, nat, I, z, "A", "NAT_P3_WT25_pCa", "Pair 3 socket (Trp−) + cognate tag  LVPNDSIFSDGFESGNTSAWSSTSP"),
        (axB, xm3, R3, t3, "B", "XM3_P2sock_P3tag_pCa", "Pair 2 socket (Trp+) + Pair 3 tag  (cross-species mismatch)"),
    ]
    info = {}
    view_pts = []
    rendered = []
    for ax, at, R, t, letter, title, sub in panels:
        ax.set_aspect("equal"); ax.axis("off")
        ksA, A = coords(at, R, t, "A")
        ksB, B = coords(at, R, t, "B")
        Av = (VIEW @ A.T).T; Bv = (VIEW @ B.T).T
        rendered.append((ax, at, R, t, Av, Bv, ksA, ksB, letter, title, sub))
        view_pts.append(Av[:, :2]); view_pts.append(Bv[:, :2])
    allp = np.vstack(view_pts)
    lo, hi = allp.min(0), allp.max(0)
    ctr = (lo + hi) / 2
    span = (hi - lo) * 1.18
    halfx = max(span[0], span[1] * 1.0) / 2 + 1.0
    halfy = halfx * 0.95

    for ax, at, R, t, Av, Bv, ksA, ksB, letter, title, sub in rendered:
        sA = smooth_trace(Av); sB = smooth_trace(Bv)
        # socket trace
        ax.plot(sA[:, 0], sA[:, 1], color=shade(C_TRACE_SOCK, 0.85), lw=3.4, solid_capstyle="round", zorder=2)
        ax.plot(sA[:, 0], sA[:, 1], color=C_TRACE_SOCK, lw=2.2, solid_capstyle="round", zorder=2.1)
        # tag trace
        ax.plot(sB[:, 0], sB[:, 1], color=shade(C_TRACE_TAG, 0.8), lw=4.2, solid_capstyle="round", zorder=3)
        ax.plot(sB[:, 0], sB[:, 1], color=C_TRACE_TAG, lw=2.8, solid_capstyle="round", zorder=3.1)
        # Ca ion
        ca = ca_ion(at)
        cav = VIEW @ apply(ca["xyz"], R, t)
        draw_sphere(ax, cav[0], cav[1], 1.25, C_CA, zorder=6, ec="#006B43", lw=0.8)
        # Trp side chains
        def draw_trp(chain, seq, color, zorder=5):
            res = {a["atom"]: a for a in residue_atoms(at, chain, seq)}
            bonds = [("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CD1", "NE1"), ("NE1", "CE2"), ("CE2", "CD2"),
                     ("CD2", "CG"), ("CD2", "CE3"), ("CE3", "CZ3"), ("CZ3", "CH2"), ("CH2", "CZ2"), ("CZ2", "CE2")]
            pts = {}
            for n, a in res.items():
                pts[n] = VIEW @ apply(a["xyz"], R, t)
            for a, b in bonds:
                if a in pts and b in pts:
                    draw_stick(ax, pts[a], pts[b], color, lw=2.2, zorder=zorder)
            for n in ("NE1",):
                if n in pts:
                    draw_sphere(ax, pts[n][0], pts[n][1], 0.55, "#3B5BA5", zorder=zorder + 0.5)
            ring = [pts[n] for n in ("CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2") if n in pts]
            return pts, np.mean(ring, axis=0)
        w20_pts, w20_c = draw_trp("B", 20, C_TRP, zorder=5)
        w20_plddt = residue_plddt(at, "B", 20)
        w6 = atom(at, "A", 6, "CA")
        rec = dict(w20_plddt=w20_plddt, w20_c=w20_c, cav=cav)
        if w6 is not None and w6["comp"] == "TRP":
            w6_pts, w6_c = draw_trp("A", 6, C_W6, zorder=4.5)
            rec["w6_plddt"] = residue_plddt(at, "A", 6)
            rec["w6_c"] = w6_c
            # closest ring-atom pair
            r1 = [a for a in trp_ring_atoms(at, "A", 6)]
            r2 = [a for a in trp_ring_atoms(at, "B", 20)]
            best = min(((dist(a, b), a, b) for a in r1 for b in r2), key=lambda x: x[0])
            rec["w_dist"] = best[0]
            pa = VIEW @ apply(best[1]["xyz"], R, t); pb = VIEW @ apply(best[2]["xyz"], R, t)
            rec["w_pair"] = (pa, pb)
            draw_dashed(ax, pa, pb, color="#444444", lw=1.1, zorder=4)
            # disulfide C1-C33
            sg1 = atom(at, "A", 1, "SG"); sg2 = atom(at, "A", 33, "SG")
            rec["ss"] = dist(sg1, sg2)
            p1 = VIEW @ apply(sg1["xyz"], R, t); p2 = VIEW @ apply(sg2["xyz"], R, t)
            for nm, pp in (("C1", p1), ("C33", p2)):
                cb = atom(at, "A", 1 if nm == "C1" else 33, "CB")
                pcb = VIEW @ apply(cb["xyz"], R, t)
                draw_stick(ax, pcb, pp, C_SS, lw=2.0, zorder=4.2)
            draw_stick(ax, p1, p2, C_SS, lw=2.6, zorder=4.3)
            for pp in (p1, p2):
                draw_sphere(ax, pp[0], pp[1], 0.6, C_SS, zorder=4.4)
            rec["ss_pts"] = (p1, p2)
            rec["w20_contacts"] = contacting_residues(at, "B", 20, "A")
            rec["w6_contacts"] = contacting_residues(at, "A", 6, "B")
        else:
            rec["w20_contacts"] = contacting_residues(at, "B", 20, "A")
        info[letter] = rec
        ax.set_xlim(ctr[0] - halfx, ctr[0] + halfx)
        ax.set_ylim(ctr[1] - halfy, ctr[1] + halfy)
        panel_label(ax, letter, x=-0.01, y=1.0)
        ax.set_title(title, fontsize=12, fontweight="bold", pad=20)
        ax.text(0.5, 1.012, sub, transform=ax.transAxes, ha="center", va="bottom", fontsize=9, color="#444444")

    # annotations after limits set
    fig.canvas.draw()
    for ax, at, R, t, Av, Bv, ksA, ksB, letter, title, sub in rendered:
        rec = info[letter]
        lpl = LabelPlacer(ax, fig)
        pxA = abs(ax.transData.transform((1, 0))[0] - ax.transData.transform((0, 0))[0])
        sA = smooth_trace(Av); sB = smooth_trace(Bv)
        for s in (sA, sB):
            for k in range(0, len(s), 3):
                lpl.reserve_point(s[k, :2], 2.5)
        lpl.reserve_point(rec["cav"][:2], 1.3 * pxA)
        # manual label positions (axes fraction), chosen by visual QA
        def lab(anchor, xyf, text, color, ec, fontsize=9, weight="bold"):
            ax.annotate(text, xy=tuple(np.asarray(anchor)[:2]), xycoords="data",
                        xytext=xyf, textcoords="axes fraction", fontsize=fontsize, color=color,
                        weight=weight, ha="center", va="center", zorder=10,
                        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=ec, lw=0.6, alpha=0.93),
                        arrowprops=dict(arrowstyle="-", color=ec if ec != "none" else "#999999", lw=0.6,
                                        shrinkA=2, shrinkB=4))
        orange_t = shade(C_TRACE_TAG, 0.6)
        if letter == "A":
            lab(sB[0, :2], (0.20, 0.93), "tag N", orange_t, "none", 8, "normal")
            lab(sB[-1, :2], (0.80, 0.36), "tag C", orange_t, "none", 8, "normal")
            lab(rec["cav"][:2], (0.80, 0.66), "Ca²⁺", "#006B43", "none", 8.5)
            n = len(rec["w20_contacts"])
            lab(rec["w20_c"][:2], (0.27, 0.20),
                f"B:W20 buried in pocket\npLDDT {rec['w20_plddt']:.1f} · {n} socket contacts", C_TRP, C_TRP)
        else:
            lab(sB[0, :2], (0.07, 0.80), "tag N", orange_t, "none", 8, "normal")
            lab(sB[-1, :2], (0.20, 0.60), "tag C", orange_t, "none", 8, "normal")
            lab(rec["cav"][:2], (0.93, 0.50), "Ca²⁺", "#006B43", "none", 8.5)
            lab(rec["w6_c"][:2], (0.36, 0.17), f"A:W6 locked in pocket\npLDDT {rec['w6_plddt']:.1f}", C_W6, C_W6)
            mid = (rec["ss_pts"][0][:2] + rec["ss_pts"][1][:2]) / 2
            lab(mid, (0.86, 0.86), f"C1–C33 disulfide\n{rec['ss']:.2f} Å", shade(C_SS, 0.7), C_SS, 8.5)
            n = len(rec["w20_contacts"])
            lab(rec["w20_c"][:2], (0.60, 0.95),
                f"B:W20 ejected into solvent\npLDDT {rec['w20_plddt']:.1f} · {n} socket contacts", C_TRP, C_TRP)
            pa, pb = rec["w_pair"]
            mid = (pa[:2] + pb[:2]) / 2
            lab(mid, (0.36, 0.90), f"W6–W20 {rec['w_dist']:.1f} Å", "#222222", "none")
        # scale bar 10 A
        x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
        sx = x0 + 0.05 * (x1 - x0); sy = y0 + 0.05 * (y1 - y0)
        ax.plot([sx, sx + 10], [sy, sy], color="#333333", lw=1.5, solid_capstyle="butt")
        ax.text(sx + 5, sy + 0.02 * (y1 - y0), "10 Å", ha="center", va="bottom", fontsize=8, color="#333333")

    axB.text(0.5, -0.005, f"socket β-core Kabsch fit to NAT_P3: {ncore} Cα pairs, RMSD {rms_core:.2f} Å; same view as A",
             transform=axB.transAxes, ha="center", va="top", fontsize=8, color="#666666")

    # ---------------- panel C: pLDDT profiles
    series = [
        ("c170_nat_p3_wt25_pca", "NAT_P3_WT25_pCa", "#1B4F72", "-", "o"),
        ("c170_nat_p3_mat_wt25_pca", "NAT_P3_MAT_WT25_pCa", "#5DADE2", "-", "s"),
        ("c170_xm3_p2sock_p3tag_pca", "XM3 (P2 socket + P3 tag)", "#C2183A", "-", "D"),
        ("c170_xm2_p1sock_p3tag_pca", "XM2 (P1 socket + P3 tag)", "#E67E22", "--", "^"),
    ]
    prof = {}
    tagseq = None
    for job, lab, col, ls, mk in series:
        at = load_atoms(day1.cif(job))
        ks = chain_seq(at, "B")[1]
        tagseq = chain_seq(at, "B")[0]
        prof[job] = np.array([residue_plddt(at, "B", k) for k in ks])
    xs = np.arange(1, len(tagseq) + 1)
    axC.axhspan(0, 50, color="#FBEAEA", zorder=0)
    axC.axhspan(70, 100, color="#EAF3EA", zorder=0)
    axC.axvspan(6.5, 13.5, color="#D9D9D9", alpha=0.55, zorder=0.5)
    axC.axvline(20, color=C_TRP, lw=0.8, ls=(0, (2, 2)), zorder=1)
    for job, lab, col, ls, mk in series:
        axC.plot(xs, prof[job], color=col, ls=ls, marker=mk, ms=5, lw=1.8, label=lab, zorder=3,
                 mec="white", mew=0.6)
    axC.set_xlim(0.5, 25.5); axC.set_ylim(30, 102)
    axC.set_xticks(xs)
    axC.set_xticklabels([f"{a}\n{i}" for a, i in zip(tagseq, xs)], fontsize=8.5)
    axC.set_xlabel("Pair 3 tag residue", fontsize=10)
    axC.set_ylabel("per-residue pLDDT", fontsize=10)
    axC.tick_params(axis="y", labelsize=9)
    for sp in ("top", "right"):
        axC.spines[sp].set_visible(False)
    axC.text(10, 33.0, "IFSDGFE core (res 7–13)", ha="center", va="bottom", fontsize=9, color="#333333",
             fontweight="bold")
    axC.text(20.25, 101, "W20", ha="left", va="top", fontsize=9, color=C_TRP, fontweight="bold")
    axC.text(25.4, 71, "confident (≥70)", ha="right", va="bottom", fontsize=7.5, color="#4C7A4C")
    axC.text(25.4, 33.5, "very low (<50)", ha="right", va="top", fontsize=7.5, color="#A05050")
    # W20 value labels
    w20 = {job: prof[job][19] for job, *_ in series}
    axC.annotate(f"{w20['c170_nat_p3_wt25_pca']:.1f} / {w20['c170_nat_p3_mat_wt25_pca']:.1f}",
                 xy=(20, max(w20['c170_nat_p3_wt25_pca'], w20['c170_nat_p3_mat_wt25_pca'])),
                 xytext=(17.6, 90), fontsize=8.5, color="#1B4F72", fontweight="bold", ha="center",
                 arrowprops=dict(arrowstyle="-", color="#1B4F72", lw=0.6))
    axC.annotate(f"XM3  {w20['c170_xm3_p2sock_p3tag_pca']:.1f}", xy=(20, w20['c170_xm3_p2sock_p3tag_pca']),
                 xytext=(21.3, 60), fontsize=8.5, color="#C2183A", fontweight="bold",
                 arrowprops=dict(arrowstyle="-", color="#C2183A", lw=0.6))
    axC.annotate(f"XM2  {w20['c170_xm2_p1sock_p3tag_pca']:.1f}", xy=(20, w20['c170_xm2_p1sock_p3tag_pca']),
                 xytext=(21.3, 36.5), fontsize=8.5, color="#B35C00", fontweight="bold",
                 arrowprops=dict(arrowstyle="-", color="#B35C00", lw=0.6))
    axC.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=True, framealpha=0.9, edgecolor="#DDDDDD",
               fontsize=8.5, ncol=1)
    panel_label(axC, "C", x=-0.055, y=1.0)
    axC.set_title("Per-residue pLDDT along the 25-aa Pair 3 tag (model_0)", fontsize=11.5, fontweight="bold", pad=8)

    handles = [
        Line2D([], [], lw=3, color=C_TRACE_SOCK, label="socket Cα trace"),
        Line2D([], [], lw=3.5, color=C_TRACE_TAG, label="tag Cα trace"),
        Line2D([], [], lw=3, color=C_TRP, label="tag Trp B:W20"),
        Line2D([], [], lw=3, color=C_W6, label="socket Trp A:W6"),
        Line2D([], [], lw=3, color=C_SS, label="disulfide"),
        Line2D([], [], marker="o", ls="", ms=10, mfc=C_CA, mec="#006B43", label="Ca²⁺"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=6, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.012))
    fig.suptitle("Trp steric exclusion: tag W20 buried in the cognate Pair 3 complex, ejected in XM3",
                 fontsize=14, fontweight="bold", y=0.972)
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    info["core"] = (ncore, rms_core)
    info["w20_profile"] = {k: float(v) for k, v in w20.items()}
    info["tagseq"] = tagseq
    return info


# ----------------------------------------------------------------------------- FIG 3
def bridge_class(at):
    ca, lig = ca_ligands(at, LIG_CUT)
    if ca is None:
        return "noca", []
    tagl = [l for l in lig if l["chain"] == "B"]
    has_o = any(l["atom"] == "O" for l in tagl)
    glu = [l for l in tagl if l["comp"] == "GLU" and l["atom"] in ("OE1", "OE2")]
    if has_o and glu:
        return "full", tagl
    if glu and not has_o and all(l["comp"] == "GLU" or l["d"] > 3.1 for l in tagl):
        return "half", tagl
    if tagl:
        return "noncanon", tagl
    return "aonly", tagl


CLASS_STYLE = {
    "full":     dict(color="#0B8F5A", marker="o", label="Full bidentate bridge (pos-5 carbonyl O + E:OE)"),
    "half":     dict(color="#E69F00", marker="D", label="Half-bridge (tag Glu only)"),
    "noncanon": dict(color="#C2183A", marker="X", label="Non-canonical tag contact (other side chain / OXT)"),
    "aonly":    dict(color="#4C6A92", marker="s", label="Socket-only Ca²⁺ / no tag bridge"),
    "noca":     dict(color="#9E9E9E", marker="v", label="No Ca²⁺ (−Ca jobs)"),
}


def short_name(job):
    s = job.replace("c170_", "")
    rep = {
        "nat_p3_mat_wt25_pca": "NAT_P3_MAT", "nat_p3_mat_wt25_mca": "NAT_P3_MAT −Ca",
        "nat_p3_wt25_pca": "NAT_P3", "nat_p3_wt25_mca": "NAT_P3 −Ca",
        "xs2_p2sock_p1tag_pca": "XS2", "xs2_p2sock_p1tag_mca": "XS2 −Ca",
        "xm3_p2sock_p3tag_pca": "XM3", "xm3_p2sock_p3tag_mca": "XM3 −Ca",
        "xm2_p1sock_p3tag_pca": "XM2", "xm2_p1sock_p3tag_mca": "XM2 −Ca",
        "xm1_p3sock_p1tag_pca": "XM1", "xm1_p3sock_p1tag_mca": "XM1 −Ca",
        "nat_p2_wt20_pca": "NAT_P2", "nat_p2_wt20_mca": "NAT_P2 −Ca",
        "nat_p2_mat_ms36_pca": "NAT_P2_MAT", "nat_p2_mat_ms36_mca": "NAT_P2_MAT −Ca",
        "nat_p1_wt20_mca": "NAT_P1 −Ca",
        "p2_scr3_pca": "P2_SCR3", "p2_rev_pca": "P2_REV", "p2_rev_pca_2": "P2_REV (run 2)",
        "p2_if2aa_pca": "P2_IF2AA",
    }
    if s in rep:
        return rep[s]
    return s.replace("_pca", "").upper()


def fig3(day1, out):
    rows = []
    for job in day1.jobs:
        at = load_atoms(day1.cif(job))
        conf = day1.summary(job)
        iptm = float(conf["chain_pair_iptm"][0][1])
        nhb = len(hbonds(at))
        cls, tagl = bridge_class(at)
        rows.append(dict(job=job, iptm=iptm, iptm_overall=float(conf["iptm"]), nhb=nhb, cls=cls,
                         tagl=[(l["chain"], l["comp"], l["seq"], l["atom"], round(l["d"], 2)) for l in tagl],
                         name=short_name(job)))
    fig, ax = plt.subplots(figsize=(11.0, 8.0))
    fig.subplots_adjust(left=0.08, right=0.97, top=0.88, bottom=0.17)
    for cls, st in CLASS_STYLE.items():
        rr = [r for r in rows if r["cls"] == cls]
        ax.scatter([r["iptm"] for r in rr], [r["nhb"] for r in rr], s=95 if cls != "noncanon" else 110,
                   c=st["color"], marker=st["marker"], edgecolors="white", linewidths=0.8,
                   label=f"{st['label']}  (n={len(rr)})", zorder=3, alpha=0.95)
    ax.set_xlabel("ipTM (socket–tag), top-ranked sample (model_0)", fontsize=11)
    ax.set_ylabel("Inter-chain backbone H-bonds (N···O ≤ 3.3 Å), model_0", fontsize=11)
    ax.set_xlim(0.18, 1.0)
    ax.set_ylim(-0.8, 14.6)
    ax.grid(True, color="#E6E6E6", lw=0.7, zorder=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=9.5)

    # annotations: hand-set offsets in points, checked visually afterwards
    offsets = {
        "NAT_P3_MAT": (-46, 22), "NAT_P3": (-8, -24), "XS2": (14, -16), "XM3": (16, -12),
        "XM2": (-16, 12), "NAT_P2": (14, 12), "P2_SCR3": (0, -20), "P2_REV": (14, 10),
        "P2_IF2AA": (-12, -16), "XM1": (12, 16),
    }
    fig.canvas.draw()
    texts = []
    for r in rows:
        if r["name"] in offsets:
            dx, dy = offsets[r["name"]]
            t = ax.annotate(r["name"], xy=(r["iptm"], r["nhb"]), xytext=(dx, dy), textcoords="offset points",
                            fontsize=9, fontweight="bold", color="#111111",
                            ha="left" if dx > 4 else ("right" if dx < -4 else "center"),
                            va="bottom" if dy > 4 else ("top" if dy < -4 else "center"),
                            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6, shrinkA=1, shrinkB=5),
                            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8), zorder=5)
            texts.append(t)
    leg = ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=2, frameon=False, fontsize=9.2,
                    handletextpad=0.5, columnspacing=1.8)
    ax.set_title("AF3 Day-1: ipTM vs inter-chain H-bonds, coloured by Ca²⁺ bridge class (29 jobs)",
                 fontsize=13, fontweight="bold", pad=12)
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", default="/workspace/conjecture170/folds_2026_12_28_10_42.zip")
    ap.add_argument("--ref", default="/workspace/conjecture170/3ZYP.cif")
    ap.add_argument("--outdir", default="/workspace/thale-jellyroll-conjecture-170/figures/day1")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    day1 = Day1(a.zip)
    r1 = fig1(day1, a.ref, os.path.join(a.outdir, "fig1_ca_coordination_vs_3zyp.png"))
    r2 = fig2(day1, os.path.join(a.outdir, "fig2_trp_exclusion_natp3_vs_xm3.png"))
    r3 = fig3(day1, os.path.join(a.outdir, "fig3_day1_summary_iptm_hbonds_ca.png"))
    print(json.dumps(dict(fig1=r1, fig2={k: (v if not isinstance(v, dict) else {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in v.items() if kk not in ("w20_c", "w6_c", "cav", "w_pair", "ss_pts")}) for k, v in r2.items()},
                          fig3=r3), indent=1, default=str))


if __name__ == "__main__":
    main()
