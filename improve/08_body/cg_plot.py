import json, numpy as np, matplotlib, trimesh
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import gen_body as G, wingxf as WX
d = json.load(open("mass_cg.json"))
fig, ax = plt.subplots(figsize=(13, 5), dpi=140)
xs = np.linspace(G.X_NOSE, G.X_TAIL1, 300); P = [G.sec_params(x) for x in xs]
ax.fill_between(xs, [p[3] - p[2] for p in P], [p[3] + p[1] for p in P], color="#d9c7a8", label="body outline")
ax.plot([G.SOCK_X0, 380], [G.BOOM_Z] * 2, "k-", lw=3, label="tail boom 6/4")
rc = WX.wing_to_body(np.array([[0, -3.1, 4.4], [0, 210, 0.4]]), 0, 1)
ax.plot(rc[:, 0], rc[:, 2], color="#777", lw=2, label="wing root chord (6 deg)")
for n, m, c, src in d["table_650_fwd"]:
    if "Wing" in n and c[1] < 0: continue
    ax.scatter(c[0], c[2], s=6 * m, alpha=0.5, color="#2e86c1" if "ASSUMED" not in src else "#e67e22", edgecolor="k", lw=0.4)
    ax.annotate(n.split("(")[0][:22], (c[0], c[2]), fontsize=6, xytext=(3, 3), textcoords="offset points")
ac = d["aero"]["ac_body"]; le = d["aero"]["le_mac_body_x"]; mac = d["aero"]["MAC"]
ax.plot([le, le + mac * G.ci], [-60, -60], "g-", lw=4); ax.text(le, -66, f"MAC {mac:.0f} mm (LE x {le:.1f})", fontsize=8, color="g")
ax.axvline(ac[0], color="g", ls="--"); ax.text(ac[0] + 1, 30, f"wing AC (25% MAC) x={ac[0]:.1f}", color="g", fontsize=8, rotation=90, va="top")
npx = d["neutral_point_assumed_tail"]["x"]
ax.axvline(npx, color="purple", ls=":"); ax.text(npx + 1, 30, f"NP (assumed tail) x={npx:.0f}", color="purple", fontsize=8, rotation=90, va="top")
for lab, c in d["cases"].items():
    ax.plot(c["cg"][0], c["cg"][2], "r+", ms=14, mew=2)
cs = d["cases"]
ax.text(-190, 35, "CG (+): " + "; ".join(f"{k}: x={v['cg'][0]:.1f} ({v['cg_pct_mac']:.1f}% MAC)" for k, v in cs.items()), fontsize=8, color="r")
ax.set_xlim(-210, 400); ax.set_ylim(-75, 45); ax.set_aspect("equal"); ax.set_xlabel("x aft from spar line [mm]"); ax.set_ylabel("z [mm]")
ax.legend(loc="lower right", fontsize=7); ax.grid(alpha=0.3)
ax.set_title("SOPDU mass/CG side view (bubble area ~ mass; orange = assumed tail)", fontsize=10)
fig.tight_layout(); fig.savefig("cg_diagram.png")
