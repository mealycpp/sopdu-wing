"""Validate the generated project 3MFs without Bambu Studio:
 (1) package/XML/JSON parse, (2) structure vs real Bambu Studio 3MFs from the BambuStudio repo,
 (3) emulation of the importer rules in bbs_3mf.cpp and of the pause->layer snapping in
 ToolOrdering::assign_custom_gcodes, (4) config key/shape checks against PrintConfig.cpp,
 (5) geometry round-trip vs out/print/*.stl and channel state at the pause heights."""
import sys, os, re, json, glob, zipfile, bisect
import xml.etree.ElementTree as ET
import numpy as np, trimesh
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bbs_profiles import PRINT_VAR, FIL_VAR, PRN_VAR1, PRN_VAR2
STL_DIR = "/home/rscl/sopdu-wing/out/print"
SRC = sys.argv[1] if len(sys.argv) > 1 else "/tmp/bs/repo/src/libslic3r"
REF = "/home/rscl/sopdu-wing/improve/19_3mf/ref/examples"
NS = {"m": "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
P_NS = "{http://schemas.microsoft.com/3dmanufacturing/production/2015/06}"

def tag(t): return t.split("}")[-1]

def skeleton(xml_bytes):
    """Set of (path, attribute-name) pairs, ignoring repeated mesh rows."""
    root = ET.fromstring(xml_bytes); out = set()
    def walk(e, path):
        p = path + "/" + tag(e.tag)
        out.add((p, None))
        for a in e.attrib: out.add((p, a.split("}")[-1]))
        for c in e: walk(c, p)
    walk(root, ""); return out

from bbs_profiles import valid_config_keys, PROJECT_META
valid = valid_config_keys(os.path.join(SRC, "PrintConfig.cpp")) | PROJECT_META

refs = {os.path.basename(f): zipfile.ZipFile(f) for f in glob.glob(os.path.join(REF, "*.3mf"))}
ref_new = refs["auto_pa_line_single.3mf"]      # BambuStudio-02.00.02.01
ref_cg = refs["pa_pattern.3mf"]                # has Metadata/custom_gcode_per_layer.xml
results, ok_all = [], True

for f in sorted(glob.glob("/home/rscl/sopdu-wing/out/3mf/*.3mf")):
    r = {"file": os.path.basename(f)}; errs = []
    z = zipfile.ZipFile(f); assert z.testzip() is None
    names = set(z.namelist())
    # (1)+(2) structure
    for n in names:
        if n.endswith((".model", ".rels", ".xml", ".config")) and n != "Metadata/project_settings.config":
            ET.fromstring(z.read(n))
    r["missing_vs_ref"] = sorted((set(ref_new.namelist()) - names) - {n for n in ref_new.namelist() if n.endswith(".png")})
    r["extra_vs_ref"] = sorted(names - set(ref_new.namelist()))
    for n in ["3D/3dmodel.model", "Metadata/model_settings.config", "Metadata/slice_info.config",
              "[Content_Types].xml", "3D/_rels/3dmodel.model.rels"]:
        mine, ref = skeleton(z.read(n)), skeleton(ref_new.read(n))
        miss = sorted(x for x in ref - mine if "thumbnail" not in str(x).lower() and "Thumbnail" not in str(x))
        if miss: r.setdefault("attr_missing_vs_ref", {})[n] = [f"{p}@{a}" for p, a in miss]
    mine_cg, ref_cgs = skeleton(z.read("Metadata/custom_gcode_per_layer.xml")), skeleton(ref_cg.read("Metadata/custom_gcode_per_layer.xml"))
    r["custom_gcode_skeleton_missing_vs_ref"] = sorted(f"{p}@{a}" for p, a in ref_cgs - mine_cg)
    # (3) importer emulation
    root = ET.fromstring(z.read("3D/3dmodel.model"))
    app = [e.text for e in root.findall("m:metadata", NS) if e.get("name") == "Application"]
    if not (app and app[0].startswith("BambuStudio-")): errs.append("Application tag: config would NOT be loaded")
    r["application"] = app[0]
    cg = ET.fromstring(z.read("Metadata/custom_gcode_per_layer.xml"))
    assert cg.tag == "custom_gcodes_per_layer"
    pauses = []
    for plate in cg.findall("plate"):
        pid = int(plate.find("plate_info").get("id"))
        for L in plate.findall("layer"):
            a = L.attrib   # importer uses tree.get<> -> these must exist
            pauses.append(dict(plate=pid, top_z=float(a["top_z"]), type=int(a["type"]),
                               extruder=int(a["extruder"]), color=a["color"], extra=a["extra"]))
        mode = plate.find("mode").get("value")
    # rev D: custom G-code items (type 4 = CustomGCode::Custom); the two pause items must contain M400 U1
    if any(p["type"] != 4 for p in pauses): errs.append("type != 4 (CustomGCode::Custom)")
    pz = [p["top_z"] for p in pauses if "M400 U1" in p["extra"]]
    if pz != [0.6, 1.8]: errs.append(f"pause items at {pz}")
    tz = {p["top_z"]: p["extra"] for p in pauses}
    if "M109 S240" not in tz.get(0.6, "") or "M104 S228" not in tz.get(1.0, "") or "M109 S228" not in tz.get(1.8, ""):
        errs.append("240/228 C temperature items")
    for p in pauses:          # net-zero Z and E in every pause item
        zs = sum(float(m) for m in re.findall(r"G1 Z(-?[0-9.]+)", p["extra"]))
        es = sum(float(m) for m in re.findall(r"G1 E(-?[0-9.]+)", p["extra"]))
        if abs(zs) > 1e-9 or abs(es) > 1e-9: errs.append(f"pause item at {p['top_z']} not net-zero (Z {zs}, E {es})")
    if mode != "SingleExtruder": errs.append("mode")
    # (4) config
    cfg = json.loads(z.read("Metadata/project_settings.config"))
    unknown = sorted(set(cfg) - valid)
    if unknown: errs.append(f"unknown keys {unknown}")
    if not (len(cfg["filament_extruder_variant"]) == len(cfg["filament_self_index"]) >= len(cfg["filament_colour"]) == 1):
        errs.append("filament variant/self_index sizes")
    bad_shape = [k for k in (PRINT_VAR | FIL_VAR | PRN_VAR1) if isinstance(cfg.get(k), list) and len(cfg[k]) != 1]
    bad_shape += [k for k in PRN_VAR2 if isinstance(cfg.get(k), list) and len(cfg[k]) != 2]
    if bad_shape: errs.append(f"variant arrays not collapsed: {bad_shape}")
    dset = set(";".join(cfg["different_settings_to_system"]).split(";")) - {""}
    if dset - set(cfg): errs.append("diff key missing")
    r["n_config_keys"] = len(cfg); r["n_valid_keys_in_PrintConfig"] = len(valid)
    r["keys_left_to_defaults"] = len(valid - set(cfg))
    chk = {k: cfg[k] for k in ["machine_pause_gcode", "printer_model", "layer_height", "initial_layer_print_height",
                               "printable_area", "curr_bed_type", "wall_generator", "outer_wall_line_width",
                               "inner_wall_line_width", "sparse_infill_density", "nozzle_temperature",
                               "filament_max_volumetric_speed", "filament_type"]}
    if chk["machine_pause_gcode"] != "M400 U1": errs.append("pause gcode")
    r["config_spot_check"] = chk
    # layer stack emulation (uniform 0.2, first 0.2; no variable layer height in file)
    # (5) geometry
    obj = ET.fromstring(z.read("3D/Objects/object_1.model"))
    V = np.array([[float(v.get(c)) for c in "xyz"] for v in obj.iter(NS["m"].join("{}") + "vertex")])
    F = np.array([[int(t.get(c)) for c in ("v1", "v2", "v3")] for t in obj.iter(NS["m"].join("{}") + "triangle")])
    item = root.find("m:build/m:item", NS); T = [float(x) for x in item.get("transform").split()]
    V = V @ np.array(T[:9]).reshape(3, 3) + np.array(T[9:])
    mm = trimesh.Trimesh(V, F, process=False)
    stl = trimesh.load(os.path.join(STL_DIR, r["file"].split("_P1S")[0] + ".stl"))
    r["bounds_err_mm"] = float(np.abs(mm.bounds - stl.bounds).max())
    r["volume_mm3"] = [round(mm.volume, 2), round(stl.volume, 2)]
    r["watertight"] = mm.is_watertight
    if r["bounds_err_mm"] > 1e-4 or abs(mm.volume - stl.volume) > 1e-3 * stl.volume or not mm.is_watertight:
        errs.append("geometry mismatch")
    if mm.bounds[0][:2].min() < 0 or mm.bounds[1][:2].max() > 256 or abs(mm.bounds[0][2]) > 1e-6:
        errs.append("off bed")
    h = mm.bounds[1][2]
    layers = [round(0.2 * (i + 1), 4) for i in range(int(h / 0.2 + 1e-6))]
    if layers[-1] < h - 1e-6: layers.append(round(h, 4))
    snap = []
    for p in pauses:   # ToolOrdering::assign_custom_gcodes: nearest layer print_z
        k = bisect.bisect_right(layers, p["top_z"])
        cand = [i for i in (k - 1, k) if 0 <= i < len(layers)]
        i = min(cand, key=lambda j: (abs(layers[j] - p["top_z"]), -j))
        snap.append(dict(top_z=p["top_z"], layer_no=i + 1, layer_print_z=layers[i],
                         stops_after_z=round(layers[i - 1], 3)))
    r["pause_layers"] = snap
    if [s["stops_after_z"] for s in snap] != [0.4, 0.8, 1.6] or [s["layer_no"] for s in snap] != [3, 5, 9]:
        errs.append("pause layers wrong")
    # channel state: count enclosed holes (slots) in sections just below/above each pause
    def holes(zc):
        s = mm.section(plane_origin=[0, 0, zc], plane_normal=[0, 0, 1])
        from shapely.geometry import Polygon
        acc = None
        for loop in s.discrete:            # even-odd fill of all closed loops (no rtree needed)
            if len(loop) < 4: continue
            pg = Polygon(loop[:, :2]).buffer(0)
            acc = pg if acc is None else acc.symmetric_difference(pg)
        geoms = getattr(acc, "geoms", [acc])
        return sum(len(g.interiors) for g in geoms), round(acc.area, 1)
    r["section_area_mm2"] = {zc: holes(zc)[1] for zc in (0.3, 0.5, 1.5, 1.7, 1.9, 2.1)}
    zl = np.unique(np.round(mm.vertices[:, 2], 3)); r["z_levels_le_2.2"] = [float(x) for x in zl if x <= 2.2]
    for need in (0.4, 1.6, 2.0):
        if need not in r["z_levels_le_2.2"]: errs.append(f"no geometry boundary at Z {need}")
    r["errors"] = errs; ok_all &= not errs
    results.append(r)

json.dump(results, open("/home/rscl/sopdu-wing/out/3mf/validation.json", "w"), indent=1)
for r in results:
    print(r["file"], "OK" if not r["errors"] else r["errors"],
          "| pauses:", [(s["top_z"], s["layer_no"], s["stops_after_z"]) for s in r["pause_layers"]],
          "| z<=2.2:", r["z_levels_le_2.2"], "| area:", r["section_area_mm2"])
print("missing files vs real BS 02.00 3mf:", results[0]["missing_vs_ref"], "extra:", results[0]["extra_vs_ref"])
print("attr missing vs ref:", json.dumps(results[0].get("attr_missing_vs_ref", {}), indent=0))
print("custom gcode skeleton missing vs ref:", results[0]["custom_gcode_skeleton_missing_vs_ref"])
print("keys:", results[0]["n_config_keys"], "valid keys in PrintConfig:", results[0]["n_valid_keys_in_PrintConfig"],
      "left to FullPrintConfig defaults:", results[0]["keys_left_to_defaults"])
print("spot:", json.dumps(results[0]["config_spot_check"]))
print("ALL OK" if ok_all else "FAILURES")
