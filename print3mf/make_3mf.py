"""Build Bambu Studio project .3mf files for the SOPDU TPU feather panels (P1-P4, R and L), REV D,
P1S 0.4 + Textured PEI, TPU 95A process per out/PRINT_GUIDE.md.
Rev D (wing integrator, from improve/19_3mf): the two pauses are CUSTOM G-code items (CustomGCode::Custom,
type 4) carrying the red-team custom pause (20 #7: retract, lift 30, park over the purge chute behind the bed,
aux fan off, 170 C standby, M400 U1, reheat, prime + wipe, return; net extrusion 0) and the 15_fabric
first-layer-over-fabric temperature: 240 C after pause 1, back to 228 C at Z 1.0 (a third custom item).

Run:  python3 make_3mf.py [BambuStudio checkout at v02.08.02.61]
  The checkout is the one improve/19_3mf used (/tmp/bs/repo = git clone https://github.com/bambulab/BambuStudio
  at tag v02.08.02.61). If it is missing, the project config is taken from the resolved settings JSON saved
  next to this script (project_settings.resolved.json, written by the last run with a checkout).
Format follows BambuStudio v02.08.02.61 src/libslic3r/Format/bbs_3mf.cpp.
"""
import sys, os, json, uuid, zipfile, datetime, hashlib
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bbs_profiles import Profiles, collapse, valid_config_keys, PROJECT_META, PRINT_VAR, FIL_VAR, PRN_VAR1, PRN_VAR2

HERE = os.path.dirname(os.path.abspath(__file__))
STL_DIR = "/home/rscl/sopdu-wing/out/print"
OUT = "/home/rscl/sopdu-wing/out/3mf"
BS_ROOT = sys.argv[1] if len(sys.argv) > 1 else "/tmp/bs/repo"   # BambuStudio checkout at tag v02.08.02.61
PROFILES = os.path.join(BS_ROOT, "resources/profiles/BBL")
PRINTCONFIG = os.path.join(BS_ROOT, "src/libslic3r/PrintConfig.cpp")

APP_VERSION = "02.08.02.61"            # Bambu Studio public release whose profiles are resolved
PRINTER = "Bambu Lab P1S 0.4 nozzle"
PROCESS = "0.20mm Standard @BBL X1C"   # system process; its compatible_printers lists the P1S 0.4
FILAMENT = "Bambu TPU 95A HF @BBL P1S"
VARIANT = "Direct Drive Standard"      # stock P1S 0.4 hotend (nozzle_volume_type Standard)
COLOUR = "#2850E0"

# Pauses: Bambu Studio labels a layer by its top Z and inserts the pause before that layer.
# top_z 0.6 -> printer stops after the Z 0.4 surface (fabric); top_z 1.8 -> after Z 1.6 (rods).
PAUSES = [(0.6, "SOPDU pause 1: lay fabric (Z 0.4)"),
          (1.8, "SOPDU pause 2: drop rods (Z 1.6)")]
T_FABRIC, T_NORMAL = 240, 228          # 15_fabric: first layers over the fabric hotter / slower, fan off


def pause_gcode(msg, t_resume):
    """20 #7 custom pause: everything net-zero in Z and E relative to the slicer's state at the layer change."""
    return "\n".join([
        f"; ===== {msg} (SOPDU rev D custom pause) =====",
        "M400", "M83", "G1 E-1.2 F1800 ; retract", "G91", "G1 Z30 F900 ; lift 30 mm", "G90",
        "G1 X60 Y265 F12000 ; park over the purge chute, off the bed and the fabric",
        "M106 P2 S0 ; aux fan off (do not lift the fabric)", "M106 P1 S0",
        "M104 S170 ; standby while the bed is open", "M400 U1 ; PAUSE -> do the step, then Resume",
        f"M109 S{t_resume} ; reheat", "G1 E3.0 F200 ; prime into the chute", "G1 E-1.8 F1800",
        "G1 X100 F12000 ; wipe", "G1 X65 F12000", "G1 X100 F12000", "M400",
        "G91", "G1 Z-30 F900", "G90",
        f"; ===== end {msg} ====="])


CUSTOM = [(0.6, 4, pause_gcode(PAUSES[0][1], T_FABRIC) + "\nM106 S0 ; part fan off for the first layers over the fabric"),
          (1.0, 4, f"M104 S{T_NORMAL} ; 15_fabric: back to the normal TPU temperature from Z 1.0"),
          (1.8, 4, pause_gcode(PAUSES[1][1], T_NORMAL))]

# ---- PRINT_GUIDE.md section A step 2 -> Bambu Studio keys (only what differs from system) ----
PROCESS_OVR = {
    "layer_height": "0.2", "initial_layer_print_height": "0.2",      # same as system, kept explicit
    "outer_wall_line_width": "0.45", "inner_wall_line_width": "0.45",
    "wall_generator": "arachne",
    "wall_loops": "2", "top_shell_layers": "2", "bottom_shell_layers": "2",
    "top_shell_thickness": "0",          # else 1.0 mm min top thickness silently adds top layers
    "sparse_infill_density": "100%",
    "outer_wall_speed": ["30"], "inner_wall_speed": ["40"], "sparse_infill_speed": ["40"],
    "internal_solid_infill_speed": ["40"], "top_surface_speed": ["40"], "gap_infill_speed": ["40"],
    "initial_layer_speed": ["20"], "initial_layer_infill_speed": ["20"], "travel_speed": ["150"],
    "reduce_crossing_wall": "1",
    "brim_type": "no_brim",              # judgement call: brim would sit under the fabric tape margin
}
FILAMENT_OVR = {
    "filament_max_volumetric_speed": ["3.5"],
    "filament_retraction_speed": ["25"],      # guide 20-30 mm/s (TPU HF base = 10)
    "close_fan_the_first_x_layers": ["3"],
    "fan_min_speed": ["40"], "fan_max_speed": ["60"],
    "textured_plate_temp": ["40"], "textured_plate_temp_initial_layer": ["40"],
}
# Unchanged because the system values already sit inside the guide's window:
#   nozzle 230 C (225-230), retraction 0.8 mm (0.4-0.8), z_hop 0.4, wipe on, layer 0.20/0.20.

EXCLUDE = {"filament_dev_ams_drying_ams_limitations", "filament_dev_ams_drying_temperature",
           "filament_dev_ams_drying_time", "filament_dev_ams_drying_heat_distortion_temperature",
           "filament_dev_chamber_drying_bed_temperature", "filament_dev_chamber_drying_time",
           "filament_dev_drying_softening_temperature", "filament_dev_drying_cooling_temperature",
           "compatible_printers", "compatible_printers_condition", "compatible_prints",
           "compatible_prints_condition", "inherits"}


def norm(v):
    return v if isinstance(v, list) else str(v)


def build_project_config():
    if not os.path.isdir(PROFILES):         # fallback: no BambuStudio checkout -> saved resolved settings
        cfg = json.load(open(os.path.join(HERE, "project_settings.resolved.json")))
        for k, v in {**PROCESS_OVR, **FILAMENT_OVR}.items():
            cfg[k] = v
        print("BambuStudio checkout not found -> using project_settings.resolved.json")
        return cfg, [], [], ["(resolved json)"]
    P = Profiles(PROFILES)
    m = P.resolve("machine", PRINTER)
    p = P.resolve("process", PROCESS)
    f = P.resolve("filament", FILAMENT)
    assert PRINTER in p["compatible_printers"], "process not compatible with P1S 0.4"
    assert PRINTER in f["compatible_printers"], "filament not compatible with P1S 0.4"
    mv, pv, fv = (list(m["printer_extruder_variant"]), list(p["print_extruder_variant"]),
                  list(f["filament_extruder_variant"]))     # read before collapsing
    collapse(m, PRN_VAR2, mv, VARIANT, pair=True)
    collapse(m, PRN_VAR1, mv, VARIANT)
    collapse(p, PRINT_VAR, pv, VARIANT)
    collapse(f, FIL_VAR, fv, VARIANT)
    print_compat = p["compatible_printers"]
    fid = P.by[("filament", "Bambu TPU 95A HF @base")][0].get("filament_id", "")

    cfg = {}
    for src in (p, f, m):
        for k, v in src.items():
            if k not in EXCLUDE:
                cfg[k] = norm(v)
    for k, v in PROCESS_OVR.items():
        cfg[k] = v
    for k, v in FILAMENT_OVR.items():
        cfg[k] = v
    sys_vals = {**p, **f}
    diff_print = [k for k, v in PROCESS_OVR.items() if norm(sys_vals.get(k)) != v]
    diff_fil = [k for k, v in FILAMENT_OVR.items() if norm(sys_vals.get(k)) != v]
    cfg.update({
        "name": "project_settings", "from": "project", "version": APP_VERSION,
        "print_settings_id": PROCESS, "printer_settings_id": PRINTER,
        "filament_settings_id": [FILAMENT], "filament_ids": [fid],
        "filament_colour": [COLOUR], "default_filament_colour": [""],
        "filament_self_index": ["1"], "filament_map": ["1"],
        "filament_extruder_variant": [VARIANT], "print_extruder_variant": [VARIANT],
        "print_extruder_id": ["1"], "printer_extruder_variant": [VARIANT],
        "printer_extruder_id": ["1"], "nozzle_volume_type": ["Standard"],
        "print_compatible_printers": print_compat,
        "curr_bed_type": "Textured PEI Plate",
        "different_settings_to_system": [";".join(sorted(diff_print)), ";".join(sorted(diff_fil)), ""],
    })
    valid = valid_config_keys(PRINTCONFIG) | PROJECT_META
    dropped = sorted(k for k in cfg if k not in valid)   # legacy keys BS drops when loading profiles
    for k in dropped:
        del cfg[k]
    print("dropped keys not defined in PrintConfig.cpp:", dropped)
    used = sorted(os.path.relpath(x, PROFILES) for x in P.used_files)
    return dict(sorted(cfg.items())), diff_print, diff_fil, used


def fmt(x):
    return ("%.6f" % x).rstrip("0").rstrip(".") if abs(x) > 5e-7 else "0"


def object_model_xml(mesh, obj_uuid):
    v = "\n".join('     <vertex x="%s" y="%s" z="%s"/>' % (fmt(a), fmt(b), fmt(c)) for a, b, c in mesh.vertices)
    t = "\n".join('     <triangle v1="%d" v2="%d" v3="%d"/>' % tuple(f) for f in mesh.faces)
    return f'''<?xml version="1.0" encoding="UTF-8"?>
<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" requiredextensions="p">
 <metadata name="BambuStudio:3mfVersion">1</metadata>
 <resources>
  <object id="1" p:UUID="{obj_uuid}" type="model">
   <mesh>
    <vertices>
{v}
    </vertices>
    <triangles>
{t}
    </triangles>
   </mesh>
  </object>
 </resources>
 <build/>
</model>
'''


def make_one(stl, cfg_json, today):
    name = os.path.splitext(os.path.basename(stl))[0]
    mesh = trimesh.load(stl, process=True)
    assert mesh.is_watertight, stl
    lo, hi = mesh.bounds
    centre = (lo + hi) / 2.0
    local = mesh.copy()
    local.apply_translation(-centre)           # object-local mesh, centred like Bambu Studio does
    tx, ty, tz = centre                        # build item puts it back where the STL had it
    u = lambda: str(uuid.uuid4())
    title = f"SOPDU {name} TPU 95A 2-pause"
    main = f'''<?xml version="1.0" encoding="UTF-8"?>
<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" requiredextensions="p">
 <metadata name="Application">BambuStudio-{APP_VERSION}</metadata>
 <metadata name="BambuStudio:3mfVersion">1</metadata>
 <metadata name="Copyright"></metadata>
 <metadata name="CreationDate">{today}</metadata>
 <metadata name="Description">SOPDU wing rev D panel {name}. Custom pauses at slider 0.60 (fabric, Z 0.4; then 240 C) and 1.80 (rods, Z 1.6); 228 C from Z 1.0. See out/PRINT_GUIDE.md.</metadata>
 <metadata name="Designer"></metadata>
 <metadata name="DesignerCover"></metadata>
 <metadata name="DesignerUserId"></metadata>
 <metadata name="License"></metadata>
 <metadata name="ModificationDate">{today}</metadata>
 <metadata name="Origin"></metadata>
 <metadata name="Title">{title}</metadata>
 <resources>
  <object id="2" p:UUID="{u()}" type="model">
   <components>
    <component p:path="/3D/Objects/object_1.model" objectid="1" p:UUID="{u()}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>
   </components>
  </object>
 </resources>
 <build p:UUID="{u()}">
  <item objectid="2" p:UUID="{u()}" transform="1 0 0 0 1 0 0 0 1 {fmt(tx)} {fmt(ty)} {fmt(tz)}" printable="1"/>
 </build>
</model>
'''
    nf = len(local.faces)
    model_settings = f'''<?xml version="1.0" encoding="UTF-8"?>
<config>
  <object id="2">
    <metadata key="name" value="{name}"/>
    <metadata key="extruder" value="1"/>
    <metadata face_count="{nf}"/>
    <part id="1" subtype="normal_part">
      <metadata key="name" value="{name}.stl"/>
      <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>
      <metadata key="source_file" value="{name}.stl"/>
      <metadata key="source_object_id" value="0"/>
      <metadata key="source_volume_id" value="0"/>
      <metadata key="source_offset_x" value="{fmt(tx)}"/>
      <metadata key="source_offset_y" value="{fmt(ty)}"/>
      <metadata key="source_offset_z" value="{fmt(tz)}"/>
      <mesh_stat face_count="{nf}" edges_fixed="0" degenerate_facets="0" facets_removed="0" facets_reversed="0" backwards_edges="0"/>
    </part>
  </object>
  <plate>
    <metadata key="plater_id" value="1"/>
    <metadata key="plater_name" value="{name}"/>
    <metadata key="locked" value="false"/>
    <model_instance>
      <metadata key="object_id" value="2"/>
      <metadata key="instance_id" value="0"/>
      <metadata key="identify_id" value="100"/>
    </model_instance>
  </plate>
  <assemble>
   <assemble_item object_id="2" instance_id="0" transform="1 0 0 0 1 0 0 0 1 {fmt(tx)} {fmt(ty)} {fmt(tz)}" offset="0 0 0" />
  </assemble>
</config>
'''
    from xml.sax.saxutils import quoteattr
    layers = "\n".join(
        f'<layer top_z="{z}" type="{t}" extruder="1" color="" extra={quoteattr(g)} gcode={quoteattr(g)}/>'
        for z, t, g in CUSTOM)
    custom = f'''<?xml version="1.0" encoding="utf-8"?>
<custom_gcodes_per_layer>
<plate>
<plate_info id="1"/>
{layers}
<mode value="SingleExtruder"/>
</plate>
</custom_gcodes_per_layer>
'''
    content_types = '''<?xml version="1.0" encoding="UTF-8"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
 <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
 <Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/>
 <Default Extension="png" ContentType="image/png"/>
 <Default Extension="gcode" ContentType="text/x.gcode"/>
</Types>
'''
    rels = '''<?xml version="1.0" encoding="UTF-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
 <Relationship Target="/3D/3dmodel.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>
</Relationships>
'''
    model_rels = '''<?xml version="1.0" encoding="UTF-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
 <Relationship Target="/3D/Objects/object_1.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>
</Relationships>
'''
    slice_info = f'''<?xml version="1.0" encoding="UTF-8"?>
<config>
  <header>
    <header_item key="X-BBL-Client-Type" value="slicer"/>
    <header_item key="X-BBL-Client-Version" value="{APP_VERSION}"/>
  </header>
</config>
'''
    path = os.path.join(OUT, f"{name}_P1S_TPU95A_2pause_revD.3mf")
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", content_types)
        z.writestr("_rels/.rels", rels)
        z.writestr("3D/3dmodel.model", main)
        z.writestr("3D/_rels/3dmodel.model.rels", model_rels)
        z.writestr("3D/Objects/object_1.model", object_model_xml(local, u()))
        z.writestr("Metadata/project_settings.config", cfg_json)
        z.writestr("Metadata/model_settings.config", model_settings)
        z.writestr("Metadata/custom_gcode_per_layer.xml", custom)
        z.writestr("Metadata/slice_info.config", slice_info)
    return path


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    cfg, dp, df, used = build_project_config()
    cfg_json = json.dumps(cfg, indent=4, ensure_ascii=False) + "\n"
    if used != ["(resolved json)"]:
        open(os.path.join(HERE, "project_settings.resolved.json"), "w").write(cfg_json)
    json.dump({"bambu_studio_tag": "v" + APP_VERSION, "printer": PRINTER, "process": PROCESS,
               "filament": FILAMENT, "variant": VARIANT, "profile_files_resolved": used,
               "different_settings_print": dp, "different_settings_filament": df,
               "pauses_top_z": [z for z, _ in PAUSES],
               "custom_gcode_items": [dict(top_z=z, type=t, gcode=g) for z, t, g in CUSTOM]},
              open(os.path.join(OUT, "build_manifest.json"), "w"), indent=2)
    today = datetime.date.today().isoformat()
    for side in ("R", "L"):
        for i in range(1, 5):
            p = make_one(os.path.join(STL_DIR, f"P{i}_{side}.stl"), cfg_json, today)
            print(os.path.basename(p), os.path.getsize(p))
    print("print diffs:", dp)
    print("filament diffs:", df)
