"""Resolve Bambu Studio system profiles (inherits + include) and collapse per-variant
arrays to one extruder variant, the way Bambu Studio writes Metadata/project_settings.config.

Source of the rules (BambuStudio tag v02.08.02.61):
  - resources/profiles/BBL/{machine,process,filament}/*.json : "inherits", "include" chains
  - src/libslic3r/PrintConfig.cpp : print_options_with_variant, filament_options_with_variant,
    printer_options_with_variant_1 (one value per variant), printer_options_with_variant_2
    (machine limits: [normal, silent] pair per variant)
"""
import json, os, glob, copy

META = {"type", "name", "inherits", "include", "from", "instantiation", "setting_id",
        "description", "filament_id", "renamed_from"}

PRINT_VAR = {
    "initial_layer_speed", "initial_layer_infill_speed", "outer_wall_speed", "inner_wall_speed",
    "small_perimeter_speed", "small_perimeter_threshold", "sparse_infill_speed",
    "internal_solid_infill_speed", "vertical_shell_speed", "top_surface_speed",
    "enable_overhang_speed", "overhang_1_4_speed", "overhang_2_4_speed", "overhang_3_4_speed",
    "overhang_4_4_speed", "overhang_totally_speed", "enable_height_slowdown",
    "slowdown_start_height", "slowdown_start_speed", "slowdown_start_acc", "slowdown_end_height",
    "slowdown_end_speed", "slowdown_end_acc", "bridge_speed", "gap_infill_speed", "support_speed",
    "support_interface_speed", "travel_speed", "travel_speed_z", "default_acceleration",
    "travel_acceleration", "travel_short_distance_acceleration", "initial_layer_travel_acceleration",
    "initial_layer_acceleration", "outer_wall_acceleration", "inner_wall_acceleration",
    "sparse_infill_acceleration", "top_surface_acceleration", "print_extruder_id",
    "print_extruder_variant", "top_solid_infill_flow_ratio"}
FIL_VAR = {
    "filament_flow_ratio", "filament_max_volumetric_speed", "filament_ramming_volumetric_speed",
    "filament_pre_cooling_temperature", "filament_ramming_travel_time",
    "filament_ramming_volumetric_speed_nc", "filament_pre_cooling_temperature_nc",
    "filament_ramming_travel_time_nc", "filament_extruder_variant", "filament_retraction_length",
    "filament_retract_length_nc", "filament_z_hop", "filament_z_hop_types",
    "filament_retract_restart_extra", "filament_retraction_speed", "filament_deretraction_speed",
    "filament_retraction_minimum_travel", "filament_retract_when_changing_layer", "filament_wipe",
    "filament_wipe_distance", "filament_retract_before_wipe", "filament_long_retractions_when_cut",
    "filament_retraction_distances_when_cut", "long_retractions_when_ec",
    "retraction_distances_when_ec", "nozzle_temperature_initial_layer", "nozzle_temperature",
    "filament_flush_volumetric_speed", "filament_flush_temp", "filament_flush_temp_fast",
    "filament_enable_overhang_speed", "filament_bridge_speed", "filament_overhang_1_4_speed",
    "filament_overhang_2_4_speed", "filament_overhang_3_4_speed", "filament_overhang_4_4_speed",
    "filament_overhang_totally_speed", "override_process_overhang_speed",
    "volumetric_speed_coefficients", "filament_adaptive_volumetric_speed",
    "filament_preheat_temperature_delta", "filament_cooling_before_tower", "slow_down_min_speed"}
PRN_VAR1 = {
    "nozzle_volume", "retraction_length", "z_hop", "retract_lift_above", "retract_lift_below",
    "z_hop_types", "retraction_speed", "deretraction_speed", "retraction_minimum_travel",
    "retract_when_changing_layer", "wipe", "wipe_distance", "retract_before_wipe",
    "retract_length_toolchange", "retract_restart_extra", "retract_restart_extra_toolchange",
    "long_retractions_when_cut", "retraction_distances_when_cut", "nozzle_type",
    "printer_extruder_id", "printer_extruder_variant", "hotend_cooling_rate",
    "hotend_heating_rate", "nozzle_flush_dataset"}
PRN_VAR2 = {"machine_max_" + a for a in (
    "acceleration_x", "acceleration_y", "acceleration_z", "acceleration_e",
    "acceleration_extruding", "acceleration_retracting", "acceleration_travel",
    "speed_x", "speed_y", "speed_z", "speed_e", "jerk_x", "jerk_y", "jerk_z", "jerk_e")}


class Profiles:
    def __init__(self, root):
        self.by = {}
        for sub in ("machine", "process", "filament"):
            for f in glob.glob(os.path.join(root, sub, "*.json")):
                d = json.load(open(f))
                if "name" not in d:
                    continue
                self.by[(sub, d["name"])] = (d, f)
        self.used_files = set()

    def resolve(self, sub, name):
        d, f = self.by[(sub, name)]
        self.used_files.add(f)
        out = {}
        if d.get("inherits"):
            out.update(self.resolve(sub, d["inherits"]))
        for inc in d.get("include", []) or []:
            # Bambu Studio applies only the include keys that differ from the default preset
            # (PresetBundle.cpp: include_config.diff(default)); all-"nil" values are the default
            # for nullable overrides, so they do not override the parent.
            out.update({k: v for k, v in self.resolve(sub, inc).items()
                        if not (isinstance(v, list) and v and all(x == "nil" for x in v))})
        out.update({k: copy.deepcopy(v) for k, v in d.items() if k not in META})
        return out


def collapse(cfg, varkeys, variant_list, want, pair=False):
    """Keep only the entries of `want` variant for keys in varkeys (as Bambu Studio does for a
    single-extruder project)."""
    if not variant_list or want not in variant_list:
        return cfg
    i, n = variant_list.index(want), len(variant_list)
    for k in varkeys:
        v = cfg.get(k)
        if not isinstance(v, list):
            continue
        if pair and len(v) == 2 * n:
            cfg[k] = v[2 * i:2 * i + 2]
        elif not pair and len(v) == n and n > 1:
            cfg[k] = [v[i]]
    return cfg


def valid_config_keys(printconfig_cpp):
    """Every option key Bambu Studio defines (PrintConfig.cpp add()/add_nullable() plus the keys
    generated from filament_extruder_override_keys / filament_overhang_override_keys loops)."""
    import re
    pc = open(printconfig_cpp).read()
    keys = set(re.findall(r'\badd(?:_nullable)?\("([A-Za-z0-9_]+)"', pc))
    for lst in ("filament_extruder_override_keys", "filament_overhang_override_keys"):
        m = re.search(lst + r" = \{(.*?)\};", pc, re.S)
        if m:
            keys |= set(re.findall(r'"([a-z0-9_]+)"', m.group(1)))
    keys |= PRN_VAR2
    return keys


PROJECT_META = {"name", "from", "version", "print_settings_id", "printer_settings_id",
                "filament_settings_id", "different_settings_to_system", "print_compatible_printers"}
