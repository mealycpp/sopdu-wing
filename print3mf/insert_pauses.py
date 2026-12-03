"""FALLBACK ONLY - use if Bambu Studio's preview does NOT show the two pause markers.

Inserts "; PAUSE_PRINTING" + "M400 U1" (the P1S machine_pause_gcode) at the start of the layers
whose top Z is 0.6 and 1.8, i.e. right after Bambu Studio's layer header
    ; CHANGE_LAYER
    ; Z_HEIGHT: 0.6
    ; LAYER_HEIGHT: 0.2
(header format from BambuStudio src/libslic3r/GCode.cpp GCode::change_layer, tag strings from
GCode/GCodeProcessor.cpp). Works on a plain .gcode or on an exported "plate sliced file"
.gcode.3mf (rewrites Metadata/plate_N.gcode and its .md5).

    python3 insert_pauses.py P1_R.gcode.3mf            -> P1_R.paused.gcode.3mf
    python3 insert_pauses.py P1_R.gcode --z 0.6 1.8    -> P1_R.paused.gcode
"""
import sys, re, hashlib, zipfile, argparse

PAUSE = "; PAUSE_PRINTING\nM400 U1\n"


def patch(text, zs):
    lines = text.splitlines(keepends=True)
    out, done, i = [], set(), 0
    while i < len(lines):
        out.append(lines[i])
        m = re.match(r";\s*Z_HEIGHT:\s*([0-9.]+)", lines[i])
        if m:
            z = round(float(m.group(1)), 3)
            if z in zs and z not in done:
                # copy the LAYER_HEIGHT line if it follows, then the pause
                if i + 1 < len(lines) and "LAYER_HEIGHT" in lines[i + 1]:
                    i += 1
                    out.append(lines[i])
                # skip if Bambu Studio already put a pause in this layer header
                nxt = "".join(lines[i + 1:i + 40])
                if "M400 U1" not in nxt.split("; FEATURE")[0]:
                    out.append(PAUSE)
                done.add(z)
        i += 1
    missing = set(zs) - done
    if missing:
        raise SystemExit(f"no layer header found for Z {sorted(missing)} - check layer height is 0.2")
    return "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("src")
    ap.add_argument("--z", nargs="+", type=float, default=[0.6, 1.8])
    a = ap.parse_args()
    zs = {round(z, 3) for z in a.z}
    if a.src.endswith(".gcode.3mf"):
        dst = a.src[:-len(".gcode.3mf")] + ".paused.gcode.3mf"
        zin = zipfile.ZipFile(a.src)
        with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as zout:
            patched = {}
            for n in zin.namelist():
                if re.fullmatch(r"Metadata/plate_\d+\.gcode", n):
                    patched[n] = patch(zin.read(n).decode("utf-8"), zs).encode("utf-8")
            for n in zin.namelist():
                if n in patched:
                    zout.writestr(n, patched[n])
                elif n.endswith(".gcode.md5") and n[:-4] in patched:
                    zout.writestr(n, hashlib.md5(patched[n[:-4]]).hexdigest().upper())
                else:
                    zout.writestr(zin.getinfo(n), zin.read(n))
    else:
        dst = re.sub(r"\.gcode$", "", a.src) + ".paused.gcode"
        open(dst, "w").write(patch(open(a.src).read(), zs))
    print("wrote", dst)


if __name__ == "__main__":
    main()
