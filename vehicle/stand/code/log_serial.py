"""Laptop-side logger for the stand (pyserial).  One file per test-matrix run.
  python3 code/log_serial.py /dev/ttyACM0 data/2027-01-15_bench
Prompts for each run id from test_matrix.csv (or type any id, e.g. cal_z1), sends 'R <id>', sets the crank
frequency from the matrix ('F <hz>'; 0 for locked/static runs -- insert the lock pin yourself), waits for
spin-up, records dwell_s seconds, stops the drive, and writes <dir>/<id>.csv.  Ctrl-C aborts a run (drive stop)."""
import csv, os, sys, time, threading
import serial   # pip install pyserial
port, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
M = {r['id']: r for r in csv.DictReader([l for l in open(os.path.join(os.path.dirname(__file__), '..', 'test_matrix.csv')) if not l.startswith('#')])}
ser = serial.Serial(port, 921600, timeout=0.1)
def send(s): ser.write((s + '\n').encode())
while True:
    rid = input('\nrun id (blank = quit): ').strip()
    if not rid: break
    m = M.get(rid, {}); f = float(m.get('f_hz', 0) or 0) if float(m.get('amp_deg', 0) or 0) > 0 else 0.0
    dwell = float(m.get('dwell_s', 0) or input('dwell s: '))
    print(f"{rid}: {m.get('series','?')} config={m.get('config','?')} V={m.get('V_ms','?')} f={f} amp={m.get('amp_deg','?')} inc={m.get('incidence_deg','?')}  {m.get('notes','')}")
    input('set up (wind speed / lock pin / incidence), then Enter to start ...')
    lines = []; stop = threading.Event()
    def rd():
        buf = b''
        while not stop.is_set():
            buf += ser.read(4096)
            *ls, buf = buf.split(b'\n'); lines.extend(l.decode(errors='ignore') for l in ls)
    th = threading.Thread(target=rd, daemon=True); th.start()
    try:
        if f > 0:
            send(f'F {f}'); spin = f / 1.0 + 3.0; print(f'spin-up {spin:.0f} s'); time.sleep(spin)
        send(f'R {rid}'); t0 = time.time()
        while time.time() - t0 < dwell:
            time.sleep(0.5); print(f'\r{time.time() - t0:5.1f}/{dwell:.0f} s  rows {len(lines)}', end='')
        send(f'R {rid}_end')
    except KeyboardInterrupt:
        print('\naborted')
    finally:
        send('S'); time.sleep(0.3); stop.set(); th.join()
    # keep only rows between the run tags
    i0 = next((i for i, l in enumerate(lines) if l.startswith(f'#RUN {rid} ')), 0)
    i1 = next((i for i, l in enumerate(lines) if l.startswith(f'#RUN {rid}_end')), len(lines))
    open(os.path.join(out, rid + '.csv'), 'w').write('\n'.join(lines[i0:i1]) + '\n')
    print(f'\nwrote {rid}.csv ({i1 - i0} rows)')
