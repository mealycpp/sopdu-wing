/* SOPDU thrust/lift stand logger + crank drive -- Raspberry Pi Pico (RP2040), Arduino-Pico core
 * (earlephilhower/arduino-pico, board "Raspberry Pi Pico").  No external libraries.
 *
 * core 0: sensors + USB-serial log.  core 1: encoder ISRs + 1 kHz phase-locked crank drive.
 *
 * Log rows (CSV, one per event; t_us = micros() on core 0 at data-ready, 32-bit, wraps after 71 min):
 *   T,t_us,raw,enc          thrust-cell HX711 sample (80 SPS), crank encoder count at that instant
 *   L,t_us,raw,enc          lift-cell HX711 sample (80 SPS)
 *   E,t_us,mV,mA            INA260 bus voltage / current on the motor-driver supply (100 Hz)
 *   A,t_us,dp_Pa,degC       MS4525DO pitot differential pressure (50 Hz; absent -> no rows)
 *   X,t_us,enc              crank index (hall) edge, encoder count at the edge
 *   M,t_us,f_set,duty_pm    drive state (10 Hz)
 *   #...                    comments / run tags / command echoes
 * Commands (newline-terminated):
 *   R <id>      start-of-run tag (prints "#RUN <id>")      F <hz>   crank frequency set-point (0 = stop, ramps 1 Hz/s)
 *   S           stop drive (coast)                           B        brake (both MD10C outputs low = short brake)
 *   G kp kd ki  loop gains (V/rad, V/(rad/s), V/(rad s))     I <A>    software current limit (default 10)
 *   D <dir>     drive direction 0/1                          Q        print config
 * The HX711 boards must be set to 80 SPS (Adafruit #5974: RATE switch to "H").
 */
#include <Arduino.h>
#include <Wire.h>

// ---------------- pins ----------------
const int T_DOUT = 2, T_SCK = 3;      // thrust-cell HX711
const int L_DOUT = 4, L_SCK = 5;      // lift-cell HX711
const int ENC_A = 10, ENC_B = 11;     // goBILDA 5203 encoder (3.3 V supply)
const int HALL = 12;                  // crank index, open-drain hall, INPUT_PULLUP
const int PWM_PIN = 14, DIR_PIN = 15; // Cytron MD10C, sign-magnitude
const int I2C_SDA = 0, I2C_SCL = 1;   // Wire on GP0/GP1 (INA260 0x40, MS4525DO 0x28 via level shifter)

// ---------------- drive model (goBILDA 5203 19.2:1, 12 V: 312 rpm, 9.2 A stall) ----------------
const float CPR = 537.7f;             // encoder counts per output rev (goBILDA spec, 4x decoded)
const float KE = 12.0f / (312.0f / 60.0f * 2.0f * PI);   // V per rad/s at the output
const float RA = 12.0f / 9.2f;        // ohm
volatile float kp = 44.0f, kd = 0.94f, ki = 415.0f;       // ~15 Hz loop for J_eff 1e-3 kg m2 (code/drive_sim.py); tune with G
volatile float iLimit = 10.0f, fSet = 0.0f;
volatile int driveDir = 0;
volatile int32_t encCount = 0;
volatile uint32_t idxT = 0; volatile int32_t idxEnc = 0; volatile bool idxNew = false;
volatile int dutyPm = 0;              // per-mille, signed
volatile float vSupply = 24.0f;       // updated from INA260

// ---------------- encoder (core 1) ----------------
volatile uint8_t encState = 0;
const int8_t QTAB[16] = {0, -1, 1, 0, 1, 0, 0, -1, -1, 0, 0, 1, 0, 1, -1, 0};
void encISR() {
  encState = ((encState << 2) | (digitalRead(ENC_A) << 1) | digitalRead(ENC_B)) & 0x0F;
  encCount += QTAB[encState];
}
void hallISR() { idxT = micros(); idxEnc = encCount; idxNew = true; }

void setup1() {
  pinMode(ENC_A, INPUT_PULLUP); pinMode(ENC_B, INPUT_PULLUP); pinMode(HALL, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(ENC_A), encISR, CHANGE);
  attachInterrupt(digitalPinToInterrupt(ENC_B), encISR, CHANGE);
  attachInterrupt(digitalPinToInterrupt(HALL), hallISR, FALLING);
  pinMode(DIR_PIN, OUTPUT);
  analogWriteFreq(20000); analogWriteRange(1000); analogWrite(PWM_PIN, 0);
}

// 1 kHz phase-locked loop: theta_ref ramps at 2 pi f; PID on the encoder angle error.
void loop1() {
  static uint32_t tNext = micros();
  static float thRef = 0, fNow = 0, integ = 0, wF = 0, thPrev = 0;
  static bool init = false;
  if ((int32_t)(micros() - tNext) < 0) return;
  tNext += 1000;
  const float dt = 1e-3f;
  float th = (driveDir ? -1 : 1) * encCount * 2.0f * PI / CPR;
  if (!init) { thRef = th; thPrev = th; init = true; }
  wF += ((th - thPrev) / dt - wF) * 0.3f; thPrev = th;
  float fT = fSet;                                    // ramp 1 Hz/s
  fNow += constrain(fT - fNow, -1.0f * dt, 1.0f * dt);
  if (fT <= 0 && fNow <= 0.02f) {                      // stopped: coast, keep reference on the shaft
    fNow = 0; thRef = th; integ = 0; analogWrite(PWM_PIN, 0); dutyPm = 0; return;
  }
  float wRef = 2.0f * PI * fNow;
  thRef += wRef * dt;
  float e = thRef - th;
  if (e > 1.0f) { thRef = th + 1.0f; e = 1.0f; }       // never wind up more than 1 rad (stall / jam)
  if (e < -1.0f) { thRef = th - 1.0f; e = -1.0f; }
  integ = constrain(integ + e * dt, -0.5f, 0.5f);
  const float Kp = kp, Kd = kd, Ki = ki;
  float V = KE * wRef + Kp * e + Kd * (wRef - wF) + Ki * integ;
  // software current limit from the motor model: |V - KE w| <= R I
  const float il = iLimit, vb = KE * wF, vmax = vb + RA * il, vmin = vb - RA * il;
  V = constrain(V, vmin, vmax);
  const float vs = fmaxf((float)vSupply, 6.0f);
  V = constrain(V, 0.0f, vs);                           // one direction only (no regeneration through the driver)
  int d = (int)(1000.0f * V / vs);
  digitalWrite(DIR_PIN, driveDir);
  analogWrite(PWM_PIN, d); dutyPm = d;
}

// ---------------- HX711 (core 0) ----------------
long hxRead(int dout, int sck) {                       // 24 bits + 1 pulse -> channel A, gain 128
  long v = 0;
  noInterrupts();
  for (int i = 0; i < 24; i++) {
    digitalWrite(sck, HIGH); delayMicroseconds(1);
    v = (v << 1) | digitalRead(dout);
    digitalWrite(sck, LOW); delayMicroseconds(1);
  }
  digitalWrite(sck, HIGH); delayMicroseconds(1); digitalWrite(sck, LOW);
  interrupts();
  if (v & 0x800000) v |= ~0xFFFFFFL;                   // sign-extend
  return v;
}

// ---------------- I2C sensors ----------------
bool haveINA = false, havePitot = false;
uint16_t rd16(uint8_t a, uint8_t r) {
  Wire.beginTransmission(a); Wire.write(r); Wire.endTransmission(false);
  Wire.requestFrom(a, (uint8_t)2); uint16_t v = Wire.read() << 8; v |= Wire.read(); return v;
}
void wr16(uint8_t a, uint8_t r, uint16_t v) { Wire.beginTransmission(a); Wire.write(r); Wire.write(v >> 8); Wire.write(v & 0xFF); Wire.endTransmission(); }
bool probe(uint8_t a) { Wire.beginTransmission(a); return Wire.endTransmission() == 0; }

String cmd;
void handle(String c) {
  c.trim(); if (!c.length()) return;
  char k = toupper(c[0]); String a = c.substring(1); a.trim();
  Serial.print("#CMD "); Serial.println(c);
  if (k == 'R') { Serial.print("#RUN "); Serial.print(a); Serial.print(" t_us="); Serial.println(micros()); }
  else if (k == 'F') fSet = constrain(a.toFloat(), 0.0f, 6.0f);
  else if (k == 'S') fSet = 0;
  else if (k == 'B') { fSet = 0; delay(5); analogWrite(PWM_PIN, 0); }
  else if (k == 'I') iLimit = constrain(a.toFloat(), 0.5f, 12.0f);
  else if (k == 'D') driveDir = a.toInt() ? 1 : 0;
  else if (k == 'G') { float p, d, i; if (sscanf(a.c_str(), "%f %f %f", &p, &d, &i) == 3) { kp = p; kd = d; ki = i; } }
  else if (k == 'Q') { Serial.printf("#CFG CPR=%.1f kp=%.3f kd=%.3f ki=%.3f Ilim=%.1f dir=%d INA=%d pitot=%d\n", CPR, (float)kp, (float)kd, (float)ki, (float)iLimit, (int)driveDir, haveINA, havePitot); }
}

void setup() {
  Serial.begin(921600);
  pinMode(T_DOUT, INPUT); pinMode(L_DOUT, INPUT); pinMode(T_SCK, OUTPUT); pinMode(L_SCK, OUTPUT);
  digitalWrite(T_SCK, LOW); digitalWrite(L_SCK, LOW);
  Wire.setSDA(I2C_SDA); Wire.setSCL(I2C_SCL); Wire.setClock(400000); Wire.begin();
  haveINA = probe(0x40); havePitot = probe(0x28);
  if (haveINA) wr16(0x40, 0x00, 0x6127);               // INA260: 1 avg, 1.1 ms V and I, continuous (datasheet default)
  delay(200);
  Serial.println("#SOPDU stand logger v1  rows: T/L (HX711 raw), E (mV,mA), A (Pa,degC), X (index), M (drive)");
  handle("Q");
}

void loop() {
  uint32_t now = micros();
  static uint32_t tE = 0, tA = 0, tM = 0;
  if (digitalRead(T_DOUT) == LOW) { uint32_t t = micros(); int32_t e = encCount; long v = hxRead(T_DOUT, T_SCK); Serial.printf("T,%lu,%ld,%ld\n", t, v, (long)e); }
  if (digitalRead(L_DOUT) == LOW) { uint32_t t = micros(); int32_t e = encCount; long v = hxRead(L_DOUT, L_SCK); Serial.printf("L,%lu,%ld,%ld\n", t, v, (long)e); }
  if (idxNew) { idxNew = false; Serial.printf("X,%lu,%ld\n", (unsigned long)idxT, (long)idxEnc); }
  if (haveINA && now - tE >= 10000) {
    tE = now;
    int16_t ic = (int16_t)rd16(0x40, 0x01); uint16_t vc = rd16(0x40, 0x02);
    long mA = (long)ic * 125 / 100, mV = (long)vc * 125 / 100;   // 1.25 mA, 1.25 mV per LSB
    vSupply = mV * 1e-3f;
    Serial.printf("E,%lu,%ld,%ld\n", now, mV, mA);
  }
  if (havePitot && now - tA >= 20000) {
    tA = now;
    Wire.requestFrom((uint8_t)0x28, (uint8_t)4);
    if (Wire.available() == 4) {
      uint8_t b0 = Wire.read(), b1 = Wire.read(), b2 = Wire.read(), b3 = Wire.read();
      if ((b0 >> 6) == 0) {                                          // status 0 = fresh data
        uint16_t pc = ((b0 & 0x3F) << 8) | b1, tc = ((uint16_t)b2 << 3) | (b3 >> 5);
        float psi = ((float)pc - 0.1f * 16383.0f) * 2.0f / (0.8f * 16383.0f) - 1.0f;   // 4525DO type A, +-1 psi
        float degC = tc * 200.0f / 2047.0f - 50.0f;
        Serial.printf("A,%lu,%.2f,%.1f\n", now, psi * 6894.757f, degC);
      }
    }
  }
  if (now - tM >= 100000) { tM = now; Serial.printf("M,%lu,%.3f,%d\n", now, (float)fSet, (int)dutyPm); }
  while (Serial.available()) { char c = Serial.read(); if (c == '\n' || c == '\r') { handle(cmd); cmd = ""; } else cmd += c; }
}
