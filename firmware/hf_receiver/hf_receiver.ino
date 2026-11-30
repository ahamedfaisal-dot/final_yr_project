// Glyph C6: receive HF event lines from the Raspberry Pi over USB.
// Line format:
//   $HF,seq,event,freq_kHz,drop_dB,faded,tracked,noise_dB,bursts,
//       iono_err,flat_err,quality*CRC        (one line; -1 = not computed)
// Arduino IDE: select your ESP32-C6 board and set "USB CDC On Boot: Enabled".
// Close the Arduino Serial Monitor before running the Pi program:
// only one program can use the port at a time.

struct HfEvent {
  uint32_t seq;
  char event[14];
  float freqKhz, dropDb, noiseDb, ionoErr, flatErr;
  int faded, tracked, bursts;
  char quality[10];
};

HfEvent latest;
char line[160];
size_t used = 0;

// CRC-16/CCITT-FALSE, same as the Pi program.
uint16_t crc16(const char *p, size_t n) {
  uint16_t crc = 0xFFFF;
  while (n--) {
    crc ^= (uint16_t)(uint8_t)*p++ << 8;
    for (int i = 0; i < 8; i++)
      crc = (crc & 0x8000) ? (crc << 1) ^ 0x1021 : (crc << 1);
  }
  return crc;
}

bool parseLine(char *s, HfEvent &e) {
  if (s[0] != '$') return false;
  char *star = strrchr(s, '*');
  if (!star || strlen(star + 1) != 4) return false;
  if (crc16(s + 1, star - s - 1) != (uint16_t)strtoul(star + 1, nullptr, 16)) return false;
  *star = '\0';
  unsigned long seq;
  int n = sscanf(s + 1, "HF,%lu,%13[^,],%f,%f,%d,%d,%f,%d,%f,%f,%9s",
                 &seq, e.event, &e.freqKhz, &e.dropDb, &e.faded,
                 &e.tracked, &e.noiseDb, &e.bursts, &e.ionoErr, &e.flatErr,
                 e.quality);
  e.seq = seq;
  return n == 11;
}

// Put your LoRa / display code here. `latest` holds the newest valid event.
// Check latest.quality: "SIM" means test data, not a real detection.
void onEvent(const HfEvent &e) {
}

void setup() {
  Serial.begin(115200);
}

void loop() {
  while (Serial.available()) {
    char c = Serial.read();
    if (c == '\n') {
      line[used] = '\0';
      HfEvent e;
      if (parseLine(line, e)) {
        latest = e;
        onEvent(latest);
        Serial.printf("ACK,%lu,%s\n", (unsigned long)e.seq, e.event);
      } else {
        Serial.println("BAD");
      }
      used = 0;
    } else if (c != '\r') {
      if (used < sizeof(line) - 1) line[used++] = c;
      else used = 0;  // too long: discard
    }
  }
}
