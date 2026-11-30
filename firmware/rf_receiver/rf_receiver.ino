// Glyph C6 receiver for the Raspberry Pi RF environment scanner (over USB).
//
//   $RF,seq,freq_kHz,width_kHz,snr_dB,seen_pct,origin,change*CRC
//   $RFFAM,seq,centre_kHz,spacing_Hz,members,strongest_kHz,snr_dB,source*CRC
//   $RFSUM,seq,total,self,clock,nolink,unsure,new,gone,quality*CRC
//
// For every line it answers with ONE line: "ACK,seq  decoded text", or "BAD".
//
// Arduino IDE: select your ESP32-C6 board and set "USB CDC On Boot: Enabled".
// Serial Monitor: 115200 baud, line ending "Newline".
// Close the Serial Monitor before the Pi uses the port.

struct RfSignal {
  uint32_t seq;
  float freqKhz, widthKhz, snrDb;
  int seenPct;
  char origin[8], change[8];
};

struct RfFamily {
  uint32_t seq;
  float centreKhz, spacingHz, strongestKhz, snrDb;
  int members;
  char source[10];
};

struct RfSummary {
  uint32_t seq;
  int total, self, clock, noLink, unsure, fresh, gone;
  char quality[10];
};

// Newest valid data, for your display or LoRa code.
RfSummary lastSummary;
RfFamily lastFamily;
RfSignal lastSignal;

char line[160];
size_t used = 0;
bool tooLong = false;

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

// Checks the CRC and cuts it off. Returns the text after '$', or nullptr.
char *checkFrame(char *s) {
  if (s[0] != '$') return nullptr;
  char *star = strrchr(s, '*');
  if (!star || strlen(star + 1) != 4) return nullptr;
  if (crc16(s + 1, star - s - 1) != (uint16_t)strtoul(star + 1, nullptr, 16)) return nullptr;
  *star = '\0';
  return s + 1;
}

bool parseSignal(const char *body, RfSignal &r) {
  unsigned long seq;
  int n = sscanf(body, "RF,%lu,%f,%f,%f,%d,%7[^,],%7s", &seq, &r.freqKhz,
                 &r.widthKhz, &r.snrDb, &r.seenPct, r.origin, r.change);
  r.seq = seq;
  return n == 7;
}

bool parseFamily(const char *body, RfFamily &r) {
  unsigned long seq;
  int n = sscanf(body, "RFFAM,%lu,%f,%f,%d,%f,%f,%9s", &seq, &r.centreKhz, &r.spacingHz,
                 &r.members, &r.strongestKhz, &r.snrDb, r.source);
  r.seq = seq;
  return n == 7;
}

bool parseSummary(const char *body, RfSummary &r) {
  unsigned long seq;
  int n = sscanf(body, "RFSUM,%lu,%d,%d,%d,%d,%d,%d,%d,%9s", &seq, &r.total, &r.self,
                 &r.clock, &r.noLink, &r.unsure, &r.fresh, &r.gone, r.quality);
  r.seq = seq;
  return n == 9;
}

const char *originText(const char *o) {
  if (strcmp(o, "SELF") == 0) return "linked to Pi load";
  if (strcmp(o, "CLOCK") == 0) return "matches Pi display timing";
  if (strcmp(o, "NOLINK") == 0) return "no link found";
  return "unsure";
}

// ---- Put your own display or LoRa code in these three functions. ----
// Do not Serial.print here: the Pi expects exactly one reply line.
void onSignal(const RfSignal &r) {
}
void onFamily(const RfFamily &r) {
}
void onSummary(const RfSummary &r) {
}

// Decodes one line and writes the reply text. Returns false if invalid.
bool handleLine(char *s, char *reply, size_t size) {
  char *body = checkFrame(s);
  if (!body) return false;

  RfSignal sig;
  if (parseSignal(body, sig)) {
    lastSignal = sig;
    onSignal(sig);
    snprintf(reply, size, "ACK,%lu  SIGNAL %.4f MHz, width %.1f kHz, %.1f dB, seen %d%%, %s, %s",
             (unsigned long)sig.seq, sig.freqKhz / 1000.0, sig.widthKhz, sig.snrDb,
             sig.seenPct, originText(sig.origin), sig.change);
    return true;
  }
  RfFamily fam;
  if (parseFamily(body, fam)) {
    lastFamily = fam;
    onFamily(fam);
    snprintf(reply, size, "ACK,%lu  GROUP %d signals at %.3f MHz grid, spacing %.2f kHz, strongest %.4f MHz %.1f dB (%s)",
             (unsigned long)fam.seq, fam.members, fam.centreKhz / 1000.0,
             fam.spacingHz / 1000.0, fam.strongestKhz / 1000.0, fam.snrDb, fam.source);
    return true;
  }
  RfSummary sum;
  if (parseSummary(body, sum)) {
    lastSummary = sum;
    onSummary(sum);
    snprintf(reply, size, "ACK,%lu  SUMMARY total %d: Pi-load %d, display %d, no-link %d, unsure %d | new %d, gone %d | power %s",
             (unsigned long)sum.seq, sum.total, sum.self, sum.clock, sum.noLink,
             sum.unsure, sum.fresh, sum.gone, sum.quality);
    return true;
  }
  return false;
}

void setup() {
  Serial.begin(115200);
}

void loop() {
  while (Serial.available()) {
    char c = Serial.read();
    if (c == '\n') {
      line[used] = '\0';
      char reply[220];
      if (!tooLong && handleLine(line, reply, sizeof(reply))) Serial.println(reply);
      else Serial.println("BAD");
      used = 0;
      tooLong = false;
    } else if (c != '\r') {
      if (used < sizeof(line) - 1) line[used++] = c;
      else tooLong = true;  // reject the whole line
    }
  }
}
