#!/bin/bash
# Record a 600-s NavIC L1 / GPS L1 dataset (8 Msps, 8-bit I/Q, cs8) to the SD card, check it, copy it to
# the My Passport disk and verify the copy. Waits for any running l1_rx --live to finish first.
set -u
ROOT="/home/jitusanwale/Desktop/NavIC L1"
DEST="/media/jitusanwale/My Passport/NavIC L1 Signal Generator-Software Receiver/datasets"
STAMP=$(date +%Y%m%d_%H%M)
LOCAL="$ROOT/captures"
NAME="sky_L1_8M_600s_$STAMP"
LOG="$LOCAL/$NAME.log"
FS=8000000; DUR=600
HT="hackrf_transfer -f 1575420000 -s $FS -b 7000000 -a 1 -l 32 -g 30"
while pgrep -f "l1_rx --live" >/dev/null; do sleep 20; done
sleep 5
echo "== $(date -Is) 60-s write test to SD card" | tee "$LOG"
TEST="$LOCAL/sdtest_60s.cs8"
$HT -n $((FS*60)) -r "$TEST" >> "$LOG" 2>&1
SZ=$(stat -c %s "$TEST" 2>/dev/null || echo 0)
SHORT=$(grep -E "MiB / [0-9.]+ sec" "$LOG" | awk 'NR>1 {if ($1/$4 < 15.5) n++} END{print n+0}')
echo "test size $SZ (expected $((FS*60*2))), readings below 15.5 MiB/s: $SHORT" | tee -a "$LOG"
rm -f "$TEST"
if [ "$SZ" -ne $((FS*60*2)) ] || [ "$SHORT" -gt 0 ]; then echo "SD card test FAILED - not recording" | tee -a "$LOG"; exit 2; fi
echo "== $(date -Is) recording $DUR s to $LOCAL/$NAME.cs8" | tee -a "$LOG"
START=$(date -Is)
$HT -n $((FS*DUR)) -r "$LOCAL/$NAME.cs8" > "$LOCAL/$NAME.transfer.log" 2>&1
END=$(date -Is)
SZ=$(stat -c %s "$LOCAL/$NAME.cs8" 2>/dev/null || echo 0)
SHORT=$(grep -E "MiB / [0-9.]+ sec" "$LOCAL/$NAME.transfer.log" | awk 'NR>1 {if ($1/$4 < 15.5) n++} END{print n+0}')
echo "recorded $SZ bytes (expected $((FS*DUR*2))), readings below 15.5 MiB/s: $SHORT" | tee -a "$LOG"
cat > "$LOCAL/$NAME.txt" <<META
NavIC L1 / GPS L1 sky recording
file:        $NAME.cs8
format:      complex int8 (I,Q interleaved), 8.000 Msps, centre 1575.420 MHz (IF 0)
front end:   HackRF One r7, 7-MHz baseband filter, RF amp on, LNA 32 dB, VGA 30 dB, antenna power off
antenna:     rooftop multi-band active antenna, 25 m HLF-400, bias-T + inline LNA (as in the paper)
reference:   20.108493703 N, 73.953308936 E, 532.373 m (ITRF2020, epoch 2026.930, CSRS-PPP)
start (host clock): $START
end   (host clock): $END
duration:    $DUR s, size $SZ bytes, readings below full rate: $SHORT
replay:      l1_rx --file $NAME.cs8 --fs 8e6
META
echo "== $(date -Is) copying to $DEST" | tee -a "$LOG"
mkdir -p "$DEST"
SUM1=$(sha256sum "$LOCAL/$NAME.cs8" | cut -d' ' -f1)
cp "$LOCAL/$NAME.cs8" "$LOCAL/$NAME.txt" "$LOCAL/$NAME.transfer.log" "$DEST/"
SUM2=$(sha256sum "$DEST/$NAME.cs8" | cut -d' ' -f1)
echo "sha256 SD $SUM1" | tee -a "$LOG"; echo "sha256 USB $SUM2" | tee -a "$LOG"
[ "$SUM1" = "$SUM2" ] && echo "COPY VERIFIED" | tee -a "$LOG" || echo "COPY MISMATCH" | tee -a "$LOG"
echo "$SUM1  $NAME.cs8" > "$DEST/$NAME.sha256"
cp "$LOG" "$DEST/"
echo "== $(date -Is) done" | tee -a "$LOG"
